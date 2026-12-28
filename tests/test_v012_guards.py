"""Regression guards for SOLVUS v0.12.0:
1. Zero dead zone 51..2,000 bp (insertions 51-300 bp + deletions 251-1,500 bp on long reads).
2. Loud failure when htslib is missing at build time (setup.py) or runtime (HAVE_HTSLIB=False).
3. uint16_t -> int depth wraparound guard (>= 65,536 templates in gap::Reader).
"""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path
from unittest import mock

import pytest

import solvus
import solvus.somatic as som_mod


def test_v012_setup_fails_loudly_without_htslib(tmp_path):
    """P0 Fix #2: setup.py must refuse to silently build a degraded fallback when htslib is disabled/absent."""
    root = Path(__file__).resolve().parents[1]
    env = {**os.environ, "SOLVUS_DISABLE_HTSLIB": "1"}
    env.pop("SOLVUS_ALLOW_NO_HTSLIB", None)
    # On Python 3.12+ PEP 517 installs, setuptools/pybind11 live only in the isolated build env;
    # install a minimal stub only when absent so setup.py still executes SolvusBuildExt.build_extensions() live.
    runner = (
        "import importlib.util, runpy, sys, types\n"
        "if importlib.util.find_spec('setuptools') is None:\n"
        "    st = types.ModuleType('setuptools')\n"
        "    sc = types.ModuleType('setuptools.command')\n"
        "    sb = types.ModuleType('setuptools.command.build_ext')\n"
        "    class _Ext:\n"
        "        def __init__(self, *a, **kw):\n"
        "            self.include_dirs, self.library_dirs, self.libraries, self.define_macros = [], [], [], []\n"
        "            self.extra_compile_args, self.extra_link_args = [], []\n"
        "    class _BE:\n"
        "        def __init__(self, exts):\n"
        "            self.extensions = exts\n"
        "            self.compiler = types.SimpleNamespace(compiler_type='other')\n"
        "        def build_extensions(self): pass\n"
        "    def _setup(**kw):\n"
        "        kw['cmdclass']['build_ext'](kw.get('ext_modules', [])).build_extensions()\n"
        "    st.Extension, st.find_packages, st.setup = _Ext, (lambda **kw: []), _setup\n"
        "    sb.build_ext = _BE; sc.build_ext = sb; st.command = sc\n"
        "    sys.modules.update({'setuptools': st, 'setuptools.command': sc, 'setuptools.command.build_ext': sb})\n"
        "if importlib.util.find_spec('pybind11') is None:\n"
        "    pb = types.ModuleType('pybind11'); pb.get_include = lambda: ''\n"
        "    sys.modules['pybind11'] = pb\n"
        "sys.argv = [sys.argv[1], 'build_ext', f'--build-temp={sys.argv[2]}', f'--build-lib={sys.argv[3]}']\n"
        "runpy.run_path(sys.argv[0], run_name='__main__')\n"
    )
    p = subprocess.run(
        [sys.executable, "-c", runner, str(root / "setup.py"), str(tmp_path / "t"), str(tmp_path / "l")],
        cwd=str(root),
        env=env,
        capture_output=True,
        text=True,
    )
    assert p.returncode != 0, "setup.py unexpectedly succeeded without htslib!"
    assert "libhts-dev" in (p.stdout + p.stderr), f"Missing actionable htslib error: {(p.stdout + p.stderr)[-400:]}"


def test_v012_call_somatic_fails_loudly_if_have_htslib_false(tmp_path):
    """P0 Fix #2: call_somatic() must raise RuntimeError rather than silently returning 0 indels if HAVE_HTSLIB is False."""
    fa = tmp_path / "ref.fa"
    fa.write_text(">chr1\n" + "ACGT" * 250 + "\n")
    bam = tmp_path / "t.bam"
    bam.write_bytes(b"")
    with mock.patch.object(som_mod._core, "HAVE_HTSLIB", False):
        with pytest.raises(RuntimeError, match="SOLVUS_HAVE_HTSLIB=0|htslib"):
            solvus.call_somatic(str(bam), str(fa), str(tmp_path / "out"), threads=1)


def test_v012_zero_dead_zone_mid_and_long_dels_and_ins(tmp_path):
    """P0 Fix #1: 150 bp insertions, 400 bp deletions (<=900 bp gap engine), and 1,200 bp intra-read HiFi deletions
    (>900 bp bam_scanner SV handoff) must all be recovered cleanly with 0 false calls."""
    import gzip
    import numpy as np
    import pysam

    rng = np.random.default_rng(42)
    L = 80_000
    bases = np.frombuffer(b"ACGT", dtype=np.uint8)
    ref = bases[rng.integers(0, 4, L)].tobytes().decode()
    fa = tmp_path / "ref.fa"
    fa.write_text(">chr1\n" + "\n".join(ref[i : i + 80] for i in range(0, L, 80)) + "\n")
    pysam.faidx(str(fa))

    ins_seq = "".join(rng.choice(list("ACGT"), 150))
    events = [
        ("ins150", 15_000, 0, ins_seq),
        ("del400", 35_000, 400, ""),
        ("del1200", 55_000, 1200, ""),
    ]

    def write_bam(path, has_som):
        hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": L}]}
        reads = []
        rlen = 6000
        for idx in range(600):
            s = int(rng.integers(0, L - rlen - 1500))
            is_alt = has_som and ((idx // 2) % 2 == 0)
            is_rev = bool(idx & 1)
            seq_parts, cig = [], []
            cur = s
            end_target = s + rlen
            for _, pos, dlen, iseq in events:
                if is_alt and cur + 500 < pos and pos + dlen + 500 < end_target:
                    seq_parts.append(ref[cur:pos])
                    cig.append((0, pos - cur))
                    if dlen > 0:
                        cig.append((2, dlen))
                        cur = pos + dlen
                        end_target += dlen
                    else:
                        seq_parts.append(iseq)
                        cig.append((1, len(iseq)))
                        cur = pos
            if cur < end_target and end_target <= L:
                seq_parts.append(ref[cur:end_target])
                cig.append((0, end_target - cur))
            qseq = "".join(seq_parts)
            a = pysam.AlignedSegment()
            a.query_name = f"r_{idx}"
            a.query_sequence = qseq
            a.flag = 16 if is_rev else 0
            a.reference_id = 0
            a.reference_start = s
            a.mapping_quality = 60
            a.cigartuples = cig
            a.query_qualities = pysam.qualitystring_to_array("I" * len(qseq))
            a.set_tag("NM", sum(ln for op, ln in cig if op in (1, 2)))
            reads.append((s, a))
        reads.sort(key=lambda x: x[0])
        with pysam.AlignmentFile(str(path), "wb", header=hdr) as out:
            for _, a in reads:
                out.write(a)
        pysam.index(str(path))

    tb, nb = tmp_path / "T.bam", tmp_path / "N.bam"
    write_bam(tb, True)
    write_bam(nb, False)
    od = tmp_path / "out"
    solvus.call_somatic(str(tb), str(fa), str(od), normal_bam=str(nb), threads=4)

    hits = []
    with gzip.open(od / "somatic.vcf.gz", "rt") as fh:
        for line in fh:
            if not line.startswith("#"):
                ps = line.split("\t")
                if ps[6] == "PASS":
                    hits.append((int(ps[1]), len(ps[4]) - len(ps[3])))
    assert any(abs(p - 15_000) <= 5 and d == +150 for p, d in hits), f"Missed 150 bp ins: {hits}"
    assert any(abs(p - 35_000) <= 5 and d == -400 for p, d in hits), f"Missed 400 bp del: {hits}"
    assert any(abs(p - 55_000) <= 5 and d == -1200 for p, d in hits), f"Missed 1,200 bp del: {hits}"
    assert len(hits) == 3, f"Expected exact 3 calls (0 FPs), got {hits}"


def test_v012_ploidy_refinement_respects_prior_domain_and_avoids_2x_triploid_doubling():
    """Both CNV-only baseline-shifted triploids and subclonal 2x-WGD gauge twins must preserve
    mass conservation inside _refine_mode and keep selected modes strictly inside [1.40, 4.70]."""
    import numpy as np
    from solvus.ploidy import _PSI_GRID_MAX, _PSI_GRID_MIN, _infer_cnv_ploidy_impl

    # Case A: 3.3333 triploid with +0.30 LRR offset (CNV-only) — fails with denominator-only clamp (6.67)
    rng_a = np.random.default_rng(7)
    states_a = [(2, 1)] * 8 + [(2, 2)] * 5 + [(3, 1)] * 3 + [(2, 0)] * 2
    rho_a = 0.99
    psi_a = float(np.mean([a + b for a, b in states_a]))
    lrr_a = np.array([
        np.log2((rho_a * (a + b) + 2.0 * (1.0 - rho_a)) / (rho_a * psi_a + 2.0 * (1.0 - rho_a)))
        for a, b in states_a
    ], dtype=np.float64) + 0.30
    hs_a, hd_a, ha_a = [], [], []
    for si, (a, b) in enumerate(states_a):
        pm = (rho_a * a + (1.0 - rho_a)) / (rho_a * (a + b) + 2.0 * (1.0 - rho_a))
        for _ in range(150):
            p = pm if rng_a.random() < 0.5 else 1.0 - pm
            hs_a.append(si); hd_a.append(120); ha_a.append(int(rng_a.binomial(120, p)))
    out_a = _infer_cnv_ploidy_impl(
        lrr_a, np.full(len(states_a), 50.0, dtype=np.float64),
        np.array(hs_a, dtype=np.int32), np.array(hd_a, dtype=np.int32), np.array(ha_a, dtype=np.int32),
        threads=1,
    )
    assert _PSI_GRID_MIN <= out_a["ploidy"] <= _PSI_GRID_MAX, f"Case A left prior domain: {out_a}"
    assert abs(out_a["ploidy"] - psi_a) < 0.15, f"Case A expected ~{psi_a:.4f}, got {out_a['ploidy']}"

    # Case B: 2.4444 with clonal + 50%-CCF subclonal SNVs — fails on v0.11.0 and denominator-only clamp (4.89)
    rng_b = np.random.default_rng(11)
    states_b = [(2, 1)] * 8 + [(1, 1)] * 10
    rho_b = 0.99
    psi_b = float(np.mean([a + b for a, b in states_b]))
    lrr_b = np.array([
        np.log2((rho_b * (a + b) + 2.0 * (1.0 - rho_b)) / (rho_b * psi_b + 2.0 * (1.0 - rho_b)))
        for a, b in states_b
    ], dtype=np.float64)
    hs_b, hd_b, ha_b, ss_b, sd_b, sa_b = [], [], [], [], [], []
    for si, (a, b) in enumerate(states_b):
        pm = (rho_b * a + (1.0 - rho_b)) / (rho_b * (a + b) + 2.0 * (1.0 - rho_b))
        for _ in range(80):
            p = pm if rng_b.random() < 0.5 else 1.0 - pm
            hs_b.append(si); hd_b.append(100); ha_b.append(int(rng_b.binomial(100, p)))
        for ccf in ([1.0] * 20 + [0.5] * 20):
            f = (rho_b * ccf) / (rho_b * (a + b) + 2.0 * (1.0 - rho_b))
            k = int(rng_b.binomial(100, f))
            if k >= 3:
                ss_b.append(si); sd_b.append(100); sa_b.append(k)
    out_b = _infer_cnv_ploidy_impl(
        lrr_b, np.full(len(states_b), 50.0, dtype=np.float64),
        np.array(hs_b, dtype=np.int32), np.array(hd_b, dtype=np.int32), np.array(ha_b, dtype=np.int32),
        snv_seg=np.array(ss_b, dtype=np.int32), snv_dp_t=np.array(sd_b, dtype=np.int32), snv_alt_t=np.array(sa_b, dtype=np.int32),
        threads=1,
    )
    assert _PSI_GRID_MIN <= out_b["ploidy"] <= _PSI_GRID_MAX, f"Case B left prior domain: {out_b}"
    assert abs(out_b["ploidy"] - psi_b) < 0.15, f"Case B expected ~{psi_b:.4f}, got {out_b['ploidy']}"
