"""Regression tests for relocated CRAM reference binding, companion indexes, and pysam CRAM fallback."""
from __future__ import annotations

import shutil
from pathlib import Path

import numpy as np
import pytest

import solvus
from solvus import _io
from solvus.somatic import _scan_somatic_pysam

pysam = pytest.importorskip("pysam")
pytestmark = pytest.mark.filterwarnings("error")


def _make_relocated_cram_fixture(tmp_path: Path, monkeypatch):
    orig_dir, moved_dir = tmp_path / "orig_ref", tmp_path / "moved_ref"
    orig_dir.mkdir()
    moved_dir.mkdir()
    fa_orig = orig_dir / "ref.fa"
    seq = "".join(np.array(list("ACGT"))[np.random.default_rng(77).integers(0, 4, size=20000)])
    fa_orig.write_text(">chr1\n" + "\n".join(seq[i : i + 80] for i in range(0, len(seq), 80)) + "\n", encoding="utf-8")
    pysam.faidx(str(fa_orig))
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": len(seq)}]}
    mut = "A" if seq[5000] != "A" else "C"
    paths = {}
    for nm, is_tumor in (("t", True), ("n", False)):
        bam, cram = tmp_path / f"{nm}.bam", tmp_path / f"{nm}.cram"
        with pysam.AlignmentFile(str(bam), "wb", header=hdr) as out:
            for i in range(400):
                pos = 4000 + (i * 5) % 2000
                rseq = list(seq[pos : pos + 100])
                hit = is_tumor and pos <= 5000 < pos + 100 and (i % 4 < 2)
                if hit:
                    rseq[5000 - pos] = mut
                a = pysam.AlignedSegment(out.header)
                a.query_name, a.query_sequence, a.flag = f"{nm}{i}", "".join(rseq), (99 if i % 2 == 0 else 147)
                a.reference_id, a.reference_start, a.mapping_quality, a.cigar = 0, pos, 60, [(0, 100)]
                a.next_reference_id, a.next_reference_start, a.template_length = 0, pos, 100
                a.query_qualities = pysam.qualitystring_to_array("I" * 100)
                a.set_tag("NM", 1 if hit else 0)
                out.write(a)
        pysam.sort("-o", str(bam) + ".s.bam", str(bam))
        Path(str(bam) + ".s.bam").replace(bam)
        pysam.index(str(bam))
        with pysam.AlignmentFile(str(bam), "rb") as src, pysam.AlignmentFile(
            str(cram), "wc", header=src.header, reference_filename=str(fa_orig)
        ) as dst:
            for rec in src:
                dst.write(rec)
        pysam.index(str(cram))
        paths[f"{nm}_bam"], paths[f"{nm}_cram"] = bam, cram
    fa_moved = moved_dir / "ref_moved.fa"
    shutil.move(str(fa_orig), str(fa_moved))
    shutil.move(str(fa_orig) + ".fai", str(fa_moved) + ".fai")
    monkeypatch.setenv("REF_PATH", str(tmp_path / "no_ref_path"))
    monkeypatch.setenv("REF_CACHE", str(tmp_path / "no_ref_cache"))
    paths["ref"] = fa_moved
    return paths


def test_relocated_cram_htslib_parity_and_companion_indexes(tmp_path: Path, monkeypatch):
    if not getattr(solvus._core, "HAVE_HTSLIB", False):
        pytest.skip("requires htslib native core")
    fx = _make_relocated_cram_fixture(tmp_path, monkeypatch)
    sm_bam = solvus.call_somatic(str(fx["t_bam"]), str(fx["ref"]), str(tmp_path / "ob"), normal_bam=str(fx["n_bam"]), threads=2)
    sm_cram = solvus.call_somatic(str(fx["t_cram"]), str(fx["ref"]), str(tmp_path / "oc"), normal_bam=str(fx["n_cram"]), threads=2)
    assert sm_bam["channel_summary"]["callable_bp"] > 0
    assert sm_cram["channel_summary"]["callable_bp"] == sm_bam["channel_summary"]["callable_bp"]
    assert sm_cram["channel_summary"]["mean_eps_f1r2"] == sm_bam["channel_summary"]["mean_eps_f1r2"]
    assert sm_bam["n_snvs_pass"] >= 1 and sm_cram["n_snvs_pass"] == sm_bam["n_snvs_pass"]

    t2_cram = tmp_path / "t2.cram"
    shutil.copy(fx["t_cram"], t2_cram)
    shutil.copy(str(fx["t_cram"]) + ".crai", tmp_path / "t2.crai")
    assert _io.validate_bam_and_fasta(str(t2_cram), str(fx["ref"])) == [("chr1", 20000)]

    t2_bam = tmp_path / "t2.bam"
    shutil.copy(fx["t_bam"], t2_bam)
    pysam.index("-c", str(t2_bam))
    shutil.move(str(t2_bam) + ".csi", tmp_path / "t2.csi")
    assert _io.validate_bam_and_fasta(str(t2_bam), str(fx["ref"])) == [("chr1", 20000)]

    # Mismatched index extensions are rejected with format-specific messages.
    cram_with_bai = tmp_path / "cram_only_bai.cram"
    shutil.copy(fx["t_cram"], cram_with_bai)
    (tmp_path / "cram_only_bai.cram.bai").write_bytes(b"x")
    (tmp_path / "cram_only_bai.cram.csi").write_bytes(b"x")
    with pytest.raises(_io.InputMissingError, match="Missing CRAM index"):
        _io.validate_bam_and_fasta(str(cram_with_bai), str(fx["ref"]))

    bam_with_crai = tmp_path / "bam_only_crai.bam"
    shutil.copy(fx["t_bam"], bam_with_crai)
    (tmp_path / "bam_only_crai.bam.crai").write_bytes(b"x")
    with pytest.raises(_io.InputMissingError, match="Missing BAM index"):
        _io.validate_bam_and_fasta(str(bam_with_crai), str(fx["ref"]))

    bad_cram = tmp_path / "bad.cram"
    bad_cram.write_bytes(b"NOT_CRAM_HEADER")
    (tmp_path / "bad.cram.crai").write_bytes(b"x")
    with pytest.raises(_io.CorruptInputError, match="CRAM"):
        _io.validate_bam_and_fasta(str(bad_cram), str(fx["ref"]))


def test_relocated_cram_pysam_fallback(tmp_path: Path, monkeypatch):
    fx = _make_relocated_cram_fixture(tmp_path, monkeypatch)
    monkeypatch.setattr(solvus._core, "HAVE_HTSLIB", False, raising=False)
    assert _io.validate_bam_and_fasta(str(fx["t_cram"]), str(fx["ref"]), str(fx["n_cram"])) == [("chr1", 20000)]
    res_bam = _scan_somatic_pysam(str(fx["t_bam"]), str(fx["n_bam"]), str(fx["ref"]), [("chr1", 4000, 6000, 0)])
    res_cram = _scan_somatic_pysam(str(fx["t_cram"]), str(fx["n_cram"]), str(fx["ref"]), [("chr1", 4000, 6000, 0)])
    assert res_cram["depth_bins"] == res_bam["depth_bins"] and res_cram["calls"] == res_bam["calls"]
    assert any(c[1] == 5001 for c in res_cram["calls"])
