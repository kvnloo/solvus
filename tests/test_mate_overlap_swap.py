"""Overlap exclusion in calibration must not depend on mate labels or on reference strand."""
import numpy as np
import pytest

pytest.importorskip("pysam")
import pysam  # noqa: E402

from solvus import _core  # noqa: E402

if not getattr(_core, "HAVE_HTSLIB", False):
    pytest.skip("solvus._core built without htslib", allow_module_level=True)

L, RL = 12000, 100
# Fitted by floating-point EM over the scored candidates, so equal only up to summation order.
EM_FIELDS = ("pi_som", "vaf_alpha", "vaf_beta")


def _templates(rng, seq, n, tlen, identical, indels, somatic):
    """Yield (tlen, forward mate, reverse mate); the noisier mate is READ2 before any swap."""
    for _ in range(n):
        t = int(rng.integers(tlen[0], tlen[1] + 1))
        s = int(rng.integers(0, L - t))
        r1_fwd = bool(rng.random() < 0.5)
        alt = rng.random() < 0.3
        mates = []
        for rev in (False, True):
            clean = rev != r1_fwd
            p = s + t - RL if rev else s
            b = list(seq[p : p + RL])
            for k in somatic if alt else ():
                if p <= k < p + RL:
                    b[k - p] = "ACGT"[("ACGT".index(seq[k]) + 1) % 4]
            for x in np.nonzero(rng.random(RL) < (0.0005 if clean else 0.004))[0]:
                b[x] = "ACGT"[("ACGT".index(b[x]) + int(rng.integers(1, 4))) % 4]
            # Disjoint quality alphabets: the scorer never has to break a base-quality tie between mates.
            q = rng.choice([32, 37, 41] if clean else [22, 31, 36], RL)
            cigar = f"{RL}M"
            if indels and not clean and rng.random() < 0.05:
                cigar = f"50M1I{RL - 51}M"
            mates.append((p, "".join(b), q, cigar, 0x40 if clean else 0x80))
        if identical:
            mates[1] = mates[0][:4] + (mates[0][4] ^ 0xC0,)
        yield t, mates


def _revcomp(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def _scan(tmp_path, name, tlen, xor=0, forward_only=False, identical=False, indels=True, rc=False, zero_isize=False, threads=1):
    rng = np.random.default_rng(11)
    seq = "".join("ACGT"[i] for i in rng.integers(0, 4, L))
    fa = tmp_path / f"{name}.fa"
    fa.write_text(f">chr1\n{_revcomp(seq) if rc else seq}\n")
    pysam.faidx(str(fa))
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": L}]}
    )
    paths = []
    for side, somatic in (("T", range(900, L - 900, 1700)), ("N", ())):
        reads = []
        for i, (t, mates) in enumerate(_templates(rng, seq, L * 40 // 150, tlen, identical, indels, somatic)):
            if rc:
                mates = [(L - p - RL, _revcomp(b), q[::-1], c, lab) for p, b, q, c, lab in reversed(mates)]
            for rev, (p, b, q, cigar, label) in enumerate(mates):
                a = pysam.AlignedSegment(header)
                a.query_name, a.flag = f"{side}{i}", (0x3 | (0x10 if rev else 0x20) | label) ^ xor
                a.reference_id = a.next_reference_id = 0
                a.reference_start, a.next_reference_start = p, mates[1 - rev][0]
                a.template_length = 0 if zero_isize else (-t if rev else t)
                a.mapping_quality, a.cigarstring, a.query_sequence, a.query_qualities = 60, cigar, b, q.tolist()
                if not (rev and forward_only):
                    reads.append(a)
        reads.sort(key=lambda a: a.reference_start)
        paths.append(str(tmp_path / f"{name}_{side}.bam"))
        with pysam.AlignmentFile(paths[-1], "wb", header=header) as f:
            for a in reads:
                f.write(a)
        pysam.index(paths[-1])
    return _core.scan_somatic_htslib(*paths, str(fa), [("chr1", 0, L, 0)], threads)


@pytest.mark.parametrize("tlen", [(100, 130), (130, 190), (210, 260)], ids=["deep", "partial", "none"])
def test_read1_read2_swap_leaves_calibration_and_scores_unchanged(tmp_path, tlen):
    base, swap = _scan(tmp_path, "base", tlen), _scan(tmp_path, "swap", tlen, xor=0xC0)
    a, b = dict(base["channel"]), dict(swap["channel"])
    # Relabelling mates turns every F1R2 template into F2R1, so the two orientation channels trade places.
    b["eps_f1r2"], b["eps_f2r1"] = b["eps_f2r1"], b["eps_f1r2"]
    assert a.pop("bg_f1r2") == pytest.approx(1.0 - b.pop("bg_f1r2"), abs=1e-15)
    for k in EM_FIELDS:
        assert a.pop(k) == pytest.approx(b.pop(k), rel=1e-12)
    assert {k: (a[k], b[k]) for k in a if a[k] != b[k]} == {}
    assert len(base["calls"]) >= 5
    for x, y in zip(base["calls"], swap["calls"], strict=True):
        assert x[:11] == y[:11] and (x[13], x[14]) == (y[14], y[13]) and x[15:] == y[15:]
        assert x[11:13] == pytest.approx(y[11:13], rel=1e-12)


def test_read1_read2_swap_zero_isize_and_thread_invariance(tmp_path):
    """Unset TLEN (isize=0) falls back symmetrically and multi-thread matches 1-thread."""
    base = _scan(tmp_path, "zbase", (130, 190), zero_isize=True, threads=1)
    swap = _scan(tmp_path, "zswap", (130, 190), xor=0xC0, zero_isize=True, threads=4)
    a, b = dict(base["channel"]), dict(swap["channel"])
    b["eps_f1r2"], b["eps_f2r1"] = b["eps_f2r1"], b["eps_f1r2"]
    assert a.pop("bg_f1r2") == pytest.approx(1.0 - b.pop("bg_f1r2"), abs=1e-15)
    for k in EM_FIELDS:
        assert a.pop(k) == pytest.approx(b.pop(k), rel=1e-12)
    assert {k: (a[k], b[k]) for k in a if a[k] != b[k]} == {}


def test_overlapping_mates_are_counted_once_per_template(tmp_path):
    """Control: identical fully overlapping mates calibrate exactly like one read per template."""
    pair, one_mate, unpaired = (
        _scan(tmp_path, f"x{xor}{fwd}", (RL, RL), xor, fwd, identical=True)["channel"]
        for xor, fwd in ((0, False), (0x2, True), (0x2, False))
    )
    fields = ("eps_f1r2", "eps_f2r1", "kappa_sub", "eps_ins", "eps_ins_n", "eps_del_n", "end_err_mult", "bq_err_mult")
    for k in fields:
        assert pair[k] == one_mate[k], k
    assert any(unpaired[k] != one_mate[k] for k in fields)


@pytest.mark.parametrize("tlen", [(100, 130), (130, 190)], ids=["deep", "partial"])
def test_reverse_complement_leaves_substitution_calibration_unchanged(tmp_path, tlen):
    """Odd-length templates have a centre base that is equally far from both 5' ends."""
    a, b = (_scan(tmp_path, n, tlen, indels=False, rc=n == "rc")["channel"] for n in ("fwd", "rc"))
    for k in ("kappa_sub", "eps_dup", "end_err_mult", "bq_err_mult", "eps_q20"):
        assert a[k] == pytest.approx(b[k], rel=1e-12), k
