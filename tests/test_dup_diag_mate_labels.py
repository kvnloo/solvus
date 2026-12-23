"""Duplicate-rate diagnostic counts each template once, whatever the READ1/READ2 labels, QNAMEs or strand."""
from __future__ import annotations

import numpy as np
import pytest

pysam = pytest.importorskip("pysam")

from solvus import _core  # noqa: E402

pytestmark = pytest.mark.skipif(not _core.HAVE_HTSLIB, reason="htslib not compiled in")

RL = 50
RC = str.maketrans("ACGT", "TGCA")
SEQ = "".join(np.random.default_rng(17).choice(list("ACGT"), 4000))
FR, FF, RR = (False, True), (False, False), (True, True)


def _tpl(a, b, strands=FR, a_is_r1=True, isize=None):
    """One template: mate `a` at a, mate `b` at b, with (isize_a, isize_b)."""
    span = b + RL - a
    return (a, b, strands, a_is_r1, (span, -span) if isize is None else isize)


# 21 distinct fragments plus one duplicate: 22 templates, 1 duplicate.
BACKGROUND = [_tpl(100 + 7 * i, 400 + 7 * i, a_is_r1=i % 2 == 0) for i in range(21)] + [_tpl(100, 400)]


def _write(tmp_path, templates, *, name="t", seq=SEQ, swap=False, rename=False, rc=False, flip_ties=False, alts=()):
    ref = seq.translate(RC)[::-1] if rc else seq
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chrT\n{ref}\n")
    pysam.faidx(str(fa))
    header = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrT", "LN": len(ref)}]})
    reads = []
    for i, (a, b, (a_rev, b_rev), a_is_r1, isizes) in enumerate(templates):
        pos, revs = [a, b], [a_rev, b_rev]
        if rc:
            pos, revs, isizes = [len(ref) - p - RL for p in pos], [not r for r in revs], [-x for x in isizes]
        for m in (0, 1):
            r = pysam.AlignedSegment(header)
            r.query_name = f"z{(i * 7919) % 100003}" if rename else f"q{i}"
            r.reference_id = r.next_reference_id = 0
            r.reference_start, r.next_reference_start = pos[m], pos[1 - m]
            r.is_paired = r.is_proper_pair = True
            r.is_reverse, r.mate_is_reverse = revs[m], revs[1 - m]
            r.is_read1 = (m == 0) == (a_is_r1 != swap)
            r.is_read2 = not r.is_read1
            r.template_length = isizes[m]
            r.mapping_quality = 60
            r.cigartuples = [(0, RL)]
            s = list(ref[pos[m] : pos[m] + RL])
            for g in alts:
                if i % 4 == 0 and 0 <= g - pos[m] < RL:
                    s[g - pos[m]] = "A" if ref[g] != "A" else "C"
            r.query_sequence = "".join(s)
            r.query_qualities = pysam.qualitystring_to_array("I" * RL)
            reads.append(r)
    if flip_ties:
        reads.reverse()
    reads.sort(key=lambda r: r.reference_start)
    bam = tmp_path / f"{name}.bam"
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
        for r in reads:
            out.write(r)
    pysam.index(str(bam))
    return str(bam), str(fa), len(ref)


def _scan(tmp_path, templates, targets=None, *, alts=(), **kw):
    """Scan the templates as tumour (alts planted) against the same templates without alts."""
    tumor, fa, n = _write(tmp_path, templates, alts=alts, **kw)
    normal = _write(tmp_path, templates, name="n", **kw)[0]
    return _core.scan_somatic_htslib(tumor, normal, fa, targets or [("chrT", 0, n, 0)], 1)


def _rates(scan):
    return scan["channel"]["tumor_est_dup_rate"], scan["channel"]["normal_est_dup_rate"]


VARIANTS = {
    "base": {},
    "swap": {"swap": True},
    "rename": {"rename": True},
    "rc": {"rc": True},
    "swap_rename_rc": {"swap": True, "rename": True, "rc": True},
    "flip_ties": {"flip_ties": True},
}


def _assert_counts(tmp_path, templates, n_templates, n_dups):
    want = (n_dups + 1) / (n_templates + len(BACKGROUND))
    got = {k: _rates(_scan(tmp_path, BACKGROUND + templates, **kw)) for k, kw in VARIANTS.items()}
    assert got == {k: (want, want) for k in VARIANTS}


def test_f1r2_and_f2r1_fragments_with_one_span_are_not_duplicates(tmp_path):
    pair = [_tpl(1000, 1200), _tpl(1000, 1200, a_is_r1=False)]
    _assert_counts(tmp_path, pair, 2, 0)
    _assert_counts(tmp_path, pair + pair, 4, 2)


def test_opposite_strand_mates_at_one_pos_count_once(tmp_path):
    pair = [_tpl(1000, 1000), _tpl(1000, 1000, a_is_r1=False)]
    _assert_counts(tmp_path, pair[:1], 1, 0)
    _assert_counts(tmp_path, pair, 2, 0)
    _assert_counts(tmp_path, pair + pair, 4, 2)


@pytest.mark.parametrize("isize", [(0, 0), (40, -40), (40, 40)], ids=["zero", "signed", "same_sign"])
@pytest.mark.parametrize("strands", [FF, RR], ids=["FF", "RR"])
def test_same_strand_mates_at_one_pos_count_once(tmp_path, strands, isize):
    one = _tpl(1000, 1000, strands, isize=isize)
    # The second copy has its labels and isize signs exchanged: still the same molecule geometry.
    two = _tpl(1000, 1000, strands, a_is_r1=False, isize=isize[::-1])
    _assert_counts(tmp_path, [one], 1, 0)
    _assert_counts(tmp_path, [one, two], 2, 1)
    _assert_counts(tmp_path, [one, _tpl(1000, 1000, isize=(40, -40))], 2, 0)


@pytest.mark.parametrize("a_is_r1", [True, False])
def test_pairs_straddling_a_target_edge_do_not_depend_on_labels(tmp_path, a_is_r1):
    # Left mates inside the first target, right mates in the gap; then left mates in the gap, right mates inside the second.
    leaving = [_tpl(1400 + i, 1600 + i, a_is_r1=a_is_r1) for i in range(5)]
    entering = [_tpl(1700 + i, 2100 + i, a_is_r1=a_is_r1) for i in range(3)]
    targets = [("chrT", 0, 1500, 0), ("chrT", 2000, 4000, 1)]
    want = 1 / (len(BACKGROUND) + len(leaving))
    for swap in (False, True):
        assert _rates(_scan(tmp_path, BACKGROUND + leaving + entering, targets, swap=swap)) == (want, want)


def test_deep_shared_start_does_not_depend_on_labels(tmp_path):
    stack = [_tpl(1000, 1100 + i) for i in range(200)]
    assert _rates(_scan(tmp_path, stack)) == _rates(_scan(tmp_path, stack, swap=True))


def test_label_swap_keeps_channel_and_calls_across_chunks(tmp_path):
    """Non-overlapping pairs over two 100 kb calibration chunks and a target gap: a swap only exchanges the F1R2/F2R1 strata."""
    rng = np.random.default_rng(5)
    seq = "".join(rng.choice(list("ACGT"), 104_000))
    starts = np.sort(rng.integers(96_000, 103_600, 3000))
    templates = [_tpl(int(p), int(p) + 60 + int(d), a_is_r1=bool(o)) for p, d, o in zip(starts, rng.integers(0, 200, 3000), rng.integers(0, 2, 3000))]
    targets = [("chrT", 0, 101_000, 0), ("chrT", 101_400, 104_000, 1)]
    alts = (97_000, 99_990, 102_000)
    base, renamed, swapped = (_scan(tmp_path, templates, targets, seq=seq, alts=alts, **kw) for kw in ({}, {"rename": True}, {"swap": True}))
    assert [c[1] - 1 for c in base["calls"]] == list(alts)
    assert renamed["channel"] == base["channel"] and renamed["calls"] == base["calls"]
    got, want = dict(swapped["channel"]), dict(base["channel"])
    got["eps_f1r2"], got["eps_f2r1"] = got["eps_f2r1"], got["eps_f1r2"]
    assert got.pop("bg_f1r2") == pytest.approx(1.0 - want.pop("bg_f1r2"), abs=1e-12)
    assert got == want
    # Columns 13 and 14 are the alt F1R2/F2R1 counts.
    assert swapped["calls"] == [(*c[:13], c[14], c[13], *c[15:]) for c in base["calls"]]
