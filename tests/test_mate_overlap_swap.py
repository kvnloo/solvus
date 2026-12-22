"""Overlap exclusion and tie-breaking must be R1/R2-invariant, strand-balanced, and CIGAR-exact."""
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


def _assert_swap_invariant(base, swap, min_calls=0):
    a, b = dict(base["channel"]), dict(swap["channel"])
    # Relabelling mates turns every F1R2 template into F2R1, so the two orientation channels trade places.
    b["eps_f1r2"], b["eps_f2r1"] = b["eps_f2r1"], b["eps_f1r2"]
    assert a.pop("bg_f1r2") == pytest.approx(1.0 - b.pop("bg_f1r2"), abs=1e-15)
    for k in EM_FIELDS:
        assert a.pop(k) == pytest.approx(b.pop(k), rel=1e-12)
    assert {k: (a[k], b[k]) for k in a if a[k] != b[k]} == {}
    assert len(base["calls"]) >= min_calls
    assert len(base["calls"]) == len(swap["calls"])
    for x, y in zip(base["calls"], swap["calls"], strict=True):
        assert x[:11] == y[:11] and (x[13], x[14]) == (y[14], y[13]) and x[15:] == y[15:]
        assert x[11:13] == pytest.approx(y[11:13], rel=1e-12)


def _write_bam(path, header, reads):
    reads.sort(key=lambda a: a.reference_start)
    with pysam.AlignmentFile(path, "wb", header=header) as f:
        for a in reads:
            f.write(a)
    pysam.index(path)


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
            q = rng.choice([32, 37, 41] if clean else [22, 31, 36], RL)
            cigar = f"{RL}M"
            if indels and not clean and rng.random() < 0.05:
                cigar = f"50M1I{RL - 51}M"
            mates.append((p, "".join(b), q, cigar, 0x40 if clean else 0x80))
        if identical:
            mates[1] = mates[0][:4] + (mates[0][4] ^ 0xC0,)
        yield t, mates


def _scan(
    tmp_path,
    name,
    tlen,
    xor=0,
    forward_only=False,
    identical=False,
    indels=True,
    zero_isize=False,
    threads=1,
    intervals=None,
):
    rng = np.random.default_rng(11)
    seq = "".join("ACGT"[i] for i in rng.integers(0, 4, L))
    fa = tmp_path / f"{name}.fa"
    fa.write_text(f">chr1\n{seq}\n")
    pysam.faidx(str(fa))
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": L}]}
    )
    paths = []
    for side, somatic in (("T", range(900, L - 900, 1700)), ("N", ())):
        reads = []
        for i, (t, mates) in enumerate(
            _templates(rng, seq, L * 55 // 150, tlen, identical, indels, somatic)
        ):
            for rev, (p, b, q, cigar, label) in enumerate(mates):
                a = pysam.AlignedSegment(header)
                a.query_name, a.flag = f"{side}{i}", (0x3 | (0x10 if rev else 0x20) | label) ^ xor
                a.reference_id = a.next_reference_id = 0
                a.reference_start, a.next_reference_start = p, mates[1 - rev][0]
                a.template_length = 0 if zero_isize else (-t if rev else t)
                a.mapping_quality, a.cigarstring, a.query_sequence, a.query_qualities = 60, cigar, b, q.tolist()
                if not (rev and forward_only):
                    reads.append(a)
        paths.append(str(tmp_path / f"{name}_{side}.bam"))
        _write_bam(paths[-1], header, reads)
    ivs = intervals if intervals is not None else [("chr1", 0, L, 0)]
    return _core.scan_somatic_htslib(*paths, str(fa), ivs, threads)


@pytest.mark.parametrize("tlen", [(100, 130), (130, 190), (210, 260)], ids=["deep", "partial", "none"])
def test_read1_read2_swap_leaves_calibration_and_scores_unchanged(tmp_path, tlen):
    base, swap = _scan(tmp_path, "base", tlen), _scan(tmp_path, "swap", tlen, xor=0xC0)
    _assert_swap_invariant(base, swap, min_calls=5)


def test_read1_read2_swap_zero_isize_chunk_boundaries_and_threads(tmp_path):
    """Unset TLEN (isize=0), multi-chunk boundaries (including dup diag), and 1t vs 4t are R1/R2-invariant."""
    ivs = [("chr1", 0, 4000, 0), ("chr1", 4000, 8000, 0), ("chr1", 8000, 12000, 0)]
    base = _scan(tmp_path, "zbase", (130, 190), zero_isize=True, threads=1, intervals=ivs)
    swap = _scan(tmp_path, "zswap", (130, 190), xor=0xC0, zero_isize=True, threads=4, intervals=ivs)
    _assert_swap_invariant(base, swap, min_calls=5)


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


def test_equal_bq_tie_swap_invariance(tmp_path):
    """Uniform Q=37 overlapping mates with equal BQ/NM/MQ ties must be R1/R2-invariant in calibration and calls."""
    rng = np.random.default_rng(71)
    seq = "".join("ACGT"[i] for i in rng.integers(0, 4, L))
    fa = tmp_path / "eq.fa"
    fa.write_text(f">chr1\n{seq}\n")
    pysam.faidx(str(fa))
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": L}]}
    )

    def _run_eq(tag, xor=0):
        r = np.random.default_rng(73)
        paths = []
        somatic_sites = (1500, 3500, 5500, 7500, 9500)
        for side, somatic in (("T", somatic_sites), ("N", ())):
            reads = []
            for i in range(4500):
                t = int(r.integers(100, 131))
                s = int(r.integers(100, L - 250))
                r1_fwd = bool(r.random() < 0.5)
                alt = r.random() < 0.30
                # Force equal-BQ, equal-MQ, equal-NM=1 mate discordance on ~15% of non-alt tumor templates
                # covering a somatic site so collapse_observations reaches the final tie-breaker.
                discordant = side == "T" and (not alt) and (r.random() < 0.15)
                mates = []
                for rev in (False, True):
                    p = s + t - RL if rev else s
                    b = list(seq[p : p + RL])
                    hit_somatic = False
                    for k in somatic:
                        if p <= k < p + RL:
                            if alt:
                                b[k - p] = "ACGT"[("ACGT".index(seq[k]) + 1) % 4]
                            elif discordant:
                                hit_somatic = True
                                if not rev:
                                    # Fwd mate carries candidate alt (NM=1)
                                    b[k - p] = "ACGT"[("ACGT".index(seq[k]) + 1) % 4]
                                else:
                                    # Rev mate carries ref at k, plus a mismatch 10bp away so both mates have NM=1
                                    off = (k - p + 10) if (k - p + 10) < RL else (k - p - 10)
                                    b[off] = "ACGT"[("ACGT".index(b[off]) + 1) % 4]
                    if not hit_somatic:
                        for x in np.nonzero(r.random(RL) < 0.0006)[0]:
                            b[x] = "ACGT"[("ACGT".index(b[x]) + int(r.integers(1, 4))) % 4]
                    label = (0x40 if r1_fwd else 0x80) if not rev else (0x80 if r1_fwd else 0x40)
                    mates.append((p, "".join(b), label))
                for rev, (p, b, label) in enumerate(mates):
                    a = pysam.AlignedSegment(header)
                    a.query_name = f"{side}{i}"
                    a.flag = (0x3 | (0x10 if rev else 0x20) | label) ^ xor
                    a.reference_id = a.next_reference_id = 0
                    a.reference_start = p
                    a.next_reference_start = mates[1 - rev][0]
                    a.template_length = -t if rev else t
                    a.mapping_quality = 60
                    a.cigarstring = f"{RL}M"
                    a.query_sequence = b
                    a.query_qualities = [37] * RL
                    reads.append(a)
            paths.append(str(tmp_path / f"{tag}_{side}.bam"))
            _write_bam(paths[-1], header, reads)
        return _core.scan_somatic_htslib(*paths, str(fa), [("chr1", 0, L, 0)], 1)

    base = _run_eq("eqbase", xor=0)
    swap = _run_eq("eqswap", xor=0xC0)
    _assert_swap_invariant(base, swap, min_calls=5)


def test_short_inserts_preserve_3prime_end_errors_and_odd_center(tmp_path):
    """Short inserts (tlen=120 with 2x150 reads, plus odd tlen=121) keep 3'-end errors, end share, and center bases."""
    rng = np.random.default_rng(23)
    seq = "".join("ACGT"[i] for i in rng.integers(0, 4, L))
    fa = tmp_path / "short.fa"
    fa.write_text(f">chr1\n{seq}\n")
    pysam.faidx(str(fa))
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": L}]}
    )

    def _run_short(tag, xor=0, end3_err_rate=0.0, single_mate=False, mode="softclip_120"):
        r = np.random.default_rng(29)
        paths = []
        somatic_sites = (2060, 4060, 6060, 8060, 10060)
        for side, somatic in (("T", somatic_sites), ("N", ())):
            reads = []
            idx = 0
            n_tpl = 3500
            for _ in range(n_tpl):
                r1_fwd = bool(r.random() < 0.5)
                alt = r.random() < 0.35
                if mode == "softclip_120":
                    # 2x150 reads on 120 bp insert: 120M30S (fwd) + 30S120M (rev)
                    t = 120
                    s = int(r.integers(200, L - 300))
                    # Place 3'-end sequencing errors in cycles 146..149? No, aligned 3' end is cycles 116..119;
                    # use trimmed 120M reads in "trimmed_120" to test bin_end(ed<=3) at 3' end, and 120M30S here
                    # for CIGAR-exact soft-clipped span testing.
                    p_f, c_f, aln_f = s, "120M30S", 120
                    p_r, c_r, aln_r = s, "30S120M", 120
                    ql_f = ql_r = 150
                    off_f, off_r = 0, 30
                elif mode == "rf_readthrough_120":
                    # 2x150 RF read-through on 120 bp insert: rev starts at s-30 (150M), fwd starts at s (150M)
                    t = 120
                    s = int(r.integers(200, L - 300))
                    p_f, c_f, aln_f = s, "150M", 150
                    p_r, c_r, aln_r = s - 30, "150M", 150
                    ql_f = ql_r = 150
                    off_f, off_r = 0, 0
                elif mode == "trimmed_121":
                    # Odd tlen=121 trimmed 121M pairs (center base at s+60) with optional 3'-end errors
                    t = 121
                    if side == "T" and idx < 250:
                        s = somatic_sites[idx % len(somatic_sites)] - 60
                    else:
                        s = int(r.integers(200, L - 300))
                    p_f, c_f, aln_f = s, "121M", 121
                    p_r, c_r, aln_r = s, "121M", 121
                    ql_f = ql_r = 121
                    off_f, off_r = 0, 0
                else:
                    raise ValueError(mode)

                specs = (
                    (False, p_f, c_f, aln_f, ql_f, off_f, 0x40 if r1_fwd else 0x80),
                    (True, p_r, c_r, aln_r, ql_r, off_r, 0x80 if r1_fwd else 0x40),
                )
                for rev, p, cig, aln, ql, qoff, label in specs:
                    if single_mate and rev:
                        continue
                    b = ["A"] * ql
                    ref_slice = list(seq[p : p + aln])
                    for k in somatic if alt else ():
                        if p <= k < p + aln:
                            ref_slice[k - p] = "ACGT"[("ACGT".index(seq[k]) + 1) % 4]
                    # Low uniform interior noise + optional 3'-end noise (last 4 bases of read's 3' end)
                    for x in np.nonzero(r.random(aln) < 0.0008)[0]:
                        ref_slice[x] = "ACGT"[("ACGT".index(ref_slice[x]) + int(r.integers(1, 4))) % 4]
                    if end3_err_rate > 0.0:
                        # 3' end in BAM coords: last 4 aligned bases for fwd, first 4 aligned bases for rev
                        e3_idxs = range(aln - 4, aln) if not rev else range(0, 4)
                        for x in e3_idxs:
                            if r.random() < end3_err_rate:
                                ref_slice[x] = "ACGT"[("ACGT".index(ref_slice[x]) + int(r.integers(1, 4))) % 4]
                    b[qoff : qoff + aln] = ref_slice
                    a = pysam.AlignedSegment(header)
                    a.query_name = f"{side}{idx}"
                    fl = (0x3 | (0x10 if rev else 0x20) | label) ^ xor
                    if single_mate:
                        fl = 0x10 if rev else 0x0
                    a.flag = fl
                    a.reference_id = a.next_reference_id = 0
                    a.reference_start = p
                    a.next_reference_start = p_r if not rev else p_f
                    a.template_length = 0 if single_mate else (-t if rev else t)
                    a.mapping_quality = 60
                    a.cigarstring = cig
                    a.query_sequence = "".join(b)
                    a.query_qualities = [37] * ql
                    reads.append(a)
                idx += 1
            paths.append(str(tmp_path / f"{tag}_{side}.bam"))
            _write_bam(paths[-1], header, reads)
        return _core.scan_somatic_htslib(*paths, str(fa), [("chr1", 0, L, 0)], 1)

    # 1. Soft-clipped 2x150 on 120bp insert: R1/R2 swap invariant
    sc_base = _run_short("sc_base", xor=0, mode="softclip_120")
    sc_swap = _run_short("sc_swap", xor=0xC0, mode="softclip_120")
    _assert_swap_invariant(sc_base, sc_swap, min_calls=3)

    # 2. RF read-through 2x150 on 120bp insert: R1/R2 swap invariant + 3'-end errors reflected
    rf_base = _run_short("rf_base", xor=0, end3_err_rate=0.04, mode="rf_readthrough_120")
    rf_swap = _run_short("rf_swap", xor=0xC0, end3_err_rate=0.04, mode="rf_readthrough_120")
    _assert_swap_invariant(rf_base, rf_swap, min_calls=3)

    # 3. Odd tlen=121: R1/R2 swap invariant, 3'-end errors captured in end_err_mult (not masked),
    #    end_prior_p matches single-mate baseline (not doubled), and odd center base is called.
    t121_clean = _run_short("t121_clean", xor=0, end3_err_rate=0.0, mode="trimmed_121")
    t121_e3 = _run_short("t121_e3", xor=0, end3_err_rate=0.04, mode="trimmed_121")
    t121_e3_swap = _run_short("t121_e3_swap", xor=0xC0, end3_err_rate=0.04, mode="trimmed_121")
    t121_single = _run_short("t121_single", xor=0, end3_err_rate=0.04, single_mate=True, mode="trimmed_121")
    _assert_swap_invariant(t121_e3, t121_e3_swap, min_calls=5)
    # 3'-end errors MUST inflate end_err_mult[0] vs clean baseline and match single-mate calibration
    assert t121_e3["channel"]["end_err_mult"][0] > 2.0 * t121_clean["channel"]["end_err_mult"][0]
    assert t121_e3["channel"]["end_err_mult"][0] == pytest.approx(
        t121_single["channel"]["end_err_mult"][0], rel=0.25
    )
    # Read-end share / end_prior_p must stay aligned with single-mate (not doubled by midpoint cutting)
    assert t121_e3["channel"]["end_prior_p"] == pytest.approx(t121_single["channel"]["end_prior_p"], rel=0.15)
    # All 5 somatic sites placed right at the odd center base (s + 60 -> 1-based VCF pos s + 61) must be called
    called_pos = {c[1] for c in t121_e3["calls"]}
    for site in (2060, 4060, 6060, 8060, 10060):
        assert (site + 1) in called_pos


def test_unequal_length_and_softclipped_mates_use_exact_cigar_intervals(tmp_path):
    """Contained 80M mate inside 150M mate and asymmetric soft-clipped mates are CIGAR-exact and R1/R2-invariant."""
    rng = np.random.default_rng(41)
    seq = "".join("ACGT"[i] for i in rng.integers(0, 4, L))
    fa = tmp_path / "uneq.fa"
    fa.write_text(f">chr1\n{seq}\n")
    pysam.faidx(str(fa))
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": L}]}
    )

    def _run_uneq(tag, xor=0, only_left=False):
        r = np.random.default_rng(43)
        paths = []
        somatic_sites = (2125, 5125, 8125)  # inside left mate's non-overlapping 3' overhang [s+100, s+150)
        for side, somatic in (("T", somatic_sites), ("N", ())):
            reads = []
            for i in range(3000):
                r1_fwd = bool(r.random() < 0.5)
                alt = r.random() < 0.35
                if i % 2 == 0:
                    # Strictly contained right mate: left=[s, s+150) 150M, right=[s+20, s+100) 80M
                    if side == "T" and i < 300:
                        s = somatic_sites[(i // 2) % len(somatic_sites)] - 125
                    else:
                        s = int(r.integers(200, L - 300))
                    mates = (
                        (False, s, "150M", 150, 150, 0, 0x40 if r1_fwd else 0x80),
                        (True, s + 20, "80M", 80, 80, 0, 0x80 if r1_fwd else 0x40),
                    )
                    t = 100
                else:
                    # Asymmetric soft-clipped mates: left=[s, s+110) 20S110M20S, right=[s+30, s+130) 15S100M35S
                    s = int(r.integers(200, L - 300))
                    mates = (
                        (False, s, "20S110M20S", 110, 150, 20, 0x40 if r1_fwd else 0x80),
                        (True, s + 30, "15S100M35S", 100, 150, 15, 0x80 if r1_fwd else 0x40),
                    )
                    t = 130
                for rev, p, cig, aln, ql, qoff, label in mates:
                    if only_left and rev:
                        continue
                    b = ["A"] * ql
                    ref_slice = list(seq[p : p + aln])
                    for k in somatic if alt else ():
                        if p <= k < p + aln:
                            ref_slice[k - p] = "ACGT"[("ACGT".index(seq[k]) + 1) % 4]
                    for x in np.nonzero(r.random(aln) < 0.001)[0]:
                        ref_slice[x] = "ACGT"[("ACGT".index(ref_slice[x]) + int(r.integers(1, 4))) % 4]
                    b[qoff : qoff + aln] = ref_slice
                    a = pysam.AlignedSegment(header)
                    a.query_name = f"{side}{i}"
                    a.flag = (0x10 if rev else 0x0) if only_left else ((0x3 | (0x10 if rev else 0x20) | label) ^ xor)
                    a.reference_id = a.next_reference_id = 0
                    a.reference_start = p
                    a.next_reference_start = mates[1 - int(rev)][1]
                    a.template_length = 0 if only_left else (-t if rev else t)
                    a.mapping_quality = 60
                    a.cigarstring = cig
                    a.query_sequence = "".join(b)
                    a.query_qualities = [37] * ql
                    reads.append(a)
            paths.append(str(tmp_path / f"{tag}_{side}.bam"))
            _write_bam(paths[-1], header, reads)
        return _core.scan_somatic_htslib(*paths, str(fa), [("chr1", 0, L, 0)], 1)

    base = _run_uneq("u_base", xor=0)
    swap = _run_uneq("u_swap", xor=0xC0)
    _assert_swap_invariant(base, swap, min_calls=3)
    called_pos = {c[1] for c in base["calls"]}
    for site in (2125, 5125, 8125):
        assert (site + 1) in called_pos


def test_anchored_amplicons_preserve_strand_balance(tmp_path):
    """Fixed-coordinate overlapping amplicon tiles stay ~50/50 strand-balanced (str_prior_t not collapsed)."""
    rng = np.random.default_rng(61)
    seq = "".join("ACGT"[i] for i in rng.integers(0, 4, L))
    fa = tmp_path / "amp.fa"
    fa.write_text(f">chr1\n{seq}\n")
    pysam.faidx(str(fa))
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": L}]}
    )

    def _run_amp(tag, xor=0):
        r = np.random.default_rng(67)
        paths = []
        # 50 fixed-coordinate amplicon tiles across chr1: each tile is 130 bp covered by 2x120 reads
        # Overlap core is [tile+10, tile+120) (110 bp, 100% of reads at fixed coordinates).
        tiles = list(range(200, L - 300, 220))
        somatic_sites = [tiles[k] + 65 for k in (5, 15, 25, 35, 45)]
        for side, somatic in (("T", somatic_sites), ("N", ())):
            reads = []
            idx = 0
            for tile in tiles:
                for _ in range(80):
                    r1_fwd = bool(r.random() < 0.5)
                    alt = r.random() < 0.35
                    for rev, p, label in (
                        (False, tile, 0x40 if r1_fwd else 0x80),
                        (True, tile + 10, 0x80 if r1_fwd else 0x40),
                    ):
                        b = list(seq[p : p + 120])
                        for k in somatic if alt else ():
                            if p <= k < p + 120:
                                b[k - p] = "ACGT"[("ACGT".index(seq[k]) + 1) % 4]
                        for x in np.nonzero(r.random(120) < 0.001)[0]:
                            b[x] = "ACGT"[("ACGT".index(b[x]) + int(r.integers(1, 4))) % 4]
                        a = pysam.AlignedSegment(header)
                        a.query_name = f"{side}{idx}"
                        a.flag = (0x3 | (0x10 if rev else 0x20) | label) ^ xor
                        a.reference_id = a.next_reference_id = 0
                        a.reference_start = p
                        a.next_reference_start = tile + 10 if not rev else tile
                        a.template_length = -130 if rev else 130
                        a.mapping_quality = 60
                        a.cigarstring = "120M"
                        a.query_sequence = "".join(b)
                        a.query_qualities = [37] * 120
                        reads.append(a)
                    idx += 1
            paths.append(str(tmp_path / f"{tag}_{side}.bam"))
            _write_bam(paths[-1], header, reads)
        return _core.scan_somatic_htslib(*paths, str(fa), [("chr1", 0, L, 0)], 1)

    base = _run_amp("amp_base", xor=0)
    swap = _run_amp("amp_swap", xor=0xC0)
    _assert_swap_invariant(base, swap, min_calls=5)
    # Midpoint splitting collapsed str_prior_t toward 0.05 on anchored amplicons;
    # strand-neutral qh64 parity keeps overlapping cores ~50/50 balanced (str_prior_t >> 1.0).
    assert base["channel"]["str_prior_t"] > 1.0, base["channel"]["str_prior_t"]
