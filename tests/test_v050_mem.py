from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
import pysam
import pytest
import solvus


def _write_sorted_bam(
    tmp_path: Path,
    bam_path: Path,
    chrom: str,
    chrom_len: int,
    records_fn,
) -> None:
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": chrom, "LN": chrom_len}]}
    raw = tmp_path / (bam_path.stem + "_unsorted.bam")
    with pysam.AlignmentFile(str(raw), "wb", header=header) as out:
        records_fn(out)
    pysam.sort("-o", str(bam_path), str(raw))
    pysam.index(str(bam_path))
    raw.unlink()


def test_v050_mem_high_tin_20pct_zero_false_drops_and_thread_parity(tmp_path: Path) -> None:
    """High-TiN (20%) multi-chunk stress test exercising all 3 memory tiers and exact 1t == 4t parity."""
    rng = np.random.default_rng(5051)
    L = 260_000  # Multi-chunk (> 2 x 100 kb) exercising deferred calibration + main chunks.
    ref_seq = "".join(rng.choice(list("ACGT"), size=L))
    ref_fa = tmp_path / "ref.fa"
    ref_fa.write_text(f">chrM\n{ref_seq}\n", encoding="utf-8")
    pysam.faidx(str(ref_fa))

    # 15 planted somatic SNVs with realistic 20% Tumor-in-Normal contamination
    # (tumor VAFs 15%..45% at 60x; normal alt counts ~ 20% * tumor_alt, spanning 1..5 reads/site),
    # plus background 2-read errors (Tier-2 CompactEbSite) and low-MAPQ errors (Tier-0 dropped).
    som_sites = [12_000 + 16_000 * i for i in range(15)]
    som_t_alt = {p: (10 + 2 * (i % 9)) for i, p in enumerate(som_sites)}  # 10..26 alt / 60 (17%..43% VAF)
    som_n_alt = {p: (1 if (i % 3 == 0) else max(1, round(0.20 * som_t_alt[p]))) for i, p in enumerate(som_sites)}
    som_set = set(som_sites)
    bg_windows = [8_000 + 2_000 * i for i in range(120)]
    windows = sorted(som_set | set(bg_windows))
    alt_map = {"A": "G", "C": "T", "G": "A", "T": "C"}

    def emit_reads(out: pysam.AlignmentFile, is_tumor: bool) -> None:
        for ridx, center in enumerate(windows):
            depth = 60
            is_som = center in som_set
            ta_c = som_t_alt.get(center, 0)
            na_c = som_n_alt.get(center, 0)
            for k in range(depth):
                s0 = max(0, min(L - 100, center - 50 + (k % 11) - 5))
                seq = list(ref_seq[s0 : s0 + 100])
                off = center - s0
                if is_som:
                    if is_tumor and k < ta_c:
                        seq[off] = alt_map[seq[off]]
                    elif (not is_tumor) and k < na_c:
                        seq[off] = alt_map[seq[off]]
                elif is_tumor and k < 2:
                    # 2-read background errors: Tier-2 (MAPQ 60) and Tier-0 (MAPQ 10)
                    seq[off] = alt_map[seq[off]]
                a = pysam.AlignedSegment(out.header)
                a.query_name = f"r_{ridx}_{k}"
                a.query_sequence = "".join(seq)
                a.flag = (99, 147, 83, 163)[k % 4]
                a.reference_id = 0
                a.reference_start = s0
                a.mapping_quality = 10 if ((not is_som) and (center % 4000 == 0)) else 60
                a.cigar = ((0, 100),)
                a.query_qualities = pysam.qualitystring_to_array("I" * 100)
                out.write(a)

    tb = tmp_path / "t.bam"
    nb = tmp_path / "n.bam"
    _write_sorted_bam(tmp_path, tb, "chrM", L, lambda o: emit_reads(o, True))
    _write_sorted_bam(tmp_path, nb, "chrM", L, lambda o: emit_reads(o, False))

    o1 = tmp_path / "out_1t"
    o4 = tmp_path / "out_4t"
    s1 = solvus.call_somatic(str(tb), str(ref_fa), str(o1), normal_bam=str(nb), region=f"chrM:1-{L}", threads=1)
    s4 = solvus.call_somatic(str(tb), str(ref_fa), str(o4), normal_bam=str(nb), region=f"chrM:1-{L}", threads=4)

    assert (o1 / "somatic.vcf.gz").read_bytes() == (o4 / "somatic.vcf.gz").read_bytes()
    assert (o1 / "summary.json").read_bytes() == (o4 / "summary.json").read_bytes()
    assert (o1 / "segments.tsv").read_bytes() == (o4 / "segments.tsv").read_bytes()
    assert s1["n_snvs_pass"] == len(som_sites), f"expected {len(som_sites)} PASS SNVs at high TiN, got {s1['n_snvs_pass']}"
    assert s1["tin_fraction"] > 0.08, f"expected high TiN estimate (>0.08), got {s1['tin_fraction']}"

    pass_pos = set()
    for line in gzip.decompress((o1 / "somatic.vcf.gz").read_bytes()).decode("utf-8").splitlines():
        if line.startswith("#"):
            continue
        cols = line.split("\t")
        if cols[6] == "PASS":
            pass_pos.add(int(cols[1]) - 1)
    assert pass_pos == som_set


def test_v050_mem_tumor_only_germline_pon_and_baf_parity(tmp_path: Path) -> None:
    """Tumor-only mode with --germline-vcf, --pon-vcf, UpperObs symmetric BAF, and 1t == 4t parity."""
    rng = np.random.default_rng(5052)
    L = 220_000
    ref_seq = "".join(rng.choice(list("ACGT"), size=L))
    ref_fa = tmp_path / "ref.fa"
    ref_fa.write_text(f">chrT\n{ref_seq}\n", encoding="utf-8")
    pysam.faidx(str(ref_fa))

    alt_map = {"A": "G", "C": "T", "G": "A", "T": "C"}
    # Plant 8 diploid germline het SNPs (50% VAF, exercising UpperObs), 4 low-VAF somatic SNVs (12% VAF at 100x),
    # 1 site listed in germline_vcf (at 15% VAF -> classified GERMLINE via LocusPriorOverride),
    # 1 site listed in pon_vcf (at 15% VAF -> classified ARTIFACT_SHARED via LocusPriorOverride),
    # plus 80 background 2-read error windows (Tier-2 CompactEbSite in tumor-only).
    ghet_sites = {15_000 + 25_000 * i for i in range(8)}
    som_sites = {22_000, 72_000, 122_000, 172_000}
    gvcf_site = 52_000
    pon_site = 152_000
    bg_err_sites = {10_000 + 40_000 * i for i in range(5)}
    clean_sites = {10_000 + 1_000 * i for i in range(200)}
    all_centers = sorted(ghet_sites | som_sites | {gvcf_site, pon_site} | bg_err_sites | clean_sites)

    def emit_to(out: pysam.AlignmentFile) -> None:
        for ridx, center in enumerate(all_centers):
            depth = 80 if (center in ghet_sites or center in som_sites or center in (gvcf_site, pon_site)) else 60
            for k in range(depth):
                s0 = max(0, min(L - 100, center - 50 + (k % 11) - 5))
                seq = list(ref_seq[s0 : s0 + 100])
                off = center - s0
                if center in ghet_sites and k < 40:
                    seq[off] = alt_map[seq[off]]
                elif center in som_sites and k < 14:
                    seq[off] = alt_map[seq[off]]
                elif center == gvcf_site and k < 14:
                    seq[off] = alt_map[seq[off]]
                elif center == pon_site and k < 14:
                    seq[off] = alt_map[seq[off]]
                elif center in bg_err_sites and k < 2:
                    seq[off] = alt_map[seq[off]]
                a = pysam.AlignedSegment(out.header)
                a.query_name = f"to_{ridx}_{k}"
                a.query_sequence = "".join(seq)
                a.flag = (99, 147, 83, 163)[k % 4]
                a.reference_id = 0
                a.reference_start = s0
                a.mapping_quality = 60
                a.cigar = ((0, 100),)
                a.query_qualities = pysam.qualitystring_to_array("I" * 100)
                out.write(a)

    tb = tmp_path / "to.bam"
    _write_sorted_bam(tmp_path, tb, "chrT", L, emit_to)

    gvcf = tmp_path / "germ.vcf"
    r_g = ref_seq[gvcf_site]
    gvcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"chrT\t{gvcf_site + 1}\t.\t{r_g}\t{alt_map[r_g]}\t.\tPASS\tAF=0.35\n",
        encoding="utf-8",
    )
    pvcf = tmp_path / "pon.vcf"
    r_p = ref_seq[pon_site]
    pvcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"chrT\t{pon_site + 1}\t.\t{r_p}\t{alt_map[r_p]}\t.\tPASS\t.\n",
        encoding="utf-8",
    )

    o1 = tmp_path / "to_1t"
    o4 = tmp_path / "to_4t"
    with pytest.warns(UserWarning, match="tumor-only mode"):
        s1 = solvus.call_somatic(
            str(tb), str(ref_fa), str(o1),
            normal_bam=None, region=f"chrT:1-{L}",
            germline_vcf=str(gvcf), pon_vcf=str(pvcf), threads=1,
        )
    with pytest.warns(UserWarning, match="tumor-only mode"):
        s4 = solvus.call_somatic(
            str(tb), str(ref_fa), str(o4),
            normal_bam=None, region=f"chrT:1-{L}",
            germline_vcf=str(gvcf), pon_vcf=str(pvcf), threads=4,
        )
    assert (o1 / "somatic.vcf.gz").read_bytes() == (o4 / "somatic.vcf.gz").read_bytes()
    assert (o1 / "summary.json").read_bytes() == (o4 / "summary.json").read_bytes()
    assert s1["tumor_only"] is True

    by_pos = {}
    for line in gzip.decompress((o1 / "somatic.vcf.gz").read_bytes()).decode("utf-8").splitlines():
        if line.startswith("#"):
            continue
        cols = line.split("\t")
        by_pos[int(cols[1]) - 1] = cols[6]
    for p in som_sites:
        assert by_pos.get(p) == "PASS", f"somatic site {p} got {by_pos.get(p)}"
    assert by_pos.get(gvcf_site) != "PASS", f"germline-vcf site should not be PASS: {by_pos.get(gvcf_site)}"
    assert by_pos.get(pon_site) != "PASS", f"pon-vcf site should not be PASS: {by_pos.get(pon_site)}"


def test_v050_mem_zero_candidate_eb_em(tmp_path: Path) -> None:
    """Zero-candidate callable region still executes EB-EM (unfloored Jeffreys posterior mean)."""
    rng = np.random.default_rng(5053)
    L = 50_000
    ref_seq = "".join(rng.choice(list("ACGT"), size=L))
    ref_fa = tmp_path / "ref.fa"
    ref_fa.write_text(f">chrZ\n{ref_seq}\n", encoding="utf-8")
    pysam.faidx(str(ref_fa))

    def emit_clean(out: pysam.AlignmentFile) -> None:
        for i in range(40):
            s0 = 5_000 + i * 1_000
            for k in range(30):
                a = pysam.AlignedSegment(out.header)
                a.query_name = f"z_{i}_{k}"
                a.query_sequence = ref_seq[s0 : s0 + 100]
                a.flag = (99, 147, 83, 163)[k % 4]
                a.reference_id = 0
                a.reference_start = s0
                a.mapping_quality = 60
                a.cigar = ((0, 100),)
                a.query_qualities = pysam.qualitystring_to_array("I" * 100)
                out.write(a)

    tb = tmp_path / "zt.bam"
    nb = tmp_path / "zn.bam"
    _write_sorted_bam(tmp_path, tb, "chrZ", L, emit_clean)
    _write_sorted_bam(tmp_path, nb, "chrZ", L, emit_clean)

    od = tmp_path / "z_out"
    s = solvus.call_somatic(str(tb), str(ref_fa), str(od), normal_bam=str(nb), region=f"chrZ:1-{L}", threads=2)
    assert s["n_snvs_pass"] == 0
    assert s["n_indels_pass"] == 0
    assert s["diagnostics"]["converged"] is True
    assert s["channel_summary"]["callable_bp"] > 0
    assert s["channel_summary"]["pi_som"] < 1.0e-6
