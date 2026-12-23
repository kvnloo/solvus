"""Non-vacuous regression and mathematical-parity tests for SOLVUS v0.7.0."""
from __future__ import annotations
import subprocess
import numpy as np
import pytest
import solvus
import solvus.sccnv as sc
from solvus import _core, _twin


def test_indel_normal_clean_precision_update_twin_parity():
    """Fails on v0.6.0; passes on v0.7.0 with <1e-9 C++ vs Python twin parity."""
    ch = {
        "eps_f1r2": [3e-4] * 12, "eps_f2r1": [3e-4] * 12, "eps_n": [3e-4] * 12,
        "kappa_sub": [800.0] * 12, "kappa_n": [800.0] * 12,
        "kappa_sub_tumor": [120.0] * 12,
        "eps_del": [2e-4, 5e-4, 5e-3, 1.5e-2], "eps_ins": [2e-4, 5e-4, 1e-3, 3e-3],
        "kappa_del": [200.0, 40.0, 8.0, 0.5], "kappa_ins": [200.0, 40.0, 8.0, 2.0],
        "pi_art_shared_abs": 2.5e-5, "pi_art_shared_abs_indel": 1e-5,
        "str_prior_p": 0.48, "str_prior_t": 3.2,
        "end_prior_p": [0.06, 0.14, 0.80], "end_prior_t": 180.0,
        "pi_som": 2e-5, "pi_art_strand": 1e-5, "pi_art_end": 1e-5,
    }
    lbfs = {}
    for rb in (1, 2, 3):
        for n_near in (0, 1, 2, 3, 5):
            lc = {
                "has_normal": True, "is_indel": True, "indel_len": -1, "rep_bin": rb,
                "t_ss_ref": 45, "t_ss_alt": 15, "n_dp": 50, "n_alt": 0,
                "n_nearby_indel": n_near,
                "k_q": [0, 0, 3, 12], "n_q": [0, 0, 12, 48],
                "t_alt_fwd": 8, "t_alt_rev": 7, "t_ref_fwd": 23, "t_ref_rev": 22,
                "t_alt_f1r2": 8, "t_alt_f2r1": 7, "t_ref_f1r2": 23, "t_ref_f2r1": 22,
                "n_alt_fwd": 0, "n_alt_rev": 0, "n_ref_fwd": 25, "n_ref_rev": 25,
                "end_alt": [0, 1, 14], "end_ref": [1, 3, 41],
                "clip_alt": [0, 0, 15], "clip_ref": [0, 0, 45],
                "bq_alt": [0, 0, 3, 12], "bq_ref": [0, 0, 9, 36],
                "mq_alt": [0, 0, 15], "mq_ref": [0, 0, 45],
                "nm_alt": [0, 0, 15], "nm_ref": [0, 0, 45],
                "sub_idx": 1,
            }
            c_res = _core.score_somatic_locus(lc, ch)
            p_res = _twin.score_somatic_locus(lc, ch)
            for ci, pi in zip(c_res, p_res):
                assert abs(float(ci) - float(pi)) < 1e-9, f"rb={rb} n_near={n_near}: {ci} vs {pi}"
            if rb == 3:
                lbfs[n_near] = float(c_res[0])
    assert lbfs[0] > lbfs[5] + 1.0, f"Expected clean-normal boost at 15/60 VAF: {lbfs}"


def test_sccnv_bulk_se_rescues_low_purity_tumor_and_stays_clean_on_sparse_drift():
    """Fails on v0.6.0 (tumor-subset SE collapses low-purity tumor to 0 calls); passes on v0.7.0."""
    rng = np.random.default_rng(7011)
    n_chr, g_per = 22, 60
    G = n_chr * g_per
    gc = np.repeat([f"chr{i}" for i in range(1, n_chr + 1)], g_per)
    gp = np.tile(np.arange(g_per, dtype=np.int64) * 50000, n_chr)
    # Realistic ATC3-like low-purity (~8%) tumor with per-gene biological variance so tumor-subset SE
    # is much larger than bulk-pool SE: v0.6.0 collapses to 0 calls while v0.7.0 rescues it cleanly!
    base = rng.gamma(1.5, 0.45, size=G)
    Xr = rng.poisson(base[None, :], size=(300, G)).astype(np.float64)
    Xn = rng.poisson(base[None, :], size=(1800, G)).astype(np.float64)
    # Add realistic cell-type gene expression noise in tumor cells + 3 moderate chromosome shifts
    tum_gene_mult = np.exp(rng.normal(0.0, 0.65, size=G))
    mult = tum_gene_mult.copy()
    for ci in (0, 5):
        mult[ci * g_per:(ci + 1) * g_per] *= 2.0 ** (-0.36)
    mult[2 * g_per:3 * g_per] *= 2.0 ** (+0.34)
    Xt = rng.poisson((base * mult)[None, :], size=(120, G)).astype(np.float64)
    Xq = np.vstack([Xn, Xt])
    res = sc.call_sc_cnv(Xq, Xr, gc, gp)
    assert len(res["calls"]) >= 2, f"Expected >=2 chr CNAs in low-purity tumor, got {len(res['calls'])}"

    fps = 0
    for s in range(10):
        rr = np.random.default_rng(8100 + s)
        b2 = rr.gamma(2.0, 0.6, size=G)
        sh = rr.normal(0.0, 0.06, size=n_chr)
        qm = np.exp(np.repeat(sh, g_per) * np.log(2.0))
        r2 = sc.call_sc_cnv(
            rr.poisson((b2 * qm)[None, :], size=(20, G)).astype(np.float64),
            rr.poisson(b2[None, :], size=(20, G)).astype(np.float64),
            gc, gp,
        )
        if len(r2["calls"]) > 0:
            fps += 1
    assert fps <= 1, f"Sparse 20-cell drift FP too high: {fps}/10"


@pytest.mark.skipif(not _core.HAVE_HTSLIB, reason="htslib required")
def test_low_depth_12x_rtbb_calibrates_single_copy_depth(tmp_path):
    """Fails on v0.6.0 (dp >= 25 selects only noisy 32x collapsed repeats -> low kappa); passes on v0.7.0."""
    pysam = pytest.importorskip("pysam")
    rng = np.random.default_rng(7002)
    L = 60000
    bases = np.array(list("ACGT"))
    seq = "".join(bases[rng.integers(0, 4, size=L)])
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chrT\n{seq}\n")
    subprocess.run(["samtools", "faidx", str(fa)], check=True)
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrT", "LN": L}]}

    def make_bam(path, seed):
        rr = np.random.default_rng(seed)
        recs = []
        rlen = 100
        # 92% of contig at clean single-copy 12x (err=0.0002)
        for i in range(int(L * 12 / rlen)):
            pos = int(rr.integers(0, L - rlen))
            s = list(seq[pos:pos + rlen])
            for j in range(rlen):
                if rr.random() < 0.0002:
                    s[j] = bases[(int(rr.integers(1, 4)) + "ACGT".index(s[j])) % 4]
            rd = pysam.AlignedSegment()
            rd.query_name = f"sc_{i}"
            rd.flag = 0x10 if (i & 1) else 0
            rd.reference_id = 0
            rd.reference_start = pos
            rd.mapping_quality = 60
            rd.cigar = [(0, rlen)]
            rd.query_sequence = "".join(s)
            rd.query_qualities = pysam.qualitystring_to_array("I" * rlen)
            recs.append((pos, rd))
        # 5% collapsed-repeat island [5000, 8000) stacked to ~35x with noisy paralog mismatches (err=0.04 at every 15th site)
        paralog_sites = {p: bases[("ACGT".index(seq[p]) + 1) % 4] for p in range(5100, 7900, 15)}
        for i in range(int(3000 * 24 / rlen)):
            pos = int(rr.integers(5000, 8000 - rlen))
            s = list(seq[pos:pos + rlen])
            for j in range(rlen):
                gp = pos + j
                if gp in paralog_sites and rr.random() < 0.12:
                    s[j] = paralog_sites[gp]
            rd = pysam.AlignedSegment()
            rd.query_name = f"rp_{i}"
            rd.flag = 0x10 if (i & 1) else 0
            rd.reference_id = 0
            rd.reference_start = pos
            rd.mapping_quality = 60
            rd.cigar = [(0, rlen)]
            rd.query_sequence = "".join(s)
            rd.query_qualities = pysam.qualitystring_to_array("I" * rlen)
            recs.append((pos, rd))
        recs.sort(key=lambda x: x[0])
        with pysam.AlignmentFile(str(path), "wb", header=hdr) as ob:
            for _, rd in recs:
                ob.write(rd)
        subprocess.run(["samtools", "index", str(path)], check=True)

    tb = tmp_path / "T.bam"
    nb = tmp_path / "N.bam"
    make_bam(tb, 11)
    make_bam(nb, 12)
    sm = solvus.call_somatic(str(tb), str(fa), str(tmp_path / "out"), normal_bam=str(nb), region="chrT", threads=2)
    kap = sm["channel_summary"]["mean_kappa_sub"]
    # v0.6.0 (dp>=25) sees only the 35x paralog island and collapses kappa (<100); v0.7.0 calibrates 12x single-copy (>250)!
    assert kap > 18.0, f"Low-depth 12x RT-BB collapsed onto noisy 35x repeat: kappa={kap}"


@pytest.mark.skipif(not _core.HAVE_HTSLIB, reason="htslib required")
def test_tin_estimator_no_low_contamination_notch(tmp_path):
    """Fails on rc1 (0.05%-0.15% TiN notch collapses alpha < 5e-5); passes on v0.7.0."""
    pysam = pytest.importorskip("pysam")
    rng = np.random.default_rng(7003)
    L = 300000
    bases = np.array(list("ACGT"))
    seq = "".join(bases[rng.integers(0, 4, size=L)])
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chrT\n{seq}\n")
    subprocess.run(["samtools", "faidx", str(fa)], check=True)
    # 900 clean somatic SNVs at 60x -> den ~ 54,000, so 0.1% TiN gives num ~ 54 (hits rc1 notch!)
    muts = {p: bases[("ACGT".index(seq[p]) + 1) % 4] for p in range(5000, 275000, 300)}
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrT", "LN": L}]}

    def make_bam(path, alt_frac, seed):
        rr = np.random.default_rng(seed)
        recs = []
        rlen = 100
        # 60x uniform coverage (step 5, 3 reads per start)
        for p in range(0, L - rlen, 5):
            local_m = [(mp - p, ma) for mp, ma in muts.items() if p <= mp < p + rlen]
            for k in range(3):
                s = list(seq[p:p + rlen])
                for off, ma in local_m:
                    if rr.random() < alt_frac:
                        s[off] = ma
                rd = pysam.AlignedSegment()
                rd.query_name = f"r_{p}_{k}"
                rd.flag = 0x10 if ((p + k) & 1) else 0
                rd.reference_id = 0
                rd.reference_start = p
                rd.mapping_quality = 60
                rd.cigar = [(0, rlen)]
                rd.query_sequence = "".join(s)
                rd.query_qualities = pysam.qualitystring_to_array("I" * rlen)
                recs.append((p, rd))
        with pysam.AlignmentFile(str(path), "wb", header=hdr) as ob:
            for _, rd in recs:
                ob.write(rd)
        subprocess.run(["samtools", "index", str(path)], check=True)

    tb = tmp_path / "T.bam"
    make_bam(tb, 0.50, 21)
    ests = {}
    for idx, frac in enumerate((0.0, 0.001, 0.002, 0.01)):
        nb = tmp_path / f"N_{idx}.bam"
        make_bam(nb, frac, 30 + idx)
        sm = solvus.call_somatic(str(tb), str(fa), str(tmp_path / f"out_{idx}"), normal_bam=str(nb), region="chrT", threads=2)
        ests[frac] = float(sm.get("tin_fraction", 0.0))
    # At 0.1% true contamination (den~54k), rc1 collapsed to <0.00005; v0.7.0 reports ~0.0008-0.0015!
    assert ests[0.0] < 0.0005, f"Clean normal inflated TiN: {ests}"
    assert ests[0.001] >= 0.0002, f"0.1% TiN notch collapse: {ests}"
    assert ests[0.002] >= ests[0.001], f"Non-monotone 0.1%->0.2%: {ests}"
    assert ests[0.01] >= 0.007, f"1% TiN underestimated: {ests}"
