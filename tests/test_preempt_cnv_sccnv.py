"""Uneven noise across segments, chromosomes or sites must not read as copy-number change, nor hide a real one."""
from __future__ import annotations

import numpy as np
import pytest

from solvus.ploidy import infer_cnv_ploidy, segment_bins_joint
from solvus.sccnv import _fit_bayesian_ard, call_sc_cnv


def _tumor(seed, states, rho, conc, depth, lrr_sd=0.02, n_snp=60):
    """One segment per (major, minor) state at purity rho; conc[s] is its Beta-Binomial concentration (0: Binomial)."""
    rng = np.random.default_rng(seed)
    na, nb = np.array(states, dtype=float).T
    ds = rho * (na + nb) + 2.0 * (1.0 - rho)
    lrr = rng.normal(np.log2(ds / ds.mean()), lrr_sd)
    seg = np.repeat(np.arange(na.size), n_snp)
    p = ((rho * na + 1.0 - rho) / ds)[seg]
    p = np.where(rng.random(seg.size) < 0.5, p, 1.0 - p)
    c = np.asarray(conc, dtype=float)[seg]
    p = np.where(c > 0.0, rng.beta(p * np.maximum(c, 1.0), (1.0 - p) * np.maximum(c, 1.0)), p)
    dp = np.full(seg.size, depth, dtype=np.int32)
    return lrr, np.full(na.size, 1.0e6), seg, dp, rng.binomial(dp, p).astype(np.int32)


@pytest.mark.parametrize("depth,conc", [
    (150, [0.0] * 42 + [10.0] * 18),
    (150, [10.0] * 60),
    (80, [6.0] * 60),
    (80, [2.5] * 60),
    (80, [0.0] * 57 + [4.0] * 3),
])
def test_diploid_with_uneven_allelic_noise_stays_diploid(depth, conc):
    for seed in range(2):
        res = infer_cnv_ploidy(*_tumor(seed, [(1, 1)] * 60, 0.0, conc, depth), threads=2)
        assert res["purity"] == 0.0 and np.all(res["n_minor"] == 1), (seed, res["purity"], res["dll_null"])


def test_true_loh_found_beside_noisy_diploid_segments():
    states = [(1, 1)] * 38 + [(1, 0)] * 4 + [(1, 1)] * 18
    found = 0
    for seed in range(3):
        res = infer_cnv_ploidy(*_tumor(seed, states, 0.25, [0.0] * 42 + [5.0] * 18, 80), threads=2)
        found += int(np.sum(res["n_minor"][38:42] == 0))
        assert np.all(res["n_minor"][42:] == 1) and np.all(res["n_minor"][:38] == 1), seed
        assert abs(res["purity"] - 0.25) < 0.05, res["purity"]
    assert found >= 11, found


@pytest.mark.parametrize("rho", [0.3, 0.8])
@pytest.mark.parametrize("event", [(1, 0), (2, 0), (2, 1)])
def test_mostly_diploid_tumor_is_detected(rho, event):
    """Six altered segments of sixty: the unaltered majority must not count as evidence against a tumor."""
    res = infer_cnv_ploidy(*_tumor(5, [event] * 6 + [(1, 1)] * 54, rho, [0.0] * 60, 80), threads=2)
    assert abs(res["purity"] - rho) < 0.06, (res["purity"], res["dll_null"])
    assert np.all(res["n_major"][:6] == event[0]) and np.all(res["n_minor"][:6] == event[1])
    assert np.all(res["total_cn"][6:] == 2) and np.all(res["n_minor"][6:] == 1)


def test_low_purity_imbalance_is_not_written_off_as_noise():
    """At 8% purity imbalance looks like mild overdispersion; the shared noise laws must leave it to the tumor model.
    These runs sit at the detection limit: five of six must be called, four of them at the right one of two twin ploidies."""
    states = [(1, 1)] * 20 + [(2, 1)] * 10 + [(1, 0)] * 8 + [(2, 0)] * 6
    called = right = 0
    for seed in range(6):
        res = infer_cnv_ploidy(*_tumor(seed, states, 0.08, [0.0] * 44, 80, lrr_sd=0.012, n_snp=600), threads=2)
        called += res["purity"] > 0.0
        right += abs(res["purity"] - 0.08) < 0.02 and abs(res["ploidy"] - 90 / 44) < 0.08
    assert called >= 5 and right >= 4, (called, right)


@pytest.mark.parametrize("sd", [0.25, 0.45])
def test_diploid_with_uneven_log_ratio_noise_stays_diploid(sd):
    for seed in range(3):
        _, w, seg, dp, alt = _tumor(seed, [(1, 1)] * 120, 0.0, [0.0] * 120, 80)
        lrr = np.random.default_rng(seed).normal(0.0, np.repeat([0.02, sd], [84, 36]))
        res = infer_cnv_ploidy(lrr, w, seg, dp, alt, threads=2)
        assert res["purity"] == 0.0, (seed, res["dll_null"])


def test_doubled_genome_keeps_its_ploidy():
    """Most segments at (2, 2): the unaltered-majority prior must not pull a doubled genome down to its diploid twin."""
    states = [(2, 2)] * 60 + [(2, 1)] * 40 + [(2, 0)] * 25 + [(3, 2)] * 15 + [(4, 2)] * 10
    res = infer_cnv_ploidy(*_tumor(2, states, 0.4, [100.0] * 150, 50, n_snp=150), threads=2)
    true = float(np.mean([a + b for a, b in states]))
    assert res["is_wgd"] and abs(res["ploidy"] - true) < 0.05 and abs(res["purity"] - 0.4) < 0.03, (res["purity"], res["ploidy"])


def test_uneven_allelic_noise_result_ignores_segment_order():
    lrr, w, seg, dp, alt = _tumor(1, [(1, 1)] * 38 + [(1, 0)] * 4 + [(1, 1)] * 18, 0.25, [0.0] * 42 + [5.0] * 18, 80)
    base = infer_cnv_ploidy(lrr, w, seg, dp, alt, threads=1)
    perm = np.random.default_rng(3).permutation(60)
    inv = np.argsort(perm)
    snp = np.random.default_rng(4).permutation(seg.size)
    got = infer_cnv_ploidy(lrr[perm], w, inv[seg[snp]], dp[snp], alt[snp], threads=3)
    assert (got["purity"], got["ploidy"], got["dll_null"]) == (base["purity"], base["ploidy"], base["dll_null"])
    assert np.array_equal(got["n_minor"], base["n_minor"][perm])


def _bins(rng, lrr_sd, mean=None, baf_conc=None):
    n, per = len(lrr_sd), 100
    lrr = np.concatenate([rng.normal(0.0, s, per) for s in lrr_sd])
    if mean is not None:
        lrr = lrr + mean
    snp_bin = np.repeat(np.arange(n * per), 10)
    p = np.full(snp_bin.size, 0.5)
    if baf_conc is not None:
        c = np.repeat(np.asarray(baf_conc, dtype=float), per * 10)
        p = np.where(c > 0.0, rng.beta(0.5 * np.maximum(c, 1.0), 0.5 * np.maximum(c, 1.0)), p)
    dp = np.full(snp_bin.size, 50, dtype=np.int32)
    chrom = [f"chr{c + 1}" for c in range(n) for _ in range(per)]
    return chrom, np.tile(np.arange(per) * 100_000, n), lrr, snp_bin, dp, rng.binomial(dp, p).astype(np.int32)


@pytest.mark.parametrize("sd", [0.12, 0.18, 0.25])
def test_noisy_chromosomes_are_not_shattered(sd):
    for seed in range(3):
        rng = np.random.default_rng(1300 + int(sd * 100) + seed)
        assert len(segment_bins_joint(*_bins(rng, [0.03] * 7 + [sd] * 3))) == 10


def test_noisy_allele_chromosomes_are_not_shattered():
    for seed in range(3):
        rng = np.random.default_rng(70 + seed)
        assert len(segment_bins_joint(*_bins(rng, [0.03] * 10, baf_conc=[0.0] * 7 + [4.0] * 3))) == 10


def test_true_breakpoints_survive_next_to_noisy_chromosomes():
    """A 20-bin loss on a tight chromosome and a 40-bin gain on a noisy one are both cut within a bin or two."""
    mean = np.zeros(1000)
    mean[140:160] = -0.15
    mean[830:870] = 0.55
    for seed in range(5):
        segs = segment_bins_joint(*_bins(np.random.default_rng(90 + seed), [0.03] * 7 + [0.18] * 3, mean=mean))
        cuts = sorted(int(s[3][0]) for s in segs if int(s[3][0]) % 100)
        assert len(cuts) == 4 and np.allclose(cuts, [140, 160, 830, 870], atol=2), cuts


CHROMS = [f"chr{c}" for c in range(1, 23)]


def _cells(rng, genes, depth, n_ref, groups):
    """Reference counts, and query counts for groups of (cells, per-gene fold change)."""
    p = rng.lognormal(0.0, 0.7, size=22 * genes)
    p /= p.sum()
    ref = rng.poisson(depth * p, size=(n_ref, p.size)).astype(float)
    query = [rng.poisson(depth * p * f / np.sum(p * f), size=(n, p.size)) for n, f in groups]
    return np.vstack(query).astype(float), ref, np.repeat(CHROMS, genes), np.tile(np.arange(genes) * 1.0e5, 22)


def test_uneven_gene_scatter_is_not_a_cna():
    for seed in range(5):
        rng = np.random.default_rng(300 + seed)
        fold = 2.0 ** np.concatenate([rng.normal(0.0, 0.04 if c < 15 else 0.55, 50) for c in range(22)])
        res = call_sc_cnv(*_cells(rng, 50, 5000.0, 300, [(300, fold)]))
        assert res["calls"] == [] and not res["cell_aneuploid"].any(), seed


def _allele_counts(rng, n_cells, depth, p_cell, kappa, sites=20):
    """Phased counts with site-to-site concentration kappa[c] around the per-cell fraction p_cell (cells x 22)."""
    dp = rng.poisson(depth, size=(n_cells, 22 * sites))
    k = np.repeat(np.asarray(kappa, dtype=float), sites)
    site = np.where(k < 1.0e5, rng.beta(0.5 * k, 0.5 * k), 0.5)
    logit = np.log(site / (1.0 - site)) + np.repeat(np.log(p_cell / (1.0 - p_cell)), sites, axis=1)
    alt = rng.binomial(dp, 1.0 / (1.0 + np.exp(-logit)))
    return {"allele_chr": np.repeat(CHROMS, sites), "allele_dp": dp.astype(float), "allele_alt": alt.astype(float)}


@pytest.mark.parametrize("kappa", [[3.0] * 22, [1.0e6] * 15 + [3.0] * 7])
def test_bursty_alleles_are_not_loh(kappa):
    """At most one chance call in 12 diploid runs of 22 chromosomes (v0.12.0: 12 of 12, several chromosomes each)."""
    called = aneuploid = 0
    for seed in range(12):
        rng = np.random.default_rng(400 + seed)
        res = call_sc_cnv(
            *_cells(rng, 30, 3000.0, 100, [(150, np.ones(660))]),
            **_allele_counts(rng, 150, 2.0, np.full((150, 22), 0.5), kappa),
        )
        called += len(res["calls"])
        aneuploid += bool(res["cell_aneuploid"].any())
    assert called <= 1 and aneuploid <= 2, (called, aneuploid)


def test_true_loh_found_beside_bursty_chromosomes():
    """Copy-neutral LOH on two evenly expressed chromosomes stands while seven bursty ones stay diploid."""
    for seed in range(4):
        rng = np.random.default_rng(440 + seed)
        p = np.full((150, 22), 0.5)
        p[60:, 2:4] = 0.95
        res = call_sc_cnv(
            *_cells(rng, 30, 3000.0, 100, [(150, np.ones(660))]),
            **_allele_counts(rng, 150, 2.0, p, [1.0e6] * 15 + [3.0] * 7),
        )
        assert {c["chrom"]: c["type"] for c in res["calls"]} == {"chr3": "cnloh", "chr4": "cnloh"}, seed
        assert np.array_equal(res["cell_aneuploid"], np.arange(150) >= 60)


@pytest.mark.parametrize("alleles", [False, True])
def test_hyperdiploid_gains_are_not_read_as_the_diploid_baseline(alleles):
    """14 of 22 chromosomes at three copies: the eight others are diploid, not lost."""
    for seed in range(5):
        rng = np.random.default_rng(12001 + seed)
        fold = np.repeat([1.5] * 14 + [1.0] * 8, 60)
        cells = _cells(rng, 60, 3000.0, 150, [(60, np.ones(1320)), (140, fold)])
        kw = {}
        if alleles:
            p = np.full((200, 22), 0.5)
            p[60:, :14] = 2.0 / 3.0
            kw = _allele_counts(rng, 200, 3.0, p, [1.0e6] * 22)
        calls = {c["chrom"]: (c["type"], tuple(c["state"])) for c in call_sc_cnv(*cells, **kw)["calls"]}
        assert calls == {f"chr{c}": ("gain", (2, 1)) for c in range(1, 15)}, (seed, calls)


def test_balanced_alleles_anchor_the_baseline_at_any_shift_size():
    """Gains damped to a log2 shift of 0.45 carry no whole-copy signature; phased alleles still settle the baseline."""
    for seed in range(5):
        rng = np.random.default_rng(77 + seed)
        fold = np.repeat([2.0 ** 0.45] * 14 + [1.0] * 8, 60)
        cells = _cells(rng, 60, 3000.0, 150, [(60, np.ones(1320)), (140, fold)])
        p = np.full((200, 22), 0.5)
        p[60:, :14] = 0.62
        calls = {c["chrom"]: c["type"] for c in call_sc_cnv(*cells, **_allele_counts(rng, 200, 3.0, p, [1.0e6] * 22))["calls"]}
        assert calls == {f"chr{c}": "gain" for c in range(1, 15)}, (seed, calls)


def test_tight_shifted_minority_does_not_capture_a_broad_diploid_majority():
    """15 noisy diploid chromosomes N(0, 0.4^2) and 7 tight ones at +1: density peaks at +1, the baseline is 0."""
    for seed in range(20):
        rng = np.random.default_rng(500 + seed)
        mus = np.concatenate([rng.normal(0.0, 0.4, 15), rng.normal(1.0, 0.05, 7)])
        _, p_h1, p_chrom, centered, _ = _fit_bayesian_ard(mus, np.r_[np.full(15, 0.16), np.full(7, 0.0025)], 0.05)
        assert p_h1 > 0.99 and p_chrom[15:].min() > 0.9, seed
        assert abs(float(np.mean(mus - centered))) < 0.15, seed
