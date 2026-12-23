"""Cells without expression counts must not change call_sc_cnv results for the observed cells."""
from __future__ import annotations
import numpy as np
import pytest
from solvus.sccnv import call_sc_cnv

N_CHR, G_PER = 22, 60
GENE_CHR = np.repeat([f"chr{i}" for i in range(1, N_CHR + 1)], G_PER)
GENE_POS = np.tile(np.arange(G_PER, dtype=np.int64) * 50000, N_CHR)


def _sim(seed):
    """120 query cells (last 48 carry chr1 loss + chr5 gain) and 150 diploid reference cells."""
    rng = np.random.default_rng(seed)
    base = rng.gamma(1.5, 0.45, size=GENE_CHR.size)
    mult = np.where(GENE_CHR == "chr1", 0.5, np.where(GENE_CHR == "chr5", 1.5, 1.0))
    lam_q = np.vstack([np.tile(base, (72, 1)), np.tile(base * mult, (48, 1))])
    Xq = rng.poisson(lam_q).astype(np.float64)
    Xr = rng.poisson(np.tile(base, (150, 1))).astype(np.float64)
    return Xq, Xr


def _with_empty(X, n_empty, seed):
    """Interleave n_empty all-zero rows; return the padded matrix and the mask of original rows."""
    observed = np.random.default_rng(seed).permutation(np.r_[np.ones(len(X), bool), np.zeros(n_empty, bool)])
    out = np.zeros((observed.size, X.shape[1]))
    out[observed] = X
    return out, observed


@pytest.mark.parametrize("n_q,n_r", [(1, 0), (6, 0), (30, 0), (0, 8), (0, 30), (6, 8)])
def test_empty_cells_leave_observed_cells_unchanged(n_q, n_r):
    Xq, Xr = _sim(2)
    want = call_sc_cnv(Xq, Xr, GENE_CHR, GENE_POS)
    assert {c["chrom"] for c in want["calls"]} == {"chr1", "chr5"}
    Xq0, obs_q = _with_empty(Xq, n_q, 5)
    Xr0, _ = _with_empty(Xr, n_r, 6)
    got = call_sc_cnv(Xq0, Xr0, GENE_CHR, GENE_POS)
    assert got["calls"] == want["calls"]
    assert got["chrom_scores"] == want["chrom_scores"]
    np.testing.assert_array_equal(got["cell_posterior"][obs_q], want["cell_posterior"])
    np.testing.assert_array_equal(got["cell_aneuploid"][obs_q], want["cell_aneuploid"])
    assert not got["cell_aneuploid"][~obs_q].any() and not got["cell_posterior"][~obs_q].any()
    assert "empty_cells" in got["diagnostics"]["warnings"]
    assert "empty_cells" not in want["diagnostics"]["warnings"]


@pytest.mark.parametrize("empty_dp", [0.0, 2.0])
def test_empty_cells_keep_allele_and_ref_cluster_rows_aligned(empty_dp):
    Xq, Xr = _sim(3)
    rng = np.random.default_rng(31)
    a_chr = np.repeat(["chr1", "chr2", "chr5"], 20)
    dp = rng.poisson(2.0, size=(len(Xq), a_chr.size)).astype(np.float64)
    p = np.full(dp.shape, 0.5)
    p[72:, a_chr == "chr1"] = 0.95
    alt = rng.binomial(dp.astype(int), p).astype(np.float64)
    clusters = np.arange(len(Xr)) % 3
    want = call_sc_cnv(Xq, Xr, GENE_CHR, GENE_POS, allele_chr=a_chr, allele_dp=dp, allele_alt=alt, ref_clusters=clusters)
    Xq0, obs_q = _with_empty(Xq, 6, 7)
    Xr0, obs_r = _with_empty(Xr, 8, 8)
    dp0 = np.full((obs_q.size, a_chr.size), empty_dp)
    alt0 = dp0 / 2
    dp0[obs_q], alt0[obs_q] = dp, alt
    cl0 = np.full(obs_r.size, 9)
    cl0[obs_r] = clusters
    got = call_sc_cnv(Xq0, Xr0, GENE_CHR, GENE_POS, allele_chr=a_chr, allele_dp=dp0, allele_alt=alt0, ref_clusters=cl0)
    assert got["calls"] == want["calls"] and got["chrom_scores"] == want["chrom_scores"]
    np.testing.assert_array_equal(got["cell_posterior"][obs_q], want["cell_posterior"])
