"""Cells without expression counts must not change call_sc_cnv results for the observed cells."""
from __future__ import annotations
import tracemalloc
import numpy as np
import pytest
from solvus import sccnv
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


def test_empty_cells_keep_allele_and_ref_cluster_rows_aligned():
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
    dp0 = np.zeros((obs_q.size, a_chr.size))
    alt0 = np.zeros_like(dp0)
    dp0[obs_q], alt0[obs_q] = dp, alt
    cl0 = np.full(obs_r.size, 9)
    cl0[obs_r] = clusters
    got = call_sc_cnv(Xq0, Xr0, GENE_CHR, GENE_POS, allele_chr=a_chr, allele_dp=dp0, allele_alt=alt0, ref_clusters=cl0)
    assert got["calls"] == want["calls"] and got["chrom_scores"] == want["chrom_scores"]
    np.testing.assert_array_equal(got["cell_posterior"][obs_q], want["cell_posterior"])


A_CHR = np.repeat(["chr1", "chr2", "chr3", "chr5"], 20)


def _alleles(n, seed, shifted=None):
    """Phased counts at mean depth 2 per site; shifted maps a chromosome to its alternate allele fraction."""
    rng = np.random.default_rng(seed)
    dp = rng.poisson(2.0, size=(n, A_CHR.size)).astype(np.float64)
    p = np.full(dp.shape, 0.5)
    for ch, frac in (shifted or {}).items():
        p[:, A_CHR == ch] = frac
    return dp, rng.binomial(dp.astype(int), p).astype(np.float64)


def _cnloh_cohort(n_expr, n_empty=0, seed=4):
    """Diploid cells with expression, then 40 diploid and 40 chr3 CN-LOH cells with allele depth only, then empty."""
    Xq, Xr = _sim(seed)
    dp_n, alt_n = _alleles(n_expr + 40, 41)
    dp_t, alt_t = _alleles(40, 42, {"chr3": 0.95})
    none = np.zeros((n_empty, A_CHR.size))
    X = np.vstack([Xq[:n_expr], np.zeros((80 + n_empty, Xq.shape[1]))])
    al = dict(allele_chr=A_CHR, allele_dp=np.vstack([dp_n, dp_t, none]), allele_alt=np.vstack([alt_n, alt_t, none]))
    return X, Xr, al


@pytest.mark.parametrize("n_expr,n_empty", [(72, 0), (72, 30), (0, 0), (0, 30)])
def test_allele_only_cells_keep_cnloh_detection(n_expr, n_empty):
    X, Xr, al = _cnloh_cohort(n_expr, n_empty)
    got = call_sc_cnv(X, Xr, GENE_CHR, GENE_POS, **al)
    assert [(c["chrom"], c["type"]) for c in got["calls"]] == [("chr3", "cnloh")]
    post, flag = got["cell_posterior"], got["cell_aneuploid"]
    tumor = slice(n_expr + 40, n_expr + 80)
    assert flag[tumor].all() and not flag[: n_expr + 40].any()
    assert not flag[n_expr + 80 :].any() and not post[n_expr + 80 :].any()
    assert np.isfinite(post).all()
    assert got["calls"][0]["cell_fraction"] == pytest.approx(40 / (n_expr + 80), abs=0.01)
    assert ("empty_cells" in got["diagnostics"]["warnings"]) == (n_empty > 0)


def test_allele_only_cells_have_no_expression_weight(monkeypatch):
    """Normalized matrices, reference means and gene weights match a run on the expression cells alone."""
    X, Xr, al = _cnloh_cohort(72)
    build = sccnv._build_blue_profiles
    seen = []

    def record(Xq_n, Xr_n, mr, w_blue, *rest, **kwargs):
        seen.append((Xq_n, Xr_n, mr, w_blue))
        return build(Xq_n, Xr_n, mr, w_blue, *rest, **kwargs)

    monkeypatch.setattr(sccnv, "_build_blue_profiles", record)
    call_sc_cnv(X, Xr, GENE_CHR, GENE_POS, **al)
    n_builds = len(seen)
    call_sc_cnv(X[:72], Xr, GENE_CHR, GENE_POS)
    assert n_builds > 0 and len(seen) == 2 * n_builds
    for got, want in zip(seen[:n_builds], seen[n_builds:]):
        for g, w in zip(got, want):
            np.testing.assert_array_equal(g, w)


def test_gene_panel_subset_keeps_tumor_cells_without_panel_counts():
    Xq, Xr = _sim(3)
    dp, alt = _alleles(len(Xq), 21)
    dp[72:], alt[72:] = _alleles(48, 22, {"chr1": 0.95, "chr5": 2 / 3})
    al = dict(allele_chr=A_CHR, allele_dp=dp, allele_alt=alt)
    Xq[:20] = 0.0
    Xq[72:87] = 0.0
    seen = Xq.sum(axis=1) > 0
    got = call_sc_cnv(Xq, Xr, GENE_CHR, GENE_POS, **al)
    assert {(c["chrom"], c["type"]) for c in got["calls"]} == {("chr1", "loss"), ("chr5", "gain")}
    np.testing.assert_array_equal(got["cell_aneuploid"], np.arange(len(Xq)) >= 72)
    sub = dict(allele_chr=A_CHR, allele_dp=dp[seen], allele_alt=alt[seen])
    want = call_sc_cnv(Xq[seen], Xr, GENE_CHR, GENE_POS, **sub)
    np.testing.assert_array_equal(got["cell_aneuploid"][seen], want["cell_aneuploid"])
    for ch, score in want["chrom_scores"].items():
        assert got["chrom_scores"][ch]["log2_fc"] == pytest.approx(score["log2_fc"], abs=1e-3)


def test_query_cell_permutation_with_empty_and_allele_only_cells():
    X, Xr, al = _cnloh_cohort(72, 10)
    want = call_sc_cnv(X, Xr, GENE_CHR, GENE_POS, **al)
    perm = np.random.default_rng(9).permutation(len(X))
    al_p = dict(allele_chr=A_CHR, allele_dp=al["allele_dp"][perm], allele_alt=al["allele_alt"][perm])
    got = call_sc_cnv(X[perm], Xr, GENE_CHR, GENE_POS, **al_p)
    np.testing.assert_array_equal(got["cell_aneuploid"], want["cell_aneuploid"][perm])
    np.testing.assert_allclose(got["cell_posterior"], want["cell_posterior"][perm], rtol=0, atol=1e-9)
    assert [(c["chrom"], c["type"]) for c in got["calls"]] == [(c["chrom"], c["type"]) for c in want["calls"]]


@pytest.mark.parametrize("empty", ["none", "some", "query", "ref"])
@pytest.mark.parametrize("bad", ["dp_rows", "alt_rows", "dp_cols", "chr_len", "dp_1d", "no_rows", "clusters"])
def test_malformed_shapes_raise_value_error(bad, empty):
    Xq, Xr = _sim(3)
    if empty == "some":
        Xq[:4] = 0.0
        Xr[:4] = 0.0
    elif empty == "query":
        Xq[:] = 0.0
    elif empty == "ref":
        Xr[:] = 0.0
    dp, alt = _alleles(len(Xq), 33)
    kw = dict(allele_chr=A_CHR, allele_dp=dp, allele_alt=alt, ref_clusters=np.arange(len(Xr)) % 3)
    if bad == "dp_rows":
        kw.update(allele_dp=dp[:-1], allele_alt=alt[:-1])
    elif bad == "alt_rows":
        kw.update(allele_alt=alt[:-1])
    elif bad == "dp_cols":
        kw.update(allele_dp=dp[:, :-1], allele_alt=alt[:, :-1])
    elif bad == "chr_len":
        kw.update(allele_chr=A_CHR[:-1])
    elif bad == "dp_1d":
        kw.update(allele_dp=dp[:, 0], allele_alt=alt[:, 0])
    elif bad == "no_rows":
        kw.update(allele_dp=dp[:0], allele_alt=alt[:0])
    else:
        kw.update(ref_clusters=kw["ref_clusters"][:-1])
    with pytest.raises(ValueError, match="allele_dp and allele_alt must|ref_clusters must"):
        call_sc_cnv(Xq, Xr, GENE_CHR, GENE_POS, **kw)


@pytest.mark.parametrize("case", ["query", "query_zero_depth", "ref", "ref_with_alleles"])
def test_all_empty_input_returns_early(case, monkeypatch):
    Xq, Xr = _sim(3)
    dp, alt = _alleles(len(Xq), 34)
    kw = {}
    if case.startswith("query"):
        Xq[:] = 0.0
        if case == "query_zero_depth":
            kw = dict(allele_chr=A_CHR, allele_dp=dp * 0, allele_alt=alt * 0)
    else:
        Xr[:] = 0.0
        if case == "ref_with_alleles":
            kw = dict(allele_chr=A_CHR, allele_dp=dp, allele_alt=alt)

    def no_fit(*args, **kwargs):
        raise AssertionError("the fit ran on empty input")

    monkeypatch.setattr(sccnv, "_build_blue_profiles", no_fit)
    monkeypatch.setattr(sccnv, "_fit_cell_mixture_em", no_fit)
    got = call_sc_cnv(Xq, Xr, GENE_CHR, GENE_POS, **kw)
    assert got["calls"] == [] and got["chrom_scores"] == {}
    assert got["cell_aneuploid"].shape == got["cell_posterior"].shape == (len(Xq),)
    assert not got["cell_aneuploid"].any() and not got["cell_posterior"].any()
    assert got["diagnostics"]["warnings"] == ["empty_input", "empty_cells"]


def test_one_empty_cell_does_not_raise_peak_memory():
    Xq, Xr = _sim(3)
    peak = []
    for n_empty in (0, 1):
        X = np.vstack([Xq[n_empty:], np.zeros((n_empty, Xq.shape[1]))])
        tracemalloc.start()
        call_sc_cnv(X, Xr, GENE_CHR, GENE_POS)
        peak.append(tracemalloc.get_traced_memory()[1])
        tracemalloc.stop()
    assert peak[1] < 1.1 * peak[0]
