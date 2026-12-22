"""Regression & contract tests for SOLVUS v0.6.0 (T2_end_only, SQUAREM clonal EM, bindings twin export)."""
from __future__ import annotations

import numpy as np
import pytest

import solvus
from solvus import _core, _twin
import solvus.ploidy as pl


def test_channel_bindings_seven_twin_fields_parity_snv_and_indel():
    """All 7 newly exported channel fields round-trip in C++ and match _twin.score_somatic_locus on paired SNV & Indel."""
    ch = {
        "eps_f1r2": [3e-4] * 12, "eps_f2r1": [3e-4] * 12, "eps_n": [3e-4] * 12,
        "kappa_sub": [800.0] * 12, "kappa_n": [800.0] * 12,
        "kappa_sub_tumor": [120.0] * 12,
        "pi_art_shared_abs": 2.5e-5,
        "pi_art_shared_abs_indel": 7.5e-4,
        "str_prior_p": 0.48, "str_prior_t": 3.2,
        "end_prior_p": [0.06, 0.14, 0.80], "end_prior_t": 180.0,
        "pi_som": 2e-5, "pi_art_strand": 1e-5, "pi_art_end": 1e-5,
    }
    base_lc = {
        "has_normal": True,
        "t_ss_ref": 50, "t_ss_alt": 8, "n_dp": 60, "n_alt": 1,
        "k_q": [0, 0, 2, 6], "n_q": [1, 2, 12, 43],
        "t_alt_fwd": 4, "t_alt_rev": 4, "t_ref_fwd": 25, "t_ref_rev": 25,
        "t_alt_f1r2": 4, "t_alt_f2r1": 4, "t_ref_f1r2": 25, "t_ref_f2r1": 25,
        "end_alt": [7, 1, 0], "end_ref": [3, 7, 40],
        "clip_alt": [0, 0, 8], "clip_ref": [0, 0, 50],
        "bq_alt": [0, 0, 2, 6], "bq_ref": [1, 2, 12, 35],
        "mq_alt": [0, 0, 8], "mq_ref": [0, 0, 50],
        "nm_alt": [0, 0, 8], "nm_ref": [0, 0, 50],
        "sub_idx": 1,
    }
    for is_indel in (False, True):
        lc = {**base_lc, "is_indel": is_indel}
        c_res = _core.score_somatic_locus(lc, ch)
        t_res = _twin.score_somatic_locus(lc, ch)
        for ci, ti in zip(c_res, t_res):
            assert abs(float(ci) - float(ti)) < 1e-9
    # Verify end_prior_t=180 shifts SNV log_bf vs legacy cap 4.0
    c_hi = _core.score_somatic_locus({**base_lc, "is_indel": False}, ch)
    c_c4 = _core.score_somatic_locus({**base_lc, "is_indel": False}, {**ch, "end_prior_t": 4.0})
    assert abs(float(c_hi[0]) - float(c_c4[0])) > 1e-4
    # Verify pi_art_shared_abs_indel shifts matched-normal indel log_bf
    c_ind1 = _core.score_somatic_locus({**base_lc, "is_indel": True}, ch)
    c_ind2 = _core.score_somatic_locus({**base_lc, "is_indel": True}, {**ch, "pi_art_shared_abs_indel": 0.05})
    assert abs(float(c_ind1[0]) - float(c_ind2[0])) > 0.01


def test_squarem_clonal_em_converges_close_subclones():
    """SQUAREM-1 + continuous golden-section alpha converges cleanly on close subclones without cap_hit."""
    rng = np.random.default_rng(17)
    S, V = 40, 2500
    n_maj = rng.choice([1, 2, 2, 3], size=S).astype(np.int32)
    n_min = np.minimum(rng.choice([0, 1, 1, 2], size=S).astype(np.int32), n_maj)
    seg = rng.integers(0, S, size=V, dtype=np.int32)
    dp = rng.poisson(55, size=V).clip(15, 150).astype(np.int32)
    rho = 0.90
    ct = (n_maj[seg] + n_min[seg]).astype(np.float64)
    uf = rho / (rho * ct + 2.0 * (1.0 - rho))
    cls = rng.choice([0, 1, 2], size=V, p=[0.60, 0.25, 0.15])
    vaf = np.where(cls == 0, uf * np.where(rng.random(V) < 0.35, n_maj[seg], 1.0), np.where(cls == 1, uf * 0.54, uf * 0.30))
    alt = rng.binomial(dp, np.clip(vaf, 0.01, 0.99)).astype(np.int32)
    keep = alt >= 3
    res = pl._fit_snv_clones_bic(seg[keep], dp[keep], alt[keep], n_maj, n_min, rho, max_iter=500)
    assert res["converged"] is True
    assert res["n_iter"] < 500
    assert res["n_clones"] >= 2
    assert abs(res["clone_ccfs"][0] - 1.0) < 1e-6


def test_removed_eval_ploidy_grid_not_exposed():
    assert not hasattr(_core, "eval_ploidy_grid")
