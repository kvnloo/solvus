"""Tests for the shared 37-point _SIGMA_SEG_GRID used by H0 and H1 (from PR #7)."""
from __future__ import annotations

import numpy as np
import pytest

import solvus.ploidy as ploidy_mod


def test_h0_and_h1_use_identical_sigma_seg_grid(monkeypatch: pytest.MonkeyPatch) -> None:
    """Both H0 and H1 read the exact same module-level _SIGMA_SEG_GRID."""
    assert ploidy_mod._SIGMA_SEG_GRID.shape == (37,)
    assert ploidy_mod._SIGMA_SEG_GRID[0] == 0.0
    assert ploidy_mod._SIGMA_SEG_GRID[-1] == pytest.approx(0.35, rel=0.0, abs=1e-12)
    seen: list[np.ndarray] = []
    orig_prof = ploidy_mod._profile_sigma_seg_alphas if hasattr(ploidy_mod, "_profile_sigma_seg_grid") is False and hasattr(ploidy_mod, "_profile_sigma_seg_alphas") else None
    orig_best = ploidy_mod._best_sigma_seg if hasattr(ploidy_mod, "_best_sigma_seg") else None
    sentinel = np.array([0.0, 0.05, 0.35], dtype=np.float64)
    monkeypatch.setattr(ploidy_mod, "_SIGMA_SEG_GRID", sentinel)
    if orig_prof is not None:
        def _wrap(*args, **kwargs):
            for a in args:
                if isinstance(a, np.ndarray) and np.array_equal(a, sentinel):
                    seen.append(a.copy())
            for v in kwargs.values():
                if isinstance(v, np.ndarray) and np.array_equal(v, sentinel):
                    seen.append(v.copy())
            return orig_prof(*args, **kwargs)
        monkeypatch.setattr(ploidy_mod, "_profile_sigma_seg_alphas", _wrap)
    elif orig_best is not None:
        def _wrap(*args, **kwargs):
            for a in args:
                if isinstance(a, np.ndarray) and np.array_equal(a, sentinel):
                    seen.append(a.copy())
            return orig_best(*args, **kwargs)
        monkeypatch.setattr(ploidy_mod, "_best_sigma_seg", _wrap)
    rng = np.random.default_rng(7)
    S = 16
    s_seg = np.repeat(np.arange(S, dtype=np.int32), 80)
    s_dp = rng.poisson(40, s_seg.size).astype(np.int32)
    s_alt = rng.binomial(s_dp, 0.5).astype(np.int32)
    lrr = rng.normal(0.0, 0.02, S)
    ploidy_mod.infer_cnv_ploidy(lrr, np.ones(S), s_seg, s_dp, s_alt, threads=1)
    assert len(seen) >= 2, f"Expected both H0 and H1 to receive sentinel _SIGMA_SEG_GRID, got {len(seen)}"


def test_diploid_null_nested_in_alternative_and_upper_tail() -> None:
    """A pure-diploid null with large Gaussian segment jitter (sigma=0.35) does not produce a false call."""
    rng = np.random.default_rng(19)
    S = 40
    s_seg = np.repeat(np.arange(S, dtype=np.int32), 100)
    s_dp = rng.poisson(45, s_seg.size).astype(np.int32)
    s_alt = rng.binomial(s_dp, 0.5).astype(np.int32)
    for sig in (0.005, 0.12, 0.35):
        lrr = rng.normal(0.0, sig, S)
        res = ploidy_mod.infer_cnv_ploidy(lrr, np.ones(S), s_seg, s_dp, s_alt, threads=2)
        assert res["purity"] == 0.0, f"False call at Gaussian sigma_seg={sig}: {res['purity']}"
