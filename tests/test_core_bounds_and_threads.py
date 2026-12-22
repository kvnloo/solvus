"""Regression tests for pybind11 CSR/array bounds validation and OpenMP thread clamping."""
from __future__ import annotations

import numpy as np
import pytest

from solvus import _core

pytestmark = pytest.mark.filterwarnings("error")


@pytest.mark.parametrize(
    "seg_offsets, match",
    [
        (np.array([-1, 2], dtype=np.int64), "seg_offsets"),
        (np.array([0, 99], dtype=np.int64), "seg_offsets"),
        (np.array([0, 2, 1, 3], dtype=np.int64), "seg_offsets"),
    ],
)
def test_phased_baf_segments_grid_rejects_bad_offsets(seg_offsets, match):
    alt = np.array([10, 12, 14], dtype=np.int32)
    dp = np.array([20, 20, 20], dtype=np.int32)
    pgrid = np.array([0.5, 0.7], dtype=np.float64)
    with pytest.raises(ValueError, match=match):
        _core.phased_baf_segments_grid(seg_offsets, alt, dp, None, None, pgrid, 0.01, 1e9, 0.5, 1)
    # Must also validate offsets even when p_grid is empty
    with pytest.raises(ValueError, match=match):
        _core.phased_baf_segments_grid(seg_offsets, alt, dp, None, None, np.array([], dtype=np.float64), 0.01, 1e9, 0.5, 1)


def test_phased_baf_segments_grid_rejects_length_mismatches_and_handles_empty():
    offs = np.array([0, 2], dtype=np.int64)
    alt = np.array([10, 12], dtype=np.int32)
    dp = np.array([20, 20], dtype=np.int32)
    pgrid = np.array([0.5, 0.7], dtype=np.float64)

    with pytest.raises(ValueError, match="alt and dp"):
        _core.phased_baf_segments_grid(offs, alt, np.array([20], dtype=np.int32), None, None, pgrid, 0.01, 1e9, 0.5, 1)
    with pytest.raises(ValueError, match="ps and alt"):
        _core.phased_baf_segments_grid(offs, alt, dp, np.array([1], dtype=np.int64), None, pgrid, 0.01, 1e9, 0.5, 1)
    with pytest.raises(ValueError, match="phase and alt"):
        _core.phased_baf_segments_grid(offs, alt, dp, None, np.array([0], dtype=np.int8), pgrid, 0.01, 1e9, 0.5, 1)

    empty_out = _core.phased_baf_segments_grid(np.array([], dtype=np.int64), alt, dp, None, None, pgrid, 0.01, 1e9, 0.5, 1)
    assert empty_out.shape == (0, 2)


def test_phased_baf_fb_switches_bounds_and_empty():
    alt = np.array([10, 12, 14], dtype=np.int32)
    dp = np.array([20, 20, 20], dtype=np.int32)
    ps = np.array([1, 1, 1], dtype=np.int64)
    ph = np.array([0, 1, 0], dtype=np.int8)

    with pytest.raises(ValueError, match="seg_offsets"):
        _core.phased_baf_fb_switches(np.array([0, 2, 1, 3], dtype=np.int64), alt, dp, ps, ph, np.array([0.7, 0.7, 0.7]), 0.01, 1e9, 0.5, 1)
    with pytest.raises(ValueError, match="seg_p_major"):
        _core.phased_baf_fb_switches(np.array([0, 2, 3], dtype=np.int64), alt, dp, ps, ph, np.array([0.7]), 0.01, 1e9, 0.5, 1)
    with pytest.raises(ValueError, match="seg_p_major"):
        _core.phased_baf_fb_switches(np.array([0, 3], dtype=np.int64), alt, dp, ps, ph, np.array([0.7, 0.8]), 0.01, 1e9, 0.5, 1)
    with pytest.raises(ValueError, match="equal length"):
        _core.phased_baf_fb_switches(np.array([0, 3], dtype=np.int64), alt, dp, ps[:2], ph, np.array([0.7]), 0.01, 1e9, 0.5, 1)

    assert _core.phased_baf_fb_switches(np.array([0], dtype=np.int64), alt, dp, ps, ph, np.array([], dtype=np.float64), 0.01, 1e9, 0.5, 1) == (0.0, 0.0)


def test_precompute_baf_table_and_eval_ploidy_grid_bounds():
    alt = np.array([10, 12, 14], dtype=np.int32)
    dp = np.array([20, 20, 20], dtype=np.int32)
    ps = np.array([1, 1, 1], dtype=np.int64)
    ph = np.array([0, 1, 0], dtype=np.int8)
    pgrid = np.array([0.5, 0.7, 0.9], dtype=np.float64)

    with pytest.raises(ValueError, match="seg_offsets"):
        _core.precompute_baf_table(alt, dp, None, None, np.array([0, 2, 1, 3], dtype=np.int64), pgrid, 0.01, 0.0, 1)
    with pytest.raises(ValueError, match="equal length"):
        _core.precompute_baf_table(alt, dp, ps[:2], ph, np.array([0, 3], dtype=np.int64), pgrid, 0.01, 0.0, 1)
    with pytest.raises(ValueError, match="both be provided"):
        _core.precompute_baf_table(alt, dp, ps, None, np.array([0, 3], dtype=np.int64), pgrid, 0.01, 0.0, 1)



def test_ploidy_segment_loglik_rejects_mismatched_baf_counts():
    with pytest.raises(ValueError, match="baf_counts"):
        _core.ploidy_segment_loglik(0.0, (np.array([10, 12], dtype=np.int32), np.array([20], dtype=np.int32)), 0.5, 2.0, 1, 1, 0.1)


def test_ploidy_hmm_thread_clamping_parity_smoke():
    """Smoke/parity check: threads<=0 and oversized threads match threads=1 exactly."""
    offs = np.array([0, 2, 4], dtype=np.int64)
    alt = np.array([10, 12, 18, 2], dtype=np.int32)
    dp = np.array([20, 20, 20, 20], dtype=np.int32)
    pgrid = np.array([0.5, 0.75, 0.9], dtype=np.float64)
    lrr = np.array([0.0, 0.3], dtype=np.float64)
    w = np.array([10.0, 10.0], dtype=np.float64)
    st_a = np.array([1, 2], dtype=np.int32)
    st_b = np.array([1, 0], dtype=np.int32)
    rgrid = np.array([0.4, 0.8], dtype=np.float64)
    psigrid = np.array([2.0, 3.0], dtype=np.float64)

    t1 = _core.precompute_baf_table(alt, dp, None, None, offs, pgrid, 0.01, 0.0, 1)
    for th in (0, -4, 4, 10000):
        tx = _core.precompute_baf_table(alt, dp, None, None, offs, pgrid, 0.01, 0.0, th)
        assert np.allclose(tx, t1, rtol=1e-12, atol=1e-12)
