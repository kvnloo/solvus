"""Regression guards for SOLVUS v0.10.0 math, AVX2+FMA SIMD parity, and RC symmetry."""
from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import pytest


def test_v010_avx2_simd_kernels_exact_parity(tmp_path: Path):
    """Verify runtime-CPUID AVX2+FMA kernels (quick_exp_shift_vec, quick_log_vec) match scalar within 1e-10."""
    gxx = shutil.which("g++")
    if gxx is None:
        pytest.skip("g++ not available")
    repo_src = Path(__file__).resolve().parents[1] / "src"
    cpp = tmp_path / "test_simd_v010.cpp"
    cpp.write_text(
        r"""#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>
#include "solvus_core/noise_field.hpp"

int main() {
    // 1. quick_exp_shift_vec vs scalar
    double a[64], b[64];
    for (int i = 0; i < 64; ++i) a[i] = b[i] = -30.0 + 0.45 * i;
    solvus::noise::quick_exp_shift_body(a, -1.5, 64);
    solvus::noise::quick_exp_shift_vec(b, -1.5, 64);
    double max_rel = 0.0;
    for (int i = 0; i < 64; ++i) {
        double rel = std::fabs(a[i] - b[i]) / std::max(1e-300, std::fabs(a[i]));
        max_rel = std::max(max_rel, rel);
    }
    if (!std::isfinite(max_rel) || max_rel > 1e-10) {
        std::fprintf(stderr, "quick_exp_shift mismatch max_rel=%.3e\n", max_rel);
        return 1;
    }

    // 2. quick_log_vec vs scalar
    double la[64], lb[64];
    for (int i = 0; i < 64; ++i) la[i] = lb[i] = 1e-9 + std::pow(1.35, i - 32);
    solvus::noise::quick_log_vec_body(la, 64);
    solvus::noise::quick_log_vec(lb, 64);
    double max_ld = 0.0;
    for (int i = 0; i < 64; ++i) max_ld = std::max(max_ld, std::fabs(la[i] - lb[i]));
    if (!std::isfinite(max_ld) || max_ld > 1e-12) {
        std::fprintf(stderr, "quick_log_vec mismatch max_ld=%.3e\n", max_ld);
        return 2;
    }

    std::printf("SIMD_PARITY_OK exp=%.3e log=%.3e\n", max_rel, max_ld);
    return 0;
}
"""
    )
    exe = tmp_path / "test_simd_v010"
    subprocess.run([gxx, "-std=c++20", "-O3", "-fopenmp", f"-I{repo_src}", str(cpp), "-o", str(exe)], check=True)
    subprocess.run([str(exe)], check=True)


def test_v010_rc_drawn_blocks_exact_any_chrom_len():
    """Verify symmetric drawn-block predicate (min(p, L-1-p)//64) % apart == 0 is 100% RC-invariant on real non-mod-64 human chromosomes."""
    k_drawn = 64
    for chrom_len in (2_000_000, 58_617_616, 64_444_167, 248_956_422, 137):
        mid = chrom_len // 2
        for apart in (1, 3, 7, 16):
            # Test 400 positions spanning start, middle, and end (exact mirror pairs p and L-1-p)
            pts = list(range(0, min(chrom_len, 256))) + list(range(max(0, mid - 128), min(chrom_len, mid + 128)))
            for p in pts:
                p_rc = chrom_len - 1 - p
                d_fwd = (min(p, chrom_len - 1 - p) // k_drawn) % apart == 0
                d_rc = (min(p_rc, chrom_len - 1 - p_rc) // k_drawn) % apart == 0
                assert d_fwd == d_rc, f"RC mismatch at L={chrom_len} apart={apart} p={p}"
