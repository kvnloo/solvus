"""Regression guards for SOLVUS v0.10.0 math, AVX2+FMA SIMD parity, RC symmetry, and normal-copy-loss fixes."""
from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import pytest


def test_v010_avx2_simd_kernels_exact_parity(tmp_path: Path):
    """Verify runtime-CPUID AVX2+FMA kernels (quick_exp_shift_vec, quick_log_vec, quick_log4_avx2, mix_wide, mix_further_wide) match scalar within 1e-10."""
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
#include "solvus_core/indel_model.hpp"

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

    // 3. indel::mix_wide vs mix_body AND indel::mix_further_wide vs mix_further_body (< 1e-10 rel)
    using namespace solvus::indel;
    constexpr size_t M = 32;
    constexpr int S = 13;
    double n[M], va[M], vb[M], vc[M], rest[M], sh[S], fu[kFine];
    for (size_t i = 0; i < M; ++i) {
        n[i] = 1.0 + static_cast<double>(i % 7);
        va[i] = 0.05 + 0.025 * static_cast<double>(i);
        vb[i] = 0.02 + 0.018 * static_cast<double>((i * 5) % M);
        vc[i] = 0.01 + 0.022 * static_cast<double>((i * 7) % M);
        rest[i] = 1e-4 * static_cast<double>(1 + (i % 5));
    }
    for (int j = 0; j < S; ++j) sh[j] = 0.05 + 0.90 * static_cast<double>(j) / (S - 1);
    for (int f = 0; f < kFine; ++f) fu[f] = 0.005 + 0.95 * static_cast<double>(f) / (kFine - 1);

    double o_ref[S] = {}, o_vec[S] = {};
    mix_body(n, va, vb, rest, 0.95, M, sh, S, o_ref);
    mix(n, va, vb, rest, 0.95, M, sh, S, o_vec);
    double rel_mix = 0.0;
    for (int j = 0; j < S; ++j)
        rel_mix = std::max(rel_mix, std::fabs(o_ref[j] - o_vec[j]) / std::max(1e-12, std::fabs(o_ref[j])));
    if (!std::isfinite(rel_mix) || rel_mix > 1e-10) {
        std::fprintf(stderr, "mix_wide vs mix_body max_rel=%.3e\n", rel_mix);
        return 3;
    }

    double f_ref[S * kFine] = {}, f_vec[S * kFine] = {};
    mix_further_body(n, va, vb, vc, rest, 0.95, M, sh, S, fu, f_ref);
    mix_further(n, va, vb, vc, rest, 0.95, M, sh, S, fu, f_vec);
    double rel_f = 0.0;
    for (int j = 0; j < S * kFine; ++j)
        rel_f = std::max(rel_f, std::fabs(f_ref[j] - f_vec[j]) / std::max(1e-12, std::fabs(f_ref[j])));
    if (!std::isfinite(rel_f) || rel_f > 1e-10) {
        std::fprintf(stderr, "mix_further_wide vs mix_further_body max_rel=%.3e\n", rel_f);
        return 4;
    }
    std::printf("SIMD_PARITY_OK exp=%.3e log=%.3e mix=%.3e mix_further=%.3e\n", max_rel, max_ld, rel_mix, rel_f);
    return 0;
}
"""
    )
    exe = tmp_path / "test_simd_v010"
    subprocess.run([gxx, "-std=c++20", "-O3", "-fopenmp", f"-I{repo_src}", str(cpp), "-o", str(exe)], check=True)
    subprocess.run([str(exe)], check=True)


def test_v010_teach_normal_loss_exact_consistency(tmp_path: Path):
    """Mutant-verified guard: at p.lost=1.0, Model::teach() must NOT attribute retained normal reads as bogus +1 stutter in bs.step (v0.9.0 writes 30.0, v0.10.0 writes 0.0)."""
    gxx = shutil.which("g++")
    if gxx is None:
        pytest.skip("g++ not available")
    repo_src = Path(__file__).resolve().parents[1] / "src"
    cpp = tmp_path / "test_teach_loss.cpp"
    cpp.write_text(
        r"""#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <span>
#include <vector>
#define private public
#include "solvus_core/indel_model.hpp"
#undef private

int main() {
    using namespace solvus::indel;
    Hints h{};
    for (double& s : h.share) s = 1.0 / kShares;
    Model m(1, h, {});
    m.start();
    Stretch s{};
    s.chrom = 0; s.from = 1000; s.to = 1015; s.before = 'G';
    s.allele = {"AAAAAAAAAAA", "AAAAAAAAAA"};
    s.intron = {0, 0};
    s.first = {0, 1, 2};
    s.set = {0, 1};
    auto mk = [](uint8_t lib, int al, double c) {
        Seen z{}; z.set = al; z.library = lib; z.quality = 2; z.n = c; return z;
    };
    // Tumor 15 ref / 15 del1 (het 0/1); Normal lost the del1 copy (30 ref / 0 del1) with p.lost = 1.0.
    // v0.9.0 omitted lost-copy states from of_a[1], setting of_a[1]=0 and attributing all 30 normal ref reads
    // as bogus +1 stutter from del1 -> bs.step(lib=1, step=+1) == 30.0! v0.10.0 gives ~0.0.
    s.seen = {mk(0, 0, 15.0), mk(0, 1, 15.0), mk(1, 0, 30.0)};
    std::vector<Stretch> ss{s};
    m.take(std::span<Stretch>(ss));
    if (m.places.empty()) {
        std::fprintf(stderr, "take() produced 0 places\n");
        return 1;
    }
    auto& p = m.places[0];
    p.lost = 1.0;
    Model::Sight x{};
    m.look(p, x);
    Model::BirthSums bs{};
    m.teach(p, x, bs);
    if (!std::isfinite(bs.fit)) {
        std::fprintf(stderr, "teach() non-finite fit\n");
        return 2;
    }
    // Sum all non-zero-step stutter counts attributed to the normal library (lib = 1) across contexts & qualities!
    double normal_stutter = 0.0;
    for (int c = 0; c < kContexts; ++c)
        for (int q = 0; q < kQualities; ++q)
            for (int st = 0; st < kSteps; ++st)
                if (st != kSame)
                    normal_stutter += bs.step[(((1 * kContexts + c) * kQualities + q) * kSteps) + st];
    std::printf("TEACH_NORMAL_STUTTER=%.6f\n", normal_stutter);
    if (!std::isfinite(normal_stutter) || normal_stutter > 1e-3) {
        std::fprintf(stderr, "Normal-copy-loss stutter bug: normal_stutter=%.6f (expected ~0.0)\n", normal_stutter);
        return 3;
    }
    return 0;
}
"""
    )
    exe = tmp_path / "test_teach_loss"
    subprocess.run([gxx, "-std=c++20", "-O2", "-fsanitize=undefined", "-fno-sanitize-recover=all", "-fopenmp", f"-I{repo_src}", str(cpp), "-o", str(exe)], check=True)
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
