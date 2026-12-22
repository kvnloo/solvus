#include "solvus_core/ploidy_hmm.hpp"
#include "solvus_core/math_utils.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace solvus::hmm {
using std::size_t;
using solvus::log_betabinom;
using solvus::logsumexp2;
constexpr double kLogHalf = -0.693147180559945309417;

namespace {

inline double emit_ll(int k, int n, double p, double conc) {
    if (conc <= 0.0 || conc >= 1.0e7) {
        return solvus::log_binom_pmf(k, n, p);
    }
    return log_betabinom(k, n, p * conc, (1.0 - p) * conc);
}


} // namespace

double phased_baf_loglik(
    const int32_t* alt,
    const int32_t* dp,
    const int64_t* ps,
    const int8_t* phase,
    size_t n,
    double p_major,
    double switch_err,
    double conc
) {
    if (n == 0) return 0.0;
    double pm = std::clamp(p_major, 0.5, 1.0 - 1.0e-12);
    double pmin = 1.0 - pm;
    double sw = std::clamp(switch_err, 1.0e-12, 0.5);
    double log_stay = std::log1p(-sw);
    double log_flip = std::log(sw);

    double total = 0.0;
    bool in_block = false;
    int64_t prev_ps = 0;
    double a0 = 0.0;
    double a1 = 0.0;

    for (size_t i = 0; i < n; ++i) {
        int d = dp[i];
        if (d <= 0) continue;
        int k = std::clamp(static_cast<int>(alt[i]), 0, d);
        int64_t blk = ps[i];
        int ph = (phase[i] != 0) ? 1 : 0;
        double e_maj = emit_ll(k, d, pm, conc);
        double e_min = emit_ll(k, d, pmin, conc);
        double e0 = (ph == 0) ? e_maj : e_min;
        double e1 = (ph == 0) ? e_min : e_maj;

        if (blk <= 0) {
            if (in_block) {
                total += logsumexp2(a0, a1);
                in_block = false;
            }
            total += logsumexp2(kLogHalf + e0, kLogHalf + e1);
        } else {
            if (!in_block || blk != prev_ps) {
                if (in_block) {
                    total += logsumexp2(a0, a1);
                }
                a0 = kLogHalf + e0;
                a1 = kLogHalf + e1;
                prev_ps = blk;
                in_block = true;
            } else {
                double na0 = logsumexp2(a0 + log_stay, a1 + log_flip) + e0;
                double na1 = logsumexp2(a1 + log_stay, a0 + log_flip) + e1;
                a0 = na0;
                a1 = na1;
            }
        }
    }
    if (in_block) {
        total += logsumexp2(a0, a1);
    }
    return total;
}

double unphased_baf_loglik(
    const int32_t* alt,
    const int32_t* dp,
    size_t n,
    double p_major,
    double conc
) {
    if (n == 0) return 0.0;
    double pm = std::clamp(p_major, 0.5, 1.0 - 1.0e-12);
    double pmin = 1.0 - pm;
    double total = 0.0;
    for (size_t i = 0; i < n; ++i) {
        int d = dp[i];
        if (d <= 0) continue;
        int k = std::clamp(static_cast<int>(alt[i]), 0, d);
        double e0 = emit_ll(k, d, pm, conc);
        double e1 = emit_ll(k, d, pmin, conc);
        total += logsumexp2(kLogHalf + e0, kLogHalf + e1);
    }
    return total;
}

std::vector<double> precompute_baf_table(
    const int32_t* alt,
    const int32_t* dp,
    const int64_t* ps,
    const int8_t* phase,
    bool is_phased,
    const int64_t* seg_offsets,
    size_t n_segs,
    const double* p_grid,
    size_t n_grid,
    double switch_err,
    double conc,
    int threads
) {
    std::vector<double> table(n_segs * n_grid, 0.0);
    if (n_segs == 0 || n_grid == 0) return table;
    (void)threads;

    // Precompute exact per-depth lgamma tables to eliminate redundant std::lgamma calls across SNPs.
    constexpr int kLutMaxDepth = 4096;  // INFRA/TILE: cap per-depth lgamma cache (exact fallback above 4096)
    constexpr size_t kLutMaxEntries = 2000000;  // INFRA/TILE: cap total cache footprint (~16 MB per table)
    int max_d = 0;
    for (size_t s = 0; s < n_segs; ++s) {
        int64_t lo = seg_offsets[s];
        int64_t hi = seg_offsets[s + 1];
        for (int64_t i = lo; i < hi; ++i) {
            int d = dp[i];
            if (d > max_d) max_d = d;
        }
    }
    const bool use_lut = (max_d > 0) && (max_d <= kLutMaxDepth) &&
                         (n_grid * static_cast<size_t>(max_d + 1) <= kLutMaxEntries) &&
                         std::isfinite(conc);
    const bool is_bb = (conc > 0.0 && conc < 1.0e7);
    const size_t stride = use_lut ? static_cast<size_t>(max_d + 1) : 0;

    std::vector<double> lg_fac;
    std::vector<double> lg_dab;
    std::vector<double> lg_a;
    std::vector<double> lg_b;
    std::vector<double> log_pm;
    std::vector<double> log_pmin;
    std::vector<uint8_t> is_half;
    if (use_lut) {
        lg_fac.resize(stride, 0.0);
        for (size_t k = 1; k < stride; ++k) {
            lg_fac[k] = std::lgamma(static_cast<double>(k) + 1.0);
        }
        is_half.resize(n_grid, 0);
        if (is_bb) {
            lg_dab.resize(stride, 0.0);
            const double lg_c = std::lgamma(conc);
            for (size_t d = 1; d < stride; ++d) {
                lg_dab[d] = std::lgamma(static_cast<double>(d) + conc) - lg_c;
            }
            lg_a.resize(n_grid * stride, 0.0);
            lg_b.resize(n_grid * stride, 0.0);
            for (size_t g = 0; g < n_grid; ++g) {
                constexpr double kPmLo = 0.5;  // Folded major-allele frequency domain lower bound
                constexpr double kPmHi = 1.0 - 1.0e-12;  // Avoid log(0) at degenerate p_major = 1
                double pm = std::clamp(p_grid[g], kPmLo, kPmHi);
                double pmin = 1.0 - pm;
                if (pm == 0.5) is_half[g] = 1;
                constexpr double kBetaShapeLo = 1.0e-300;  // Strict positivity floor for lgamma shape argument
                double a = std::isfinite(pm * conc) ? std::max(pm * conc, kBetaShapeLo) : kBetaShapeLo;
                double b = std::isfinite(pmin * conc) ? std::max(pmin * conc, kBetaShapeLo) : kBetaShapeLo;
                const double lga0 = std::lgamma(a);
                const double lgb0 = std::lgamma(b);
                double* row_a = lg_a.data() + g * stride;
                double* row_b = lg_b.data() + g * stride;
                for (size_t k = 1; k < stride; ++k) {
                    const double dk = static_cast<double>(k);
                    row_a[k] = std::lgamma(dk + a) - lga0;
                    row_b[k] = std::lgamma(dk + b) - lgb0;
                }
            }
        } else {
            log_pm.resize(n_grid, 0.0);
            log_pmin.resize(n_grid, 0.0);
            for (size_t g = 0; g < n_grid; ++g) {
                constexpr double kPmLo = 0.5;  // Folded major-allele frequency domain lower bound
                constexpr double kPmHi = 1.0 - 1.0e-12;  // Avoid log(0) at degenerate p_major = 1
                double pm = std::clamp(p_grid[g], kPmLo, kPmHi);
                if (pm == 0.5) is_half[g] = 1;
                log_pm[g] = std::log(pm);
                log_pmin[g] = std::log1p(-pm);
            }
        }
    }

    constexpr double kSwLo = 1.0e-12;  // Avoid log(0) at zero switch error
    constexpr double kSwHi = 0.5;  // Maximum random-phase switch rate
    double sw = std::clamp(switch_err, kSwLo, kSwHi);
    const double log_stay = std::log1p(-sw);
    const double log_flip = std::log(sw);

    size_t total_jobs = n_segs * n_grid;
#ifdef _OPENMP
    int nt = solvus::effective_threads(threads);
#pragma omp parallel for schedule(dynamic, 4) num_threads(nt)
#endif
    for (size_t job = 0; job < total_jobs; ++job) {
        size_t s = job / n_grid;
        size_t g = job % n_grid;
        int64_t lo = seg_offsets[s];
        int64_t hi = seg_offsets[s + 1];
        size_t m = (hi > lo) ? static_cast<size_t>(hi - lo) : 0;
        if (m == 0) {
            table[job] = 0.0;
        } else if (!use_lut) {
            if (is_phased) {
                table[job] = phased_baf_loglik(alt + lo, dp + lo, ps + lo, phase + lo, m, p_grid[g], switch_err, conc);
            } else {
                table[job] = unphased_baf_loglik(alt + lo, dp + lo, m, p_grid[g], conc);
            }
        } else if (!is_phased) {
            double total = 0.0;
            const bool half = (is_half[g] != 0);
            if (is_bb) {
                const double* row_a = lg_a.data() + g * stride;
                const double* row_b = lg_b.data() + g * stride;
                for (int64_t i = lo; i < hi; ++i) {
                    int d = dp[i];
                    if (d <= 0) continue;
                    int k = std::clamp(static_cast<int>(alt[i]), 0, d);
                    int r = d - k;
                    double base = lg_fac[d] - lg_fac[k] - lg_fac[r] - lg_dab[d];
                    double e0 = row_a[k] + row_b[r];
                    if (half) {
                        total += base + e0;
                    } else {
                        double e1 = row_a[r] + row_b[k];
                        total += base + logsumexp2(kLogHalf + e0, kLogHalf + e1);
                    }
                }
            } else {
                const double lpm = log_pm[g];
                const double lpn = log_pmin[g];
                for (int64_t i = lo; i < hi; ++i) {
                    int d = dp[i];
                    if (d <= 0) continue;
                    int k = std::clamp(static_cast<int>(alt[i]), 0, d);
                    int r = d - k;
                    double base = lg_fac[d] - lg_fac[k] - lg_fac[r];
                    if (half) {
                        total += base + static_cast<double>(d) * lpm;
                    } else {
                        double e0 = static_cast<double>(k) * lpm + static_cast<double>(r) * lpn;
                        double e1 = static_cast<double>(r) * lpm + static_cast<double>(k) * lpn;
                        total += base + logsumexp2(kLogHalf + e0, kLogHalf + e1);
                    }
                }
            }
            table[job] = total;
        } else {
            double total = 0.0;
            bool in_block = false;
            int64_t prev_ps = 0;
            double a0 = 0.0;
            double a1 = 0.0;
            const double* row_a = is_bb ? (lg_a.data() + g * stride) : nullptr;
            const double* row_b = is_bb ? (lg_b.data() + g * stride) : nullptr;
            const double lpm = is_bb ? 0.0 : log_pm[g];
            const double lpn = is_bb ? 0.0 : log_pmin[g];
            for (int64_t i = lo; i < hi; ++i) {
                int d = dp[i];
                if (d <= 0) continue;
                int k = std::clamp(static_cast<int>(alt[i]), 0, d);
                int r = d - k;
                double e_maj = 0.0;
                double e_min = 0.0;
                if (is_bb) {
                    double base = lg_fac[d] - lg_fac[k] - lg_fac[r] - lg_dab[d];
                    e_maj = base + row_a[k] + row_b[r];
                    e_min = base + row_a[r] + row_b[k];
                } else {
                    double base = lg_fac[d] - lg_fac[k] - lg_fac[r];
                    e_maj = base + static_cast<double>(k) * lpm + static_cast<double>(r) * lpn;
                    e_min = base + static_cast<double>(r) * lpm + static_cast<double>(k) * lpn;
                }
                int64_t blk = ps[i];
                int ph = (phase[i] != 0) ? 1 : 0;
                double e0 = (ph == 0) ? e_maj : e_min;
                double e1 = (ph == 0) ? e_min : e_maj;
                if (blk <= 0) {
                    if (in_block) {
                        total += logsumexp2(a0, a1);
                        in_block = false;
                    }
                    total += logsumexp2(kLogHalf + e0, kLogHalf + e1);
                } else if (!in_block || blk != prev_ps) {
                    if (in_block) total += logsumexp2(a0, a1);
                    a0 = kLogHalf + e0;
                    a1 = kLogHalf + e1;
                    prev_ps = blk;
                    in_block = true;
                } else {
                    double na0 = logsumexp2(a0 + log_stay, a1 + log_flip) + e0;
                    double na1 = logsumexp2(a1 + log_stay, a0 + log_flip) + e1;
                    a0 = na0;
                    a1 = na1;
                }
            }
            if (in_block) total += logsumexp2(a0, a1);
            table[job] = total;
        }
    }
    return table;
}

double ploidy_segment_loglik(
    double lrr,
    const int32_t* alt,
    const int32_t* dp,
    size_t n_snps,
    double rho,
    double psi,
    int n_a,
    int n_b,
    double sigma_lrr,
    double delta_lrr,
    double conc
) {
    double r = std::clamp(rho, 0.0, 1.0);
    double p = std::clamp(psi, 0.5, 12.0);
    int na = std::max(n_a, n_b);
    int nb = std::min(n_a, n_b);
    double ct = static_cast<double>(na + nb);
    double denom_g = r * p + 2.0 * (1.0 - r);
    double denom_s = std::max(r * ct + 2.0 * (1.0 - r), 1.0e-3);
    double mu_lrr = std::log2(denom_s / std::max(denom_g, 1.0e-3)) + delta_lrr;
    double sig = std::max(sigma_lrr, 1.0e-3);
    double resid = lrr - mu_lrr;
    constexpr double df = 4.0;
    double ll_lrr = -0.5 * (df + 1.0) * std::log1p((resid * resid) / (df * sig * sig)) - std::log(sig);
    double p_maj = (r * static_cast<double>(na) + (1.0 - r)) / denom_s;
    double ll_baf = unphased_baf_loglik(alt, dp, n_snps, p_maj, conc);
    return ll_lrr + ll_baf;
}

} // namespace solvus
