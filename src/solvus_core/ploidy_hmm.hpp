#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

namespace solvus::hmm {

double phased_baf_loglik(
    const int32_t* alt,
    const int32_t* dp,
    const int64_t* ps,
    const int8_t* phase,
    std::size_t n,
    double p_major,
    double switch_err,
    double conc = 0.0
);

double unphased_baf_loglik(
    const int32_t* alt,
    const int32_t* dp,
    std::size_t n,
    double p_major,
    double conc = 0.0
);

// Precompute BAF log-likelihood matrix of shape (n_segs, n_grid) for each segment
// over p_major grid p_grid[0..n_grid-1]. seg_offsets has length n_segs + 1 (CSR).
std::vector<double> precompute_baf_table(
    const int32_t* alt,
    const int32_t* dp,
    const int64_t* ps,
    const int8_t* phase,
    bool is_phased,
    const int64_t* seg_offsets,
    std::size_t n_segs,
    const double* p_grid,
    std::size_t n_grid,
    double switch_err,
    double conc,
    int threads
);

double ploidy_segment_loglik(
    double lrr,
    const int32_t* alt,
    const int32_t* dp,
    std::size_t n_snps,
    double rho,
    double psi,
    int n_a,
    int n_b,
    double sigma_lrr,
    double delta_lrr = 0.0,
    double conc = 0.0
);

} // namespace solvus
