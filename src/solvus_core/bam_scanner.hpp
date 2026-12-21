#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "solvus_core/math_utils.hpp"
#include "solvus_core/models.hpp"
#include "solvus_core/haplotype_realign.hpp"

#ifdef SOLVUS_HAVE_HTSLIB
#include <htslib/faidx.h>
#include <htslib/hts.h>
#include <htslib/sam.h>
#endif

namespace solvus {

inline constexpr int kMaxSamMapq = 254;                // SAMv1 specification maximum valid MAPQ (255 denotes missing).
inline constexpr int kMaxPhredScore = 60;              // Standard Phred-scaled quality cap for collapsed/averaged calls.
inline constexpr int kMinMidMapq = 15;                 // Lower boundary of mid-MAPQ covariate bin in bin_mq (0..14 low, 15..34 mid).
inline constexpr int kDiscordantMapqCap = kMinMidMapq - 1; // Derived cap (14) keeping discordant pairs strictly in the low-MAPQ bin.
inline constexpr int kSuboptMapqSlope = 2;             // Empirical conservative MAPQ slope per (AS - XS) point (Karlin-Altschul 10*log10(e)*lambda = 6.01 for (+1, -4)).
inline constexpr int kMinNormalSnvBq = 10;             // Canonical Phred Q10 floor (P_err <= 0.1) for normal SNV pileup counting.
inline constexpr int kMaxCalChunks = 16;               // Equal-basepair calibration bucket count spanning the full target region.
inline constexpr uint64_t kMinCalChunkSites = 1000;    // Minimum interior normal sites in a chunk for per-chunk robust RT-BB pooling.
inline constexpr double kRtbbPriorKappa = 2500.0;      // Weakly informative log-normal hyperprior median for kappa_sub (HARMLESS_FLAT).
inline constexpr double kRtbbPriorSigma = 1.5;         // Weakly informative log-normal hyperprior log-SD for kappa_sub (HARMLESS_FLAT).
inline constexpr double kMinKappaSub = 200.0;          // Lower bound on fitted tumor-channel Beta-Binomial concentration kappa_sub.
inline constexpr double kMaxKappaSub = 25000.0;        // Upper bound on fitted tumor-channel Beta-Binomial concentration kappa_sub.
inline constexpr double kMinKappaN = 200.0;            // Lower bound on fitted normal-channel Beta-Binomial concentration kappa_n.
inline constexpr double kMaxKappaN = 15000.0;          // Upper bound on fitted normal-channel Beta-Binomial concentration kappa_n (0.6 * kMaxKappaSub).
inline constexpr double kRtbbChunkDf = 4.0;            // Student-t degrees of freedom for normal-chunk deviance IRLS (matches ploidy_hmm df = 4).

struct Interval {
    std::string chrom;
    int64_t start0 = 0;
    int64_t end0 = 0;
    int32_t seg_id = 0;
};

struct CandidateCall {
    std::string chrom;
    int64_t pos0 = 0;
    int32_t seg_id = 0;
    std::string ref;
    std::string alt;
    LocusCounts counts;
    LocusScore score;
};

struct HetSnpObs {
    int32_t seg_id = 0;
    int64_t pos0 = 0;
    int32_t t_dp = 0;
    int32_t t_alt = 0;
    int32_t n_dp = 0;
    int32_t n_alt = 0;
};

struct DepthBin {
    int32_t seg_id = 0;
    std::string chrom;
    int64_t start0 = 0;
    int64_t end0 = 0;
    uint32_t t_reads = 0;
    uint32_t n_reads = 0;
    uint32_t gc_bases = 0;
    uint32_t acgt_bases = 0;
};

struct ScanResult {
    ChannelModel channel;
    std::vector<CandidateCall> candidates;
    std::vector<HetSnpObs> het_snps;
    std::vector<DepthBin> depth_bins;
    int64_t total_bp = 0;
    int64_t callable_bp = 0;
    bool converged = true;
    int n_iter = 0;
    std::vector<std::string> warnings;
};


// Exact 2-component (Right-Truncated Beta-Binomial + pi_g * Bin(n, 0.5)) MAP over k in {0, 1, 2, 3},
// with weakly informative log-normal hyperprior centered at (mu0, kap0) and zero tail trimming.
// Returns (mu_map, kappa_map).
template <int NBins>
inline std::pair<double, double> fit_rtbb_map(
    const std::array<std::array<uint64_t, 4>, NBins>& hist,
    const std::array<uint64_t, NBins>& dpsum,
    const std::array<uint64_t, NBins>& sites,
    double pi_g,
    double mu0,
    double kap0,
    double mu_lo,
    double mu_hi,
    double kap_lo,
    double kap_hi,
    double sig_k,
    double sig_m
) noexcept {
    uint64_t tot_sites = 0;
    for (int bi = 0; bi < NBins; ++bi) tot_sites += sites[bi];
    if (tot_sites == 0) return {mu0, kap0};
    const double pg = clamp_prob(pi_g, 1e-12);
    const double log_1mp = std::log1p(-pg);
    const double log_pg = std::log(pg);
    const double lkap0 = std::log(kap0);
    const double lmu0 = std::log(mu0);
    const double lmu_lo = std::log(mu_lo);
    const double lmu_hi = std::log(mu_hi);
    const double lkap_lo = std::log(kap_lo);
    const double lkap_hi = std::log(kap_hi);
    int bin_n[NBins]{};
    double bin_lg[NBins][4]{};
    for (int bi = 0; bi < NBins; ++bi) {
        if (sites[bi] == 0) continue;
        int n = static_cast<int>(std::llround(static_cast<double>(dpsum[bi]) / static_cast<double>(sites[bi])));
        bin_n[bi] = n;
        for (int k = 0; k < 4; ++k) bin_lg[bi][k] = log_pg + log_binom_pmf(k, n, 0.5);
    }
    auto eval_ll = [&](double lmu, double lkap) noexcept -> double {
        const double mu = std::exp(lmu);
        const double kap = std::exp(lkap);
        const double tiny = 1e-300;
        const double a_r = kap * mu;
        const double b_r = kap * (1.0 - mu);
        const double a = (std::isfinite(a_r) && a_r > tiny) ? a_r : tiny;
        const double b = (std::isfinite(b_r) && b_r > tiny) ? b_r : tiny;
        const double ab = a + b;
        const double lg_a = std::lgamma(a);
        const double lg_b = std::lgamma(b);
        const double lg_ab = std::lgamma(ab);
        const double z_k = (lkap - lkap0) / sig_k;
        const double z_m = (lmu - lmu0) / sig_m;
        double ll = -0.5 * z_k * z_k - 0.5 * z_m * z_m;
        for (int bi = 0; bi < NBins; ++bi) {
            if (sites[bi] == 0) continue;
            const int n = bin_n[bi];
            const double t3 = (n > 0) ? (std::lgamma(static_cast<double>(n) + ab) - lg_ab) : 0.0;
            double lp[4];
            for (int k = 0; k < 4; ++k) {
                lp[k] = logsumexp2(log_1mp + log_betabinom_pre(k, n, a, b, ab, lg_a, lg_b, lg_ab, t3), bin_lg[bi][k]);
            }
            const double lz = logsumexp_arr(lp, 4);
            for (int k = 0; k < 4; ++k) {
                if (hist[bi][k] > 0) ll += static_cast<double>(hist[bi][k]) * (lp[k] - lz);
            }
        }
        return ll;
    };
    double best_ll = kNegInf, best_lmu = lmu0, best_lkap = lkap0;
    for (int im = 0; im <= 36; ++im) {
        const double lmu = lmu_lo + static_cast<double>(im) * ((lmu_hi - lmu_lo) / 36.0);
        for (int ik = 0; ik <= 32; ++ik) {
            const double lkap = lkap_lo + static_cast<double>(ik) * ((lkap_hi - lkap_lo) / 32.0);
            const double v = eval_ll(lmu, lkap);
            if (v > best_ll) { best_ll = v; best_lmu = lmu; best_lkap = lkap; }
        }
    }
    double sm = 0.20, sk = 0.20;
    for (int r = 0; r < 6; ++r) {
        for (int dm = -1; dm <= 1; ++dm) {
            for (int dk = -1; dk <= 1; ++dk) {
                if (dm == 0 && dk == 0) continue;
                const double cm = std::clamp(best_lmu + dm * sm, lmu_lo, lmu_hi);
                const double ck = std::clamp(best_lkap + dk * sk, lkap_lo, lkap_hi);
                const double v = eval_ll(cm, ck);
                if (v > best_ll) { best_ll = v; best_lmu = cm; best_lkap = ck; }
            }
        }
        sm *= 0.5;
        sk *= 0.5;
    }
    return {std::exp(best_lmu), std::exp(best_lkap)};
}

// Exact 3-component (Right-Truncated Beta-Binomial + pi_g * Bin(n, 0.5) + pi_sh * BB(n, 0.8, 3.0)) MAP
// over k in {0..5}, separating background locus-error overdispersion from shared/hotspot loci (H_art_shared)
// and germline heterozygotes without tail trimming. Returns (mu_map, kappa_map, pi_sh_map).
struct Rtbb3Fit {
    double mu = 1e-5;
    double kappa = 100.0;
    double pi_sh = 1e-5;
};

template <int NBins>
inline Rtbb3Fit fit_rtbb3_map(
    const std::array<std::array<uint64_t, 6>, NBins>& hist,
    const std::array<uint64_t, NBins>& dpsum,
    const std::array<uint64_t, NBins>& sites,
    double pi_g,
    double mu0,
    double kap0,
    double mu_lo,
    double mu_hi,
    double kap_lo,
    double kap_hi,
    double sig_k,
    double sig_m
) noexcept {
    constexpr int K = 6;
    uint64_t tot_sites = 0;
    for (int bi = 0; bi < NBins; ++bi) tot_sites += sites[bi];
    if (tot_sites == 0) return {mu0, kap0, 1e-5};
    const double pg = clamp_prob(pi_g, 1e-12);
    const double lpg = std::log(pg);
    const double lkap0 = std::log(kap0);
    const double lmu0 = std::log(mu0);
    const double lmu_lo = std::log(mu_lo);
    const double lmu_hi = std::log(mu_hi);
    const double lkap_lo = std::log(kap_lo);
    const double lkap_hi = std::log(kap_hi);
    const double lps_lo = std::log(1e-7);
    const double lps_hi = std::log(0.05);
    const double lps0 = std::log(1e-5);
    int active[NBins]{};
    int bin_n[NBins]{};
    int n_act = 0;
    double bin_lg[NBins][K]{};
    double bin_lsh[NBins][K]{};
    for (int bi = 0; bi < NBins; ++bi) {
        if (sites[bi] == 0) continue;
        int n = static_cast<int>(std::llround(static_cast<double>(dpsum[bi]) / static_cast<double>(sites[bi])));
        active[n_act] = bi;
        bin_n[n_act] = n;
        for (int k = 0; k < K; ++k) {
            bin_lg[n_act][k] = lpg + log_binom_pmf(k, n, 0.5);
            bin_lsh[n_act][k] = log_betabinom(k, n, 0.8, 3.0);
        }
        ++n_act;
    }
    double lbb_cache[NBins][K]{};
    auto fill_lbb = [&](double lmu, double lkap) noexcept {
        const double mu = std::exp(lmu);
        const double kap = std::exp(lkap);
        const double tiny = 1e-300;
        const double a_r = kap * mu;
        const double b_r = kap * (1.0 - mu);
        const double a = (std::isfinite(a_r) && a_r > tiny) ? a_r : tiny;
        const double b = (std::isfinite(b_r) && b_r > tiny) ? b_r : tiny;
        const double ab = a + b;
        const double lg_a = std::lgamma(a);
        const double lg_b = std::lgamma(b);
        const double lg_ab = std::lgamma(ab);
        for (int ai = 0; ai < n_act; ++ai) {
            const int n = bin_n[ai];
            const double t3 = (n > 0) ? (std::lgamma(static_cast<double>(n) + ab) - lg_ab) : 0.0;
            for (int k = 0; k < K; ++k) {
                lbb_cache[ai][k] = log_betabinom_pre(k, n, a, b, ab, lg_a, lg_b, lg_ab, t3);
            }
        }
    };
    auto eval_cached = [&](double lmu, double lkap, double lps) noexcept -> double {
        const double ps = std::exp(lps);
        const double lp0 = std::log(std::max(1e-9, 1.0 - pg - ps));
        const double z_k = (lkap - lkap0) / sig_k;
        const double z_m = (lmu - lmu0) / sig_m;
        const double z_p = (lps - lps0) / 3.0;
        double ll = -0.5 * z_k * z_k - 0.5 * z_m * z_m - 0.5 * z_p * z_p;
        for (int ai = 0; ai < n_act; ++ai) {
            const int bi = active[ai];
            double lp[K];
            for (int k = 0; k < K; ++k) {
                lp[k] = logsumexp2(logsumexp2(lp0 + lbb_cache[ai][k], bin_lg[ai][k]), lps + bin_lsh[ai][k]);
            }
            const double lz = logsumexp_arr(lp, K);
            for (int k = 0; k < K; ++k) {
                if (hist[bi][k] > 0) ll += static_cast<double>(hist[bi][k]) * (lp[k] - lz);
            }
        }
        return ll;
    };
    double best_ll = kNegInf, best_lmu = lmu0, best_lkap = lkap0, best_lps = lps0;
    for (int im = 0; im <= 18; ++im) {
        const double lmu = lmu_lo + static_cast<double>(im) * ((lmu_hi - lmu_lo) / 18.0);
        for (int ik = 0; ik <= 18; ++ik) {
            const double lkap = lkap_lo + static_cast<double>(ik) * ((lkap_hi - lkap_lo) / 18.0);
            fill_lbb(lmu, lkap);
            for (int ip = 0; ip <= 10; ++ip) {
                const double lps = lps_lo + static_cast<double>(ip) * ((lps_hi - lps_lo) / 10.0);
                const double v = eval_cached(lmu, lkap, lps);
                if (v > best_ll) { best_ll = v; best_lmu = lmu; best_lkap = lkap; best_lps = lps; }
            }
        }
    }
    double sm = 0.30, sk = 0.30, sp = 0.40;
    for (int r = 0; r < 5; ++r) {
        for (int dm = -1; dm <= 1; ++dm) {
            for (int dk = -1; dk <= 1; ++dk) {
                const double cm = std::clamp(best_lmu + dm * sm, lmu_lo, lmu_hi);
                const double ck = std::clamp(best_lkap + dk * sk, lkap_lo, lkap_hi);
                fill_lbb(cm, ck);
                for (int dp = -1; dp <= 1; ++dp) {
                    if (dm == 0 && dk == 0 && dp == 0) continue;
                    const double cp = std::clamp(best_lps + dp * sp, lps_lo, lps_hi);
                    const double v = eval_cached(cm, ck, cp);
                    if (v > best_ll) { best_ll = v; best_lmu = cm; best_lkap = ck; best_lps = cp; }
                }
            }
        }
        sm *= 0.5; sk *= 0.5; sp *= 0.5;
    }
    return {std::exp(best_lmu), std::exp(best_lkap), std::exp(best_lps)};
}

#ifdef SOLVUS_HAVE_HTSLIB

inline int safe_sam_itr_next(samFile* fp, hts_itr_t* itr, bam1_t* b) {
    int r = sam_itr_next(fp, itr, b);
    if (r < -1) throw std::runtime_error("Corrupt or truncated BAM record");
    return r;
}

struct SamFileCloser {
    void operator()(samFile* f) const noexcept { if (f) sam_close(f); }
};
struct SamHdrCloser {
    void operator()(sam_hdr_t* h) const noexcept { if (h) sam_hdr_destroy(h); }
};
struct HtsIdxCloser {
    void operator()(hts_idx_t* x) const noexcept { if (x) hts_idx_destroy(x); }
};
struct HtsItrCloser {
    void operator()(hts_itr_t* x) const noexcept { if (x) hts_itr_destroy(x); }
};
struct FaiCloser {
    void operator()(faidx_t* f) const noexcept { if (f) fai_destroy(f); }
};
struct Bam1Closer {
    void operator()(bam1_t* b) const noexcept { if (b) bam_destroy1(b); }
};

using SamFilePtr = std::unique_ptr<samFile, SamFileCloser>;
using SamHdrPtr = std::unique_ptr<sam_hdr_t, SamHdrCloser>;
using HtsIdxPtr = std::unique_ptr<hts_idx_t, HtsIdxCloser>;
using HtsItrPtr = std::unique_ptr<hts_itr_t, HtsItrCloser>;
using FaiPtr = std::unique_ptr<faidx_t, FaiCloser>;
using Bam1Ptr = std::unique_ptr<bam1_t, Bam1Closer>;

inline int seq4_to_idx(uint8_t code) noexcept {
    // htslib 4-bit encoding: =:0, A:1, C:2, G:4, T:8
    static constexpr int8_t kLut[16] = {-1, 0, 1, -1, 2, -1, -1, -1, 3, -1, -1, -1, -1, -1, -1, -1};
    return static_cast<int>(kLut[code & 15u]);
}

inline int64_t aux_read_int_unchecked(const uint8_t* s) noexcept {
    switch (static_cast<char>(*s)) {
        case 'c': { int8_t v; std::memcpy(&v, s + 1, 1); return static_cast<int64_t>(v); }
        case 'C': return static_cast<int64_t>(s[1]);
        case 's': { int16_t v; std::memcpy(&v, s + 1, 2); return static_cast<int64_t>(v); }
        case 'S': { uint16_t v; std::memcpy(&v, s + 1, 2); return static_cast<int64_t>(v); }
        case 'i': { int32_t v; std::memcpy(&v, s + 1, 4); return static_cast<int64_t>(v); }
        case 'I': { uint32_t v; std::memcpy(&v, s + 1, 4); return static_cast<int64_t>(v); }
        default: return 0;
    }
}

struct FastAuxTags {
    const uint8_t* mi = nullptr;
    const uint8_t* rx = nullptr;
    const uint8_t* as = nullptr;
    const uint8_t* xs = nullptr;
    std::size_t mi_len = 0;
    std::size_t rx_len = 0;
};

// Single-pass bounds-checked SAMv1 BAM aux scanner matching first-occurrence bam_aux_get semantics.
template <bool WantUmi, bool WantAsXs>
inline FastAuxTags scan_bam_aux_fast(const bam1_t* b) noexcept {
    FastAuxTags out;
    const uint8_t* p = bam_get_aux(b);
    const uint8_t* end = b->data + b->l_data;
    while (p && end - p >= 3) {
        const uint8_t t0 = p[0];
        const uint8_t t1 = p[1];
        const uint8_t* val = p + 2;
        const char ty = static_cast<char>(*val);
        const uint8_t* next = nullptr;
        std::size_t slen = 0;
        switch (ty) {
            case 'A': case 'c': case 'C':
                if (end - val < 2) return out;
                next = val + 2;
                break;
            case 's': case 'S':
                if (end - val < 3) return out;
                next = val + 3;
                break;
            case 'i': case 'I': case 'f':
                if (end - val < 5) return out;
                next = val + 5;
                break;
            case 'd':
                if (end - val < 9) return out;
                next = val + 9;
                break;
            case 'Z': case 'H': {
                const uint8_t* nul = static_cast<const uint8_t*>(std::memchr(val + 1, 0, static_cast<std::size_t>(end - (val + 1))));
                if (!nul) return out;
                slen = static_cast<std::size_t>(nul - (val + 1));
                next = nul + 1;
                break;
            }
            case 'B': {
                if (end - val < 6) return out;
                const char sub = static_cast<char>(val[1]);
                uint32_t cnt = 0;
                std::memcpy(&cnt, val + 2, 4);
                std::size_t elem = 0;
                if (sub == 'c' || sub == 'C') elem = 1;
                else if (sub == 's' || sub == 'S') elem = 2;
                else if (sub == 'i' || sub == 'I' || sub == 'f') elem = 4;
                else if (sub == 'd') elem = 8;
                else return out;
                if (cnt > static_cast<std::size_t>(end - (val + 6)) / elem) return out;
                next = val + 6 + static_cast<std::size_t>(cnt) * elem;
                break;
            }
            default:
                return out;
        }
        if constexpr (WantUmi) {
            if (!out.mi && t0 == 'M' && t1 == 'I') { out.mi = val; out.mi_len = slen; }
            else if (!out.rx && t0 == 'R' && t1 == 'X') { out.rx = val; out.rx_len = slen; }
        }
        if constexpr (WantAsXs) {
            if (!out.as && t0 == 'A' && t1 == 'S') out.as = val;
            else if (!out.xs && t0 == 'X' && t1 == 'S') out.xs = val;
        }
        if constexpr (WantUmi && WantAsXs) {
            if (out.mi && out.rx && out.as && out.xs) break;
        } else if constexpr (WantAsXs) {
            if (out.as && out.xs) break;
        } else if constexpr (WantUmi) {
            if (out.mi && out.rx) break;
        }
        p = next;
    }
    return out;
}

inline void decode_umi_from_aux(const FastAuxTags& tags, bool& has_mi, Hash128& prefix_h, uint8_t& mi_strand) noexcept {
    has_mi = false;
    mi_strand = 0;
    const uint8_t* aux = tags.mi;
    std::size_t len = tags.mi_len;
    if (!aux || (*aux != 'Z' && *aux != 'H')) {
        aux = tags.rx;
        len = tags.rx_len;
    }
    if (!aux || (*aux != 'Z' && *aux != 'H') || len == 0) return;
    const char* s = reinterpret_cast<const char*>(aux + 1);
    if (len >= 2 && s[len - 2] == '/' && (s[len - 1] == 'A' || s[len - 1] == 'B')) {
        mi_strand = (s[len - 1] == 'A') ? 1 : 2;
        len -= 2;
    }
    if (len == 0) return;
    has_mi = true;
    prefix_h = hash_bytes_128(s, len);
}

inline int effective_mapq_from_aux(const bam1_t* b, const uint8_t* as_tag, const uint8_t* xs_tag) noexcept {
    int mq = static_cast<int>(b->core.qual);
    if (as_tag && xs_tag) {
        int64_t gap = aux_read_int_unchecked(as_tag) - aux_read_int_unchecked(xs_tag);
        int64_t sub_mq64 = std::max<int64_t>(0, gap) * static_cast<int64_t>(kSuboptMapqSlope);
        int sub_mq = static_cast<int>(std::min<int64_t>(sub_mq64, kMaxSamMapq));
        if (sub_mq < mq) mq = sub_mq;
    }
    uint16_t fl = b->core.flag;
    if ((fl & BAM_FPAIRED) && !(fl & BAM_FPROPER_PAIR)) {
        bool mate_unmapped = (fl & BAM_FMUNMAP) != 0;
        bool diff_chr = (b->core.mtid != b->core.tid);
        bool same_strand = (((fl & BAM_FREVERSE) != 0) == ((fl & BAM_FMREVERSE) != 0));
        bool huge_ins = (std::abs(static_cast<int64_t>(b->core.isize)) > 2000);
        if (mate_unmapped || diff_chr || same_strand || huge_ins) {
            mq = std::min(mq, kDiscordantMapqCap);
        }
    }
    return std::clamp(mq, 0, kMaxSamMapq);
}

inline bool bam_has_qual(const uint8_t* qual, int32_t qlen) noexcept {
    return qlen > 0 && qual != nullptr && qual[0] != 0xff;
}

inline uint8_t bam_bq_at(const uint8_t* qual, int32_t idx, int32_t qlen, bool has_qual) noexcept {
    if (!has_qual || idx < 0 || idx >= qlen) return 0;
    uint8_t q = qual[idx];
    return (q == 0xff) ? 0 : q;
}

inline void parse_umi_tag(const bam1_t* b, bool& has_mi, Hash128& prefix_h, uint8_t& mi_strand) noexcept {
    auto tags = scan_bam_aux_fast<true, false>(b);
    decode_umi_from_aux(tags, has_mi, prefix_h, mi_strand);
}

inline bool is_f1r2_read(uint16_t flag) noexcept {
    bool is_rev = (flag & BAM_FREVERSE) != 0;
    if (!(flag & BAM_FPAIRED)) return !is_rev;
    bool is_r1 = (flag & BAM_FREAD1) != 0;
    bool is_r2 = (flag & BAM_FREAD2) != 0;
    return (is_r1 && !is_rev) || (is_r2 && is_rev);
}

inline uint8_t bin_end(int d) noexcept {
    if (d <= 3) return 0;
    if (d <= 11) return 1;
    return 2;
}

inline int effective_mapq(const bam1_t* b) noexcept {
    if (b->core.qual == 0) return 0;
    auto tags = scan_bam_aux_fast<false, true>(b);
    return effective_mapq_from_aux(b, tags.as, tags.xs);
}

inline int normal_raw_mapq(const bam1_t* b) noexcept {
    // METHOD.md section 1: matched-normal reads use raw MAPQ without AS==XS paralog downweighting.
    return std::clamp(static_cast<int>(b->core.qual), 0, kMaxSamMapq);
}

// MAPQ with AS-XS suboptimal gap adjustment, omitting the discordant-mate cap (used only for verified
// split-read SA alignments and discordant-pair evidence supporting structural deletions > kMaxIndelLen).
inline int effective_mapq_split(const bam1_t* b) noexcept {
    int mq = static_cast<int>(b->core.qual);
    if (mq == 0) return 0;
    auto tags = scan_bam_aux_fast<false, true>(b);
    if (tags.as && tags.xs) {
        int64_t gap = aux_read_int_unchecked(tags.as) - aux_read_int_unchecked(tags.xs);
        int64_t sub_mq64 = std::max<int64_t>(0, gap) * static_cast<int64_t>(kSuboptMapqSlope);
        int sub_mq = static_cast<int>(std::min<int64_t>(sub_mq64, kMaxSamMapq));
        if (sub_mq < mq) mq = sub_mq;
    }
    return std::clamp(mq, 0, kMaxSamMapq);
}

inline bool parse_sa_cigar_bounds(const char* p, int len, int& ref_len, int& q_start, int& q_end, int& aln_len) noexcept {
    ref_len = 0; aln_len = 0;
    int lead = 0, trail = 0, q_tot = 0;
    bool seen_aln = false;
    int i = 0;
    while (i < len) {
        int num = 0;
        if (p[i] < '0' || p[i] > '9') return false;
        while (i < len && p[i] >= '0' && p[i] <= '9') {
            if (num > 1000000) return false;
            num = num * 10 + (p[i] - '0');
            ++i;
        }
        if (i >= len || num <= 0) return false;
        char op = p[i++];
        if (op == 'S' || op == 'H') {
            q_tot += num;
            if (!seen_aln) lead += num;
            else trail += num;
        } else if (op == 'M' || op == '=' || op == 'X') {
            seen_aln = true; trail = 0;
            ref_len += num; q_tot += num; aln_len += num;
        } else if (op == 'I') {
            seen_aln = true; trail = 0;
            q_tot += num;
        } else if (op == 'D' || op == 'N') {
            seen_aln = true; trail = 0;
            ref_len += num;
        } else if (op != 'P') {
            return false;
        }
    }
    q_start = lead;
    q_end = q_tot - trail;
    return seen_aln && ref_len > 0 && q_end > q_start;
}

struct SvSaHit {
    int64_t anc = 0;
    int dlen = 0;
    int sa_mq = 0;
    int sa_nm = 0;
    int sa_aln = 0;
    int q_split = 0;
    int p_aln = 0;
};

// Extract pure same-chrom, same-strand structural deletion hits (kMaxIndelLen < dlen <= kMaxSvDelLen)
// from a soft-clipped primary read's SA:Z supplementary-alignment tag.
inline void extract_sa_del_hits(
    const bam1_t* b,
    const char* target_chrom,
    size_t target_chrom_len,
    std::vector<SvSaHit>& out
) {
    out.clear();
    const uint8_t* sa_tag = bam_aux_get(b, "SA");
    if (!sa_tag) return;
    const char* sa = bam_aux2Z(sa_tag);
    if (!sa || !*sa) return;
    const uint32_t* cig = bam_get_cigar(b);
    uint32_t nc = b->core.n_cigar;
    if (nc == 0) return;
    int p_rlen = 0, p_aln = 0, p_lead = 0, p_trail = 0, p_qtot = 0, p_lead_s = 0, p_trail_s = 0;
    bool seen_aln = false;
    for (uint32_t ci = 0; ci < nc; ++ci) {
        int op = bam_cigar_op(cig[ci]);
        int ln = bam_cigar_oplen(cig[ci]);
        if (op == BAM_CSOFT_CLIP || op == BAM_CHARD_CLIP) {
            p_qtot += ln;
            if (!seen_aln) { p_lead += ln; if (op == BAM_CSOFT_CLIP) p_lead_s = ln; }
            else { p_trail += ln; if (op == BAM_CSOFT_CLIP) p_trail_s = ln; }
        } else if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
            seen_aln = true; p_trail = 0; p_trail_s = 0;
            p_rlen += ln; p_qtot += ln; p_aln += ln;
        } else if (op == BAM_CINS) {
            seen_aln = true; p_trail = 0; p_trail_s = 0;
            p_qtot += ln;
        } else if (op == BAM_CDEL || op == BAM_CREF_SKIP) {
            seen_aln = true; p_trail = 0; p_trail_s = 0;
            p_rlen += ln;
        }
    }
    if (!seen_aln || (p_lead_s < kMinClipLen && p_trail_s < kMinClipLen)) return;
    const int p_qs = p_lead;
    const int p_qe = p_qtot - p_trail;
    const int64_t p_rs = b->core.pos;
    const int64_t p_re = p_rs + p_rlen;
    const char p_strand = (b->core.flag & BAM_FREVERSE) ? '-' : '+';

    const char* cur = sa;
    while (*cur) {
        const char* semi = std::strchr(cur, ';');
        const char* end = semi ? semi : (cur + std::strlen(cur));
        const char* c1 = static_cast<const char*>(std::memchr(cur, ',', static_cast<size_t>(end - cur)));
        if (c1 && static_cast<size_t>(c1 - cur) == target_chrom_len
            && std::memcmp(cur, target_chrom, target_chrom_len) == 0) {
            const char* c2 = static_cast<const char*>(std::memchr(c1 + 1, ',', static_cast<size_t>(end - (c1 + 1))));
            const char* c3 = c2 ? static_cast<const char*>(std::memchr(c2 + 1, ',', static_cast<size_t>(end - (c2 + 1)))) : nullptr;
            const char* c4 = c3 ? static_cast<const char*>(std::memchr(c3 + 1, ',', static_cast<size_t>(end - (c3 + 1)))) : nullptr;
            const char* c5 = c4 ? static_cast<const char*>(std::memchr(c4 + 1, ',', static_cast<size_t>(end - (c4 + 1)))) : nullptr;
            if (c2 && c3 && c4 && c5 && (c3 - (c2 + 1)) == 1 && *(c2 + 1) == p_strand) {
                char* ep = nullptr;
                int64_t s_pos1 = std::strtoll(c1 + 1, &ep, 10);
                if (ep == c2 && s_pos1 >= 1) {
                    int s_rlen = 0, s_qs = 0, s_qe = 0, s_aln = 0;
                    if (parse_sa_cigar_bounds(c3 + 1, static_cast<int>(c4 - (c3 + 1)), s_rlen, s_qs, s_qe, s_aln)) {
                        int s_mq = std::clamp(static_cast<int>(std::strtol(c4 + 1, nullptr, 10)), 0, 254);
                        int s_nm = std::max(0, static_cast<int>(std::strtol(c5 + 1, nullptr, 10)));
                        int64_t s_rs = s_pos1 - 1;
                        int64_t s_re = s_rs + s_rlen;
                        int64_t l_re = 0, r_rs = 0;
                        int l_qs = 0, l_qe = 0, r_qs = 0, r_qe = 0, q_sp = 0;
                        bool ok_ord = false;
                        if (p_qs < s_qs && p_qe < s_qe && p_trail_s >= kMinClipLen) {
                            l_re = p_re; l_qs = p_qs; l_qe = p_qe;
                            r_rs = s_rs; r_qs = s_qs; r_qe = s_qe;
                            q_sp = std::max(0, b->core.l_qseq - p_trail_s - 1);
                            ok_ord = true;
                        } else if (s_qs < p_qs && s_qe < p_qe && p_lead_s >= kMinClipLen) {
                            l_re = s_re; l_qs = s_qs; l_qe = s_qe;
                            r_rs = p_rs; r_qs = p_qs; r_qe = p_qe;
                            q_sp = p_lead_s;
                            ok_ord = true;
                        }
                        if (ok_ord && l_qe <= r_qe - kMinSvQueryUnique && r_qs >= l_qs + kMinSvQueryUnique) {
                            int q_ov = l_qe - r_qs;
                            if (q_ov >= 0) {
                                int64_t dlen = r_rs - l_re + q_ov;
                                if (dlen > kMaxIndelLen && dlen <= kMaxSvDelLen && l_re >= 1) {
                                    out.push_back({l_re - 1, static_cast<int>(dlen), s_mq, s_nm, s_aln, q_sp, p_aln});
                                }
                            }
                        }
                    }
                }
            }
        }
        if (!semi) break;
        cur = semi + 1;
    }
}

inline uint8_t bin_clip(int d, bool has_any_clip) noexcept {
    if (d <= 8) return 0;
    if (has_any_clip) return 1;
    return 2;
}
inline uint8_t bin_bq(int q) noexcept {
    if (q < 15) return 0;
    if (q < 25) return 1;
    return 2;
}
inline uint8_t bin_mq(int m) noexcept {
    if (m < kMinMidMapq) return 0;
    if (m < 35) return 1;
    return 2;
}
inline uint8_t bin_nm(int excess_nm, int aligned_len) noexcept {
    if (excess_nm >= 6 || (aligned_len >= 50 && excess_nm * 18 >= aligned_len)) return 0;
    if (excess_nm >= 4) return 1;
    return 2;
}

inline void attach_cram_reference(samFile* fp, const std::string& ref_fasta) {
    if (fp && !ref_fasta.empty() && hts_set_fai_filename(fp, ref_fasta.c_str()) != 0) {
        throw std::runtime_error("Failed to attach reference FASTA for CRAM decoding: " + ref_fasta);
    }
}

inline std::vector<std::pair<std::string, int64_t>> validate_and_list_contigs(
    const std::string& tumor_bam,
    const std::string& normal_bam,
    const std::string& ref_fasta
) {
    // Validate FASTA + index
    FaiPtr fai(fai_load_format(ref_fasta.c_str(), FAI_FASTA));
    if (!fai) {
        throw std::runtime_error("Failed to open reference FASTA or index: " + ref_fasta);
    }
    SamFilePtr tf(sam_open(tumor_bam.c_str(), "r"));
    if (!tf) throw std::runtime_error("Failed to open tumor BAM: " + tumor_bam);
    attach_cram_reference(tf.get(), ref_fasta);
    SamHdrPtr th(sam_hdr_read(tf.get()));
    if (!th || th->n_targets <= 0) throw std::runtime_error("Corrupt or empty tumor BAM header: " + tumor_bam);
    HtsIdxPtr ti(sam_index_load(tf.get(), tumor_bam.c_str()));
    if (!ti) throw std::runtime_error("Missing BAM index for tumor BAM: " + tumor_bam);

    if (!normal_bam.empty()) {
        SamFilePtr nf(sam_open(normal_bam.c_str(), "r"));
        if (!nf) throw std::runtime_error("Failed to open normal BAM: " + normal_bam);
        attach_cram_reference(nf.get(), ref_fasta);
        SamHdrPtr nh(sam_hdr_read(nf.get()));
        if (!nh || nh->n_targets <= 0) throw std::runtime_error("Corrupt or empty normal BAM header: " + normal_bam);
        HtsIdxPtr ni(sam_index_load(nf.get(), normal_bam.c_str()));
        if (!ni) throw std::runtime_error("Missing BAM index for normal BAM: " + normal_bam);
    }

    std::vector<std::pair<std::string, int64_t>> out;
    out.reserve(th->n_targets);
    for (int i = 0; i < th->n_targets; ++i) {
        const char* nm = sam_hdr_tid2name(th.get(), i);
        int64_t ln = static_cast<int64_t>(sam_hdr_tid2len(th.get(), i));
        if (nm && ln > 0) out.emplace_back(nm, ln);
    }
    return out;
}

inline std::string fetch_ref_upper(faidx_t* fai, const std::string& chrom, int64_t s0, int64_t e0) {
    if (e0 <= s0) return {};
    hts_pos_t len = 0;
    char* raw = faidx_fetch_seq64(fai, chrom.c_str(), static_cast<hts_pos_t>(s0), static_cast<hts_pos_t>(e0 - 1), &len);
    if (!raw || len <= 0) {
        if (raw) std::free(raw);
        return std::string(static_cast<size_t>(e0 - s0), 'N');
    }
    std::string out(static_cast<size_t>(e0 - s0), 'N');
    int64_t cp = std::min<int64_t>(len, e0 - s0);
    for (int64_t i = 0; i < cp; ++i) {
        char c = raw[i];
        if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 'a' + 'A');
        out[static_cast<size_t>(i)] = c;
    }
    std::free(raw);
    return out;
}

inline uint8_t base_to_seq4(char c) noexcept {
    static constexpr std::array<uint8_t, 256> kLut = []() {
        std::array<uint8_t, 256> t{};
        t.fill(0);
        t[static_cast<std::size_t>('A')] = 1; t[static_cast<std::size_t>('a')] = 1;
        t[static_cast<std::size_t>('C')] = 2; t[static_cast<std::size_t>('c')] = 2;
        t[static_cast<std::size_t>('G')] = 4; t[static_cast<std::size_t>('g')] = 4;
        t[static_cast<std::size_t>('T')] = 8; t[static_cast<std::size_t>('t')] = 8;
        return t;
    }();
    return kLut[static_cast<unsigned char>(c)];
}

inline uint64_t load_u64_unaligned(const uint8_t* p) noexcept {
    uint64_t v = 0;
    std::memcpy(&v, p, sizeof(v));
    return v;
}

// True iff all 16 packed 4-bit bases in seq match ref (both strictly in {A=1, C=2, G=4, T=8}, no N/'='/IUPAC).
// Caller guarantees qidx is even, qidx + 16 <= qlen, and r_off + 16 <= rlen.
inline bool match16_exact_acgt(
    const uint8_t* seq, int32_t qidx,
    const uint8_t* ref_p0, const uint8_t* ref_p1, int64_t r_off
) noexcept {
    const uint64_t sw = load_u64_unaligned(seq + (qidx >> 1));
    const uint64_t rw = load_u64_unaligned(((r_off & 1) == 0 ? ref_p0 : ref_p1) + (r_off >> 1));
    if (sw != rw) return false;
    // Every valid ref nibble is in {1, 2, 4, 8}; invalid ('N') is 0. Detect any zero nibble.
    return (((rw - 0x1111111111111111ULL) & ~rw & 0x8888888888888888ULL) == 0ULL);
}

// True iff all 8 bytes lie in [lo, 127] (excludes low-Q and 0xff missing quality).
template <uint8_t Lo>
inline bool qual8_ge(uint64_t qw) noexcept {
    constexpr uint64_t kLo = static_cast<uint64_t>(Lo) * 0x0101010101010101ULL;
    return (((qw - kLo) | qw) & 0x8080808080808080ULL) == 0ULL;
}

// True iff all 8 bytes lie in [Lo, Hi] where Lo <= Hi <= 127.
template <uint8_t Lo, uint8_t Hi>
inline bool qual8_in(uint64_t qw) noexcept {
    constexpr uint64_t kLo = static_cast<uint64_t>(Lo) * 0x0101010101010101ULL;
    constexpr uint64_t kHi = static_cast<uint64_t>(127u - Hi) * 0x0101010101010101ULL;
    return (((qw - kLo) | (qw + kHi)) & 0x8080808080808080ULL) == 0ULL;
}

inline bool match8_exact_acgt(
    const uint8_t* seq, int32_t qidx,
    const uint8_t* ref_p0, const uint8_t* ref_p1, int64_t r_off
) noexcept {
    uint32_t sw = 0, rw = 0;
    std::memcpy(&sw, seq + (qidx >> 1), 4);
    std::memcpy(&rw, ((r_off & 1) == 0 ? ref_p0 : ref_p1) + (r_off >> 1), 4);
    if (sw != rw) return false;
    return (((rw - 0x11111111u) & ~rw & 0x88888888u) == 0u);
}

inline bool match4_exact_acgt(
    const uint8_t* seq, int32_t qidx,
    const uint8_t* ref_p0, const uint8_t* ref_p1, int64_t r_off
) noexcept {
    uint16_t sw = 0, rw = 0;
    std::memcpy(&sw, seq + (qidx >> 1), 2);
    std::memcpy(&rw, ((r_off & 1) == 0 ? ref_p0 : ref_p1) + (r_off >> 1), 2);
    if (sw != rw) return false;
    return (((static_cast<uint32_t>(rw) - 0x1111u) & ~static_cast<uint32_t>(rw) & 0x8888u) == 0u);
}

template <uint8_t Lo>
inline bool qual4_ge(const uint8_t* qual) noexcept {
    uint32_t qw = 0;
    std::memcpy(&qw, qual, 4);
    constexpr uint32_t kLo = static_cast<uint32_t>(Lo) * 0x01010101u;
    return (((qw - kLo) | qw) & 0x80808080u) == 0u;
}

inline void build_ref_packed(
    const std::string& ref,
    std::vector<uint8_t>& p0,
    std::vector<uint8_t>& p1
) {
    const std::size_t n = ref.size();
    const std::size_t pn = (n + 2) / 2 + 8;
    p0.assign(pn, 0);
    p1.assign(pn, 0);
    const char* rp = ref.data();
    uint8_t* o0 = p0.data();
    uint8_t* o1 = p1.data();
    for (std::size_t i = 0; i < n; i += 2) {
        const uint8_t b0 = base_to_seq4(rp[i]);
        const uint8_t b1 = (i + 1 < n) ? base_to_seq4(rp[i + 1]) : 0u;
        const uint8_t b2 = (i + 2 < n) ? base_to_seq4(rp[i + 2]) : 0u;
        o0[i >> 1] = static_cast<uint8_t>((b0 << 4) | b1);
        o1[i >> 1] = static_cast<uint8_t>((b1 << 4) | b2);
    }
}

inline void fetch_ref_and_idx(
    faidx_t* fai,
    const std::string& chrom,
    int64_t s0,
    int64_t e0,
    std::string& out,
    std::vector<int8_t>& out_idx
) {
    if (e0 <= s0) { out.clear(); out_idx.clear(); return; }
    const std::size_t n = static_cast<std::size_t>(e0 - s0);
    out.resize(n);
    out_idx.resize(n);
    hts_pos_t len = 0;
    char* raw = faidx_fetch_seq64(fai, chrom.c_str(), static_cast<hts_pos_t>(s0), static_cast<hts_pos_t>(e0 - 1), &len);
    char* op = out.data();
    int8_t* ip = out_idx.data();
    if (!raw || len <= 0) {
        if (raw) std::free(raw);
        std::memset(op, 'N', n);
        std::memset(ip, -1, n);
        return;
    }
    const std::size_t cp = static_cast<std::size_t>(std::min<int64_t>(len, e0 - s0));
    for (std::size_t i = 0; i < cp; ++i) {
        char c = raw[i];
        if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 'a' + 'A');
        op[i] = c;
        ip[i] = static_cast<int8_t>(base_to_idx(c));
    }
    if (cp < n) {
        std::memset(op + cp, 'N', n - cp);
        std::memset(ip + cp, -1, n - cp);
    }
    std::free(raw);
}

inline int homopolymer_len(const std::string& ref, int64_t idx) noexcept {
    int64_t n = static_cast<int64_t>(ref.size());
    if (idx < 0 || idx >= n) return 1;
    auto run_at = [&](int64_t p) -> int {
        if (p < 0 || p >= n) return 1;
        char c = ref[static_cast<size_t>(p)];
        if (base_to_idx(c) < 0) return 1;
        int r = 1;
        for (int64_t j = p + 1; j < n && ref[static_cast<size_t>(j)] == c && r < 30; ++j) ++r;
        for (int64_t j = p - 1; j >= 0 && ref[static_cast<size_t>(j)] == c && r < 30; --j) ++r;
        return r;
    };
    return std::max({run_at(idx - 1), run_at(idx), run_at(idx + 1)});
}

// Unified tandem-repeat bin covering motif periods 1..6 (0=unique, 1=mild, 2=moderate, 3=long STR/homopolymer).
inline int tandem_repeat_bin(const std::string& ref, int64_t idx, int right_pad = 1) noexcept {
    int64_t n = static_cast<int64_t>(ref.size());
    int hp = homopolymer_len(ref, idx);
    if (hp < 12 && right_pad > 1) {
        for (int d = 2; d <= right_pad; ++d) {
            if (idx + d < n) hp = std::max(hp, homopolymer_len(ref, idx + d));
        }
    }
    if (hp >= 12) return 3;
    int max_span = 0;
    int64_t lo = std::max<int64_t>(0, idx - 1);
    int64_t hi = std::min<int64_t>(n - 1, idx + right_pad);
    for (int k = 2; k <= 6; ++k) {
        int64_t best_k = 0;
        for (int64_t seed = lo; seed <= hi; ++seed) {
            // Check both forward (left-edge/interior) and backward (right-edge) periodicity
            for (int dir = 0; dir < 2; ++dir) {
                int64_t a = (dir == 0) ? seed : (seed - k);
                int64_t b = a + k;
                if (a < 0 || b >= n || ref[static_cast<size_t>(a)] != ref[static_cast<size_t>(b)]) continue;
                int64_t l = a;
                while (l > 0 && a - l < 44 && ref[static_cast<size_t>(l - 1)] == ref[static_cast<size_t>(l - 1 + k)]) --l;
                int64_t r = b;
                while (r + 1 < n && r - b < 44 && ref[static_cast<size_t>(r + 1)] == ref[static_cast<size_t>(r + 1 - k)]) ++r;
                int64_t span = r - l + 1;
                if (span >= 3 * k && span > best_k) best_k = span;
            }
        }
        if (best_k > max_span) max_span = static_cast<int>(best_k);
    }
    if (hp >= 12 || max_span >= 18) return 3;
    if (hp >= 7 || max_span >= 12) return 2;
    if (hp >= 5 || max_span >= 8) return 1;
    return 0;
}

// Exact O(n) precomputation of tandem_repeat_bin(ref, start_idx + off, 1) and (..., 4) for off in [0, L).
inline void compute_repeat_bins_linear(
    const std::string& ref,
    const int8_t* ref_idx,
    int64_t start_idx,
    int64_t L,
    std::vector<uint8_t>& rb1,
    std::vector<uint8_t>& rb4,
    std::vector<uint8_t>& hp_bin,
    std::vector<uint8_t>& seed_bin
) {
    const int64_t n = static_cast<int64_t>(ref.size());
    rb1.resize(static_cast<std::size_t>(L));
    rb4.resize(static_cast<std::size_t>(L));
    if (L <= 0 || n <= 0) {
        std::fill(rb1.begin(), rb1.end(), uint8_t(0));
        std::fill(rb4.begin(), rb4.end(), uint8_t(0));
        return;
    }
    hp_bin.assign(static_cast<std::size_t>(n), 0);
    seed_bin.assign(static_cast<std::size_t>(n), 0);
    const char* rp = ref.data();
    // Homopolymer run lengths (matches homopolymer_len: base_to_idx >= 0, thresholds 5/7/12)
    int64_t i = 0;
    while (i < n) {
        if (ref_idx[i] < 0) { ++i; continue; }
        const char c = rp[i];
        int64_t j = i + 1;
        while (j < n && rp[j] == c) ++j;
        const int64_t r = j - i;
        if (r >= 5) {
            const uint8_t bv = (r >= 12) ? 3u : ((r >= 7) ? 2u : 1u);
            std::memset(hp_bin.data() + i, bv, static_cast<std::size_t>(r));
        }
        i = j;
    }
    // Periodic runs for k in 2..6. Since max(3*k, 18) = 18 <= 45, clamping left/right extensions
    // at 44 gives the exact same bin as span = run_len + k (matching raw char equality including 'N').
    uint8_t* sb = seed_bin.data();
    for (int k = 2; k <= 6; ++k) {
        const int64_t lim = n - k;
        const int64_t min_span = std::max(3 * k, 8);
        const int64_t min_run = min_span - k;
        int64_t a = 0;
        while (a < lim) {
            if (rp[a] != rp[a + k]) { ++a; continue; }
            int64_t j = a + 1;
            while (j < lim && rp[j] == rp[j + k]) ++j;
            const int64_t r = j - a;
            if (r >= min_run) {
                const int64_t span = r + k;
                const uint8_t bv = (span >= 18) ? 3u : ((span >= 12) ? 2u : 1u);
                for (int64_t p = a; p < j; ++p) {
                    if (bv > sb[p]) sb[p] = bv;
                }
                for (int64_t p = a + k; p < j + k; ++p) {
                    if (bv > sb[p]) sb[p] = bv;
                }
            }
            a = j;
        }
    }
    const uint8_t* hb = hp_bin.data();
    uint8_t* o1 = rb1.data();
    uint8_t* o4 = rb4.data();
    const bool interior_ok = (start_idx >= 1 && start_idx + L + 4 < n);
    if (interior_ok) {
        for (int64_t off = 0; off < L; ++off) {
            const int64_t p = start_idx + off;
            uint8_t h1 = std::max({hb[p - 1], hb[p], hb[p + 1]});
            uint8_t s1 = std::max({sb[p - 1], sb[p], sb[p + 1]});
            uint8_t b1 = std::max(h1, s1);
            o1[off] = b1;
            if (b1 == 3u) {
                o4[off] = 3u;
            } else {
                uint8_t h4 = std::max({hb[p + 2], hb[p + 3], hb[p + 4], hb[p + 5]});
                uint8_t s4 = std::max({sb[p + 2], sb[p + 3], sb[p + 4]});
                o4[off] = std::max(b1, std::max(h4, s4));
            }
        }
    } else {
        for (int64_t off = 0; off < L; ++off) {
            const int64_t idx = start_idx + off;
            auto get_h = [&](int64_t q) -> uint8_t { return (q >= 0 && q < n) ? hb[q] : 0u; };
            uint8_t h1 = std::max({get_h(idx - 1), get_h(idx), get_h(idx + 1)});
            uint8_t s1 = 0u;
            int64_t lo = std::max<int64_t>(0, idx - 1);
            int64_t hi1 = std::min<int64_t>(n - 1, idx + 1);
            for (int64_t q = lo; q <= hi1; ++q) if (sb[q] > s1) s1 = sb[q];
            uint8_t b1 = std::max(h1, s1);
            o1[off] = b1;
            uint8_t h4 = h1;
            for (int d = 2; d <= 4; ++d) {
                if (idx + d < n) h4 = std::max({h4, get_h(idx + d - 1), get_h(idx + d), get_h(idx + d + 1)});
            }
            uint8_t s4 = s1;
            int64_t hi4 = std::min<int64_t>(n - 1, idx + 4);
            for (int64_t q = hi1 + 1; q <= hi4; ++q) if (sb[q] > s4) s4 = sb[q];
            o4[off] = std::max(h4, s4);
        }
    }
}

// Canonical left-alignment & parsimonious trimming (Tan-Abecasis-Kang 2015).
inline void normalize_indel(
    const std::string& ref_slice,
    int64_t slice_start0,
    int64_t& pos0,
    std::string& ref_a,
    std::string& alt_a
) {
    while (!ref_a.empty() && !alt_a.empty() && ref_a.back() == alt_a.back()) {
        ref_a.pop_back();
        alt_a.pop_back();
        if (ref_a.empty() || alt_a.empty()) {
            if (pos0 <= slice_start0) {
                char pad = (pos0 >= slice_start0 && pos0 < slice_start0 + static_cast<int64_t>(ref_slice.size()))
                    ? ref_slice[static_cast<size_t>(pos0 - slice_start0)] : 'N';
                ref_a.insert(ref_a.begin(), pad);
                alt_a.insert(alt_a.begin(), pad);
                break;
            }
            --pos0;
            char left = ref_slice[static_cast<size_t>(pos0 - slice_start0)];
            ref_a.insert(ref_a.begin(), left);
            alt_a.insert(alt_a.begin(), left);
        }
    }
    while (ref_a.size() > 1 && alt_a.size() > 1 && ref_a.front() == alt_a.front()) {
        ref_a.erase(ref_a.begin());
        alt_a.erase(alt_a.begin());
        ++pos0;
    }
}

struct CalStats {
    uint64_t n_reads = 0;
    uint64_t n_reads_seq = 0;
    uint64_t n_reads_no_qual = 0;
    uint64_t n_reads_mi = 0;
    uint64_t n_dup_pairs = 0;
    uint64_t n_ss_mols = 0;
    uint64_t t_cov_dpsum = 0;
    uint64_t t_call_sites = 0;

    std::array<uint64_t, 4> ref_f1r2{};
    std::array<uint64_t, 4> ref_f2r1{};
    std::array<uint64_t, 12> err_f1r2{};
    std::array<uint64_t, 12> err_f2r1{};
    // Empirical read-end (0:0..3, 1:4..11, 2:>=12) and interior q_eff-tier (0:20..29, 1:30..34, 2:35..39, 3:>=40) stats
    std::array<uint64_t, 3> ed_tot{};
    std::array<uint64_t, 3> ed_err{};
    std::array<uint64_t, 4> bq_tot{};
    std::array<uint64_t, 4> bq_err{};

    std::array<uint64_t, 4> n_ref_tot{};
    std::array<uint64_t, 12> n_err_tot{};
    // Log-spaced depth histogram bins over [25, 1000] for right-truncated Beta-Binomial fitting.
    static constexpr int kRtbbBins = 24;
    std::array<std::array<uint64_t, 4>, kRtbbBins> n_rtbb_hist{};
    std::array<uint64_t, kRtbbBins> n_rtbb_dpsum{};
    std::array<uint64_t, kRtbbBins> n_rtbb_sites{};
    // Normal-only RT-BB histograms for repeat-bin SNVs (bins 1..3) and indels (bins 0..3).
    std::array<std::array<std::array<uint64_t, 4>, kRtbbBins>, 3> n_rtbb_rsnv_hist{};
    std::array<std::array<uint64_t, kRtbbBins>, 3> n_rtbb_rsnv_dpsum{};
    std::array<std::array<uint64_t, kRtbbBins>, 3> n_rtbb_rsnv_sites{};
    static constexpr int kRtbbIndK = 6;
    std::array<std::array<std::array<uint64_t, kRtbbIndK>, kRtbbBins>, 4> n_rtbb_ins_hist{};
    std::array<std::array<std::array<uint64_t, kRtbbIndK>, kRtbbBins>, 4> n_rtbb_del_hist{};
    std::array<std::array<uint64_t, kRtbbBins>, 4> n_rtbb_ind_dpsum{};
    std::array<std::array<uint64_t, kRtbbBins>, 4> n_rtbb_ind_sites{};
    // 4-bp binned proper-pair fragment-length histogram covering [0, 2000) bp (normal preferred, else tumor).
    static constexpr int kIsizeBins = 500; // Covers [0, 2000) bp at 4-bp resolution (matches kMaxSvDelLen).
    static constexpr int kIsizeBinWidth = 4;
    std::array<uint32_t, kIsizeBins> t_isize_hist{};
    std::array<uint32_t, kIsizeBins> n_isize_hist{};

    std::array<uint64_t, 4> rep_snv_tot{};
    std::array<uint64_t, 4> rep_snv_err{};
    std::array<uint64_t, 4> hp_tot{};
    std::array<uint64_t, 4> hp_ins{};
    std::array<uint64_t, 4> hp_del{};
    std::array<uint64_t, 4> hp_ins_long{};
    std::array<uint64_t, 4> hp_del_long{};
    std::array<uint64_t, 4> n_hp_tot{};
    std::array<uint64_t, 4> n_hp_ins{};
    std::array<uint64_t, 4> n_hp_del{};

    // Read-level 7-channel mismatch feature histogram (6 binary bits: f1r2, end_near, clip_near, mq_low, bq_low, nm_high)
    std::array<uint64_t, 64> mm_feat_hist{};
    std::array<uint64_t, 64> ref_feat_hist{};

    uint64_t dup_site_pairs = 0;
    uint64_t dup_site_alt_bg = 0;
    uint64_t dup_site_disc = 0;

    uint64_t bg_ref_f1r2 = 0;
    uint64_t bg_ref_fwd = 0;
    uint64_t bg_ref_tot = 0;

    void add(const CalStats& o) {
        n_reads += o.n_reads;
        n_reads_seq += o.n_reads_seq;
        n_reads_no_qual += o.n_reads_no_qual;
        n_reads_mi += o.n_reads_mi;
        n_dup_pairs += o.n_dup_pairs;
        n_ss_mols += o.n_ss_mols;
        t_cov_dpsum += o.t_cov_dpsum;
        t_call_sites += o.t_call_sites;
        for (int i = 0; i < 4; ++i) {
            ref_f1r2[i] += o.ref_f1r2[i];
            ref_f2r1[i] += o.ref_f2r1[i];
            n_ref_tot[i] += o.n_ref_tot[i];
            bq_tot[i] += o.bq_tot[i];
            bq_err[i] += o.bq_err[i];
        }
        for (int i = 0; i < 3; ++i) {
            ed_tot[i] += o.ed_tot[i];
            ed_err[i] += o.ed_err[i];
        }
        for (int bi = 0; bi < kRtbbBins; ++bi) {
            n_rtbb_dpsum[bi] += o.n_rtbb_dpsum[bi];
            n_rtbb_sites[bi] += o.n_rtbb_sites[bi];
            for (int k = 0; k < 4; ++k) n_rtbb_hist[bi][k] += o.n_rtbb_hist[bi][k];
            for (int rb = 0; rb < 3; ++rb) {
                n_rtbb_rsnv_dpsum[rb][bi] += o.n_rtbb_rsnv_dpsum[rb][bi];
                n_rtbb_rsnv_sites[rb][bi] += o.n_rtbb_rsnv_sites[rb][bi];
                for (int k = 0; k < 4; ++k) n_rtbb_rsnv_hist[rb][bi][k] += o.n_rtbb_rsnv_hist[rb][bi][k];
            }
            for (int rb = 0; rb < 4; ++rb) {
                n_rtbb_ind_dpsum[rb][bi] += o.n_rtbb_ind_dpsum[rb][bi];
                n_rtbb_ind_sites[rb][bi] += o.n_rtbb_ind_sites[rb][bi];
                for (int k = 0; k < kRtbbIndK; ++k) {
                    n_rtbb_ins_hist[rb][bi][k] += o.n_rtbb_ins_hist[rb][bi][k];
                    n_rtbb_del_hist[rb][bi][k] += o.n_rtbb_del_hist[rb][bi][k];
                }
            }
        }
        for (int i = 0; i < kIsizeBins; ++i) {
            t_isize_hist[i] += o.t_isize_hist[i];
            n_isize_hist[i] += o.n_isize_hist[i];
        }
        for (int i = 0; i < 12; ++i) {
            err_f1r2[i] += o.err_f1r2[i];
            err_f2r1[i] += o.err_f2r1[i];
            n_err_tot[i] += o.n_err_tot[i];
        }
        for (int i = 0; i < 4; ++i) {
            rep_snv_tot[i] += o.rep_snv_tot[i];
            rep_snv_err[i] += o.rep_snv_err[i];
            hp_tot[i] += o.hp_tot[i];
            hp_ins[i] += o.hp_ins[i];
            hp_del[i] += o.hp_del[i];
            hp_ins_long[i] += o.hp_ins_long[i];
            hp_del_long[i] += o.hp_del_long[i];
            n_hp_tot[i] += o.n_hp_tot[i];
            n_hp_ins[i] += o.n_hp_ins[i];
            n_hp_del[i] += o.n_hp_del[i];
        }
        for (int i = 0; i < 64; ++i) {
            mm_feat_hist[i] += o.mm_feat_hist[i];
            ref_feat_hist[i] += o.ref_feat_hist[i];
        }
        dup_site_pairs += o.dup_site_pairs;
        dup_site_alt_bg += o.dup_site_alt_bg;
        dup_site_disc += o.dup_site_disc;
        bg_ref_f1r2 += o.bg_ref_f1r2;
        bg_ref_fwd += o.bg_ref_fwd;
        bg_ref_tot += o.bg_ref_tot;
    }
};

struct RawReadObs {
    Hash128 mol_h{};
    Hash128 qh{};
    int32_t allele = 0;   // SNV: 0..3 base idx; Indel: 0=ref, >=1 index into allele table
    uint8_t mi_strand = 0; // 0=none, 1=A, 2=B
    uint8_t has_mi = 0;
    uint8_t bq = 0;
    uint8_t mq = 0;
    uint8_t f1r2 = 0;
    uint8_t is_rev = 0;
    uint8_t end_b = 2;
    uint8_t clip_b = 2;
    uint8_t nm_b = 2;
    uint8_t is_r2 = 0;
    uint8_t no_qual = 0;
};

struct CollapsedObs {
    int32_t allele = 0;
    uint8_t bq = 0;
    uint8_t mq = 0;
    uint8_t f1r2 = 0;
    uint8_t is_rev = 0;
    uint8_t end_b = 2;
    uint8_t clip_b = 2;
    uint8_t nm_b = 2;
    uint8_t is_duplex = 0;
    uint8_t no_qual = 0;
};

struct LocusCollapsed {
    std::vector<CollapsedObs> obs;
    std::vector<int32_t> disc_alleles; // one entry per strand of each discordant pair
    int32_t n_dup_tot = 0;
};

inline void collapse_observations(std::vector<RawReadObs>& raw, int n_alleles, LocusCollapsed& out) {
    out.obs.clear();
    out.disc_alleles.clear();
    out.n_dup_tot = 0;
    if (raw.empty()) return;

    std::sort(raw.begin(), raw.end(), [](const RawReadObs& a, const RawReadObs& b) {
        if (a.has_mi != b.has_mi) return a.has_mi < b.has_mi;
        if (a.mol_h != b.mol_h) return a.mol_h < b.mol_h;
        if (a.mi_strand != b.mi_strand) return a.mi_strand < b.mi_strand;
        if (a.qh != b.qh) return a.qh < b.qh;
        if (a.is_r2 != b.is_r2) return a.is_r2 < b.is_r2;
        return a.allele < b.allele;
    });

    auto make_sscs = [&](size_t l, size_t r, CollapsedObs& res) -> bool {
        if (r - l == 1) {
            const auto& x = raw[l];
            res = {x.allele, x.bq, x.mq, x.f1r2, x.is_rev, x.end_b, x.clip_b, x.nm_b, 0, x.no_qual};
            return true;
        }
        // Small stack buffer for SNVs (n_alleles <= 4), vector fallback for indels
        double stack_w[16] = {0.0};
        std::vector<double> heap_w;
        double* w = stack_w;
        if (n_alleles > 16) {
            heap_w.assign(static_cast<size_t>(n_alleles), 0.0);
            w = heap_w.data();
        }
        double tot_w = 0.0;
        for (size_t i = l; i < r; ++i) {
            int al = raw[i].allele;
            if (al < 0 || al >= n_alleles) continue;
            double wi = std::max(1.0, static_cast<double>(raw[i].bq));
            w[al] += wi;
            tot_w += wi;
        }
        if (tot_w <= 0.0) return false;
        int best_a = 0;
        for (int a = 1; a < n_alleles; ++a) {
            if (w[a] > w[best_a]) best_a = a;
        }
        if (w[best_a] < 0.70 * tot_w) return false; // ambiguous family
        // Deterministic representative among supporting reads (highest BQ, then real BQ over QUAL='*', then lowest index)
        size_t rep = l;
        bool found_rep = false;
        uint8_t max_bq = 0, max_mq = 0, max_end = 0, max_clip = 0;
        uint8_t all_no_qual = 1;
        for (size_t i = l; i < r; ++i) {
            if (raw[i].allele != best_a) continue;
            if (!found_rep || raw[i].bq > max_bq || (raw[i].bq == max_bq && !raw[i].no_qual && raw[rep].no_qual)) {
                found_rep = true;
                max_bq = raw[i].bq;
                rep = i;
            }
            if (!raw[i].no_qual) all_no_qual = 0;
            if (raw[i].mq > max_mq) max_mq = raw[i].mq;
            if (raw[i].end_b > max_end) max_end = raw[i].end_b;
            if (raw[i].clip_b > max_clip) max_clip = raw[i].clip_b;
        }
        const auto& x = raw[rep];
        res = {best_a, std::min<uint8_t>(42, max_bq), max_mq, x.f1r2, x.is_rev, max_end, max_clip, x.nm_b, 0, all_no_qual};
        return true;
    };

    size_t i = 0;
    size_t n = raw.size();
    while (i < n) {
        size_t j = i + 1;
        while (j < n && raw[j].has_mi == raw[i].has_mi && raw[j].mol_h == raw[i].mol_h) ++j;
        if (!raw[i].has_mi) {
            // Overlapping mate pair collapse (same QNAME)
            if (j - i == 1) {
                const auto& x = raw[i];
                out.obs.push_back({x.allele, x.bq, x.mq, x.f1r2, x.is_rev, x.end_b, x.clip_b, x.nm_b, 0, x.no_qual});
            } else {
                // Usually 2 overlapping reads (R1 and R2)
                const auto& a = raw[i];
                const auto& b = raw[i + 1];
                if (j - i == 2 && a.allele != b.allele) {
                    int diff = static_cast<int>(a.bq) - static_cast<int>(b.bq);
                    if (diff >= 15) {
                        out.obs.push_back({a.allele, a.bq, a.mq, a.f1r2, a.is_rev, a.end_b, a.clip_b, a.nm_b, 0, a.no_qual});
                    } else if (diff <= -15) {
                        out.obs.push_back({b.allele, b.bq, b.mq, b.f1r2, b.is_rev, b.end_b, b.clip_b, b.nm_b, 0, b.no_qual});
                    }
                    // else discordant overlap -> discard
                } else {
                    CollapsedObs c{};
                    if (make_sscs(i, j, c)) out.obs.push_back(c);
                }
            }
        } else {
            // UMI molecule: split by mi_strand (0, 1=A, 2=B)
            bool has_a = false, has_b = false;
            CollapsedObs ca{}, cb{};
            size_t k = i;
            while (k < j) {
                size_t k2 = k + 1;
                while (k2 < j && raw[k2].mi_strand == raw[k].mi_strand) ++k2;
                CollapsedObs cs{};
                if (make_sscs(k, k2, cs)) {
                    if (raw[k].mi_strand == 1) { has_a = true; ca = cs; }
                    else if (raw[k].mi_strand == 2) { has_b = true; cb = cs; }
                    else { out.obs.push_back(cs); }
                }
                k = k2;
            }
            if (has_a && has_b) {
                out.n_dup_tot += 1;
                if (ca.allele == cb.allele) {
                    CollapsedObs d = (ca.bq > cb.bq || (ca.bq == cb.bq && (!ca.no_qual || cb.no_qual))) ? ca : cb;
                    d.bq = std::min<uint8_t>(45, std::max(ca.bq, cb.bq));
                    d.mq = std::max(ca.mq, cb.mq);
                    d.end_b = std::max(ca.end_b, cb.end_b);
                    d.clip_b = std::max(ca.clip_b, cb.clip_b);
                    d.is_duplex = 1;
                    d.no_qual = static_cast<uint8_t>(ca.no_qual && cb.no_qual);
                    out.obs.push_back(d);
                } else {
                    out.disc_alleles.push_back(ca.allele);
                    out.disc_alleles.push_back(cb.allele);
                }
            } else if (has_a) {
                out.obs.push_back(ca);
            } else if (has_b) {
                out.obs.push_back(cb);
            }
        }
        i = j;
    }
}

// Infrastructure tile span and memory ceiling (powers of two) for tiled per-thread read caching.
// Keeps peak RSS strictly bounded with transparent htslib streaming fallback.
inline constexpr int64_t kTileBp = 8192;
inline constexpr int64_t kTileCarryPad = 256;
inline constexpr std::size_t kMaxTileCacheBytes = static_cast<std::size_t>(8u) * 1024u * 1024u;
inline constexpr std::size_t kMaxRealignBucketReads = 2048; // Power-of-two per-locus snapshot cap before streaming fallback.

inline std::size_t fast_qname_len(const bam1_t* b, const char* qn) noexcept {
    if (b->core.l_qname > b->core.l_extranul) {
        std::size_t l = static_cast<std::size_t>(b->core.l_qname - b->core.l_extranul - 1);
        if (qn[l] == '\0' && (l == 0 || qn[l - 1] != '\0')) return l;
    }
    return std::strlen(qn);
}

template <typename T>
inline void append_pod(std::vector<T>& v, const T* src, std::size_t n) {
    v.insert(v.end(), src, src + n);
}

struct CachedRead {
    int64_t pos = 0;
    int64_t rend = 0;
    Hash128 mih{};
    uint32_t cigar_off = 0;
    uint32_t seq_off = 0;
    uint32_t qual_off = 0;
    uint32_t qn_off = 0;
    int32_t qlen = 0;
    uint16_t n_cigar = 0;
    uint16_t flag = 0;
    uint16_t qn_len = 0;
    uint8_t mq = 0;
    uint8_t has_mi = 0;
    uint8_t mi_strand = 0;
    uint8_t has_qual = 0;
    uint8_t pad = 0;
};

struct ReadView {
    const uint32_t* cigar = nullptr;
    const uint8_t* seq = nullptr;
    const uint8_t* qual = nullptr;
    const char* qname = nullptr;
    const bam1_t* raw_bam = nullptr;
    int64_t pos = 0;
    int64_t rend = 0;
    Hash128 mih{};
    int32_t qlen = 0;
    uint32_t n_cigar = 0;
    uint16_t flag = 0;
    uint16_t qn_len = 0;
    uint8_t mq = 255; // 255 indicates lazy resolution via raw_bam
    uint8_t has_mi = 0;
    uint8_t mi_strand = 0;
    uint8_t has_qual = 0;

    inline uint8_t resolve_mq(bool is_tumor) const noexcept {
        if (mq != 255) return mq;
        return static_cast<uint8_t>(is_tumor ? effective_mapq(raw_bam) : normal_raw_mapq(raw_bam));
    }
};

struct ChunkReadCache {
    int64_t start0 = 0;
    int64_t end0 = 0;
    int64_t max_dropped_rend = std::numeric_limits<int64_t>::min();
    bool truncated = false;
    bool active = false;
    std::size_t approx_bytes = 0;
    std::vector<CachedRead> reads;
    std::vector<int64_t> max_rend;
    std::vector<uint32_t> cigars;
    std::vector<uint8_t> seqs;
    std::vector<uint8_t> quals;
    std::vector<char> qnames;

    void reset(int64_t s0, int64_t e0) noexcept {
        start0 = s0;
        end0 = e0;
        max_dropped_rend = std::numeric_limits<int64_t>::min();
        truncated = false;
        active = true;
        approx_bytes = 0;
        reads.clear();
        max_rend.clear();
        cigars.clear();
        seqs.clear();
        quals.clear();
        qnames.clear();
    }

    inline void note_dropped(int64_t rend) noexcept {
        if (rend > max_dropped_rend) max_dropped_rend = rend;
    }

    // Retain only reads with rend > keep_after for the next sliding tile, reusing tmp buffers.
    void compact_keep_after(int64_t keep_after, int64_t cur_end0, ChunkReadCache& tmp) {
        if (truncated || !active) {
            if (keep_after >= max_dropped_rend) {
                reset(keep_after, cur_end0);
            } else {
                active = false;
                truncated = true;
                end0 = cur_end0;
                reads.clear(); max_rend.clear(); cigars.clear(); seqs.clear(); quals.clear(); qnames.clear();
                approx_bytes = 0;
            }
            return;
        }
        const int64_t new_s0 = std::max(start0, keep_after);
        tmp.reset(new_s0, cur_end0);
        auto it = std::upper_bound(max_rend.begin(), max_rend.end(), keep_after);
        std::size_t i = static_cast<std::size_t>(it - max_rend.begin());
        const std::size_t n = reads.size();
        for (; i < n; ++i) {
            const CachedRead& cr = reads[i];
            if (cr.rend <= keep_after) continue;
            const std::size_t seq_bytes = static_cast<std::size_t>((cr.qlen + 1) / 2);
            const std::size_t qual_bytes = cr.has_qual ? static_cast<std::size_t>(cr.qlen) : 0u;
            const std::size_t add_bytes = sizeof(CachedRead) + sizeof(int64_t)
                + static_cast<std::size_t>(cr.n_cigar) * sizeof(uint32_t)
                + seq_bytes + qual_bytes + cr.qn_len;
            if (tmp.approx_bytes + add_bytes > kMaxTileCacheBytes) {
                tmp.truncated = true;
                tmp.active = false;
                tmp.max_dropped_rend = max_rend.back();
                tmp.reads.clear(); tmp.max_rend.clear(); tmp.cigars.clear(); tmp.seqs.clear(); tmp.quals.clear(); tmp.qnames.clear();
                tmp.approx_bytes = 0;
                break;
            }
            CachedRead nc = cr;
            nc.cigar_off = static_cast<uint32_t>(tmp.cigars.size());
            nc.seq_off = static_cast<uint32_t>(tmp.seqs.size());
            nc.qual_off = static_cast<uint32_t>(tmp.quals.size());
            nc.qn_off = static_cast<uint32_t>(tmp.qnames.size());
            tmp.reads.push_back(nc);
            int64_t mr = tmp.max_rend.empty() ? nc.rend : std::max(tmp.max_rend.back(), nc.rend);
            tmp.max_rend.push_back(mr);
            if (cr.n_cigar > 0) {
                std::size_t old = tmp.cigars.size();
                tmp.cigars.resize(old + cr.n_cigar);
                std::memcpy(tmp.cigars.data() + old, cigars.data() + cr.cigar_off, static_cast<std::size_t>(cr.n_cigar) * sizeof(uint32_t));
            }
            if (seq_bytes > 0) {
                std::size_t old = tmp.seqs.size();
                tmp.seqs.resize(old + seq_bytes);
                std::memcpy(tmp.seqs.data() + old, seqs.data() + cr.seq_off, seq_bytes);
            }
            if (qual_bytes > 0) {
                std::size_t old = tmp.quals.size();
                tmp.quals.resize(old + qual_bytes);
                std::memcpy(tmp.quals.data() + old, quals.data() + cr.qual_off, qual_bytes);
            }
            if (cr.qn_len > 0) {
                std::size_t old = tmp.qnames.size();
                tmp.qnames.resize(old + cr.qn_len);
                std::memcpy(tmp.qnames.data() + old, qnames.data() + cr.qn_off, cr.qn_len);
            }
            tmp.approx_bytes += add_bytes;
        }
        std::swap(start0, tmp.start0);
        std::swap(end0, tmp.end0);
        std::swap(max_dropped_rend, tmp.max_dropped_rend);
        std::swap(truncated, tmp.truncated);
        std::swap(active, tmp.active);
        std::swap(approx_bytes, tmp.approx_bytes);
        reads.swap(tmp.reads);
        max_rend.swap(tmp.max_rend);
        cigars.swap(tmp.cigars);
        seqs.swap(tmp.seqs);
        quals.swap(tmp.quals);
        qnames.swap(tmp.qnames);
    }

    inline bool covers(int64_t lo, int64_t hi) const noexcept {
        return active && !truncated && lo >= start0 && hi <= end0;
    }

    inline void push(
        int64_t pos, int64_t rend, uint16_t flag, int32_t qlen,
        const uint32_t* cigar, uint32_t n_cigar,
        const uint8_t* seq, const uint8_t* qual, bool has_qual,
        const char* qn, std::size_t qn_len, uint8_t mq,
        bool has_mi, const Hash128& mih, uint8_t mi_strand
    ) {
        if (truncated) { note_dropped(rend); return; }
        if (!reads.empty() && pos < reads.back().pos) {
            truncated = true;
            note_dropped(std::max(max_rend.back(), rend));
            reads.clear(); max_rend.clear(); cigars.clear(); seqs.clear(); quals.clear(); qnames.clear();
            approx_bytes = 0;
            return;
        }
        if (n_cigar > 65535u || qn_len > 65535u || qlen < 0) {
            truncated = true;
            note_dropped(max_rend.empty() ? rend : std::max(max_rend.back(), rend));
            reads.clear(); max_rend.clear(); cigars.clear(); seqs.clear(); quals.clear(); qnames.clear();
            approx_bytes = 0;
            return;
        }
        const std::size_t seq_bytes = static_cast<std::size_t>((qlen + 1) / 2);
        const std::size_t qual_bytes = has_qual ? static_cast<std::size_t>(qlen) : 0u;
        const std::size_t add_bytes = sizeof(CachedRead) + sizeof(int64_t)
            + static_cast<std::size_t>(n_cigar) * sizeof(uint32_t)
            + seq_bytes + qual_bytes + qn_len;
        if (approx_bytes + add_bytes > kMaxTileCacheBytes) {
            truncated = true;
            note_dropped(max_rend.empty() ? rend : std::max(max_rend.back(), rend));
            reads.clear(); max_rend.clear(); cigars.clear(); seqs.clear(); quals.clear(); qnames.clear();
            reads.shrink_to_fit(); max_rend.shrink_to_fit(); cigars.shrink_to_fit(); seqs.shrink_to_fit(); quals.shrink_to_fit(); qnames.shrink_to_fit();
            approx_bytes = 0;
            return;
        }
        CachedRead cr;
        cr.pos = pos;
        cr.rend = rend;
        cr.mih = mih;
        cr.cigar_off = static_cast<uint32_t>(cigars.size());
        cr.seq_off = static_cast<uint32_t>(seqs.size());
        cr.qual_off = static_cast<uint32_t>(quals.size());
        cr.qn_off = static_cast<uint32_t>(qnames.size());
        cr.qlen = qlen;
        cr.n_cigar = static_cast<uint16_t>(n_cigar);
        cr.flag = flag;
        cr.qn_len = static_cast<uint16_t>(qn_len);
        cr.mq = mq;
        cr.has_mi = static_cast<uint8_t>(has_mi);
        cr.mi_strand = mi_strand;
        cr.has_qual = static_cast<uint8_t>(has_qual);
        reads.push_back(cr);
        int64_t mr = max_rend.empty() ? rend : std::max(max_rend.back(), rend);
        max_rend.push_back(mr);
        if (n_cigar > 0) append_pod(cigars, cigar, n_cigar);
        if (seq_bytes > 0) append_pod(seqs, seq, seq_bytes);
        if (qual_bytes > 0) append_pod(quals, qual, qual_bytes);
        if (qn_len > 0) append_pod(qnames, qn, qn_len);
        approx_bytes += add_bytes;
    }

    inline ReadView view(std::size_t i) const noexcept {
        const CachedRead& cr = reads[i];
        ReadView rv;
        rv.cigar = cigars.data() + cr.cigar_off;
        rv.seq = seqs.data() + cr.seq_off;
        rv.qual = cr.has_qual ? (quals.data() + cr.qual_off) : nullptr;
        rv.qname = qnames.data() + cr.qn_off;
        rv.raw_bam = nullptr;
        rv.pos = cr.pos;
        rv.rend = cr.rend;
        rv.mih = cr.mih;
        rv.qlen = cr.qlen;
        rv.n_cigar = cr.n_cigar;
        rv.flag = cr.flag;
        rv.qn_len = cr.qn_len;
        rv.mq = cr.mq;
        rv.has_mi = cr.has_mi;
        rv.mi_strand = cr.mi_strand;
        rv.has_qual = cr.has_qual;
        return rv;
    }
};

// Iterate over all filtered reads overlapping [w_lo, w_hi) in exact BAM coordinate order.
// Callback returns true to continue, false to stop early.
template <typename Fn>
inline void for_each_read_window(
    const ChunkReadCache& cache,
    samFile* sf,
    hts_idx_t* idx,
    int qtid,
    bool check_umi,
    bam1_t* b,
    int64_t w_lo,
    int64_t w_hi,
    Fn&& fn
) {
    if (w_hi <= w_lo) return;
    if (cache.covers(w_lo, w_hi)) {
        const auto& reads = cache.reads;
        if (reads.empty()) return;
        auto it = std::upper_bound(cache.max_rend.begin(), cache.max_rend.end(), w_lo);
        std::size_t i = static_cast<std::size_t>(it - cache.max_rend.begin());
        const std::size_t n = reads.size();
        for (; i < n; ++i) {
            if (reads[i].pos >= w_hi) break;
            if (reads[i].rend <= w_lo) continue;
            if (!fn(cache.view(i))) break;
        }
        return;
    }
    if (!sf || !idx || qtid < 0) return;
    HtsItrPtr it(sam_itr_queryi(idx, qtid, static_cast<hts_pos_t>(w_lo), static_cast<hts_pos_t>(w_hi)));
    while (it && safe_sam_itr_next(sf, it.get(), b) >= 0) {
        const uint16_t fl = b->core.flag;
        if (fl & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY)) continue;
        bool has_mi = false; Hash128 mih{}; uint8_t mis = 0;
        if (check_umi) parse_umi_tag(b, has_mi, mih, mis);
        if (!has_mi && (fl & BAM_FDUP)) continue;
        const int32_t qlen = b->core.l_qseq;
        if (qlen <= 0) continue;
        const uint8_t* qual = bam_get_qual(b);
        const char* qn = bam_get_qname(b);
        ReadView rv;
        rv.cigar = bam_get_cigar(b);
        rv.seq = bam_get_seq(b);
        rv.qual = qual;
        rv.qname = qn;
        rv.raw_bam = b;
        rv.pos = b->core.pos;
        rv.rend = bam_endpos(b);
        rv.mih = mih;
        rv.qlen = qlen;
        rv.n_cigar = b->core.n_cigar;
        rv.flag = fl;
        rv.qn_len = static_cast<uint16_t>(std::min<std::size_t>(std::strlen(qn), 65535u));
        rv.mq = 255;
        rv.has_mi = static_cast<uint8_t>(has_mi);
        rv.mi_strand = mis;
        rv.has_qual = static_cast<uint8_t>(bam_has_qual(qual, qlen));
        if (!fn(rv)) break;
    }
}

// Compact per-locus snapshot of realignment-eligible reads covering [pos0 - 2, pos0 + 3).
struct RealignPool {
    std::vector<CachedRead> reads;
    std::vector<uint32_t> cigars;
    std::vector<uint8_t> seqs;
    std::vector<uint8_t> quals;
    std::vector<char> qnames;
    std::map<int64_t, std::pair<std::size_t, std::size_t>> ranges;
    bool overflowed = false;

    void clear() noexcept {
        reads.clear(); cigars.clear(); seqs.clear(); quals.clear(); qnames.clear();
        ranges.clear();
        overflowed = false;
    }

    std::size_t max_bytes = kMaxTileCacheBytes;
    void snapshot_window(int64_t pos0, const ChunkReadCache& src, int64_t w_lo, int64_t w_hi) {
        if (overflowed || ranges.find(pos0) != ranges.end()) return;
        if (!src.covers(w_lo, w_hi)) return;
        const std::size_t beg = reads.size();
        const std::size_t cb = cigars.size(), sb = seqs.size(), qb = quals.size(), nb = qnames.size();
        auto it = std::upper_bound(src.max_rend.begin(), src.max_rend.end(), w_lo);
        std::size_t i = static_cast<std::size_t>(it - src.max_rend.begin());
        const std::size_t n = src.reads.size();
        std::size_t added = 0;
        for (; i < n; ++i) {
            const CachedRead& cr = src.reads[i];
            if (cr.pos >= w_hi) break;
            if (cr.rend <= w_lo) continue;
            if (cr.qlen < 25 || cr.mq < 20) continue;
            if (++added > kMaxRealignBucketReads) {
                reads.resize(beg); cigars.resize(cb); seqs.resize(sb); quals.resize(qb); qnames.resize(nb);
                return; // fallback to sam_itr_queryi for ultra-deep loci
            }
            CachedRead nc = cr;
            nc.cigar_off = static_cast<uint32_t>(cigars.size());
            nc.seq_off = static_cast<uint32_t>(seqs.size());
            nc.qual_off = static_cast<uint32_t>(quals.size());
            nc.qn_off = static_cast<uint32_t>(qnames.size());
            reads.push_back(nc);
            if (cr.n_cigar > 0) {
                std::size_t old = cigars.size();
                cigars.resize(old + cr.n_cigar);
                std::memcpy(cigars.data() + old, src.cigars.data() + cr.cigar_off, static_cast<std::size_t>(cr.n_cigar) * sizeof(uint32_t));
            }
            const std::size_t seq_bytes = static_cast<std::size_t>((cr.qlen + 1) / 2);
            if (seq_bytes > 0) {
                std::size_t old = seqs.size();
                seqs.resize(old + seq_bytes);
                std::memcpy(seqs.data() + old, src.seqs.data() + cr.seq_off, seq_bytes);
            }
            if (cr.has_qual && cr.qlen > 0) {
                std::size_t old = quals.size();
                quals.resize(old + static_cast<std::size_t>(cr.qlen));
                std::memcpy(quals.data() + old, src.quals.data() + cr.qual_off, static_cast<std::size_t>(cr.qlen));
            }
            if (cr.qn_len > 0) {
                std::size_t old = qnames.size();
                qnames.resize(old + cr.qn_len);
                std::memcpy(qnames.data() + old, src.qnames.data() + cr.qn_off, cr.qn_len);
            }
        }
        const std::size_t bytes = reads.size() * sizeof(CachedRead) + cigars.size() * 4 + seqs.size() + quals.size() + qnames.size();
        if (bytes > max_bytes) {
            reads.resize(beg); cigars.resize(cb); seqs.resize(sb); quals.resize(qb); qnames.resize(nb);
            overflowed = true;
            return;
        }
        ranges.emplace(pos0, std::make_pair(beg, reads.size()));
    }

    inline ReadView view(std::size_t i) const noexcept {
        const CachedRead& cr = reads[i];
        ReadView rv;
        rv.cigar = cigars.data() + cr.cigar_off;
        rv.seq = seqs.data() + cr.seq_off;
        rv.qual = cr.has_qual ? (quals.data() + cr.qual_off) : nullptr;
        rv.qname = qnames.data() + cr.qn_off;
        rv.raw_bam = nullptr;
        rv.pos = cr.pos;
        rv.rend = cr.rend;
        rv.mih = cr.mih;
        rv.qlen = cr.qlen;
        rv.n_cigar = cr.n_cigar;
        rv.flag = cr.flag;
        rv.qn_len = cr.qn_len;
        rv.mq = cr.mq;
        rv.has_mi = cr.has_mi;
        rv.mi_strand = cr.mi_strand;
        rv.has_qual = cr.has_qual;
        return rv;
    }
};

struct NormIndelKey {
    int64_t pos0 = 0;
    std::string ref;
    std::string alt;
    bool operator<(const NormIndelKey& o) const {
        if (pos0 != o.pos0) return pos0 < o.pos0;
        if (ref != o.ref) return ref < o.ref;
        return alt < o.alt;
    }
};

struct DeferredChunk {
    std::map<std::pair<int64_t, int>, std::vector<RawReadObs>> t_sv_sa;
    std::map<NormIndelKey, LocusCounts> norm_indels;
    RealignPool ra_t_pool;
    RealignPool ra_n_pool;
    int tid = -1;
    int ntid = -1;
    void clear() {
        t_sv_sa.clear();
        norm_indels.clear();
        ra_t_pool.clear();
        ra_n_pool.clear();
        ra_t_pool.reads.shrink_to_fit(); ra_t_pool.cigars.shrink_to_fit(); ra_t_pool.seqs.shrink_to_fit(); ra_t_pool.quals.shrink_to_fit(); ra_t_pool.qnames.shrink_to_fit();
        ra_n_pool.reads.shrink_to_fit(); ra_n_pool.cigars.shrink_to_fit(); ra_n_pool.seqs.shrink_to_fit(); ra_n_pool.quals.shrink_to_fit(); ra_n_pool.qnames.shrink_to_fit();
        tid = ntid = -1;
    }
};

struct CalTumorSlot {
    uint16_t cnt[4];
    uint16_t f1[4];
    uint16_t f2[4];
    uint16_t ed_tot[3];
    uint16_t ed_err[3];
    uint16_t bq_tot[4];
    uint16_t bq_err[4];
    uint16_t ind_dp;
    uint16_t ins;
    uint16_t del;
    uint16_t ins_long;
    uint16_t del_long;
    int32_t d_f1_bt[3];
    int32_t d_f2_bt[3];
    int32_t d_ed_ref[2];
    int32_t d_q20_int;
    int32_t d_ov_cnt;
};

struct CalNormalSlot {
    uint16_t cnt[4];
    uint16_t int_cnt[4];
    uint16_t ind_dp;
    uint16_t ins;
    uint16_t del;
    int32_t d_ref30_int;
    int32_t d_ref30_end;
    int32_t d_ov_cnt;
};

struct ThreadScratch {
    std::string ref;
    std::vector<int8_t> ref_idx;
    std::vector<uint8_t> ref_p0, ref_p1;
    std::vector<uint8_t> rb1, rb4, hp_bin, seed_bin;
    // L2-resident calibration ring buffers (32768 slots = ~2.6 MB tumor, ~1.0 MB normal; dynamically grown only if read > 32 kb)
    std::vector<CalTumorSlot> cal_t_ring;
    std::vector<CalNormalSlot> cal_n_ring;
    std::vector<uint16_t> feat_ev_buf;
    // Chunk-wide compact indel/clip/germline arrays (~7 MB)
    std::vector<uint16_t> p_t_indel, p_t_rclip, p_t_lclip;
    std::vector<uint16_t> p_n_indel, p_n_rclip, p_n_lclip;
    std::vector<uint8_t> is_germ_alt;
    // L2-resident Pass-1 tiled ring arrays
    std::vector<uint16_t> r_t_cnt, r_t_clean, r_t_hq_alt;
    std::vector<int32_t> r_t_dref_hi;
    std::vector<uint16_t> r_n_cnt, r_n_clean;
    std::vector<int32_t> r_n_dref_hi;
    std::vector<int32_t> snv_id, ind_id;
    ChunkReadCache t_win, n_win, cache_tmp;
    RealignPool ra_t_pool, ra_n_pool;
    // Reusable micro-realignment buffers
    RealignScratch rsc;
    std::vector<uint64_t> seen_mol;
    std::vector<uint8_t> rseq, rqual, rh, ah;
    std::string cseq_buf;
};

struct ThreadHandles {
    SamFilePtr tf;
    SamHdrPtr th;
    HtsIdxPtr ti;
    SamFilePtr nf;
    SamHdrPtr nh;
    HtsIdxPtr ni;
    FaiPtr fai;
    Bam1Ptr b;
    Bam1Ptr b2;
    ThreadScratch sc;

    void open(const std::string& tbam, const std::string& nbam, const std::string& ref) {
        tf.reset(sam_open(tbam.c_str(), "r"));
        if (!tf) throw std::runtime_error("Cannot open tumor BAM in worker");
        attach_cram_reference(tf.get(), ref);
        th.reset(sam_hdr_read(tf.get()));
        ti.reset(sam_index_load(tf.get(), tbam.c_str()));
        if (!th || !ti) throw std::runtime_error("Cannot load tumor BAM index in worker");
        if (!nbam.empty()) {
            nf.reset(sam_open(nbam.c_str(), "r"));
            if (!nf) throw std::runtime_error("Cannot open normal BAM in worker");
            attach_cram_reference(nf.get(), ref);
            nh.reset(sam_hdr_read(nf.get()));
            ni.reset(sam_index_load(nf.get(), nbam.c_str()));
            if (!nh || !ni) throw std::runtime_error("Cannot open normal BAM in worker");
        }
        fai.reset(fai_load_format(ref.c_str(), FAI_FASTA));
        if (!fai) throw std::runtime_error("Cannot open FASTA in worker");
        b.reset(bam_init1());
        b2.reset(bam_init1());
    }
};

// Streaming single-pass calibration accumulator shared by calibrate_chunk and fused process_chunk.
struct ChunkCalState {
    ThreadScratch* sc = nullptr;
    CalStats* st = nullptr;
    int64_t start0 = 0, end0 = 0, L = 0;
    int64_t rs0 = 0, rs_end = 0, ref_off0 = 0;
    int64_t cal_rs0 = 0, cal_rs_end = 0;
    const int8_t* ref_idx_p = nullptr;
    const uint8_t* ref_p0 = nullptr;
    const uint8_t* ref_p1 = nullptr;
    const uint8_t* rb1_p = nullptr;
    const uint8_t* rb4_p = nullptr;

    static constexpr std::size_t kInitRing = 16384; // Power-of-two initial L2-resident ring span (grows dynamically for long reads).
    std::size_t t_rsz = 0, t_rmask = 0;
    int64_t t_flush = 0;
    int32_t cur_f1_bt[3] = {0, 0, 0};
    int32_t cur_f2_bt[3] = {0, 0, 0};
    int32_t cur_ed_ref[2] = {0, 0};
    int32_t cur_q20_int = 0;
    int32_t cur_ov_cnt = 0;

    std::size_t n_rsz = 0, n_rmask = 0;
    int64_t n_flush = 0;
    int32_t cur_n_ref = 0, cur_n_end = 0, cur_n_ov = 0;
    bool n_init = false;

    std::vector<std::pair<uint64_t, uint8_t>> mi_sample;
    std::map<int64_t, std::vector<RawReadObs>> dup_probes;

    static inline uint32_t sat16(uint32_t v) noexcept { return (v < 65535u) ? v : 65535u; }

    void init(ThreadScratch& sc_, CalStats& st_, int64_t s0, int64_t e0, int64_t rs0_, bool init_normal) {
        sc = &sc_;
        st = &st_;
        start0 = s0; end0 = e0; L = e0 - s0;
        rs0 = rs0_;
        rs_end = rs0 + static_cast<int64_t>(sc->ref.size());
        ref_off0 = start0 - rs0;
        cal_rs0 = std::max<int64_t>(0, start0 - 256);
        cal_rs_end = std::min(rs_end, end0 + 256);
        ref_idx_p = sc->ref_idx.data();
        ref_p0 = sc->ref_p0.data();
        ref_p1 = sc->ref_p1.data();
        compute_repeat_bins_linear(sc->ref, ref_idx_p, ref_off0, L, sc->rb1, sc->rb4, sc->hp_bin, sc->seed_bin);
        rb1_p = sc->rb1.data();
        rb4_p = sc->rb4.data();
        t_rsz = kInitRing; t_rmask = t_rsz - 1;
        sc->cal_t_ring.assign(t_rsz, CalTumorSlot{});
        t_flush = 0;
        cur_f1_bt[0] = cur_f1_bt[1] = cur_f1_bt[2] = 0;
        cur_f2_bt[0] = cur_f2_bt[1] = cur_f2_bt[2] = 0;
        cur_ed_ref[0] = cur_ed_ref[1] = 0;
        cur_q20_int = 0; cur_ov_cnt = 0;
        n_init = init_normal;
        if (init_normal) {
            n_rsz = kInitRing; n_rmask = n_rsz - 1;
            sc->cal_n_ring.assign(n_rsz, CalNormalSlot{});
            n_flush = 0;
            cur_n_ref = cur_n_end = cur_n_ov = 0;
        }
    }

    void grow_t_ring(int64_t need_off) {
        if (need_off < t_flush + static_cast<int64_t>(t_rsz) - 2) return;
        std::size_t nsz = t_rsz;
        while (static_cast<int64_t>(nsz) <= need_off - t_flush + 2) nsz <<= 1;
        std::vector<CalTumorSlot> nr(nsz, CalTumorSlot{});
        const std::size_t nmask = nsz - 1;
        for (int64_t off = t_flush; off < t_flush + static_cast<int64_t>(t_rsz); ++off) {
            nr[static_cast<std::size_t>(off) & nmask] = sc->cal_t_ring[static_cast<std::size_t>(off) & t_rmask];
        }
        sc->cal_t_ring.swap(nr);
        t_rsz = nsz; t_rmask = nmask;
    }

    void flush_t_to(int64_t target) {
        if (target > L) target = L;
        CalTumorSlot* __restrict__ ring = sc->cal_t_ring.data();
        CalStats& s_out = *st;
        for (; t_flush < target; ++t_flush) {
            CalTumorSlot& s = ring[static_cast<std::size_t>(t_flush) & t_rmask];
            cur_f1_bt[0] += s.d_f1_bt[0]; cur_f1_bt[1] += s.d_f1_bt[1]; cur_f1_bt[2] += s.d_f1_bt[2];
            cur_f2_bt[0] += s.d_f2_bt[0]; cur_f2_bt[1] += s.d_f2_bt[1]; cur_f2_bt[2] += s.d_f2_bt[2];
            cur_ed_ref[0] += s.d_ed_ref[0]; cur_ed_ref[1] += s.d_ed_ref[1];
            cur_q20_int += s.d_q20_int;
            cur_ov_cnt += s.d_ov_cnt;
            const int rb = static_cast<int>(ref_idx_p[ref_off0 + t_flush]);
            if (rb >= 0) {
                const uint32_t af1 = static_cast<uint32_t>(cur_f1_bt[0] + cur_f1_bt[1] + cur_f1_bt[2]);
                const uint32_t af2 = static_cast<uint32_t>(cur_f2_bt[0] + cur_f2_bt[1] + cur_f2_bt[2]);
                const uint32_t aall = af1 + af2;
                const uint32_t aed0 = static_cast<uint32_t>(cur_ed_ref[0]);
                const uint32_t aed1 = static_cast<uint32_t>(cur_ed_ref[1]);
                const uint32_t aq20 = static_cast<uint32_t>(cur_q20_int);
                const uint32_t aov = static_cast<uint32_t>(cur_ov_cnt);
                const uint32_t tc = static_cast<uint32_t>(s.cnt[0]) + s.cnt[1] + s.cnt[2] + s.cnt[3] - s.cnt[rb] + sat16(s.cnt[rb] + aall + aed0 + aed1 + aq20 + aov);
                if (tc >= 5u) s_out.t_call_sites += 1;
                const uint32_t r1 = sat16(s.f1[rb] + af1);
                const uint32_t r2 = sat16(s.f2[rb] + af2);
                const uint32_t alt_tot = (static_cast<uint32_t>(s.f1[0]) + s.f1[1] + s.f1[2] + s.f1[3] - s.f1[rb])
                                       + (static_cast<uint32_t>(s.f2[0]) + s.f2[1] + s.f2[2] + s.f2[3] - s.f2[rb]);
                const uint32_t dp = r1 + r2 + alt_tot;
                if (dp >= 10u && alt_tot * 20u < dp * 3u) {
                    const int rbin = static_cast<int>(rb1_p[static_cast<std::size_t>(t_flush)]);
                    s_out.rep_snv_tot[rbin] += dp;
                    s_out.rep_snv_err[rbin] += alt_tot;
                    if (rbin == 0) {
                        s_out.ref_f1r2[rb] += r1;
                        s_out.ref_f2r1[rb] += r2;
                        for (int a = 0; a < 4; ++a) {
                            if (a == rb) continue;
                            const int si = sub_idx(rb, a);
                            s_out.err_f1r2[si] += s.f1[a];
                            s_out.err_f2r1[si] += s.f2[a];
                        }
                        s_out.ed_tot[0] += sat16(s.ed_tot[0] + aed0);
                        s_out.ed_tot[1] += sat16(s.ed_tot[1] + aed1);
                        s_out.ed_tot[2] += sat16(s.ed_tot[2] + aall);
                        s_out.ed_err[0] += s.ed_err[0];
                        s_out.ed_err[1] += s.ed_err[1];
                        s_out.ed_err[2] += s.ed_err[2];
                        s_out.bq_tot[0] += sat16(s.bq_tot[0] + aq20);
                        s_out.bq_tot[1] += sat16(s.bq_tot[1] + static_cast<uint32_t>(cur_f1_bt[0] + cur_f2_bt[0]));
                        s_out.bq_tot[2] += sat16(s.bq_tot[2] + static_cast<uint32_t>(cur_f1_bt[1] + cur_f2_bt[1]));
                        s_out.bq_tot[3] += sat16(s.bq_tot[3] + static_cast<uint32_t>(cur_f1_bt[2] + cur_f2_bt[2]));
                        s_out.bq_err[0] += s.bq_err[0];
                        s_out.bq_err[1] += s.bq_err[1];
                        s_out.bq_err[2] += s.bq_err[2];
                        s_out.bq_err[3] += s.bq_err[3];
                    }
                    const uint32_t idp_t = sat16(s.ind_dp + aall + aed0 + aed1);
                    const uint32_t ti_tot = static_cast<uint32_t>(s.ins) + static_cast<uint32_t>(s.ins_long);
                    const uint32_t td_tot = static_cast<uint32_t>(s.del) + static_cast<uint32_t>(s.del_long);
                    if (idp_t >= 10u && ti_tot * 5u < idp_t && td_tot * 5u < idp_t) {
                        const int rbin_i = static_cast<int>(rb4_p[static_cast<std::size_t>(t_flush)]);
                        s_out.hp_tot[rbin_i] += idp_t;
                        s_out.hp_ins[rbin_i] += s.ins;
                        s_out.hp_del[rbin_i] += s.del;
                        s_out.hp_ins_long[rbin_i] += s.ins_long;
                        s_out.hp_del_long[rbin_i] += s.del_long;
                    }
                }
            }
            s = CalTumorSlot{};
        }
    }

    void add_tumor_read(const bam1_t* b, bool has_mi, const Hash128& mih, uint8_t mis, int mq) {
        const int64_t rstart = b->core.pos;
        if (rstart >= end0) return;
        CalStats& s_out = *st;
        s_out.n_reads += 1;
        if (has_mi) {
            s_out.n_reads_mi += 1;
            if (mi_sample.size() < 200000) mi_sample.emplace_back(mih.h1 ^ mih.h2, mis);
        }
        const int32_t qlen = b->core.l_qseq;
        if (qlen <= 0) return;
        const uint8_t* __restrict__ seq = bam_get_seq(b);
        const uint8_t* __restrict__ qual = bam_get_qual(b);
        const bool has_qual = bam_has_qual(qual, qlen);
        s_out.n_reads_seq += 1;
        if (!has_qual) s_out.n_reads_no_qual += 1;
        const uint16_t fl = b->core.flag;
        const uint32_t* __restrict__ cigar = bam_get_cigar(b);
        const uint32_t nc = b->core.n_cigar;
        const bool f1r2 = is_f1r2_read(fl);
        const bool is_rev = (fl & BAM_FREVERSE) != 0;
        if ((fl & BAM_FPROPER_PAIR) && mq >= 20 && b->core.mtid == b->core.tid && b->core.isize > 0
            && b->core.isize < CalStats::kIsizeBins * CalStats::kIsizeBinWidth
            && rstart >= start0 && rstart < end0) {
            ++s_out.t_isize_hist[static_cast<std::size_t>(b->core.isize / CalStats::kIsizeBinWidth)];
        }
        int64_t sc_left = -1, sc_right = -1, rtmp = rstart;
        for (uint32_t ci = 0; ci < nc; ++ci) {
            const int op = bam_cigar_op(cigar[ci]);
            const int ln = bam_cigar_oplen(cigar[ci]);
            if (op == BAM_CSOFT_CLIP) { if (ci == 0) sc_left = rstart; else sc_right = rtmp; }
            else if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF || op == BAM_CDEL || op == BAM_CREF_SKIP) rtmp += ln;
        }
        const int64_t off_s = rstart - start0;
        if (off_s - t_flush >= 1024) flush_t_to(off_s);
        const int64_t off_e = std::min(L, rtmp - start0);
        if (off_e >= t_flush + static_cast<int64_t>(t_rsz) - 2) {
            if (off_s > t_flush) flush_t_to(off_s);
            grow_t_ring(off_e);
        }
        Hash128 qh{};
        if (has_mi) { const char* qn = bam_get_qname(b); qh = hash_bytes_128(qn, std::strlen(qn)); }
        int64_t ov_s = -1, ov_e = -1;
        if ((fl & BAM_FREAD2) && (fl & BAM_FPROPER_PAIR) && b->core.mtid == b->core.tid) { ov_s = b->core.mpos; ov_e = ov_s + qlen; }
        const bool has_ov = (ov_s >= 0 && rtmp > ov_s && rstart < ov_e);
        const bool has_sc = (sc_left >= 0 || sc_right >= 0);
        const uint8_t base_mask = static_cast<uint8_t>((f1r2 ? 1u : 0u) | (mq < 15 ? 8u : 0u));
        const bool mq1 = (mq >= 1), mq20 = (mq >= 20), mq30_fast = has_qual && (mq >= 30) && !has_mi;
        const int max_bt_idx = (mq < 35) ? 0 : ((mq < 40) ? 1 : 2);
        uint16_t ev_stack[512];
        uint16_t* ev_ptr = ev_stack;
        if (qlen > 512) { sc->feat_ev_buf.resize(static_cast<std::size_t>(qlen)); ev_ptr = sc->feat_ev_buf.data(); }
        int n_ev = 0, nm_tot = 0;
        uint64_t fast_bases = 0, fast_ov_bases = 0, fast_cov_only = 0;
        CalTumorSlot* __restrict__ ring = sc->cal_t_ring.data();
        const int32_t qm1 = qlen - 1;
        auto do_scalar = [&](int64_t g, int32_t qidx) {
            const int64_t off = g - start0;
            const int rb = static_cast<int>(ref_idx_p[ref_off0 + off]);
            const int qb = seq4_to_idx(bam_seqi(seq, qidx));
            if (qb < 0 || rb < 0) return;
            const bool is_mm = (rb != qb);
            if (is_mm) ++nm_tot;
            const int bq = has_qual ? ((qual[qidx] == 0xff) ? 0 : static_cast<int>(qual[qidx])) : 0;
            CalTumorSlot& s = ring[static_cast<std::size_t>(off) & t_rmask];
            if (s.cnt[qb] < 65535) ++s.cnt[qb];
            const bool is_r2_ov = has_ov && (g >= ov_s && g < ov_e);
            const int ed = (qidx < qm1 - qidx) ? qidx : (qm1 - qidx);
            if (!is_r2_ov) {
                if (bq >= 8 && mq1) s_out.t_cov_dpsum += 1;
                const int qeff = (bq < mq) ? bq : mq;
                if (qeff >= 30) {
                    if (s.ind_dp < 65535) ++s.ind_dp;
                    const int eb = bin_end(ed);
                    if (s.ed_tot[eb] < 65535) ++s.ed_tot[eb];
                    if (is_mm && s.ed_err[eb] < 65535) ++s.ed_err[eb];
                    if (eb == 2) {
                        uint16_t* ori = f1r2 ? s.f1 : s.f2;
                        if (ori[qb] < 65535) ++ori[qb];
                        const int bt = (qeff < 35) ? 1 : ((qeff < 40) ? 2 : 3);
                        if (s.bq_tot[bt] < 65535) ++s.bq_tot[bt];
                        if (is_mm && s.bq_err[bt] < 65535) ++s.bq_err[bt];
                    }
                } else if (qeff >= 20 && ed > 11) {
                    if (s.bq_tot[0] < 65535) ++s.bq_tot[0];
                    if (is_mm && s.bq_err[0] < 65535) ++s.bq_err[0];
                }
            }
            if (!is_mm && bq >= 20 && mq20) {
                s_out.bg_ref_tot += 1;
                if (f1r2) s_out.bg_ref_f1r2 += 1;
                if (!is_rev) s_out.bg_ref_fwd += 1;
            }
            if (is_mm || ((g & 63) == 0)) {
                int cd = 999;
                if (has_sc) {
                    if (sc_left >= 0) cd = std::min(cd, static_cast<int>(std::abs(g - sc_left)));
                    if (sc_right >= 0) cd = std::min(cd, static_cast<int>(std::abs(g - sc_right)));
                }
                ev_ptr[n_ev++] = static_cast<uint16_t>(base_mask | (ed <= 5 ? 2u : 0u) | (cd <= 8 ? 4u : 0u) | (bq < 15 ? 16u : 0u) | (is_mm ? 64u : 0u));
            }
            if (has_mi && (g % 31 == 0) && (dup_probes.size() < 4000 || dup_probes.find(g) != dup_probes.end())) {
                dup_probes[g].push_back({mih, qh, qb, mis, 1, static_cast<uint8_t>(bq), static_cast<uint8_t>(mq),
                    static_cast<uint8_t>(f1r2), static_cast<uint8_t>(is_rev), 2, 2, 2,
                    static_cast<uint8_t>((fl & BAM_FREAD2) != 0), static_cast<uint8_t>(!has_qual)});
            }
        };
        auto emit_g64 = [&](int64_t g_lo, int64_t g_hi, uint8_t end_bit) {
            const int64_t g64 = (g_lo + 63) & ~int64_t(63);
            if (g64 < g_hi) {
                int cd = 999;
                if (has_sc) {
                    if (sc_left >= 0) cd = std::min(cd, static_cast<int>(std::abs(g64 - sc_left)));
                    if (sc_right >= 0) cd = std::min(cd, static_cast<int>(std::abs(g64 - sc_right)));
                }
                ev_ptr[n_ev++] = static_cast<uint16_t>(base_mask | end_bit | (cd <= 8 ? 4u : 0u));
            }
        };
        int64_t rp = rstart; int32_t qp = 0;
        for (uint32_t ci = 0; ci < nc; ++ci) {
            const int op = bam_cigar_op(cigar[ci]);
            const int ln = bam_cigar_oplen(cigar[ci]);
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                const int64_t k_lim = std::min<int64_t>(ln, std::max<int32_t>(0, qlen - qp));
                const int64_t k_s = std::clamp<int64_t>(start0 - rp, 0, k_lim);
                const int64_t k_e = std::clamp<int64_t>(end0 - rp, k_s, k_lim);
                for (int64_t k = 0; k < k_s; ++k) {
                    const int64_t g = rp + k;
                    if (g >= cal_rs0 && g < cal_rs_end) {
                        const int rb = static_cast<int>(ref_idx_p[g - rs0]);
                        const int qb = seq4_to_idx(bam_seqi(seq, qp + static_cast<int32_t>(k)));
                        if (rb >= 0 && qb >= 0 && rb != qb) ++nm_tot;
                    }
                }
                int64_t k = k_s;
                if (mq30_fast && k_e - k_s >= 4) {
                    if ((qp + k) & 1) { do_scalar(rp + k, qp + static_cast<int32_t>(k)); ++k; }
                    auto scan_end_span = [&](int64_t k_lim_end, int eb_idx) {
                        while (k < k_lim_end) {
                            const int32_t qidx = qp + static_cast<int32_t>(k);
                            if (qidx & 1) { do_scalar(rp + k, qidx); ++k; continue; }
                            const int64_t g = rp + k;
                            const bool no_ov8 = (!has_ov || g + 8 <= ov_s || g >= ov_e);
                            const bool in_ov8 = (has_ov && g >= ov_s && g + 8 <= ov_e);
                            if (k + 8 <= k_lim_end && (no_ov8 || in_ov8)) {
                                const uint64_t qw = load_u64_unaligned(qual + qidx);
                                if (no_ov8 && qual8_ge<30>(qw) && match8_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                    const int64_t o = g - start0;
                                    ++ring[static_cast<std::size_t>(o) & t_rmask].d_ed_ref[eb_idx];
                                    --ring[static_cast<std::size_t>(o + 8) & t_rmask].d_ed_ref[eb_idx];
                                    fast_bases += 8;
                                    const int64_t g64 = (g + 63) & ~int64_t(63);
                                    if (g64 < g + 8) { const int32_t q64 = qidx + static_cast<int32_t>(g64 - g); emit_g64(g64, g64 + 1, (std::min(q64, qm1 - q64) <= 5) ? 2u : 0u); }
                                    k += 8; continue;
                                }
                                if (in_ov8 && qual8_ge<20>(qw) && match8_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                    const int64_t o = g - start0;
                                    ++ring[static_cast<std::size_t>(o) & t_rmask].d_ov_cnt;
                                    --ring[static_cast<std::size_t>(o + 8) & t_rmask].d_ov_cnt;
                                    fast_ov_bases += 8;
                                    const int64_t g64 = (g + 63) & ~int64_t(63);
                                    if (g64 < g + 8) { const int32_t q64 = qidx + static_cast<int32_t>(g64 - g); emit_g64(g64, g64 + 1, (std::min(q64, qm1 - q64) <= 5) ? 2u : 0u); }
                                    k += 8; continue;
                                }
                            }
                            if (k + 4 <= k_lim_end && (!has_ov || g + 4 <= ov_s || g >= ov_e)) {
                                if (qual4_ge<30>(qual + qidx) && match4_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                    const int64_t o = g - start0;
                                    ++ring[static_cast<std::size_t>(o) & t_rmask].d_ed_ref[eb_idx];
                                    --ring[static_cast<std::size_t>(o + 4) & t_rmask].d_ed_ref[eb_idx];
                                    fast_bases += 4;
                                    const int64_t g64 = (g + 63) & ~int64_t(63);
                                    if (g64 < g + 4) { const int32_t q64 = qidx + static_cast<int32_t>(g64 - g); emit_g64(g64, g64 + 1, (std::min(q64, qm1 - q64) <= 5) ? 2u : 0u); }
                                    k += 4; continue;
                                }
                            }
                            do_scalar(g, qidx); ++k;
                        }
                    };
                    if (qlen >= 24) {
                        const int64_t k_e0 = std::min(k_e, static_cast<int64_t>(4 - qp));
                        const int64_t k_e1 = std::min(k_e, static_cast<int64_t>(12 - qp));
                        if (k < k_e0) scan_end_span(k_e0, 0);
                        if (k < k_e1) scan_end_span(k_e1, 1);
                    }
                    const int64_t k_int_s = std::max(k, static_cast<int64_t>(12 - qp));
                    const int64_t k_int_e = std::min(k_e, static_cast<int64_t>(qm1 - 12 + 1 - qp));
                    if (k_int_e - k_int_s >= 4) {
                        while (k < k_int_s) { do_scalar(rp + k, qp + static_cast<int32_t>(k)); ++k; }
                        if ((qp + k) & 1) { do_scalar(rp + k, qp + static_cast<int32_t>(k)); ++k; }
                        int run_bt = -1; int64_t run_off_s = 0, ov_run_s = -1;
                        auto close_run = [&](int64_t oe) {
                            if (run_bt >= 0) {
                                if (f1r2) { ++ring[static_cast<std::size_t>(run_off_s) & t_rmask].d_f1_bt[run_bt]; --ring[static_cast<std::size_t>(oe) & t_rmask].d_f1_bt[run_bt]; }
                                else { ++ring[static_cast<std::size_t>(run_off_s) & t_rmask].d_f2_bt[run_bt]; --ring[static_cast<std::size_t>(oe) & t_rmask].d_f2_bt[run_bt]; }
                                run_bt = -1;
                            }
                        };
                        auto close_ov = [&](int64_t oe) {
                            if (ov_run_s >= 0) { ++ring[static_cast<std::size_t>(ov_run_s) & t_rmask].d_ov_cnt; --ring[static_cast<std::size_t>(oe) & t_rmask].d_ov_cnt; ov_run_s = -1; }
                        };
                        auto handle_q8 = [&](int64_t g, int32_t qidx, uint64_t qw) {
                            const int64_t off = g - start0;
                            int bti = -1;
                            if (qual8_ge<40>(qw)) bti = 2;
                            else if (qual8_in<35, 39>(qw)) bti = 1;
                            else if (qual8_in<30, 34>(qw)) bti = 0;
                            if (bti >= 0) {
                                if (bti > max_bt_idx) bti = max_bt_idx;
                                if (bti != run_bt) { close_run(off); run_bt = bti; run_off_s = off; }
                            } else {
                                for (int j = 0; j < 8; ++j) {
                                    const uint8_t q = qual[qidx + j];
                                    int bj = (q >= 40) ? 2 : ((q >= 35) ? 1 : 0);
                                    if (bj > max_bt_idx) bj = max_bt_idx;
                                    if (bj != run_bt) { close_run(off + j); run_bt = bj; run_off_s = off + j; }
                                }
                            }
                        };
                        auto try8 = [&](int64_t g, int32_t qidx, uint64_t qw) -> bool {
                            if ((!has_ov || g + 8 <= ov_s || g >= ov_e) && qual8_ge<30>(qw) && match8_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                close_ov(g - start0); handle_q8(g, qidx, qw); fast_bases += 8; emit_g64(g, g + 8, 0u); return true;
                            }
                            if (has_ov && g >= ov_s && g + 8 <= ov_e && qual8_ge<20>(qw) && match8_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                close_run(g - start0); if (ov_run_s < 0) { ov_run_s = g - start0; } fast_ov_bases += 8; emit_g64(g, g + 8, 0u); return true;
                            }
                            return false;
                        };
                        while (k + 16 <= k_int_e) {
                            const int32_t qidx = qp + static_cast<int32_t>(k);
                            const int64_t g = rp + k;
                            const uint64_t qw0 = load_u64_unaligned(qual + qidx);
                            const uint64_t qw1 = load_u64_unaligned(qual + qidx + 8);
                            if ((!has_ov || g + 16 <= ov_s || g >= ov_e) && qual8_ge<30>(qw0) && qual8_ge<30>(qw1) && match16_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                close_ov(g - start0); handle_q8(g, qidx, qw0); handle_q8(g + 8, qidx + 8, qw1); fast_bases += 16; emit_g64(g, g + 16, 0u); k += 16; continue;
                            }
                            if (has_ov && g >= ov_s && g + 16 <= ov_e && qual8_ge<20>(qw0) && qual8_ge<20>(qw1) && match16_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                close_run(g - start0); if (ov_run_s < 0) { ov_run_s = g - start0; } fast_ov_bases += 16; emit_g64(g, g + 16, 0u); k += 16; continue;
                            }
                            if (!try8(g, qidx, qw0)) { close_run(g - start0); close_ov(g - start0); for (int j = 0; j < 8; ++j) do_scalar(g + j, qidx + j); }
                            if (!try8(g + 8, qidx + 8, qw1)) { close_run(g + 8 - start0); close_ov(g + 8 - start0); for (int j = 8; j < 16; ++j) do_scalar(g + j, qidx + j); }
                            k += 16;
                        }
                        if (k + 8 <= k_int_e) { const int32_t qidx = qp + static_cast<int32_t>(k); if (try8(rp + k, qidx, load_u64_unaligned(qual + qidx))) k += 8; }
                        if (k + 4 <= k_int_e) {
                            const int32_t qidx = qp + static_cast<int32_t>(k); const int64_t g = rp + k;
                            if ((!has_ov || g + 4 <= ov_s || g >= ov_e) && qual4_ge<30>(qual + qidx) && match4_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                close_ov(g - start0);
                                const int64_t off = g - start0;
                                for (int j = 0; j < 4; ++j) {
                                    const uint8_t q = qual[qidx + j];
                                    int bj = (q >= 40) ? 2 : ((q >= 35) ? 1 : 0);
                                    if (bj > max_bt_idx) bj = max_bt_idx;
                                    if (bj != run_bt) { close_run(off + j); run_bt = bj; run_off_s = off + j; }
                                }
                                fast_bases += 4; emit_g64(g, g + 4, 0u); k += 4;
                            }
                        }
                        close_run(rp + k - start0); close_ov(rp + k - start0);
                    }
                    if (qlen >= 24 && k < k_e) {
                        const int64_t k_t0 = std::min(k_e, static_cast<int64_t>(qlen - 12 - qp));
                        while (k < k_t0) { do_scalar(rp + k, qp + static_cast<int32_t>(k)); ++k; }
                        const int64_t k_t1 = std::min(k_e, static_cast<int64_t>(qlen - 4 - qp));
                        if (k < k_t1) scan_end_span(k_t1, 1);
                        if (k < k_e) scan_end_span(k_e, 0);
                    }
                } else if (has_qual && !has_mi && k_e - k_s >= 16) {
                    if ((qp + k) & 1) { do_scalar(rp + k, qp + static_cast<int32_t>(k)); ++k; }
                    while (k + 16 <= k_e) {
                        const int32_t qidx = qp + static_cast<int32_t>(k); const int64_t g = rp + k;
                        if (qidx >= 12 && qm1 - (qidx + 15) >= 12) {
                            const uint64_t qw0 = load_u64_unaligned(qual + qidx);
                            const uint64_t qw1 = load_u64_unaligned(qual + qidx + 8);
                            const bool no_ov16 = (!has_ov || g + 16 <= ov_s || g >= ov_e);
                            const bool in_ov16 = (has_ov && g >= ov_s && g + 16 <= ov_e);
                            if (mq < 20 && (no_ov16 || in_ov16) && qual8_ge<15>(qw0) && qual8_ge<15>(qw1) && match16_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                const int64_t o = g - start0;
                                ++ring[static_cast<std::size_t>(o) & t_rmask].d_ov_cnt;
                                --ring[static_cast<std::size_t>(o + 16) & t_rmask].d_ov_cnt;
                                if (mq1 && no_ov16) fast_cov_only += 16;
                                emit_g64(g, g + 16, 0u); k += 16; continue;
                            }
                            if (mq20 && no_ov16 && qual8_ge<20>(qw0) && qual8_ge<20>(qw1) && match16_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                const int64_t o = g - start0;
                                ++ring[static_cast<std::size_t>(o) & t_rmask].d_q20_int;
                                --ring[static_cast<std::size_t>(o + 16) & t_rmask].d_q20_int;
                                fast_bases += 16; emit_g64(g, g + 16, 0u); k += 16; continue;
                            }
                        }
                        for (int j = 0; j < 16; ++j) do_scalar(g + j, qidx + j);
                        k += 16;
                    }
                }
                for (; k < k_e; ++k) do_scalar(rp + k, qp + static_cast<int32_t>(k));
                for (int64_t k2 = k_e; k2 < k_lim; ++k2) {
                    const int64_t g = rp + k2;
                    if (g >= cal_rs0 && g < cal_rs_end) {
                        const int rb = static_cast<int>(ref_idx_p[g - rs0]);
                        const int qb = seq4_to_idx(bam_seqi(seq, qp + static_cast<int32_t>(k2)));
                        if (rb >= 0 && qb >= 0 && rb != qb) ++nm_tot;
                    }
                }
                rp += ln; qp += ln;
            } else if (op == BAM_CINS) {
                nm_tot += ln;
                const int64_t anc = rp - 1;
                if (mq >= 30 && anc >= start0 && anc < end0 && !(has_ov && anc >= ov_s && anc < ov_e)) {
                    int bq_sum = 0;
                    for (int j = 0; j < ln && qp + j < qlen; ++j) bq_sum += bam_bq_at(qual, qp + j, qlen, has_qual);
                    if (ln > 0 && bq_sum / ln >= 30) {
                        CalTumorSlot& s = ring[static_cast<std::size_t>(anc - start0) & t_rmask];
                        if (ln == 1) { if (s.ins < 65535) ++s.ins; } else { if (s.ins_long < 65535) ++s.ins_long; }
                    }
                }
                qp += ln;
            } else if (op == BAM_CDEL) {
                nm_tot += ln;
                const int64_t anc = rp - 1;
                const int anc_bq = (qp > 0) ? bam_bq_at(qual, qp - 1, qlen, has_qual) : 0;
                if (mq >= 30 && anc_bq >= 30 && anc >= start0 && anc < end0 && !(has_ov && anc >= ov_s && anc < ov_e)) {
                    CalTumorSlot& s = ring[static_cast<std::size_t>(anc - start0) & t_rmask];
                    if (ln == 1) { if (s.del < 65535) ++s.del; } else { if (s.del_long < 65535) ++s.del_long; }
                }
                rp += ln;
            } else if (op == BAM_CSOFT_CLIP) { qp += ln; }
            else if (op == BAM_CREF_SKIP) { rp += ln; }
        }
        if (fast_bases + fast_cov_only > 0) s_out.t_cov_dpsum += fast_bases + fast_cov_only;
        const uint64_t bg_add = fast_bases + fast_ov_bases;
        if (bg_add > 0) {
            s_out.bg_ref_tot += bg_add;
            if (f1r2) s_out.bg_ref_f1r2 += bg_add;
            if (!is_rev) s_out.bg_ref_fwd += bg_add;
        }
        const uint8_t nm_ref_bit = (nm_tot >= 4) ? 32u : 0u;
        const uint8_t nm_mm_bit = (nm_tot >= 5) ? 32u : 0u;
        for (int ei = 0; ei < n_ev; ++ei) {
            const uint16_t ev = ev_ptr[ei];
            if (ev & 64u) s_out.mm_feat_hist[(ev & 31u) | nm_mm_bit] += 1;
            else s_out.ref_feat_hist[(ev & 31u) | nm_ref_bit] += 1;
        }
    }

    void grow_n_ring(int64_t need_off) {
        if (!n_init || need_off < n_flush + static_cast<int64_t>(n_rsz) - 2) return;
        std::size_t nsz = n_rsz;
        while (static_cast<int64_t>(nsz) <= need_off - n_flush + 2) nsz <<= 1;
        std::vector<CalNormalSlot> nr(nsz, CalNormalSlot{});
        const std::size_t nmask = nsz - 1;
        for (int64_t off = n_flush; off < n_flush + static_cast<int64_t>(n_rsz); ++off) {
            nr[static_cast<std::size_t>(off) & nmask] = sc->cal_n_ring[static_cast<std::size_t>(off) & n_rmask];
        }
        sc->cal_n_ring.swap(nr);
        n_rsz = nsz; n_rmask = nmask;
    }

    void flush_n_to(int64_t target) {
        if (!n_init) return;
        if (target > L) target = L;
        static const auto kBiSnv = []() {
            std::array<uint8_t, 1001> t{};
            const double log25 = std::log(25.0), log_span = std::log(1000.0) - log25;
            for (int d = 25; d <= 1000; ++d) t[static_cast<std::size_t>(d)] = static_cast<uint8_t>(std::clamp(static_cast<int>(((std::log(static_cast<double>(d)) - log25) / log_span) * CalStats::kRtbbBins), 0, CalStats::kRtbbBins - 1));
            return t;
        }();
        static const auto kBiInd = []() {
            std::array<uint8_t, 1001> t{};
            const double log15 = std::log(15.0), log_span_ind = std::log(1000.0) - log15;
            for (int d = 15; d <= 1000; ++d) t[static_cast<std::size_t>(d)] = static_cast<uint8_t>(std::clamp(static_cast<int>(((std::log(static_cast<double>(d)) - log15) / log_span_ind) * CalStats::kRtbbBins), 0, CalStats::kRtbbBins - 1));
            return t;
        }();
        CalNormalSlot* __restrict__ ring = sc->cal_n_ring.data();
        CalStats& s_out = *st;
        for (; n_flush < target; ++n_flush) {
            CalNormalSlot& s = ring[static_cast<std::size_t>(n_flush) & n_rmask];
            cur_n_ref += s.d_ref30_int; cur_n_end += s.d_ref30_end; cur_n_ov += s.d_ov_cnt;
            const int rb = static_cast<int>(ref_idx_p[ref_off0 + n_flush]);
            if (rb >= 0) {
                const uint32_t add_r = static_cast<uint32_t>(cur_n_ref);
                const uint32_t add_end = static_cast<uint32_t>(cur_n_end);
                const uint32_t int_alt = static_cast<uint32_t>(s.int_cnt[0]) + s.int_cnt[1] + s.int_cnt[2] + s.int_cnt[3] - s.int_cnt[rb];
                const uint32_t idp = sat16(s.int_cnt[rb] + add_r) + int_alt;
                const std::size_t u = static_cast<std::size_t>(n_flush);
                if (idp >= 25u && idp <= 1000u) {
                    const int rbin_cached = static_cast<int>(rb1_p[u]);
                    const int bi = static_cast<int>(kBiSnv[idp]);
                    if (rbin_cached == 0) {
                        s_out.n_rtbb_dpsum[bi] += idp; s_out.n_rtbb_sites[bi] += 1;
                        for (int a = 0; a < 4; ++a) if (a != rb && s.int_cnt[a] < 4u) s_out.n_rtbb_hist[bi][s.int_cnt[a]] += 1;
                    } else {
                        const int ridx = rbin_cached - 1;
                        s_out.n_rtbb_rsnv_dpsum[ridx][bi] += idp; s_out.n_rtbb_rsnv_sites[ridx][bi] += 1;
                        for (int a = 0; a < 4; ++a) if (a != rb && s.int_cnt[a] < 4u) s_out.n_rtbb_rsnv_hist[ridx][bi][s.int_cnt[a]] += 1;
                    }
                }
                const uint32_t idp_n_all = sat16(s.ind_dp + add_r + add_end);
                if (idp_n_all >= 15u && idp_n_all <= 1000u) {
                    const int rbin_i = static_cast<int>(rb4_p[u]);
                    const int bi_i = static_cast<int>(kBiInd[idp_n_all]);
                    s_out.n_rtbb_ind_dpsum[rbin_i][bi_i] += idp_n_all; s_out.n_rtbb_ind_sites[rbin_i][bi_i] += 1;
                    if (s.ins < static_cast<uint32_t>(CalStats::kRtbbIndK)) s_out.n_rtbb_ins_hist[rbin_i][bi_i][s.ins] += 1;
                    if (s.del < static_cast<uint32_t>(CalStats::kRtbbIndK)) s_out.n_rtbb_del_hist[rbin_i][bi_i][s.del] += 1;
                }
                const uint32_t nref = sat16(s.cnt[rb] + add_r + add_end + static_cast<uint32_t>(cur_n_ov));
                const uint32_t alt = static_cast<uint32_t>(s.cnt[0]) + s.cnt[1] + s.cnt[2] + s.cnt[3] - s.cnt[rb];
                const uint32_t dp = nref + alt;
                if (dp >= 10u && alt * 20u < dp * 3u) {
                    s_out.n_ref_tot[rb] += nref;
                    for (int a = 0; a < 4; ++a) if (a != rb) s_out.n_err_tot[sub_idx(rb, a)] += s.cnt[a];
                    if (idp_n_all >= 10u && static_cast<uint32_t>(s.ins) * 5u < idp_n_all && static_cast<uint32_t>(s.del) * 5u < idp_n_all) {
                        const int rbin_i = static_cast<int>(rb4_p[u]);
                        s_out.n_hp_tot[rbin_i] += idp_n_all; s_out.n_hp_ins[rbin_i] += s.ins; s_out.n_hp_del[rbin_i] += s.del;
                    }
                }
            }
            s = CalNormalSlot{};
        }
    }

    void add_normal_read(const bam1_t* b, int nmq, int64_t rend) {
        if (!n_init || nmq < 25) return;
        const int64_t rstart = b->core.pos;
        if (rstart >= end0) return;
        const int32_t qlen = b->core.l_qseq;
        if (qlen <= 0) return;
        const uint16_t fl = b->core.flag;
        if ((fl & BAM_FPROPER_PAIR) && b->core.mtid == b->core.tid && b->core.isize > 0
            && b->core.isize < CalStats::kIsizeBins * CalStats::kIsizeBinWidth
            && rstart >= start0 && rstart < end0) {
            ++st->n_isize_hist[static_cast<std::size_t>(b->core.isize / CalStats::kIsizeBinWidth)];
        }
        const int64_t off_s = rstart - start0;
        if (off_s - n_flush >= 1024) flush_n_to(off_s);
        const int64_t off_e = std::min(L, rend - start0);
        if (off_e >= n_flush + static_cast<int64_t>(n_rsz) - 2) {
            if (off_s > n_flush) flush_n_to(off_s);
            grow_n_ring(off_e);
        }
        int64_t ov_s = -1, ov_e = -1;
        if ((fl & BAM_FREAD2) && (fl & BAM_FPROPER_PAIR) && b->core.mtid == b->core.tid) { ov_s = b->core.mpos; ov_e = ov_s + qlen; }
        const bool has_ov = (ov_s >= 0 && rend > ov_s && rstart < ov_e);
        const uint8_t* __restrict__ seq = bam_get_seq(b);
        const uint8_t* __restrict__ qual = bam_get_qual(b);
        const bool has_qual = bam_has_qual(qual, qlen);
        const bool nmq30_q = has_qual && (nmq >= 30);
        const int32_t qm1 = qlen - 1;
        CalNormalSlot* __restrict__ ring = sc->cal_n_ring.data();
        auto do_n_scalar = [&](int64_t g, int32_t qidx) {
            const int bq = has_qual ? ((qual[qidx] == 0xff) ? 0 : static_cast<int>(qual[qidx])) : 0;
            if (!has_qual || bq >= 20) {
                const int qb = seq4_to_idx(bam_seqi(seq, qidx));
                if (qb >= 0) {
                    CalNormalSlot& s = ring[static_cast<std::size_t>(g - start0) & n_rmask];
                    if (s.cnt[qb] < 65535) ++s.cnt[qb];
                    if (nmq30_q && bq >= 30 && !(has_ov && g >= ov_s && g < ov_e)) {
                        if (s.ind_dp < 65535) ++s.ind_dp;
                        if (qidx >= 12 && qm1 - qidx >= 12 && s.int_cnt[qb] < 65535) ++s.int_cnt[qb];
                    }
                }
            }
        };
        const uint32_t* __restrict__ cigar = bam_get_cigar(b);
        const uint32_t nc = b->core.n_cigar;
        int64_t rp = rstart; int32_t qp = 0;
        for (uint32_t ci = 0; ci < nc; ++ci) {
            const int op = bam_cigar_op(cigar[ci]);
            const int ln = bam_cigar_oplen(cigar[ci]);
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                const int64_t k_lim = std::min<int64_t>(ln, std::max<int32_t>(0, qlen - qp));
                const int64_t k_s = std::clamp<int64_t>(start0 - rp, 0, k_lim);
                const int64_t k_e = std::clamp<int64_t>(end0 - rp, k_s, k_lim);
                int64_t k = k_s;
                auto scan_n_span = [&](int64_t k_lim_s, bool is_interior) {
                    while (k < k_lim_s && ((qp + k) & 1)) { do_n_scalar(rp + k, qp + static_cast<int32_t>(k)); ++k; }
                    int64_t run_s = -1, ov_s_run = -1;
                    auto close_nr = [&](int64_t oe) {
                        if (run_s >= 0) {
                            if (is_interior) { ++ring[static_cast<std::size_t>(run_s) & n_rmask].d_ref30_int; --ring[static_cast<std::size_t>(oe) & n_rmask].d_ref30_int; }
                            else { ++ring[static_cast<std::size_t>(run_s) & n_rmask].d_ref30_end; --ring[static_cast<std::size_t>(oe) & n_rmask].d_ref30_end; }
                            run_s = -1;
                        }
                    };
                    auto close_no = [&](int64_t oe) {
                        if (ov_s_run >= 0) { ++ring[static_cast<std::size_t>(ov_s_run) & n_rmask].d_ov_cnt; --ring[static_cast<std::size_t>(oe) & n_rmask].d_ov_cnt; ov_s_run = -1; }
                    };
                    auto try_n8 = [&](int64_t g, int32_t qidx, uint64_t qw) -> bool {
                        if ((!has_ov || g + 8 <= ov_s || g >= ov_e) && qual8_ge<30>(qw) && match8_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                            close_no(g - start0); if (run_s < 0) { run_s = g - start0; } return true;
                        }
                        if (has_ov && g >= ov_s && g + 8 <= ov_e && qual8_ge<20>(qw) && match8_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                            close_nr(g - start0); if (ov_s_run < 0) { ov_s_run = g - start0; } return true;
                        }
                        return false;
                    };
                    while (k + 16 <= k_lim_s) {
                        const int32_t qidx = qp + static_cast<int32_t>(k); const int64_t g = rp + k;
                        const uint64_t qw0 = load_u64_unaligned(qual + qidx);
                        const uint64_t qw1 = load_u64_unaligned(qual + qidx + 8);
                        if ((!has_ov || g + 16 <= ov_s || g >= ov_e) && qual8_ge<30>(qw0) && qual8_ge<30>(qw1) && match16_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                            close_no(g - start0); if (run_s < 0) { run_s = g - start0; } k += 16; continue;
                        }
                        if (has_ov && g >= ov_s && g + 16 <= ov_e && qual8_ge<20>(qw0) && qual8_ge<20>(qw1) && match16_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                            close_nr(g - start0); if (ov_s_run < 0) { ov_s_run = g - start0; } k += 16; continue;
                        }
                        if (!try_n8(g, qidx, qw0)) { close_nr(g - start0); close_no(g - start0); for (int j = 0; j < 8; ++j) do_n_scalar(g + j, qidx + j); }
                        if (!try_n8(g + 8, qidx + 8, qw1)) { close_nr(g + 8 - start0); close_no(g + 8 - start0); for (int j = 8; j < 16; ++j) do_n_scalar(g + j, qidx + j); }
                        k += 16;
                    }
                    if (k + 8 <= k_lim_s) { const int32_t qidx = qp + static_cast<int32_t>(k); if (try_n8(rp + k, qidx, load_u64_unaligned(qual + qidx))) k += 8; }
                    if (k + 4 <= k_lim_s) {
                        const int32_t qidx = qp + static_cast<int32_t>(k); const int64_t g = rp + k;
                        if ((!has_ov || g + 4 <= ov_s || g >= ov_e) && qual4_ge<30>(qual + qidx) && match4_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                            close_no(g - start0); if (run_s < 0) { run_s = g - start0; } k += 4;
                        }
                    }
                    close_nr(rp + k - start0); close_no(rp + k - start0);
                    while (k < k_lim_s) { do_n_scalar(rp + k, qp + static_cast<int32_t>(k)); ++k; }
                };
                if (nmq30_q && k_e - k_s >= 4) {
                    const int64_t k_int_s = std::clamp<int64_t>(12 - qp, k_s, k_e);
                    const int64_t k_int_e = std::clamp<int64_t>(qm1 - 12 + 1 - qp, k_int_s, k_e);
                    if (k < k_int_s) scan_n_span(k_int_s, false);
                    if (k < k_int_e) scan_n_span(k_int_e, true);
                    if (k < k_e) scan_n_span(k_e, false);
                } else if (has_qual && k_e - k_s >= 16) {
                    if ((qp + k) & 1) { do_n_scalar(rp + k, qp + static_cast<int32_t>(k)); ++k; }
                    int64_t ov_s_run = -1;
                    while (k + 16 <= k_e) {
                        const int32_t qidx = qp + static_cast<int32_t>(k); const int64_t g = rp + k;
                        const uint64_t qw0 = load_u64_unaligned(qual + qidx);
                        const uint64_t qw1 = load_u64_unaligned(qual + qidx + 8);
                        if (qual8_ge<20>(qw0) && qual8_ge<20>(qw1) && match16_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                            if (ov_s_run < 0) { ov_s_run = g - start0; } k += 16; continue;
                        }
                        if (ov_s_run >= 0) { ++ring[static_cast<std::size_t>(ov_s_run) & n_rmask].d_ov_cnt; --ring[static_cast<std::size_t>(g - start0) & n_rmask].d_ov_cnt; ov_s_run = -1; }
                        for (int j = 0; j < 16; ++j) do_n_scalar(g + j, qidx + j);
                        k += 16;
                    }
                    if (ov_s_run >= 0) { ++ring[static_cast<std::size_t>(ov_s_run) & n_rmask].d_ov_cnt; --ring[static_cast<std::size_t>(rp + k - start0) & n_rmask].d_ov_cnt; }
                }
                for (; k < k_e; ++k) do_n_scalar(rp + k, qp + static_cast<int32_t>(k));
                rp += ln; qp += ln;
            } else if (op == BAM_CINS) {
                const int64_t anc = rp - 1;
                if (nmq >= 30 && anc >= start0 && anc < end0 && !(has_ov && anc >= ov_s && anc < ov_e)) {
                    int bq_sum = 0;
                    for (int j = 0; j < ln && qp + j < qlen; ++j) bq_sum += bam_bq_at(qual, qp + j, qlen, has_qual);
                    if (ln > 0 && bq_sum / ln >= 30) { CalNormalSlot& s = ring[static_cast<std::size_t>(anc - start0) & n_rmask]; if (s.ins < 65535) ++s.ins; }
                }
                qp += ln;
            } else if (op == BAM_CDEL) {
                const int64_t anc = rp - 1;
                const int anc_bq = (qp > 0) ? bam_bq_at(qual, qp - 1, qlen, has_qual) : 0;
                if (nmq >= 30 && anc_bq >= 30 && anc >= start0 && anc < end0 && !(has_ov && anc >= ov_s && anc < ov_e)) {
                    CalNormalSlot& s = ring[static_cast<std::size_t>(anc - start0) & n_rmask]; if (s.del < 65535) ++s.del;
                }
                rp += ln;
            } else if (op == BAM_CSOFT_CLIP) { qp += ln; }
            else if (op == BAM_CREF_SKIP) { rp += ln; }
        }
    }

    void finish() {
        flush_t_to(L);
        flush_n_to(L);
        CalStats& s_out = *st;
        if (!mi_sample.empty()) {
            std::sort(mi_sample.begin(), mi_sample.end());
            std::size_t i = 0;
            while (i < mi_sample.size()) {
                std::size_t j = i + 1;
                while (j < mi_sample.size() && mi_sample[j].first == mi_sample[i].first) ++j;
                bool ha = false, hb = false;
                for (std::size_t k = i; k < j; ++k) { if (mi_sample[k].second == 1) ha = true; else if (mi_sample[k].second == 2) hb = true; }
                if (ha && hb) s_out.n_dup_pairs += 1; else s_out.n_ss_mols += 1;
                i = j;
            }
        }
        if (!dup_probes.empty()) {
            LocusCollapsed lc;
            for (auto& kv : dup_probes) {
                int rb = static_cast<int>(ref_idx_p[kv.first - rs0]);
                if (rb < 0) continue;
                collapse_observations(kv.second, 4, lc);
                if (lc.n_dup_tot <= 0) continue;
                s_out.dup_site_pairs += static_cast<uint64_t>(lc.n_dup_tot);
                s_out.dup_site_disc += static_cast<uint64_t>(lc.disc_alleles.size() / 2);
                int d_alt[4] = {0, 0, 0, 0};
                for (const auto& o : lc.obs) if (o.is_duplex && o.allele != rb && o.allele >= 0 && o.allele < 4) d_alt[o.allele]++;
                for (int a = 0; a < 4; ++a) if (a != rb && d_alt[a] == 1) s_out.dup_site_alt_bg += 1;
            }
        }
    }
};

inline void calibrate_chunk(
    ThreadHandles& h,
    const Interval& iv,
    CalStats& st
) {
    int tid = sam_hdr_name2tid(h.th.get(), iv.chrom.c_str());
    if (tid < 0 || iv.end0 <= iv.start0) return;
    HtsItrPtr itr(sam_itr_queryi(h.ti.get(), tid, static_cast<hts_pos_t>(iv.start0), static_cast<hts_pos_t>(iv.end0)));
    if (!itr) return;
    const int ntid = (h.nf && h.ni) ? sam_hdr_name2tid(h.nh.get(), iv.chrom.c_str()) : -1;
    HtsItrPtr nitr(ntid >= 0 ? sam_itr_queryi(h.ni.get(), ntid, static_cast<hts_pos_t>(iv.start0), static_cast<hts_pos_t>(iv.end0)) : nullptr);
    // htslib CRAM iterators populate is_cram=1 with off==nullptr/n_off==0; never skip them.
    const bool t_has = itr->is_cram || (itr->off != nullptr && itr->n_off > 0);
    const bool n_has = nitr && (nitr->is_cram || (nitr->off != nullptr && nitr->n_off > 0));
    if (!t_has && !n_has) return;
    constexpr int64_t kPad = 256;
    const int64_t rs0 = std::max<int64_t>(0, iv.start0 - kPad);
    fetch_ref_and_idx(h.fai.get(), iv.chrom, rs0, iv.end0 + kPad, h.sc.ref, h.sc.ref_idx);
    build_ref_packed(h.sc.ref, h.sc.ref_p0, h.sc.ref_p1);
    ChunkCalState cal;
    cal.init(h.sc, st, iv.start0, iv.end0, rs0, ntid >= 0);
    bam1_t* b = h.b.get();
    {
        while (safe_sam_itr_next(h.tf.get(), itr.get(), b) >= 0) {
            const uint16_t fl = b->core.flag;
            if (fl & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY)) continue;
            bool has_mi = false; Hash128 mih{}; uint8_t mis = 0;
            const bool want_mq = (b->core.qual != 0);
            FastAuxTags tags = want_mq ? scan_bam_aux_fast<true, true>(b) : scan_bam_aux_fast<true, false>(b);
            decode_umi_from_aux(tags, has_mi, mih, mis);
            if (!has_mi && (fl & BAM_FDUP)) continue;
            const int mq = want_mq ? effective_mapq_from_aux(b, tags.as, tags.xs) : 0;
            cal.add_tumor_read(b, has_mi, mih, mis, mq);
        }
    }
    if (ntid >= 0) {
        while (nitr && safe_sam_itr_next(h.nf.get(), nitr.get(), b) >= 0) {
            const uint16_t fl = b->core.flag;
            if (fl & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY)) continue;
            if (b->core.qual < 25) continue;
            int nmq = 0;
            if (fl & BAM_FDUP) {
                FastAuxTags tags = scan_bam_aux_fast<true, true>(b);
                bool has_mi = false; Hash128 mih{}; uint8_t mis = 0;
                decode_umi_from_aux(tags, has_mi, mih, mis);
                if (!has_mi) continue;
                nmq = effective_mapq_from_aux(b, tags.as, tags.xs);
            } else {
                nmq = effective_mapq(b);
            }
            if (nmq < 25) continue;
            const uint32_t* cig = bam_get_cigar(b);
            const uint32_t nc = b->core.n_cigar;
            const int64_t rend = (nc == 1 && (bam_cigar_op(cig[0]) == BAM_CMATCH || bam_cigar_op(cig[0]) == BAM_CEQUAL || bam_cigar_op(cig[0]) == BAM_CDIFF))
                ? (b->core.pos + bam_cigar_oplen(cig[0])) : bam_endpos(b);
            cal.add_normal_read(b, nmq, rend);
        }
    }
    cal.finish();
}

inline ChannelModel fit_channel_model(const CalStats& st, const std::vector<CalStats>* cal_parts = nullptr) {
    ChannelModel ch;
    ch.has_umi = (st.n_reads > 0 && st.n_reads_mi * 20 >= st.n_reads);
    ch.tumor_no_qual = (st.n_reads_seq > 0 && st.n_reads_no_qual == st.n_reads_seq);
    ch.cal_dup_pairs = st.n_dup_pairs;
    ch.cal_ss_mols = st.n_ss_mols;
    ch.cal_disc_pairs = st.dup_site_disc;
    ch.duplex_detected = ch.has_umi && (st.n_dup_pairs >= 20) && (st.n_dup_pairs * 20 >= st.n_dup_pairs + st.n_ss_mols);
    if (st.bg_ref_tot > 0) {
        ch.bg_f1r2 = static_cast<double>(st.bg_ref_f1r2 + 5) / static_cast<double>(st.bg_ref_tot + 10);
        ch.bg_fwd = static_cast<double>(st.bg_ref_fwd + 5) / static_cast<double>(st.bg_ref_tot + 10);
    }

    // Exact 2-component (Right-Truncated Beta-Binomial + pi_germ * Bin(n, 0.5)) MAP on k=0..3
    // computed strictly on the matched normal (interior ed >= 12, unique rep_bin == 0, overlap-deduped),
    // so kappa_sub / kappa_n are 100% invariant to tumor LOH and purity, with no null-tail trimming.
    // When multiple calibration chunks are supplied, pool them via Student-t4 profile-deviance IRLS
    // initialized at the site-count-weighted median (50% breakdown point) so pericentromeric or
    // subtelomeric outlier chunks cannot drag kappa_sub down across an entire interval.
    double kap_sub_hat = kRtbbPriorKappa;
    double kap_n_hat = 0.6 * kRtbbPriorKappa;
    {
        const double pi_g = ch.pi_germ_het / 3.0;
        const double log_1mp = std::log1p(-pi_g);
        const double log_pg = std::log(pi_g);
        const double lkap0 = std::log(kRtbbPriorKappa);
        const double lmu0 = std::log(6e-5);
        const double lmu_lo = std::log(2e-6), lmu_hi = std::log(1e-2);
        const double lmu_glo = std::log(5e-6), lmu_ghi = std::log(5e-3);
        const double lkap_lo = std::log(150.0), lkap_hi = std::log(40000.0);

        struct WtRtbb {
            double hist[CalStats::kRtbbBins][4]{};
            double dpsum[CalStats::kRtbbBins]{};
            double sites[CalStats::kRtbbBins]{};
            int bin_n[CalStats::kRtbbBins]{};
            double bin_lg[CalStats::kRtbbBins][4]{};
            double tot_sites = 0.0;
            void finalize(double log_pg_v) {
                tot_sites = 0.0;
                for (int bi = 0; bi < CalStats::kRtbbBins; ++bi) {
                    tot_sites += sites[bi];
                    if (sites[bi] <= 0.0) { bin_n[bi] = 0; continue; }
                    int n = static_cast<int>(std::llround(dpsum[bi] / sites[bi]));
                    bin_n[bi] = std::max(1, n);
                    for (int k = 0; k < 4; ++k) bin_lg[bi][k] = log_pg_v + log_binom_pmf(k, bin_n[bi], 0.5);
                }
            }
        };

        auto from_cal = [&](const CalStats& cs) -> WtRtbb {
            WtRtbb w;
            for (int bi = 0; bi < CalStats::kRtbbBins; ++bi) {
                w.sites[bi] = static_cast<double>(cs.n_rtbb_sites[bi]);
                w.dpsum[bi] = static_cast<double>(cs.n_rtbb_dpsum[bi]);
                for (int k = 0; k < 4; ++k) w.hist[bi][k] = static_cast<double>(cs.n_rtbb_hist[bi][k]);
            }
            w.finalize(log_pg);
            return w;
        };

        auto eval_ll = [&](const WtRtbb& w, double lmu, double lkap, double prior_w) -> double {
            double mu = std::exp(lmu);
            double kap = std::exp(lkap);
            const double tiny = 1e-300;
            double a_r = kap * mu;
            double b_r = kap * (1.0 - mu);
            double a = (std::isfinite(a_r) && a_r > tiny) ? a_r : tiny;
            double b = (std::isfinite(b_r) && b_r > tiny) ? b_r : tiny;
            double ab = a + b;
            double lg_a = std::lgamma(a);
            double lg_b = std::lgamma(b);
            double lg_ab = std::lgamma(ab);
            double z_k = (lkap - lkap0) / kRtbbPriorSigma;
            double z_m = (lmu - lmu0) / 2.0;
            double ll = prior_w * (-0.5 * z_k * z_k - 0.5 * z_m * z_m);
            for (int bi = 0; bi < CalStats::kRtbbBins; ++bi) {
                if (w.sites[bi] <= 0.0) continue;
                int n = w.bin_n[bi];
                double t3 = std::lgamma(static_cast<double>(n) + ab) - lg_ab;
                double lp[4];
                for (int k = 0; k < 4; ++k) {
                    lp[k] = logsumexp2(log_1mp + log_betabinom_pre(k, n, a, b, ab, lg_a, lg_b, lg_ab, t3), w.bin_lg[bi][k]);
                }
                double lz = logsumexp_arr(lp, 4);
                for (int k = 0; k < 4; ++k) {
                    if (w.hist[bi][k] > 0.0) ll += w.hist[bi][k] * (lp[k] - lz);
                }
            }
            return ll;
        };

        auto fit_2d = [&](const WtRtbb& w, double& best_lmu, double& best_lkap) {
            double best_ll = kNegInf;
            best_lmu = std::log(5e-5);
            best_lkap = lkap0;
            for (int im = 0; im <= 36; ++im) {
                double lmu = lmu_glo + static_cast<double>(im) * ((lmu_ghi - lmu_glo) / 36.0);
                for (int ik = 0; ik <= 32; ++ik) {
                    double lkap = lkap_lo + static_cast<double>(ik) * ((lkap_hi - lkap_lo) / 32.0);
                    double v = eval_ll(w, lmu, lkap, 1.0);
                    if (v > best_ll) { best_ll = v; best_lmu = lmu; best_lkap = lkap; }
                }
            }
            double sm = 0.20, sk = 0.20;
            for (int r = 0; r < 6; ++r) {
                for (int dm = -1; dm <= 1; ++dm) {
                    for (int dk = -1; dk <= 1; ++dk) {
                        if (dm == 0 && dk == 0) continue;
                        double cm = std::clamp(best_lmu + dm * sm, lmu_lo, lmu_hi);
                        double ck = std::clamp(best_lkap + dk * sk, lkap_lo, lkap_hi);
                        double v = eval_ll(w, cm, ck, 1.0);
                        if (v > best_ll) { best_ll = v; best_lmu = cm; best_lkap = ck; }
                    }
                }
                sm *= 0.5; sk *= 0.5;
            }
        };

        auto fit_mu_1d = [&](const WtRtbb& w, double lmu_init, double lkap) -> double {
            double bm = std::clamp(lmu_init, lmu_lo, lmu_hi);
            double bv = eval_ll(w, bm, lkap, 1.0);
            double step = 0.25;
            for (int r = 0; r < 8; ++r) {
                for (int d : {-1, 1}) {
                    double cm = std::clamp(bm + d * step, lmu_lo, lmu_hi);
                    double cv = eval_ll(w, cm, lkap, 1.0);
                    if (cv > bv) { bv = cv; bm = cm; }
                }
                step *= 0.5;
            }
            return bm;
        };

        auto profile_deviance = [&](const WtRtbb& w, double lmu_c, double lkap) -> double {
            double mu = std::exp(lmu_c);
            double kap = std::exp(lkap);
            double a = kap * mu;
            double b = kap * (1.0 - mu);
            double obs[4] = {0.0, 0.0, 0.0, 0.0};
            double exp_c[4] = {0.0, 0.0, 0.0, 0.0};
            for (int bi = 0; bi < CalStats::kRtbbBins; ++bi) {
                if (w.sites[bi] <= 0.0) continue;
                double m_bi = w.hist[bi][0] + w.hist[bi][1] + w.hist[bi][2] + w.hist[bi][3];
                if (m_bi <= 0.0) continue;
                int n = w.bin_n[bi];
                double lp[4];
                for (int k = 0; k < 4; ++k) {
                    lp[k] = logsumexp2(log_1mp + log_betabinom(k, n, a, b), w.bin_lg[bi][k]);
                }
                double lz = logsumexp_arr(lp, 4);
                for (int k = 0; k < 4; ++k) {
                    obs[k] += w.hist[bi][k];
                    exp_c[k] += m_bi * std::exp(lp[k] - lz);
                }
            }
            double dev = 0.0;
            for (int k = 0; k < 4; ++k) {
                if (obs[k] > 0.0) {
                    dev += 2.0 * obs[k] * std::log(obs[k] / std::max(exp_c[k], 1e-12));
                }
            }
            return std::max(0.0, dev);
        };

        std::vector<WtRtbb> valid_chunks;
        if (cal_parts) {
            for (const auto& cp : *cal_parts) {
                uint64_t cs = 0;
                for (int bi = 0; bi < CalStats::kRtbbBins; ++bi) cs += cp.n_rtbb_sites[bi];
                if (cs >= kMinCalChunkSites) valid_chunks.push_back(from_cal(cp));
            }
        }

        if (valid_chunks.size() >= 3) {
            const size_t nc = valid_chunks.size();
            std::vector<double> c_lmu(nc), c_lkap(nc);
            std::vector<std::pair<double, double>> kap_wt(nc);
            double tot_wt = 0.0;
            for (size_t i = 0; i < nc; ++i) {
                fit_2d(valid_chunks[i], c_lmu[i], c_lkap[i]);
                kap_wt[i] = {c_lkap[i], valid_chunks[i].tot_sites};
                tot_wt += valid_chunks[i].tot_sites;
            }
            std::sort(kap_wt.begin(), kap_wt.end());
            double acc_w = 0.0;
            double cur_lkap = kap_wt[nc / 2].first;
            for (const auto& kv : kap_wt) {
                acc_w += kv.second;
                if (acc_w >= 0.5 * tot_wt) { cur_lkap = kv.first; break; }
            }
            double cur_lmu = lmu0;
            // Student-t4 IRLS over per-chunk profile deviance (df_cells = 2 after profiling mu_c and total)
            for (int it = 0; it < 10; ++it) {
                WtRtbb pooled;
                for (size_t i = 0; i < nc; ++i) {
                    double lm_i = fit_mu_1d(valid_chunks[i], c_lmu[i], cur_lkap);
                    double dev = profile_deviance(valid_chunks[i], lm_i, cur_lkap);
                    double wc = std::min(1.0, (kRtbbChunkDf + 2.0) / (kRtbbChunkDf + dev));
                    for (int bi = 0; bi < CalStats::kRtbbBins; ++bi) {
                        pooled.sites[bi] += wc * valid_chunks[i].sites[bi];
                        pooled.dpsum[bi] += wc * valid_chunks[i].dpsum[bi];
                        for (int k = 0; k < 4; ++k) pooled.hist[bi][k] += wc * valid_chunks[i].hist[bi][k];
                    }
                }
                pooled.finalize(log_pg);
                if (pooled.tot_sites <= 0.0) break;
                double next_lmu = cur_lmu, next_lkap = cur_lkap;
                fit_2d(pooled, next_lmu, next_lkap);
                double diff = std::abs(next_lkap - cur_lkap);
                cur_lmu = next_lmu;
                cur_lkap = next_lkap;
                if (diff < 1e-3) break;
            }
            double k_mle = std::exp(cur_lkap);
            kap_sub_hat = std::clamp(k_mle, kMinKappaSub, kMaxKappaSub);
            kap_n_hat = std::clamp(0.6 * k_mle, kMinKappaN, kMaxKappaN);
        } else {
            WtRtbb pooled = from_cal(st);
            if (pooled.tot_sites > 0.0) {
                double best_lmu = lmu0, best_lkap = lkap0;
                fit_2d(pooled, best_lmu, best_lkap);
                double k_mle = std::exp(best_lkap);
                kap_sub_hat = std::clamp(k_mle, kMinKappaSub, kMaxKappaSub);
                kap_n_hat = std::clamp(0.6 * k_mle, kMinKappaN, kMaxKappaN);
            }
        }
    }

    // Per-substitution orientation-resolved error rates & Beta-Binomial overdispersion
    for (int r = 0; r < 4; ++r) {
        double d1 = static_cast<double>(st.ref_f1r2[r]);
        double d2 = static_cast<double>(st.ref_f2r1[r]);
        double dn = static_cast<double>(st.n_ref_tot[r]);
        for (int a = 0; a < 4; ++a) {
            if (a == r) continue;
            int si = sub_idx(r, a);
            double e1 = (static_cast<double>(st.err_f1r2[si]) + 1.0) / (d1 + 10000.0);
            double e2 = (static_cast<double>(st.err_f2r1[si]) + 1.0) / (d2 + 10000.0);
            ch.eps_f1r2[si] = std::clamp(e1, 2.5e-5, 0.08);
            ch.eps_f2r1[si] = std::clamp(e2, 2.5e-5, 0.08);

            double en = (dn > 100.0)
                ? (static_cast<double>(st.n_err_tot[si]) + 1.0) / (dn + 10000.0)
                : 0.5 * (ch.eps_f1r2[si] + ch.eps_f2r1[si]);
            ch.eps_n[si] = std::clamp(en, 1.0e-4, 0.08);

            ch.kappa_sub[si] = kap_sub_hat;
            ch.kappa_n[si] = kap_n_hat;

            // Continuous orientation-damage prior boost (captures FFPE C>T/G>A and 8-oxoG G>T/C>A automatically)
            double min_e = std::min(ch.eps_f1r2[si], ch.eps_f2r1[si]);
            double ratio1 = ch.eps_f1r2[si] / std::max(min_e, 1e-4);
            double ratio2 = ch.eps_f2r1[si] / std::max(min_e, 1e-4);
            double exc1 = std::max(0.0, ch.eps_f1r2[si] - min_e);
            double exc2 = std::max(0.0, ch.eps_f2r1[si] - min_e);
            double base_lp = std::log(ch.pi_art_base);
            double boost1 = (d1 > 5000.0 && d2 > 5000.0)
                ? std::clamp(3.0 * std::log(std::max(1.0, ratio1)) + 1.5 * std::max(0.0, std::log10(std::max(1e-4, exc1) / 2e-4)), 0.0, 7.0)
                : 0.0;
            double boost2 = (d1 > 5000.0 && d2 > 5000.0)
                ? std::clamp(3.0 * std::log(std::max(1.0, ratio2)) + 1.5 * std::max(0.0, std::log10(std::max(1e-4, exc2) / 2e-4)), 0.0, 7.0)
                : 0.0;
            ch.log_prior_orient_f1r2[si] = base_lp + boost1;
            ch.log_prior_orient_f2r1[si] = base_lp + boost2;
        }
    }

    // Empirical read-end (0:0..3, 1:4..11, 2:>=12) error multipliers at q_eff >= 30 (monotone, shrunk toward {3.0, 1.4, 1.0})
    {
        const double int_tot = static_cast<double>(st.ed_tot[2]);
        const double int_err = static_cast<double>(st.ed_err[2]);
        const double base_r = (int_tot > 10000.0) ? std::max(3e-5, (int_err + 1.5) / (int_tot + 10000.0)) : 2e-4;
        const double ps_ed = 100000.0;
        double r0 = (static_cast<double>(st.ed_err[0]) + ps_ed * base_r * 3.0) / (static_cast<double>(st.ed_tot[0]) + ps_ed);
        double r1 = (static_cast<double>(st.ed_err[1]) + ps_ed * base_r * 1.4) / (static_cast<double>(st.ed_tot[1]) + ps_ed);
        double m1 = std::clamp(r1 / base_r, 1.0, 20.0);
        double m0 = std::clamp(r0 / base_r, m1, 20.0);
        ch.end_err_mult = {m0, m1, 1.0};
    }

    // Empirical interior q_eff-tier multipliers (30..34, 35..39, >=40) relative to pooled interior q_eff >= 30 mean,
    // plus empirical per-alt error rate for q_eff in 20..29.
    {
        const double q3_tot = static_cast<double>(st.bq_tot[1] + st.bq_tot[2] + st.bq_tot[3]);
        const double q3_err = static_cast<double>(st.bq_err[1] + st.bq_err[2] + st.bq_err[3]);
        const double base_q3 = (q3_tot > 10000.0) ? std::max(3e-5, (q3_err + 1.5) / (q3_tot + 10000.0)) : 2e-4;
        const double ps_bq = 100000.0;
        const double prior_m[3] = {2.5, 1.0, 0.6};
        double mults[3] = {1.0, 1.0, 1.0};
        for (int b = 0; b < 3; ++b) {
            double rb = (static_cast<double>(st.bq_err[b + 1]) + ps_bq * base_q3 * prior_m[b])
                      / (static_cast<double>(st.bq_tot[b + 1]) + ps_bq);
            mults[b] = std::clamp(rb / base_q3, 0.30, 25.0);
        }
        // Enforce monotone non-increasing error with higher base quality
        mults[1] = std::max(mults[1], mults[2]);
        mults[0] = std::max(mults[0], mults[1]);
        ch.bq_err_mult = {mults[0], mults[1], mults[2]};

        const double ps_q20 = 50000.0;
        double r20_tot = (static_cast<double>(st.bq_err[0]) + ps_q20 * 0.012)
                       / (static_cast<double>(st.bq_tot[0]) + ps_q20);
        ch.eps_q20 = std::clamp(r20_tot / 3.0, 2e-4, 0.05);
    }

    // Tandem-repeat-stratified SNV & indel calibration (0=unique, 1=mild, 2=moderate, 3=long STR/homopolymer)
    double base_snv_e = (st.rep_snv_tot[0] > 1000)
        ? std::max(2e-4, static_cast<double>(st.rep_snv_err[0] + 10) / static_cast<double>(st.rep_snv_tot[0] + 20000))
        : 6e-4;
    const double snv_m0[4] = {1.0, 2.0, 8.0, 25.0};
    // Conservative log-normal hyperprior centers for normal-only RT-BB MAP dispersion fitting.
    const double snv_k0[4] = {2500.0, 800.0, 60.0, 15.0};
    const double ind_p0_i[4] = {1.0e-5, 5.0e-5, 5.0e-4, 5.0e-3};
    const double ind_p0_d[4] = {1.2e-5, 6.0e-5, 6.0e-4, 6.0e-3};
    const double ind_k0_i[4] = {600.0, 140.0, 18.0, 5.0};
    const double ind_k0_d[4] = {550.0, 120.0, 16.0, 4.5};
    const double pseudo_rep[4] = {20000.0, 5000.0, 1500.0, 500.0};
    // Empirical indel Q30 error-rate floor (matched normal keeps a higher floor against single-read noise).
    constexpr double kIndelEpsFloor = 2.0e-6; // Empirical Q30 indel error floor (ablation: 1e-6/2e-6/5e-6).
    constexpr double kIndelEpsNormalFloor = 5.0e-5; // Matched-normal floor buffering single-read noise.
    const double pi_g_snv = ch.pi_germ_het / 3.0;
    const double pi_g_indel = 0.08 * ch.pi_germ_het;
    for (int h = 0; h < 4; ++h) {
        double stot = static_cast<double>(st.rep_snv_tot[h]);
        double ps = pseudo_rep[h];
        double er = (static_cast<double>(st.rep_snv_err[h]) + ps * base_snv_e * snv_m0[h]) / (stot + ps);
        ch.rep_snv_mult[h] = (h == 0) ? 1.0 : std::clamp(std::max(snv_m0[h] * 0.6, er / base_snv_e), 1.0, 80.0);
        if (h == 0 || h == 3) {
            // Bin 0 is covered by kappa_sub; bin 3 retains its conservative STR dispersion (15.0).
            ch.rep_snv_kappa[h] = snv_k0[h];
        } else {
            auto [mu_s, k_s] = fit_rtbb_map<CalStats::kRtbbBins>(
                st.n_rtbb_rsnv_hist[h - 1], st.n_rtbb_rsnv_dpsum[h - 1], st.n_rtbb_rsnv_sites[h - 1],
                pi_g_snv, base_snv_e * snv_m0[h] / 3.0, snv_k0[h], 1.0e-6, 0.25, 2.0, 40000.0, 1.0, 2.0);
            (void)mu_s;
            ch.rep_snv_kappa[h] = k_s;
        }

        double dt = static_cast<double>(st.hp_tot[h]);
        double ei = (static_cast<double>(st.hp_ins[h]) + ps * ind_p0_i[h]) / (dt + ps);
        double ed = (static_cast<double>(st.hp_del[h]) + ps * ind_p0_d[h]) / (dt + ps);
        double ei_l = (static_cast<double>(st.hp_ins_long[h]) + ps * ind_p0_i[h]) / (dt + ps);
        double ed_l = (static_cast<double>(st.hp_del_long[h]) + ps * ind_p0_d[h]) / (dt + ps);
        ch.eps_ins[h] = std::clamp(ei, kIndelEpsFloor, 0.25);
        ch.eps_del[h] = std::clamp(ed, kIndelEpsFloor, 0.30);
        ch.eps_ins_long[h] = std::clamp(ei_l, kIndelEpsFloor, 0.25);
        ch.eps_del_long[h] = std::clamp(ed_l, kIndelEpsFloor, 0.30);
        double dn = static_cast<double>(st.n_hp_tot[h]);
        ch.eps_ins_n[h] = (dn > 100.0)
            ? std::clamp((static_cast<double>(st.n_hp_ins[h]) + ps * ind_p0_i[h]) / (dn + ps), kIndelEpsNormalFloor, 0.25)
            : std::max(kIndelEpsNormalFloor, ch.eps_ins[h]);
        ch.eps_del_n[h] = (dn > 100.0)
            ? std::clamp((static_cast<double>(st.n_hp_del[h]) + ps * ind_p0_d[h]) / (dn + ps), kIndelEpsNormalFloor, 0.30)
            : std::max(kIndelEpsNormalFloor, ch.eps_del[h]);
        auto fi = fit_rtbb3_map<CalStats::kRtbbBins>(
            st.n_rtbb_ins_hist[h], st.n_rtbb_ind_dpsum[h], st.n_rtbb_ind_sites[h],
            pi_g_indel, ind_p0_i[h], ind_k0_i[h], 1.0e-7, 0.25, 0.5, 40000.0, 1.5, 2.5);
        auto fd = fit_rtbb3_map<CalStats::kRtbbBins>(
            st.n_rtbb_del_hist[h], st.n_rtbb_ind_dpsum[h], st.n_rtbb_ind_sites[h],
            pi_g_indel, ind_p0_d[h], ind_k0_d[h], 1.0e-7, 0.25, 0.5, 40000.0, 1.5, 2.5);
        ch.kappa_ins[h] = fi.kappa;
        ch.kappa_del[h] = fd.kappa;
    }
    // Empirical paired-end insert-size median and MAD-based sigma (normal preferred, else tumor).
    {
        uint64_t n_tot_is = 0, t_tot_is = 0;
        for (int i = 0; i < CalStats::kIsizeBins; ++i) {
            n_tot_is += st.n_isize_hist[i];
            t_tot_is += st.t_isize_hist[i];
        }
        const auto& ih = (n_tot_is >= 200) ? st.n_isize_hist : st.t_isize_hist;
        const uint64_t itot = (n_tot_is >= 200) ? n_tot_is : t_tot_is;
        if (itot >= 50) {
            uint64_t half = itot / 2, acc = 0;
            double med = 350.0;
            for (int i = 0; i < CalStats::kIsizeBins; ++i) {
                acc += ih[i];
                if (acc > half) { med = (i + 0.5) * CalStats::kIsizeBinWidth; break; }
            }
            std::array<uint32_t, CalStats::kIsizeBins> dev_h{};
            for (int i = 0; i < CalStats::kIsizeBins; ++i) {
                if (!ih[i]) continue;
                double x = (i + 0.5) * CalStats::kIsizeBinWidth;
                int db = std::clamp(static_cast<int>(std::abs(x - med) / CalStats::kIsizeBinWidth), 0, CalStats::kIsizeBins - 1);
                dev_h[static_cast<size_t>(db)] += ih[i];
            }
            acc = 0;
            double mad = 50.0;
            for (int i = 0; i < CalStats::kIsizeBins; ++i) {
                acc += dev_h[i];
                if (acc > half) { mad = (i + 0.5) * CalStats::kIsizeBinWidth; break; }
            }
            ch.isize_median = std::clamp(med, 80.0, 1500.0); // Physical paired-end short-read fragment span (bp).
            ch.isize_sigma = std::clamp(1.4826 * mad, 15.0, 400.0); // Robust Gaussian-equivalent MAD spread (bp).
        }
    }

    // Duplex / single-strand empirical error rate calibration
    if (st.dup_site_pairs > 0) {
        // Two independent strands can be discordant -> per-strand rate ~ disc / (2 * pairs)
        double ess = (static_cast<double>(st.dup_site_disc) + 2.0) / (2.0 * static_cast<double>(st.dup_site_pairs) + 1000.0);
        ch.eps_ss = std::clamp(ess, 1e-4, 0.05);
        double mu_dup = std::max(1e-7, (ch.eps_ss * ch.eps_ss) / 3.0);
        double beta_p = 0.05 / mu_dup;
        double edup = (static_cast<double>(st.dup_site_alt_bg) + 0.05) / (static_cast<double>(st.dup_site_pairs) + beta_p);
        ch.eps_dup = std::clamp(edup, 1e-7, 1e-3);
        ch.kappa_dup = 1e5;
    } else {
        double mean_e = 0.0;
        for (int i = 0; i < 12; ++i) mean_e += 0.5 * (ch.eps_f1r2[i] + ch.eps_f2r1[i]);
        ch.eps_ss = std::clamp(mean_e / 4.0, 2e-4, 0.05);
        ch.eps_dup = std::clamp((ch.eps_ss * ch.eps_ss) / 3.0, 1e-7, 1e-3);
    }

    // Closed-form Dirichlet-Multinomial EM over the 7 read-level latent mismatch channels
    // [true_mol, seq_err, orient_F1R2, orient_F2R1, end_err, map_err, clip_err]
    // Feature bits: 0:f1r2, 1:end_near, 2:clip_near, 3:mq_low, 4:bq_low, 5:nm_high
    double ref_tot = 1.0;
    double ref_p[6] = {0.5, 0.08, 0.03, 0.02, 0.02, 0.01};
    {
        uint64_t rt = 0;
        uint64_t rc[6] = {0};
        for (int m = 0; m < 64; ++m) {
            rt += st.ref_feat_hist[m];
            for (int f = 0; f < 6; ++f) if (m & (1 << f)) rc[f] += st.ref_feat_hist[m];
        }
        if (rt > 0) {
            ref_tot = static_cast<double>(rt);
            for (int f = 0; f < 6; ++f) {
                ref_p[f] = std::clamp((static_cast<double>(rc[f]) + 1.0) / (ref_tot + 2.0), 0.005, 0.995);
            }
        }
    }
    // Emission probabilities P(bit_f = 1 | z = k) for k=0..6
    double em_p[7][6] = {
        {ref_p[0], ref_p[1], ref_p[2], ref_p[3], ref_p[4], ref_p[5]}, // true_mol
        {ref_p[0], ref_p[1], ref_p[2], ref_p[3], std::max(0.50, ref_p[4]), ref_p[5]}, // seq_err
        {0.94,     ref_p[1], ref_p[2], ref_p[3], ref_p[4], ref_p[5]}, // orient_F1R2
        {0.06,     ref_p[1], ref_p[2], ref_p[3], ref_p[4], ref_p[5]}, // orient_F2R1
        {ref_p[0], 0.88,     ref_p[2], ref_p[3], ref_p[4], ref_p[5]}, // end_err
        {ref_p[0], ref_p[1], ref_p[2], 0.70,     ref_p[4], 0.65},     // map_err (MQ + NM)
        {ref_p[0], ref_p[1], 0.88,     ref_p[3], ref_p[4], ref_p[5]}, // clip_err
    };
    const double dir_alpha[7] = {1.0, 2.0, 1.0, 1.0, 1.0, 1.0, 1.0};
    std::array<double, 7> pi = {0.05, 0.35, 0.12, 0.12, 0.12, 0.14, 0.10};
    for (int it = 0; it < 20; ++it) {
        std::array<double, 7> acc{};
        for (int k = 0; k < 7; ++k) acc[k] = dir_alpha[k];
        for (int m = 0; m < 64; ++m) {
            if (st.mm_feat_hist[m] == 0) continue;
            double cnt = static_cast<double>(st.mm_feat_hist[m]);
            double lp[7];
            for (int k = 0; k < 7; ++k) {
                double s = std::log(std::max(1e-9, pi[k]));
                for (int f = 0; f < 6; ++f) {
                    s += (m & (1 << f)) ? std::log(em_p[k][f]) : std::log1p(-em_p[k][f]);
                }
                lp[k] = s;
            }
            double lz = logsumexp_arr(lp, 7);
            for (int k = 0; k < 7; ++k) acc[k] += cnt * std::exp(lp[k] - lz);
        }
        double tot = 0.0;
        for (int k = 0; k < 7; ++k) tot += acc[k];
        for (int k = 0; k < 7; ++k) pi[k] = acc[k] / tot;
    }
    ch.em_pi = pi;
    return ch;
}

struct ChunkOut {
    int64_t callable_bp = 0;
    std::vector<CandidateCall> candidates;
    std::vector<HetSnpObs> het_snps;
    std::vector<DepthBin> depth_bins;
};

struct IndelTable {
    // allele 0 is reserved for "ref (no indel)"
    // entries encode (is_del, del_len, ins_seq)
    std::vector<std::string> keys; // "D:<len>" or "I:<seq>"
    int32_t intern(const std::string& key) {
        for (size_t i = 0; i < keys.size(); ++i) {
            if (keys[i] == key) return static_cast<int32_t>(i + 1);
        }
        if (keys.size() >= 64) return -1;
        keys.push_back(key);
        return static_cast<int32_t>(keys.size());
    }
};

inline void accumulate_cov_obs(LocusCounts& lc, const CollapsedObs& o, bool is_alt) noexcept {
    uint8_t qb = bin_bq(o.bq);
    uint8_t mb = bin_mq(o.mq);
    if (is_alt) {
        lc.end_alt[o.end_b]++;
        lc.clip_alt[o.clip_b]++;
        lc.bq_alt[qb]++;
        lc.mq_alt[mb]++;
        lc.nm_alt[o.nm_b]++;
        if (!o.is_duplex) {
            lc.t_ss_alt++;
            if (o.f1r2) lc.t_alt_f1r2++; else lc.t_alt_f2r1++;
            if (!o.is_rev) lc.t_alt_fwd++; else lc.t_alt_rev++;
            int qeff = std::min<int>(o.bq, o.mq);
            if (qeff < 10) { lc.k_q[0]++; lc.n_q[0]++; }
            else if (qeff < 20) { lc.k_q[1]++; lc.n_q[1]++; }
            else if (qeff < 30) { lc.k_q[2]++; lc.n_q[2]++; }
            else {
                int bt = (qeff < 35) ? 0 : ((qeff < 40) ? 1 : 2);
                int gi = bt * 3 + std::min<int>(o.end_b, 2);
                if (o.f1r2) { lc.k_q3_f1r2++; lc.n_q3_f1r2++; lc.k_q3_f1_g[gi]++; lc.n_q3_f1_g[gi]++; }
                else { lc.k_q3_f2r1++; lc.n_q3_f2r1++; lc.k_q3_f2_g[gi]++; lc.n_q3_f2_g[gi]++; }
            }
        } else {
            lc.t_k_dup++;
            lc.t_n_dup++;
        }
    } else {
        lc.end_ref[o.end_b]++;
        lc.clip_ref[o.clip_b]++;
        lc.bq_ref[qb]++;
        lc.mq_ref[mb]++;
        lc.nm_ref[o.nm_b]++;
        if (!o.is_duplex) {
            lc.t_ss_ref++;
            if (o.f1r2) lc.t_ref_f1r2++; else lc.t_ref_f2r1++;
            if (!o.is_rev) lc.t_ref_fwd++; else lc.t_ref_rev++;
            int qeff = std::min<int>(o.bq, o.mq);
            if (qeff < 10) lc.n_q[0]++;
            else if (qeff < 20) lc.n_q[1]++;
            else if (qeff < 30) lc.n_q[2]++;
            else {
                int bt = (qeff < 35) ? 0 : ((qeff < 40) ? 1 : 2);
                int gi = bt * 3 + std::min<int>(o.end_b, 2);
                if (o.f1r2) { lc.n_q3_f1r2++; lc.n_q3_f1_g[gi]++; }
                else { lc.n_q3_f2r1++; lc.n_q3_f2_g[gi]++; }
            }
        } else {
            lc.t_n_dup++;
        }
    }
}

inline void finish_chunk_post_ch(
    ThreadHandles& h,
    const Interval& iv,
    const ChannelModel& ch,
    bool has_normal,
    int tid,
    int ntid_chunk,
    const std::string& ref,
    int64_t rs0,
    std::map<std::pair<int64_t, int>, std::vector<RawReadObs>>& t_sv_sa,
    std::map<NormIndelKey, LocusCounts>& norm_indels,
    const RealignPool& ra_t_pool,
    const RealignPool& ra_n_pool,
    ChunkOut& out
) {
    ThreadScratch& sc = h.sc;
    const int64_t rlen = static_cast<int64_t>(ref.size());
    bam1_t* b = h.b.get();
    LocusCollapsed t_lc, n_lc;
    ChunkReadCache empty_cache;
    auto accumulate_cov = [](LocusCounts& lc, const CollapsedObs& o, bool is_alt) { accumulate_cov_obs(lc, o, is_alt); };
    // 5. Discover and score structural deletions (kMaxIndelLen < dlen <= kMaxSvDelLen) from SA split alignments
    //    and concordant discordant-insert FR read pairs, strictly scoped to [iv.start0, iv.end0) chunk ownership
    //    and deduplicated per physical molecule before unified 16-hypothesis scoring.
    if (!t_sv_sa.empty()) {
        auto dedup_mol_obs = [](std::vector<RawReadObs>& v) {
            if (v.size() <= 1) return;
            auto prio = [](int32_t a) noexcept -> int { return (a == 1) ? 0 : ((a == 2) ? 1 : 2); };
            std::sort(v.begin(), v.end(), [&](const RawReadObs& a, const RawReadObs& c) {
                if (a.has_mi != c.has_mi) return a.has_mi < c.has_mi;
                if (a.mol_h != c.mol_h) return a.mol_h < c.mol_h;
                if (a.mi_strand != c.mi_strand) return a.mi_strand < c.mi_strand;
                return prio(a.allele) < prio(c.allele);
            });
            size_t w = 1;
            for (size_t i = 1; i < v.size(); ++i) {
                const auto& p = v[w - 1];
                const auto& c = v[i];
                if (c.has_mi == p.has_mi && c.mol_h == p.mol_h && c.mi_strand == p.mi_strand) continue;
                v[w++] = c;
            }
            v.resize(w);
        };
        struct SvWork {
            int64_t pos0 = 0;
            int dlen = 0;
            int64_t bp2 = 0;
            std::vector<RawReadObs> t_obs;
            std::vector<RawReadObs> n_obs;
        };
        std::vector<SvWork> sv_work;
        for (auto& kv : t_sv_sa) {
            dedup_mol_obs(kv.second);
            if (kv.second.size() < 2) continue; // require >= 2 distinct split-read molecules
            SvWork sw;
            sw.pos0 = kv.first.first;
            sw.dlen = kv.first.second;
            sw.bp2 = sw.pos0 + 1 + sw.dlen;
            sw.t_obs = std::move(kv.second);
            sv_work.push_back(std::move(sw));
        }
        if (!sv_work.empty()) {
            const int64_t isize_pad = std::clamp(
                static_cast<int64_t>(std::llround(ch.isize_median + 6.0 * ch.isize_sigma)),
                int64_t(400), int64_t(1500));
            const int64_t isize_disc_lo = static_cast<int64_t>(std::llround(ch.isize_median + std::max(200.0, 5.0 * ch.isize_sigma)));
            const int64_t isize_prop_hi = static_cast<int64_t>(std::llround(ch.isize_median + 4.0 * ch.isize_sigma));
            std::vector<std::pair<int64_t, int64_t>> sv_wins;
            for (const auto& sw : sv_work) {
                int64_t lo = std::max<int64_t>(0, sw.pos0 - isize_pad);
                int64_t hi = sw.bp2 + isize_pad;
                if (!sv_wins.empty() && lo <= sv_wins.back().second + 500) {
                    sv_wins.back().second = std::max(sv_wins.back().second, hi);
                } else {
                    sv_wins.emplace_back(lo, hi);
                }
            }
            auto scan_sv_bam = [&](samFile* sf, sam_hdr_t* hdr, hts_idx_t* idx, bool is_tumor) {
                if (!sf || !hdr || !idx) return;
                int qtid = sam_hdr_name2tid(hdr, iv.chrom.c_str());
                if (qtid < 0) return;
                std::vector<SvSaHit> hits;
                for (const auto& w : sv_wins) {
                    HtsItrPtr it(sam_itr_queryi(idx, qtid, static_cast<hts_pos_t>(w.first), static_cast<hts_pos_t>(w.second)));
                    while (it && safe_sam_itr_next(sf, it.get(), b) >= 0) {
                        uint16_t fl = b->core.flag;
                        if (fl & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY)) continue;
                        bool has_mi = false; Hash128 mih{}; uint8_t mis = 0;
                        if (ch.has_umi) parse_umi_tag(b, has_mi, mih, mis);
                        if (!has_mi && (fl & BAM_FDUP)) continue;
                        int32_t ql = b->core.l_qseq;
                        uint32_t nc = b->core.n_cigar;
                        if (ql <= 0 || nc == 0) continue;
                        int64_t rstart = b->core.pos;
                        int64_t rend = bam_endpos(b);
                        const uint32_t* cig = bam_get_cigar(b);
                        uint32_t lci = (bam_cigar_op(cig[0]) == BAM_CHARD_CLIP && nc > 1) ? 1u : 0u;
                        int lead_s = (bam_cigar_op(cig[lci]) == BAM_CSOFT_CLIP) ? static_cast<int>(bam_cigar_oplen(cig[lci])) : 0;
                        uint32_t rci = (bam_cigar_op(cig[nc - 1]) == BAM_CHARD_CLIP && nc > 1) ? (nc - 2u) : (nc - 1u);
                        int trail_s = (bam_cigar_op(cig[rci]) == BAM_CSOFT_CLIP) ? static_cast<int>(bam_cigar_oplen(cig[rci])) : 0;
                        const bool has_sc = (lead_s >= kMinClipLen || trail_s >= kMinClipLen);
                        const bool is_fr_left = ((fl & BAM_FPAIRED) != 0) && ((fl & BAM_FREVERSE) == 0)
                            && ((fl & BAM_FMREVERSE) != 0) && ((fl & BAM_FMUNMAP) == 0)
                            && (b->core.mtid == b->core.tid) && (b->core.isize > 0);
                        const int64_t tlen = static_cast<int64_t>(b->core.isize);
                        const int64_t mpos = static_cast<int64_t>(b->core.mpos);

                        // Normal SA split-read check (once per clipped normal read)
                        if (!is_tumor && has_sc) {
                            extract_sa_del_hits(b, iv.chrom.c_str(), iv.chrom.size(), hits);
                        } else {
                            hits.clear();
                        }

                        bool meta_ok = false;
                        Hash128 qh{}, mol_h{};
                        uint8_t f1r2 = 0, is_rev = 0, is_r2 = 0, mbq = 30, no_qual_f = 0;
                        int mq_std = 0, mq_sp = 0, nm_val = 0;
                        auto load_meta = [&]() {
                            if (meta_ok) return;
                            meta_ok = true;
                            const char* qn = bam_get_qname(b);
                            qh = hash_bytes_128(qn, std::strlen(qn));
                            mol_h = has_mi ? mih : qh;
                            f1r2 = static_cast<uint8_t>(is_f1r2_read(fl));
                            is_rev = static_cast<uint8_t>((fl & BAM_FREVERSE) != 0);
                            is_r2 = static_cast<uint8_t>((fl & BAM_FREAD2) != 0);
                            mq_std = is_tumor ? effective_mapq(b) : normal_raw_mapq(b);
                            mq_sp = is_tumor ? effective_mapq_split(b) : normal_raw_mapq(b);
                            const uint8_t* nm_tag = bam_aux_get(b, "NM");
                            nm_val = nm_tag ? std::max(0, static_cast<int>(bam_aux2i(nm_tag))) : 0;
                            const uint8_t* qq = bam_get_qual(b);
                            const bool has_q_sa = bam_has_qual(qq, ql);
                            no_qual_f = static_cast<uint8_t>(!has_q_sa);
                            int bs = 0;
                            for (int32_t j = 0; j < ql; ++j) bs += bam_bq_at(qq, j, ql, has_q_sa);
                            mbq = static_cast<uint8_t>(std::clamp(bs / ql, 0, kMaxPhredScore));
                        };

                        for (auto& sw : sv_work) {
                            if (rstart > sw.bp2 + 32) continue;
                            if (rend < sw.pos0 - isize_pad && (!is_fr_left || mpos < sw.pos0 - 32)) break;
                            auto& dst = is_tumor ? sw.t_obs : sw.n_obs;

                            // (a) Normal SA split read matching candidate within +-25 bp tolerance
                            if (!is_tumor && !hits.empty()) {
                                int best_mq = -1;
                                for (const auto& ht : hits) {
                                    int64_t np = ht.anc;
                                    if (np >= rs0 && np + ht.dlen < rs0 + rlen) {
                                        while (np > rs0 && ref[static_cast<size_t>(np - rs0)] == ref[static_cast<size_t>(np + ht.dlen - rs0)]) --np;
                                    }
                                    if ((std::abs(np - sw.pos0) <= 25 || std::abs(ht.anc - sw.pos0) <= 25)
                                        && std::abs(ht.dlen - sw.dlen) <= 25) {
                                        best_mq = std::max(best_mq, std::min(static_cast<int>(b->core.qual), ht.sa_mq));
                                    }
                                }
                                if (best_mq >= 0) {
                                    load_meta();
                                    dst.push_back({mol_h, qh, 1, mis, static_cast<uint8_t>(has_mi), mbq,
                                        static_cast<uint8_t>(std::clamp(best_mq, 0, kMaxSamMapq)), f1r2, is_rev, 2, 2, 2, is_r2, no_qual_f});
                                    continue;
                                }
                            }

                            // (b) Normal soft-clip anchored directly at either deletion breakpoint (+-5 bp)
                            if (!is_tumor && has_sc) {
                                bool at_l = (trail_s >= kMinClipLen && std::abs(rend - (sw.pos0 + 1)) <= 5);
                                bool at_r = (lead_s >= kMinClipLen && std::abs(rstart - sw.bp2) <= 5);
                                if ((at_l || at_r) && static_cast<int>(b->core.qual) >= 5) {
                                    load_meta();
                                    dst.push_back({mol_h, qh, 1, mis, static_cast<uint8_t>(has_mi), mbq,
                                        static_cast<uint8_t>(mq_sp), f1r2, is_rev, 2, 2, 2, is_r2, no_qual_f});
                                    continue;
                                }
                            }

                            // (c) Discordant FR read pair spanning [pos0, bp2) consistent with dlen
                            if (is_fr_left && rstart < sw.pos0 + 1 && rend <= sw.bp2 && mpos >= sw.bp2 - 15) {
                                const int64_t disc_hi = static_cast<int64_t>(std::llround(
                                    ch.isize_median + static_cast<double>(sw.dlen) + std::max(600.0, 10.0 * ch.isize_sigma)));
                                if (tlen >= isize_disc_lo && tlen <= disc_hi) {
                                    load_meta();
                                    if (mq_sp >= (is_tumor ? 20 : 5)) {
                                        // A spanning FR pair carries both a forward and reverse mate; assign strand symmetrically from mol_h.
                                        uint8_t pair_rev = static_cast<uint8_t>(mol_h.h1 & 1ULL);
                                        dst.push_back({mol_h, qh, 1, mis, static_cast<uint8_t>(has_mi), mbq,
                                            static_cast<uint8_t>(mq_sp), f1r2, pair_rev, 2, 2, bin_nm(nm_val, ql), is_r2, no_qual_f});
                                        continue;
                                    }
                                }
                            }

                            // (d) Clean ref-spanning read crossing pos0 without a breakpoint-adjacent soft-clip
                            if (rstart <= sw.pos0 - 5 && rend >= sw.pos0 + 6) {
                                bool clip_at_bp = (trail_s >= kMinClipLen && std::abs(rend - (sw.pos0 + 1)) <= 5)
                                               || (lead_s >= kMinClipLen && std::abs(rstart - (sw.pos0 + 1)) <= 5);
                                if (!clip_at_bp) {
                                    load_meta();
                                    int qidx = static_cast<int>(std::clamp<int64_t>(sw.pos0 - rstart, 0, ql - 1));
                                    int ed = std::min(qidx, ql - 1 - qidx);
                                    dst.push_back({mol_h, qh, 0, mis, static_cast<uint8_t>(has_mi), mbq,
                                        static_cast<uint8_t>(mq_std), f1r2, is_rev, bin_end(ed), bin_clip(999, has_sc), bin_nm(nm_val, ql), is_r2, no_qual_f});
                                    continue;
                                }
                            }

                            // (e) Proper FR pair whose inner gap strictly straddles pos0 (ref-supporting fragment)
                            if (is_fr_left && (fl & BAM_FPROPER_PAIR) && rend <= sw.pos0 && mpos > sw.pos0 && tlen <= isize_prop_hi) {
                                load_meta();
                                uint8_t pair_rev = static_cast<uint8_t>(mol_h.h1 & 1ULL);
                                dst.push_back({mol_h, qh, 0, mis, static_cast<uint8_t>(has_mi), mbq,
                                    static_cast<uint8_t>(mq_std), f1r2, pair_rev, 2, 2, bin_nm(nm_val, ql), is_r2, no_qual_f});
                            }
                        }
                    }
                }
            };
            scan_sv_bam(h.tf.get(), h.th.get(), h.ti.get(), true);
            if (has_normal && h.nf && h.ni) {
                scan_sv_bam(h.nf.get(), h.nh.get(), h.ni.get(), false);
            }
            for (auto& sw : sv_work) {
                if (sw.pos0 < rs0 || sw.pos0 + 1 + sw.dlen > rs0 + rlen) continue;
                std::string ra = ref.substr(static_cast<size_t>(sw.pos0 - rs0), static_cast<size_t>(1 + sw.dlen));
                std::string aa = ref.substr(static_cast<size_t>(sw.pos0 - rs0), 1);
                bool bases_ok = (base_to_idx(aa[0]) >= 0);
                for (size_t i = 0; i < ra.size() && bases_ok; ++i) {
                    if (base_to_idx(ra[i]) < 0) bases_ok = false;
                }
                if (!bases_ok) continue;
                int64_t npos = sw.pos0;
                normalize_indel(ref, rs0, npos, ra, aa);
                if (npos < iv.start0 || npos >= iv.end0) continue;
                NormIndelKey nk{npos, std::move(ra), std::move(aa)};
                if (norm_indels.find(nk) != norm_indels.end()) continue;
                dedup_mol_obs(sw.t_obs);
                collapse_observations(sw.t_obs, 2, t_lc);
                int ta = 0;
                for (const auto& o : t_lc.obs) if (o.allele == 1) ++ta;
                if (ta < 2) continue;
                LocusCounts lc;
                lc.is_indel = true;
                lc.is_del = true;
                lc.has_normal = has_normal;
                lc.hplen = homopolymer_len(ref, nk.pos0 - rs0);
                lc.rep_bin = tandem_repeat_bin(ref, nk.pos0 - rs0, 4);
                lc.indel_len = sw.dlen;
                lc.t_n_dup_tot = t_lc.n_dup_tot;
                if (has_normal) {
                    dedup_mol_obs(sw.n_obs);
                    collapse_observations(sw.n_obs, 2, n_lc);
                    int ndp = 0, nalt = 0;
                    for (const auto& o : n_lc.obs) {
                        if (o.allele == 0 || o.allele == 1) {
                            ++ndp;
                            if (o.allele == 1) ++nalt;
                        }
                    }
                    lc.n_dp = ndp;
                    lc.n_alt = nalt;
                    lc.n_nearby_indel = nalt;
                }
                for (const auto& o : t_lc.obs) {
                    if (o.allele == 1) accumulate_cov(lc, o, true);
                    else if (o.allele == 0) accumulate_cov(lc, o, false);
                }
                norm_indels.emplace(std::move(nk), std::move(lc));
            }
        }
    }

    // Surgical local haplotype micro-realignment for promising indel candidates (exact semi-global affine-gap Viterbi)
    {
        RealignScratch& rsc = sc.rsc;
        int ntid_ra = ntid_chunk;
        for (auto& kv : norm_indels) {
            auto& lc = kv.second;
            if (lc.t_ss_alt + lc.t_k_dup < 2 || lc.t_k_dup > 0) continue;
            auto sc0 = score_somatic_locus(lc, ch);
            if (sc0.ll_somatic - sc0.ll_null < 3.5) continue;
            // Keep GERMLINE/ARTIFACT_SHARED candidates with t_alt >= 3 and low normal VAF (< 0.20) for realignment ahead of TiN EM.
            const bool clear_germ_n = (lc.n_dp >= 15 && lc.n_alt * 5 >= lc.n_dp);
            const bool skip_gs = (sc0.filter == FilterCode::GERMLINE || sc0.filter == FilterCode::ARTIFACT_SHARED)
                && (lc.t_ss_alt + lc.t_k_dup < 3 || clear_germ_n);
            if (sc0.post < 1e-4 && (skip_gs || sc0.filter == FilterCode::ARTIFACT_MAPQ || sc0.filter == FilterCode::LOW_EV)) continue;
            int64_t pos0 = kv.first.pos0;
            const std::string& ra = kv.first.ref;
            const std::string& aa = kv.first.alt;
            int idiff = std::abs(static_cast<int>(aa.size()) - static_cast<int>(ra.size()));
            if (idiff <= 0 || idiff > kMaxIndelLen) continue;
            const bool is_del_ra = (ra.size() > aa.size());
            const bool split_del = (is_del_ra && idiff >= kMinClipIndelLen);
            const bool split_ins = (!is_del_ra && idiff >= kMinClipIndelLen);
            int mhom_ra = 0;
            if (split_del && pos0 + 1 >= rs0) {
                while (mhom_ra < idiff && pos0 + 1 + mhom_ra + idiff < rs0 + rlen
                       && ref[static_cast<size_t>(pos0 + 1 + mhom_ra - rs0)] == ref[static_cast<size_t>(pos0 + 1 + idiff + mhom_ra - rs0)]) {
                    ++mhom_ra;
                }
            } else if (split_ins && pos0 + 1 >= rs0 && aa.size() >= static_cast<size_t>(idiff) + 1) {
                const size_t isz = static_cast<size_t>(idiff);
                while (mhom_ra < idiff && pos0 + 1 + mhom_ra < rs0 + rlen
                       && ref[static_cast<size_t>(pos0 + 1 + mhom_ra - rs0)] == aa[1 + (static_cast<size_t>(mhom_ra) % isz)]) {
                    ++mhom_ra;
                }
            }
            const int64_t rbp_base = split_del ? (pos0 + idiff) : pos0;
            const int64_t ah_shift = split_del ? -static_cast<int64_t>(idiff) : static_cast<int64_t>(idiff);
            const int64_t flank = std::max<int64_t>(200, static_cast<int64_t>(idiff) + mhom_ra + 120);
            int64_t h_beg = std::max(rs0, pos0 - flank);
            int64_t h_end = std::min(rs0 + rlen, pos0 + static_cast<int64_t>(ra.size()) + flank);
            if (pos0 < h_beg + 20 || pos0 + static_cast<int64_t>(ra.size()) + 20 > h_end) continue;
            std::string rh_s = ref.substr(static_cast<size_t>(h_beg - rs0), static_cast<size_t>(h_end - h_beg));
            size_t loff = static_cast<size_t>(pos0 - h_beg);
            std::string ah_s = rh_s.substr(0, loff) + aa + rh_s.substr(loff + ra.size());
            sc.rh.resize(rh_s.size());
            sc.ah.resize(ah_s.size());
            std::vector<uint8_t>& rh = sc.rh;
            std::vector<uint8_t>& ah = sc.ah;
            for (std::size_t i = 0; i < rh_s.size(); ++i) {
                int b_i = base_to_idx(rh_s[i]);
                rh[i] = (b_i >= 0) ? static_cast<uint8_t>(b_i) : 4u;
            }
            for (std::size_t i = 0; i < ah_s.size(); ++i) {
                int b_i = base_to_idx(ah_s[i]);
                ah[i] = (b_i >= 0) ? static_cast<uint8_t>(b_i) : 4u;
            }
            auto rh_hp = homopolymer_runs(rh_s);
            auto ah_hp = homopolymer_runs(ah_s);
            int band = realign_band_half(idiff);
            auto realign_bam = [&](samFile* sf, hts_idx_t* si_idx, int tid_use, bool is_tum,
                                   int32_t& out_ref, int32_t& out_alt, int32_t& a_f1, int32_t& a_f2,
                                   int32_t& a_fw, int32_t& a_rv, int32_t& r_f1, int32_t& r_f2,
                                   int32_t& r_fw, int32_t& r_rv) {
                out_ref = out_alt = a_f1 = a_f2 = a_fw = a_rv = r_f1 = r_f2 = r_fw = r_rv = 0;
                if (!sf || !si_idx || tid_use < 0) return;
                std::vector<uint64_t>& seen_mol = sc.seen_mol;
                seen_mol.clear();
                std::vector<uint8_t>& rseq = sc.rseq;
                std::vector<uint8_t>& rqual = sc.rqual;
                const RealignPool& pool = is_tum ? ra_t_pool : ra_n_pool;
                int seen_cnt = 0;
                auto eval_region = [&](int64_t qbeg, int64_t qend, bool rbp_lclip_only) {
                    if (seen_cnt >= 400) return;
                    auto handle_ra = [&](const ReadView& rv) -> bool {
                        if (seen_cnt >= 400) return false;
                        const int32_t ql = rv.qlen;
                        if (ql < 25) return true;
                        const int mq = static_cast<int>(rv.resolve_mq(is_tum));
                        if (mq < 20) return true;
                        const uint32_t* cig = rv.cigar;
                        const uint32_t nc = rv.n_cigar;
                        const uint32_t lsc_ci = (nc > 1 && bam_cigar_op(cig[0]) == BAM_CHARD_CLIP) ? 1u : 0u;
                        const int lead_sc = (nc > 0 && bam_cigar_op(cig[lsc_ci]) == BAM_CSOFT_CLIP) ? static_cast<int>(bam_cigar_oplen(cig[lsc_ci])) : 0;
                        const uint32_t rsc_ci = (nc > 1 && bam_cigar_op(cig[nc - 1]) == BAM_CHARD_CLIP) ? (nc - 2u) : (nc - 1u);
                        const int tail_sc = (nc > 0 && bam_cigar_op(cig[rsc_ci]) == BAM_CSOFT_CLIP) ? static_cast<int>(bam_cigar_oplen(cig[rsc_ci])) : 0;
                        int center_rh = 0, center_ah = 0;
                        if (rbp_lclip_only) {
                            if (lead_sc < kMinClipLen || rv.pos < rbp_base || rv.pos > rbp_base + 2 + mhom_ra) return true;
                            center_rh = static_cast<int>((rv.pos - lead_sc) - h_beg);
                            center_ah = static_cast<int>((rv.pos + ah_shift - lead_sc) - h_beg);
                        } else {
                            int64_t est_s = rv.pos - lead_sc;
                            int64_t est_e = rv.rend + tail_sc;
                            int64_t req_end = split_del ? (pos0 + 1) : (pos0 + static_cast<int64_t>(ra.size()));
                            if (pos0 < est_s + 2 || req_end > est_e - 2) return true;
                            center_rh = static_cast<int>(est_s - h_beg);
                            center_ah = (split_ins && lead_sc >= kMinClipLen && rv.pos >= pos0 && rv.pos <= pos0 + 2 + mhom_ra)
                                ? static_cast<int>((rv.pos + ah_shift - lead_sc) - h_beg)
                                : center_rh;
                        }
                        int q_lo = 0;
                        if (center_rh < 4) q_lo = std::max(q_lo, 4 - center_rh);
                        if (center_ah < 4) q_lo = std::max(q_lo, 4 - center_ah);
                        int q_hi = ql;
                        if (center_rh + q_hi > static_cast<int>(rh.size()) - 4) q_hi = std::max(q_lo, static_cast<int>(rh.size()) - 4 - center_rh);
                        if ((split_del || split_ins || rbp_lclip_only) && center_ah + q_hi > static_cast<int>(ah.size()) - 4) {
                            q_hi = std::max(q_lo, static_cast<int>(ah.size()) - 4 - center_ah);
                        }
                        const int sl = q_hi - q_lo;
                        if (sl < 20) return true;
                        const uint64_t mh = (rv.has_mi != 0)
                            ? (rv.mih.h1 ^ (rv.mih.h2 * 0x9e3779b97f4a7c15ULL))
                            : hash_bytes_128(rv.qname, rv.qn_len).h1;
                        if (std::find(seen_mol.begin(), seen_mol.end(), mh) != seen_mol.end()) return true;
                        rseq.resize(static_cast<std::size_t>(sl));
                        rqual.resize(static_cast<std::size_t>(sl));
                        const uint8_t* sq = rv.seq;
                        const uint8_t* qq = rv.qual;
                        const bool has_q = (rv.has_qual != 0);
                        for (int i = 0; i < sl; ++i) {
                            int bi = seq4_to_idx(bam_seqi(sq, q_lo + i));
                            rseq[static_cast<std::size_t>(i)] = (bi >= 0) ? static_cast<uint8_t>(bi) : 4u;
                            rqual[static_cast<std::size_t>(i)] = bam_bq_at(qq, q_lo + i, ql, has_q);
                        }
                        float sr = align_read_to_hap(rseq.data(), rqual.data(), sl, rh.data(), rh_hp.data(), static_cast<int>(rh.size()), center_rh + q_lo, band, -6.9f, -1.386f, rsc);
                        float sa = align_read_to_hap(rseq.data(), rqual.data(), sl, ah.data(), ah_hp.data(), static_cast<int>(ah.size()), center_ah + q_lo, band, -6.9f, -1.386f, rsc);
                        if (std::abs(sa - sr) < 1.5f) return true;
                        if (rbp_lclip_only && sa <= sr) return true;
                        seen_mol.push_back(mh);
                        ++seen_cnt;
                        const uint16_t fl = rv.flag;
                        bool f1 = is_f1r2_read(fl);
                        bool fw = ((fl & BAM_FREVERSE) == 0);
                        if (sa > sr) {
                            ++out_alt;
                            if (is_tum) { if (f1) ++a_f1; else ++a_f2; if (fw) ++a_fw; else ++a_rv; }
                        } else {
                            ++out_ref;
                            if (is_tum) { if (f1) ++r_f1; else ++r_f2; if (fw) ++r_fw; else ++r_rv; }
                        }
                        return seen_cnt < 400;
                    };
                    if (!rbp_lclip_only) {
                        auto pit = pool.ranges.find(pos0);
                        if (pit != pool.ranges.end()) {
                            for (std::size_t ri_i = pit->second.first; ri_i < pit->second.second; ++ri_i) {
                                if (!handle_ra(pool.view(ri_i))) break;
                            }
                            return;
                        }
                    }
                    for_each_read_window(empty_cache, sf, si_idx, tid_use, ch.has_umi, b, std::max<int64_t>(0, qbeg), qend, handle_ra);
                };
                eval_region(pos0 - 2, pos0 + 3, false);
                if (split_del || split_ins) eval_region(rbp_base, rbp_base + 3 + mhom_ra, true);
            };
            int32_t tr, ta, af1, af2, afw, arv, rf1, rf2, rfw, rrv;
            realign_bam(h.tf.get(), h.ti.get(), tid, true, tr, ta, af1, af2, afw, arv, rf1, rf2, rfw, rrv);
            int32_t orig_t_dp = lc.t_ss_ref + lc.t_ss_alt;
            int32_t orig_t_alt = lc.t_ss_alt;
            (void)rf1; (void)rf2; (void)rfw; (void)rrv;
            const int32_t eff_dp = std::min<int32_t>(orig_t_dp, 400);
            if (eff_dp > 0 && tr + ta >= (eff_dp * 7) / 10) {
                // Only prune alt reads when >= 70% of spanning reads resolve unambiguously (prevents repeat survivorship bias)
                int32_t new_alt = std::min(orig_t_alt, ta);
                int32_t new_ref = std::max(tr, orig_t_dp - new_alt);
                if (new_alt < orig_t_alt) {
                    lc.t_ss_ref = new_ref;
                    lc.t_ss_alt = new_alt;
                    lc.t_alt_f1r2 = std::min(lc.t_alt_f1r2, af1);
                    lc.t_alt_f2r1 = std::min(lc.t_alt_f2r1, af2);
                    lc.t_alt_fwd = std::min(lc.t_alt_fwd, afw);
                    lc.t_alt_rev = std::min(lc.t_alt_rev, arv);
                    const double keep_frac = static_cast<double>(new_alt) / static_cast<double>(std::max(1, orig_t_alt));
                    for (int qb = 0; qb < 3; ++qb) {
                        lc.k_q[qb] = static_cast<int32_t>(std::floor(lc.k_q[qb] * keep_frac + 1e-9));
                        lc.n_q[qb] = std::max(lc.n_q[qb], lc.k_q[qb]);
                    }
                    lc.k_q3_f1r2 = std::min(lc.k_q3_f1r2, lc.t_alt_f1r2);
                    lc.k_q3_f2r1 = std::min(lc.k_q3_f2r1, lc.t_alt_f2r1);
                    lc.n_q3_f1r2 = std::max(lc.n_q3_f1r2, lc.k_q3_f1r2);
                    lc.n_q3_f2r1 = std::max(lc.n_q3_f2r1, lc.k_q3_f2r1);
                }
            }
            if (has_normal && ntid_ra >= 0) {
                int32_t nr, na, d1, d2, d3, d4, d5, d6, d7, d8;
                realign_bam(h.nf.get(), h.ni.get(), ntid_ra, false, nr, na, d1, d2, d3, d4, d5, d6, d7, d8);
                if (nr + na >= 4) {
                    lc.n_dp = std::max(lc.n_dp, nr + na);
                    lc.n_alt = std::max(lc.n_alt, na);
                }
            }
        }
    }

    for (auto& kv : norm_indels) {
        if (kv.second.t_ss_alt + kv.second.t_k_dup < 2) continue;
        CandidateCall cc;
        cc.chrom = iv.chrom;
        cc.pos0 = kv.first.pos0;
        cc.seg_id = iv.seg_id;
        cc.ref = kv.first.ref;
        cc.alt = kv.first.alt;
        cc.counts = kv.second;
        out.candidates.push_back(std::move(cc));
    }

    std::sort(out.candidates.begin(), out.candidates.end(), [](const CandidateCall& a, const CandidateCall& b) {
        if (a.pos0 != b.pos0) return a.pos0 < b.pos0;
        if (a.ref != b.ref) return a.ref < b.ref;
        return a.alt < b.alt;
    });

}

inline void process_chunk(
    ThreadHandles& h,
    const Interval& iv,
    const ChannelModel& ch,
    bool has_normal,
    ChunkOut& out,
    CalStats* cal_out = nullptr,
    DeferredChunk* deferred = nullptr,
    bool* n_saw_mi_out = nullptr,
    uint64_t* call_tdp_hist = nullptr
) {
    int tid = sam_hdr_name2tid(h.th.get(), iv.chrom.c_str());
    if (tid < 0) return;
    const int64_t L = iv.end0 - iv.start0;
    if (L <= 0) return;
    constexpr int64_t kPad = 512;
    constexpr int64_t kRightIndelPad = 260;
    const int64_t Lext = L + kRightIndelPad;
    const int64_t Lclip = Lext + kMaxIndelLen;
    const int64_t Lsv = Lext + kMaxSvDelLen;
    const int64_t rs0 = std::max<int64_t>(0, iv.start0 - kPad);
    ThreadScratch& sc = h.sc;
    fetch_ref_and_idx(h.fai.get(), iv.chrom, rs0, iv.start0 + Lsv + kPad, sc.ref, sc.ref_idx);
    build_ref_packed(sc.ref, sc.ref_p0, sc.ref_p1);
    const std::string& ref = sc.ref;
    const int8_t* __restrict__ ref_idx_p = sc.ref_idx.data();
    const uint8_t* __restrict__ ref_p0 = sc.ref_p0.data();
    const uint8_t* __restrict__ ref_p1 = sc.ref_p1.data();
    const int64_t rlen = static_cast<int64_t>(ref.size());
    const int64_t rs_end = rs0 + rlen;
    const int64_t ref_off0 = iv.start0 - rs0;
    const std::size_t Lu = static_cast<std::size_t>(L);
    const std::size_t Lextu = static_cast<std::size_t>(Lext);
    const std::size_t Lclipu = static_cast<std::size_t>(Lclip);

    // Depth bins (100 kb) for GC-corrected LRR
    constexpr int64_t kBinBp = 100000;
    const int n_bins = static_cast<int>((L + kBinBp - 1) / kBinBp);
    out.depth_bins.resize(static_cast<std::size_t>(n_bins));
    for (int bi = 0; bi < n_bins; ++bi) {
        auto& db = out.depth_bins[static_cast<std::size_t>(bi)];
        db.seg_id = iv.seg_id;
        db.chrom = iv.chrom;
        db.start0 = iv.start0 + static_cast<int64_t>(bi) * kBinBp;
        db.end0 = std::min(iv.end0, db.start0 + kBinBp);
        uint32_t gc = 0, acgt = 0;
        const int64_t g0 = db.start0 - rs0;
        const int64_t g1 = db.end0 - rs0;
        for (int64_t gi = g0; gi < g1; ++gi) {
            const int8_t rb = ref_idx_p[gi];
            if (rb >= 0) {
                ++acgt;
                if (rb == 1 || rb == 2) ++gc;
            }
        }
        db.gc_bases = gc;
        db.acgt_bases = acgt;
    }

    // Compact chunk-wide indel/clip/germline arrays
    sc.p_t_indel.assign(Lextu, 0);
    sc.p_t_rclip.assign(Lextu, 0);
    sc.p_t_lclip.assign(Lclipu, 0);
    uint16_t* __restrict__ t_indel = sc.p_t_indel.data();
    std::vector<uint16_t>& t_rclip = sc.p_t_rclip;
    std::vector<uint16_t>& t_lclip = sc.p_t_lclip;

    uint16_t* __restrict__ n_indel = nullptr;
    std::vector<uint16_t>& n_rclip = sc.p_n_rclip;
    std::vector<uint16_t>& n_lclip = sc.p_n_lclip;
    if (has_normal) {
        sc.p_n_indel.assign(Lextu, 0);
        n_rclip.assign(Lextu, 0);
        n_lclip.assign(Lclipu, 0);
        n_indel = sc.p_n_indel.data();
    }
    sc.is_germ_alt.assign(Lu, 255);
    std::vector<uint8_t>& is_germ_alt = sc.is_germ_alt;
    std::vector<uint8_t> ind_is_cand(Lextu, 0);
    std::vector<int64_t> lclip_cands;

    // L2-resident power-of-two Pass-1 sliding ring buffers (dynamically resized for long reads)
    constexpr std::size_t kInitP1Ring = 16384;
    std::size_t t_rsz = kInitP1Ring, t_rmask = t_rsz - 1;
    sc.r_t_cnt.assign(t_rsz * 4, 0);
    sc.r_t_clean.assign(t_rsz * 4, 0);
    sc.r_t_hq_alt.assign(t_rsz, 0);
    sc.r_t_dref_hi.assign(t_rsz, 0);
    int64_t t_flush = 0;
    int32_t cur_t_ref_hi = 0;

    std::size_t n_rsz = has_normal ? kInitP1Ring : 0;
    std::size_t n_rmask = (n_rsz > 0) ? (n_rsz - 1) : 0;
    if (has_normal) {
        sc.r_n_cnt.assign(n_rsz * 4, 0);
        sc.r_n_clean.assign(n_rsz * 4, 0);
        sc.r_n_dref_hi.assign(n_rsz, 0);
    }
    int64_t n_flush = 0;
    int32_t cur_n_ref_hi = 0;
    int64_t n_germ_done = 0;
    int32_t cur_n_germ_ref = 0;

    auto grow_t_ring = [&](int64_t need_off) {
        if (need_off < t_flush + static_cast<int64_t>(t_rsz) - 2) return;
        std::size_t nsz = t_rsz;
        while (static_cast<int64_t>(nsz) <= need_off - t_flush + 2) nsz <<= 1;
        std::size_t nm = nsz - 1;
        std::vector<uint16_t> nc(nsz * 4, 0), ncl(nsz * 4, 0), nhq(nsz, 0);
        std::vector<int32_t> ndr(nsz, 0);
        for (int64_t off = t_flush; off < t_flush + static_cast<int64_t>(t_rsz); ++off) {
            std::size_t os = static_cast<std::size_t>(off) & t_rmask;
            std::size_t ns = static_cast<std::size_t>(off) & nm;
            std::memcpy(&nc[ns * 4], &sc.r_t_cnt[os * 4], 8);
            std::memcpy(&ncl[ns * 4], &sc.r_t_clean[os * 4], 8);
            nhq[ns] = sc.r_t_hq_alt[os];
            ndr[ns] = sc.r_t_dref_hi[os];
        }
        sc.r_t_cnt.swap(nc); sc.r_t_clean.swap(ncl); sc.r_t_hq_alt.swap(nhq); sc.r_t_dref_hi.swap(ndr);
        t_rsz = nsz; t_rmask = nm;
    };
    auto grow_n_ring = [&](int64_t need_off) {
        if (!has_normal || need_off < n_flush + static_cast<int64_t>(n_rsz) - 2) return;
        std::size_t nsz = n_rsz;
        while (static_cast<int64_t>(nsz) <= need_off - n_flush + 2) nsz <<= 1;
        std::size_t nm = nsz - 1;
        std::vector<uint16_t> nc(nsz * 4, 0), ncl(nsz * 4, 0);
        std::vector<int32_t> ndr(nsz, 0);
        for (int64_t off = n_flush; off < n_flush + static_cast<int64_t>(n_rsz); ++off) {
            std::size_t os = static_cast<std::size_t>(off) & n_rmask;
            std::size_t ns = static_cast<std::size_t>(off) & nm;
            std::memcpy(&nc[ns * 4], &sc.r_n_cnt[os * 4], 8);
            std::memcpy(&ncl[ns * 4], &sc.r_n_clean[os * 4], 8);
            ndr[ns] = sc.r_n_dref_hi[os];
        }
        sc.r_n_cnt.swap(nc); sc.r_n_clean.swap(ncl); sc.r_n_dref_hi.swap(ndr);
        n_rsz = nsz; n_rmask = nm;
    };

    auto sat16 = [](uint32_t v) noexcept -> uint32_t { return (v < 65535u) ? v : 65535u; };

    sc.ra_t_pool.clear();
    sc.ra_n_pool.clear();
    // Bound deferred calibration realign pools to keep concurrent chunks within tight RSS.
    const std::size_t ra_cap = (deferred != nullptr) ? (static_cast<std::size_t>(256u) * 1024u) : kMaxTileCacheBytes;
    sc.ra_t_pool.max_bytes = ra_cap;
    sc.ra_n_pool.max_bytes = ra_cap;
    const bool use_umi = ch.has_umi || (cal_out != nullptr);
    sc.snv_id.assign(static_cast<std::size_t>(kTileBp), -1);
    sc.ind_id.assign(static_cast<std::size_t>(kTileBp), -1);

    std::map<std::pair<int64_t, int>, std::vector<RawReadObs>> t_sv_sa;
    std::vector<SvSaHit> sv_hits_buf;

    // Helpers shared across tiles
    auto accumulate_cov = [](LocusCounts& lc, const CollapsedObs& o, bool is_alt) { accumulate_cov_obs(lc, o, is_alt); };

    struct NormIndelRaw {
        bool is_del = false;
        bool has_ref_obs = false;
        int32_t t_alt_raw = 0;
        int32_t n_nearby_indel = 0;
        int32_t t_other_alt = 0;
        std::vector<RawReadObs> t_obs;
        std::vector<RawReadObs> n_obs;
    };
    struct SavedIndObs {
        IndelTable tbl;
        std::vector<RawReadObs> t_obs;
        std::vector<RawReadObs> n_obs;
    };
    auto make_norm_key = [&](int64_t anc, bool is_del, int dlen, const std::string& iseq, NormIndelKey& nk) -> bool {
        if (anc < rs0 || anc >= rs0 + rlen) return false;
        int64_t npos = anc;
        std::string ra, aa;
        if (is_del) {
            if (dlen < 1 || dlen > kMaxIndelLen || anc + 1 + dlen > rs0 + rlen) return false;
            ra = ref.substr(static_cast<std::size_t>(anc - rs0), static_cast<std::size_t>(1 + dlen));
            aa = ref.substr(static_cast<std::size_t>(anc - rs0), 1);
        } else {
            if (iseq.empty() || static_cast<int>(iseq.size()) > kMaxIndelLen) return false;
            ra = ref.substr(static_cast<std::size_t>(anc - rs0), 1);
            aa = ra + iseq;
        }
        for (char c : ra) if (base_to_idx(c) < 0) return false;
        for (char c : aa) if (base_to_idx(c) < 0) return false;
        if (ra == aa) return false;
        normalize_indel(ref, rs0, npos, ra, aa);
        if (npos < iv.start0 || npos >= iv.end0) return false;
        nk = {npos, std::move(ra), std::move(aa)};
        return true;
    };
    auto nearby_n_indel = [&](int64_t p0) -> int32_t {
        if (!has_normal) return 0;
        int32_t mx = 0;
        int64_t off = p0 - iv.start0;
        for (int d = -3; d <= 3; ++d) {
            if (off + d >= 0 && off + d < Lext) {
                mx = std::max<int32_t>(mx, static_cast<int32_t>(n_indel[static_cast<std::size_t>(off + d)]));
            }
        }
        return mx;
    };
    auto dedup_read_obs = [](std::vector<RawReadObs>& v) {
        if (v.size() <= 1) return;
        auto prio = [](int32_t a) noexcept -> int { return (a == 1) ? 0 : ((a == 2) ? 1 : 2); };
        std::sort(v.begin(), v.end(), [&](const RawReadObs& a, const RawReadObs& b_o) {
            if (a.has_mi != b_o.has_mi) return a.has_mi < b_o.has_mi;
            if (a.mol_h != b_o.mol_h) return a.mol_h < b_o.mol_h;
            if (a.mi_strand != b_o.mi_strand) return a.mi_strand < b_o.mi_strand;
            if (a.qh != b_o.qh) return a.qh < b_o.qh;
            if (a.is_r2 != b_o.is_r2) return a.is_r2 < b_o.is_r2;
            return prio(a.allele) < prio(b_o.allele);
        });
        std::size_t w = 1;
        for (std::size_t i = 1; i < v.size(); ++i) {
            const auto& p = v[w - 1];
            const auto& c = v[i];
            if (c.has_mi == p.has_mi && c.mol_h == p.mol_h && c.mi_strand == p.mi_strand
                && c.qh == p.qh && c.is_r2 == p.is_r2) continue;
            v[w++] = c;
        }
        v.resize(w);
    };
    // Helper computing nm_tot & aln_len with 64-bit packed-ref XOR fast path
    auto scan_read_nm = [&](const uint8_t* seq, int32_t qlen_m, const uint32_t* cig, uint32_t nc, int64_t rstart,
                            bool is_tumor, int64_t& sc_left, int64_t& sc_right, bool& has_clip, int& nm_tot, int& aln_len) {
        sc_left = -1; sc_right = -1; has_clip = false; nm_tot = 0; aln_len = 0;
        const uint8_t* germ_p = is_germ_alt.data();
        int64_t rp = rstart;
        int32_t qp = 0;
        for (uint32_t ci = 0; ci < nc; ++ci) {
            const int op = bam_cigar_op(cig[ci]);
            const int ln = bam_cigar_oplen(cig[ci]);
            if (op == BAM_CSOFT_CLIP) {
                has_clip = true;
                if (ci == 0) sc_left = rstart;
                else sc_right = rp;
                qp += ln;
            } else if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                if (is_tumor && qlen_m > 0) {
                    const int64_t k_lim = std::min<int64_t>(ln, std::max<int32_t>(0, qlen_m - qp));
                    const int64_t k_s = std::clamp<int64_t>(rs0 - rp, 0, k_lim);
                    const int64_t k_e = std::clamp<int64_t>(rs_end - rp, k_s, k_lim);
                    int64_t k = k_s;
                    auto nm_scalar = [&](int64_t kk) {
                        const int64_t g = rp + kk;
                        const int rb = static_cast<int>(ref_idx_p[g - rs0]);
                        const int qb = seq4_to_idx(bam_seqi(seq, qp + static_cast<int32_t>(kk)));
                        if (rb >= 0 && qb >= 0) {
                            ++aln_len;
                            if (rb != qb) {
                                const bool gmask = (g >= iv.start0 && g < iv.end0 && germ_p[static_cast<std::size_t>(g - iv.start0)] == static_cast<uint8_t>(qb));
                                if (!gmask) ++nm_tot;
                            }
                        }
                    };
                    if (k < k_e && ((qp + k) & 1)) { nm_scalar(k); ++k; }
                    while (k + 16 <= k_e) {
                        if (match16_exact_acgt(seq, qp + static_cast<int32_t>(k), ref_p0, ref_p1, rp + k - rs0)) {
                            aln_len += 16;
                        } else {
                            for (int j = 0; j < 16; ++j) nm_scalar(k + j);
                        }
                        k += 16;
                    }
                    for (; k < k_e; ++k) nm_scalar(k);
                }
                rp += ln; qp += ln;
            } else if (op == BAM_CINS) {
                if (is_tumor) nm_tot += ln;
                qp += ln;
            } else if (op == BAM_CDEL) {
                if (is_tumor) nm_tot += ln;
                rp += ln;
            } else if (op == BAM_CREF_SKIP) {
                rp += ln;
            }
        }
    };
    auto build_read_meta = [&](const ReadView& rv, bool is_tumor, bool& has_mi, Hash128& mih, uint8_t& mis,
                               Hash128& qh, Hash128& mol_h, uint8_t& mq, uint8_t& f1r2, uint8_t& is_rev, uint8_t& is_r2,
                               int64_t& sc_left, int64_t& sc_right, bool& has_clip, int& nm_tot, int& aln_len) {
        const uint16_t fl = rv.flag;
        has_mi = (rv.has_mi != 0); mih = rv.mih; mis = rv.mi_strand;
        mq = rv.resolve_mq(is_tumor);
        f1r2 = static_cast<uint8_t>(is_f1r2_read(fl));
        is_rev = static_cast<uint8_t>((fl & BAM_FREVERSE) != 0);
        is_r2 = static_cast<uint8_t>((fl & BAM_FREAD2) != 0);
        qh = hash_bytes_128(rv.qname, rv.qn_len);
        mol_h = has_mi ? mih : qh;
        scan_read_nm(rv.seq, rv.qlen, rv.cigar, rv.n_cigar, rv.pos, is_tumor, sc_left, sc_right, has_clip, nm_tot, aln_len);
    };

    std::map<NormIndelKey, LocusCounts> norm_indels;
    std::map<NormIndelKey, NormIndelRaw> raw_indels;
    std::vector<std::pair<NormIndelKey, RawReadObs>> pending_n_lclip;
    std::map<int64_t, SavedIndObs> saved_ind_obs;

    // Single-pass iterators with 1-read lookahead (zero redundant BGZF decode across Pass 1, Pass 2, lclip, realign)
    bam1_t* tb = h.b.get();
    bam1_t* nb = h.b2.get();
    Bam1Ptr fb_holder(bam_init1());
    bam1_t* fb = fb_holder.get(); // separate record for rare uncached streaming fallback while t_itr/n_itr hold lookahead
    HtsItrPtr t_itr(sam_itr_queryi(h.ti.get(), tid, static_cast<hts_pos_t>(iv.start0), static_cast<hts_pos_t>(iv.start0 + Lsv)));
    bool t_has = t_itr && (safe_sam_itr_next(h.tf.get(), t_itr.get(), tb) >= 0);

    int ntid_chunk = -1;
    HtsItrPtr n_itr;
    bool n_has = false;
    if (has_normal && h.nf && h.ni) {
        ntid_chunk = sam_hdr_name2tid(h.nh.get(), iv.chrom.c_str());
        if (ntid_chunk >= 0) {
            n_itr.reset(sam_itr_queryi(h.ni.get(), ntid_chunk, static_cast<hts_pos_t>(iv.start0), static_cast<hts_pos_t>(iv.start0 + Lclip)));
            n_has = n_itr && (safe_sam_itr_next(h.nf.get(), n_itr.get(), nb) >= 0);
        }
    }
    ChunkCalState cal_st;
    const bool do_cal = (cal_out != nullptr) && (t_itr != nullptr);
    if (do_cal) cal_st.init(sc, *cal_out, iv.start0, iv.end0, rs0, ntid_chunk >= 0);
    bool local_n_saw_mi = false;
    sc.t_win.reset(iv.start0, iv.start0);
    sc.n_win.active = false;
    if (ntid_chunk >= 0) sc.n_win.reset(iv.start0, iv.start0);

    auto ingest_tumor_read = [&](bam1_t* b, int64_t& max_rend_out, bool push_cache) {
        const uint16_t fl = b->core.flag;
        if (fl & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY)) return;
        bool has_mi = false; Hash128 mih{}; uint8_t mis = 0;
        int mq = 0;
        if (use_umi) {
            const bool want_mq = (b->core.qual != 0);
            FastAuxTags tags = want_mq ? scan_bam_aux_fast<true, true>(b) : scan_bam_aux_fast<true, false>(b);
            decode_umi_from_aux(tags, has_mi, mih, mis);
            if (!has_mi && (fl & BAM_FDUP)) return;
            mq = want_mq ? effective_mapq_from_aux(b, tags.as, tags.xs) : 0;
        } else {
            if (fl & BAM_FDUP) return;
            mq = effective_mapq(b);
        }
        const int64_t rstart = b->core.pos;
        if (do_cal && rstart < iv.end0) cal_st.add_tumor_read(b, has_mi, mih, mis, mq);
        if (mq >= 25 && rstart >= iv.start0 && rstart < iv.end0) {
            const int bi = static_cast<int>((rstart - iv.start0) / kBinBp);
            out.depth_bins[static_cast<std::size_t>(bi)].t_reads += 1;
        }
        const int32_t qlen = b->core.l_qseq;
        if (qlen <= 0) return;
        const uint8_t* __restrict__ seq = bam_get_seq(b);
        const uint8_t* __restrict__ qual = bam_get_qual(b);
        const bool has_qual = bam_has_qual(qual, qlen);
        const uint32_t* __restrict__ cigar = bam_get_cigar(b);
        const uint32_t nc = b->core.n_cigar;
        const int64_t rend_est = (nc == 1 && (bam_cigar_op(cigar[0]) == BAM_CMATCH || bam_cigar_op(cigar[0]) == BAM_CEQUAL || bam_cigar_op(cigar[0]) == BAM_CDIFF))
            ? (rstart + bam_cigar_oplen(cigar[0]))
            : bam_endpos(b);
        grow_t_ring(std::min(L, rend_est - iv.start0));
        uint16_t* __restrict__ t_cnt = sc.r_t_cnt.data();
        uint16_t* __restrict__ t_clean = sc.r_t_clean.data();
        uint16_t* __restrict__ t_hq = sc.r_t_hq_alt.data();
        int32_t* __restrict__ t_dr = sc.r_t_dref_hi.data();
        const bool mq30_q = has_qual && (mq >= 30);
        const bool mq1_q = has_qual && (mq >= 1);
        bool has_sv_clip = false;
        int64_t rp = rstart;
        int32_t qp = 0;
        for (uint32_t ci = 0; ci < nc; ++ci) {
            const int op = bam_cigar_op(cigar[ci]);
            const int ln = bam_cigar_oplen(cigar[ci]);
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                const int64_t k_lim = std::min<int64_t>(ln, std::max<int32_t>(0, qlen - qp));
                const int64_t k_s = std::clamp<int64_t>(iv.start0 - rp, 0, k_lim);
                const int64_t k_e = std::clamp<int64_t>(iv.end0 - rp, k_s, k_lim);
                if (mq30_q) {
                    int64_t k = k_s;
                    auto t_sc = [&](int64_t kk) {
                        const int32_t qidx = qp + static_cast<int32_t>(kk);
                        const int qb = seq4_to_idx(bam_seqi(seq, qidx));
                        if (qb < 0) return;
                        const int64_t off = rp + kk - iv.start0;
                        const std::size_t sl = static_cast<std::size_t>(off) & t_rmask;
                        const std::size_t idx4 = sl * 4 + static_cast<std::size_t>(qb);
                        if (t_cnt[idx4] < 65535) ++t_cnt[idx4];
                        const uint8_t qr = qual[qidx];
                        const int bq = (qr == 0xff) ? 0 : static_cast<int>(qr);
                        if (bq >= 20 && t_clean[idx4] < 65535) ++t_clean[idx4];
                        if (bq >= 8) {
                            const int8_t rb = ref_idx_p[ref_off0 + off];
                            if (rb >= 0 && qb != rb && t_hq[sl] < 65535) ++t_hq[sl];
                        }
                    };
                    if (k_e - k_s >= 8) {
                        if ((qp + k) & 1) { t_sc(k); ++k; }
                        int64_t run_s = -1;
                        while (k + 16 <= k_e) {
                            const int32_t qidx = qp + static_cast<int32_t>(k);
                            const int64_t g = rp + k;
                            const uint64_t qw0 = load_u64_unaligned(qual + qidx);
                            const uint64_t qw1 = load_u64_unaligned(qual + qidx + 8);
                            if (qual8_ge<20>(qw0) && qual8_ge<20>(qw1) && match16_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                if (run_s < 0) run_s = g - iv.start0;
                                k += 16;
                                continue;
                            }
                            if (qual8_ge<20>(qw0) && match8_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                if (run_s < 0) run_s = g - iv.start0;
                            } else {
                                if (run_s >= 0) { ++t_dr[static_cast<std::size_t>(run_s) & t_rmask]; --t_dr[static_cast<std::size_t>(g - iv.start0) & t_rmask]; run_s = -1; }
                                for (int j = 0; j < 8; ++j) t_sc(k + j);
                            }
                            if (qual8_ge<20>(qw1) && match8_exact_acgt(seq, qidx + 8, ref_p0, ref_p1, g + 8 - rs0)) {
                                if (run_s < 0) run_s = g + 8 - iv.start0;
                            } else {
                                if (run_s >= 0) { ++t_dr[static_cast<std::size_t>(run_s) & t_rmask]; --t_dr[static_cast<std::size_t>(g + 8 - iv.start0) & t_rmask]; run_s = -1; }
                                for (int j = 8; j < 16; ++j) t_sc(k + j);
                            }
                            k += 16;
                        }
                        if (k + 8 <= k_e) {
                            const int32_t qidx = qp + static_cast<int32_t>(k);
                            const int64_t g = rp + k;
                            if (qual8_ge<20>(load_u64_unaligned(qual + qidx)) && match8_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                if (run_s < 0) run_s = g - iv.start0;
                                k += 8;
                            }
                        }
                        if (k + 4 <= k_e) {
                            const int32_t qidx = qp + static_cast<int32_t>(k);
                            const int64_t g = rp + k;
                            if (qual4_ge<20>(qual + qidx) && match4_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                if (run_s < 0) run_s = g - iv.start0;
                                k += 4;
                            }
                        }
                        if (run_s >= 0) {
                            ++t_dr[static_cast<std::size_t>(run_s) & t_rmask];
                            --t_dr[static_cast<std::size_t>(rp + k - iv.start0) & t_rmask];
                        }
                    }
                    for (; k < k_e; ++k) t_sc(k);
                } else if (mq1_q) {
                    for (int64_t k = k_s; k < k_e; ++k) {
                        const int32_t qidx = qp + static_cast<int32_t>(k);
                        const int qb = seq4_to_idx(bam_seqi(seq, qidx));
                        if (qb < 0) continue;
                        const int64_t off = rp + k - iv.start0;
                        const std::size_t sl = static_cast<std::size_t>(off) & t_rmask;
                        const std::size_t idx4 = sl * 4 + static_cast<std::size_t>(qb);
                        if (t_cnt[idx4] < 65535) ++t_cnt[idx4];
                        const uint8_t qr = qual[qidx];
                        const int bq = (qr == 0xff) ? 0 : static_cast<int>(qr);
                        if (bq >= 8) {
                            const int8_t rb = ref_idx_p[ref_off0 + off];
                            if (rb >= 0 && qb != rb && t_hq[sl] < 65535) ++t_hq[sl];
                        }
                    }
                } else {
                    for (int64_t k = k_s; k < k_e; ++k) {
                        const int32_t qidx = qp + static_cast<int32_t>(k);
                        const int qb = seq4_to_idx(bam_seqi(seq, qidx));
                        if (qb < 0) continue;
                        const std::size_t sl = static_cast<std::size_t>(rp + k - iv.start0) & t_rmask;
                        const std::size_t idx4 = sl * 4 + static_cast<std::size_t>(qb);
                        if (t_cnt[idx4] < 65535) ++t_cnt[idx4];
                    }
                }
                rp += ln; qp += ln;
            } else if (op == BAM_CINS) {
                const int64_t anc = rp - 1;
                if (mq >= 5 && anc >= iv.start0 && anc < iv.start0 + Lext && t_indel[anc - iv.start0] < 65535) {
                    ++t_indel[anc - iv.start0];
                }
                qp += ln;
            } else if (op == BAM_CDEL) {
                const int64_t anc = rp - 1;
                if (mq >= 5 && anc >= iv.start0 && anc < iv.start0 + Lext && t_indel[anc - iv.start0] < 65535) {
                    ++t_indel[anc - iv.start0];
                }
                rp += ln;
            } else if (op == BAM_CSOFT_CLIP) {
                if (ln >= kMinClipLen) {
                    const bool is_lead = (ci == 0) || (ci == 1 && bam_cigar_op(cigar[0]) == BAM_CHARD_CLIP);
                    const bool is_trail = (ci + 1 == nc) || (ci + 2 == nc && bam_cigar_op(cigar[ci + 1]) == BAM_CHARD_CLIP);
                    if (mq >= 5) {
                        if (is_lead && rp >= iv.start0 && rp < iv.start0 + Lclip && t_lclip[static_cast<std::size_t>(rp - iv.start0)] < 65535) {
                            ++t_lclip[static_cast<std::size_t>(rp - iv.start0)];
                        }
                        if (is_trail && rp - 1 >= iv.start0 && rp - 1 < iv.start0 + Lext && t_rclip[static_cast<std::size_t>(rp - 1 - iv.start0)] < 65535) {
                            ++t_rclip[static_cast<std::size_t>(rp - 1 - iv.start0)];
                        }
                    }
                    if (is_lead || is_trail) has_sv_clip = true;
                }
                qp += ln;
            } else if (op == BAM_CREF_SKIP) {
                rp += ln;
            }
        }
        const int64_t rend = (rp > rstart) ? rp : (rstart + 1);
        if (rend > max_rend_out) max_rend_out = rend;
        if (push_cache) {
            const char* qn = bam_get_qname(b);
            sc.t_win.push(rstart, rend, fl, qlen, cigar, nc, seq, qual, has_qual,
                          qn, fast_qname_len(b, qn), static_cast<uint8_t>(mq), has_mi, mih, mis);
        }
        if (has_sv_clip) {
            extract_sa_del_hits(b, iv.chrom.c_str(), iv.chrom.size(), sv_hits_buf);
            if (!sv_hits_buf.empty()) {
                int mq_sp = effective_mapq_split(b);
                const char* qn = bam_get_qname(b);
                Hash128 qh = hash_bytes_128(qn, std::strlen(qn));
                Hash128 mol_h = has_mi ? mih : qh;
                uint8_t f1r2 = static_cast<uint8_t>(is_f1r2_read(fl));
                uint8_t is_rev = static_cast<uint8_t>((fl & BAM_FREVERSE) != 0);
                uint8_t is_r2 = static_cast<uint8_t>((fl & BAM_FREAD2) != 0);
                const uint8_t* nm_tag = bam_aux_get(b, "NM");
                int p_nm = nm_tag ? std::max(0, static_cast<int>(bam_aux2i(nm_tag))) : 0;
                int bs = 0;
                for (int32_t j = 0; j < qlen; ++j) bs += bam_bq_at(qual, j, qlen, has_qual);
                uint8_t mbq = static_cast<uint8_t>(std::clamp(bs / qlen, 0, kMaxPhredScore));
                for (const auto& ht : sv_hits_buf) {
                    if (ht.anc < rs0 || ht.anc + 1 + ht.dlen > rs0 + rlen) continue;
                    int64_t npos = ht.anc;
                    while (npos > rs0 && ref[static_cast<std::size_t>(npos - rs0)] == ref[static_cast<std::size_t>(npos + ht.dlen - rs0)]) --npos;
                    if (npos < iv.start0 || npos >= iv.end0) continue;
                    uint8_t mq_u = static_cast<uint8_t>(std::clamp(std::min(mq_sp, ht.sa_mq), 0, kMaxSamMapq));
                    int ed = std::min(ht.q_split, std::max(0, qlen - 1 - ht.q_split));
                    uint8_t nmb = bin_nm(p_nm + ht.sa_nm, std::max(1, ht.p_aln + ht.sa_aln));
                    t_sv_sa[{npos, ht.dlen}].push_back({mol_h, qh, 1, mis, static_cast<uint8_t>(has_mi),
                        mbq, mq_u, f1r2, is_rev, bin_end(ed), bin_clip(999, false), nmb, is_r2, static_cast<uint8_t>(!has_qual)});
                }
            }
        }
    };

    auto ingest_normal_read = [&](bam1_t* b) {
        const uint16_t fl = b->core.flag;
        if (fl & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY)) return;
        const int raw_mq = std::clamp(static_cast<int>(b->core.qual), 0, kMaxSamMapq);
        bool has_mi = false; Hash128 mih{}; uint8_t mis = 0;
        int mq = raw_mq;
        if (use_umi) {
            if (raw_mq >= 25) {
                FastAuxTags tags = scan_bam_aux_fast<true, true>(b);
                decode_umi_from_aux(tags, has_mi, mih, mis);
                if (has_mi) local_n_saw_mi = true;
                if (!has_mi && (fl & BAM_FDUP)) return;
                mq = effective_mapq_from_aux(b, tags.as, tags.xs);
            } else {
                parse_umi_tag(b, has_mi, mih, mis);
                if (has_mi) local_n_saw_mi = true;
                if (!has_mi && (fl & BAM_FDUP)) return;
            }
        } else {
            if (fl & BAM_FDUP) return;
            if (raw_mq >= 25) mq = effective_mapq(b);
        }
        const int64_t rstart = b->core.pos;
        if (mq >= 25 && rstart >= iv.start0 && rstart < iv.end0) {
            const int bi = static_cast<int>((rstart - iv.start0) / kBinBp);
            out.depth_bins[static_cast<std::size_t>(bi)].n_reads += 1;
        }
        const int32_t qlen = b->core.l_qseq;
        if (qlen <= 0) return;
        const uint8_t* __restrict__ seq = bam_get_seq(b);
        const uint8_t* __restrict__ qual = bam_get_qual(b);
        const bool has_qual = bam_has_qual(qual, qlen);
        const uint32_t* __restrict__ cigar = bam_get_cigar(b);
        const uint32_t nc = b->core.n_cigar;
        const int64_t rend_est = (nc == 1 && (bam_cigar_op(cigar[0]) == BAM_CMATCH || bam_cigar_op(cigar[0]) == BAM_CEQUAL || bam_cigar_op(cigar[0]) == BAM_CDIFF))
            ? (rstart + bam_cigar_oplen(cigar[0]))
            : bam_endpos(b);
        if (do_cal && mq >= 25 && rstart < iv.end0) cal_st.add_normal_read(b, mq, rend_est);
        grow_n_ring(std::min(L, rend_est - iv.start0));
        uint16_t* __restrict__ n_cnt = sc.r_n_cnt.data();
        uint16_t* __restrict__ n_clean = sc.r_n_clean.data();
        int32_t* __restrict__ n_dr = sc.r_n_dref_hi.data();
        const bool raw_mq5 = (raw_mq >= 5);
        const bool mq30 = (mq >= 30);
        int64_t rp = rstart;
        int32_t qp = 0;
        for (uint32_t ci = 0; ci < nc; ++ci) {
            const int op = bam_cigar_op(cigar[ci]);
            const int ln = bam_cigar_oplen(cigar[ci]);
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                if (raw_mq5) {
                    const int64_t k_lim = std::min<int64_t>(ln, std::max<int32_t>(0, qlen - qp));
                    const int64_t k_s = std::clamp<int64_t>(iv.start0 - rp, 0, k_lim);
                    const int64_t k_e = std::clamp<int64_t>(iv.end0 - rp, k_s, k_lim);
                    if (has_qual && mq30) {
                        int64_t k = k_s;
                        auto n_sc = [&](int64_t kk) {
                            const int32_t qidx = qp + static_cast<int32_t>(kk);
                            const uint8_t qr = qual[qidx];
                            const int bq = (qr == 0xff) ? 0 : static_cast<int>(qr);
                            if (bq < 10) return;
                            const int qb = seq4_to_idx(bam_seqi(seq, qidx));
                            if (qb < 0) return;
                            const std::size_t sl = static_cast<std::size_t>(rp + kk - iv.start0) & n_rmask;
                            const std::size_t idx4 = sl * 4 + static_cast<std::size_t>(qb);
                            if (n_cnt[idx4] < 65535) ++n_cnt[idx4];
                            if (bq >= 20 && n_clean[idx4] < 65535) ++n_clean[idx4];
                        };
                        if (k_e - k_s >= 8) {
                            if ((qp + k) & 1) { n_sc(k); ++k; }
                            int64_t run_s = -1;
                            while (k + 16 <= k_e) {
                                const int32_t qidx = qp + static_cast<int32_t>(k);
                                const int64_t g = rp + k;
                                const uint64_t qw0 = load_u64_unaligned(qual + qidx);
                                const uint64_t qw1 = load_u64_unaligned(qual + qidx + 8);
                                if (qual8_ge<20>(qw0) && qual8_ge<20>(qw1) && match16_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                    if (run_s < 0) run_s = g - iv.start0;
                                    k += 16;
                                    continue;
                                }
                                if (qual8_ge<20>(qw0) && match8_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                    if (run_s < 0) run_s = g - iv.start0;
                                } else {
                                    if (run_s >= 0) { ++n_dr[static_cast<std::size_t>(run_s) & n_rmask]; --n_dr[static_cast<std::size_t>(g - iv.start0) & n_rmask]; run_s = -1; }
                                    for (int j = 0; j < 8; ++j) n_sc(k + j);
                                }
                                if (qual8_ge<20>(qw1) && match8_exact_acgt(seq, qidx + 8, ref_p0, ref_p1, g + 8 - rs0)) {
                                    if (run_s < 0) run_s = g + 8 - iv.start0;
                                } else {
                                    if (run_s >= 0) { ++n_dr[static_cast<std::size_t>(run_s) & n_rmask]; --n_dr[static_cast<std::size_t>(g + 8 - iv.start0) & n_rmask]; run_s = -1; }
                                    for (int j = 8; j < 16; ++j) n_sc(k + j);
                                }
                                k += 16;
                            }
                            if (k + 8 <= k_e) {
                                const int32_t qidx = qp + static_cast<int32_t>(k);
                                const int64_t g = rp + k;
                                if (qual8_ge<20>(load_u64_unaligned(qual + qidx)) && match8_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                    if (run_s < 0) run_s = g - iv.start0;
                                    k += 8;
                                }
                            }
                            if (k + 4 <= k_e) {
                                const int32_t qidx = qp + static_cast<int32_t>(k);
                                const int64_t g = rp + k;
                                if (qual4_ge<20>(qual + qidx) && match4_exact_acgt(seq, qidx, ref_p0, ref_p1, g - rs0)) {
                                    if (run_s < 0) run_s = g - iv.start0;
                                    k += 4;
                                }
                            }
                            if (run_s >= 0) {
                                ++n_dr[static_cast<std::size_t>(run_s) & n_rmask];
                                --n_dr[static_cast<std::size_t>(rp + k - iv.start0) & n_rmask];
                            }
                        }
                        for (; k < k_e; ++k) n_sc(k);
                    } else if (has_qual) {
                        for (int64_t k = k_s; k < k_e; ++k) {
                            const int32_t qidx = qp + static_cast<int32_t>(k);
                            const uint8_t qr = qual[qidx];
                            const int bq = (qr == 0xff) ? 0 : static_cast<int>(qr);
                            if (bq < 10) continue;
                            const int qb = seq4_to_idx(bam_seqi(seq, qidx));
                            if (qb < 0) continue;
                            const std::size_t sl = static_cast<std::size_t>(rp + k - iv.start0) & n_rmask;
                            const std::size_t idx4 = sl * 4 + static_cast<std::size_t>(qb);
                            if (n_cnt[idx4] < 65535) ++n_cnt[idx4];
                        }
                    } else {
                        for (int64_t k = k_s; k < k_e; ++k) {
                            const int32_t qidx = qp + static_cast<int32_t>(k);
                            const int qb = seq4_to_idx(bam_seqi(seq, qidx));
                            if (qb < 0) continue;
                            const std::size_t sl = static_cast<std::size_t>(rp + k - iv.start0) & n_rmask;
                            const std::size_t idx4 = sl * 4 + static_cast<std::size_t>(qb);
                            if (n_cnt[idx4] < 65535) ++n_cnt[idx4];
                        }
                    }
                }
                rp += ln; qp += ln;
            } else if (op == BAM_CINS) {
                const int64_t anc = rp - 1;
                if (raw_mq5 && anc >= iv.start0 && anc < iv.start0 + Lext && n_indel[anc - iv.start0] < 65535) {
                    ++n_indel[anc - iv.start0];
                }
                qp += ln;
            } else if (op == BAM_CDEL) {
                const int64_t anc = rp - 1;
                if (raw_mq5 && anc >= iv.start0 && anc < iv.start0 + Lext && n_indel[anc - iv.start0] < 65535) {
                    ++n_indel[anc - iv.start0];
                }
                rp += ln;
            } else if (op == BAM_CSOFT_CLIP) {
                if (ln >= kMinClipLen && raw_mq5) {
                    const bool is_lead = (ci == 0) || (ci == 1 && bam_cigar_op(cigar[0]) == BAM_CHARD_CLIP);
                    const bool is_trail = (ci + 1 == nc) || (ci + 2 == nc && bam_cigar_op(cigar[ci + 1]) == BAM_CHARD_CLIP);
                    if (is_lead && rp >= iv.start0 && rp < iv.start0 + Lclip && n_lclip[static_cast<std::size_t>(rp - iv.start0)] < 65535) {
                        ++n_lclip[static_cast<std::size_t>(rp - iv.start0)];
                    }
                    if (is_trail && rp - 1 >= iv.start0 && rp - 1 < iv.start0 + Lext && n_rclip[static_cast<std::size_t>(rp - 1 - iv.start0)] < 65535) {
                        ++n_rclip[static_cast<std::size_t>(rp - 1 - iv.start0)];
                    }
                }
                qp += ln;
            } else if (op == BAM_CREF_SKIP) {
                rp += ln;
            }
        }
        const int64_t rend = (rp > rstart) ? rp : (rstart + 1);
        {
            const char* qn = bam_get_qname(b);
            sc.n_win.push(rstart, rend, fl, qlen, cigar, nc, seq, qual, has_qual,
                          qn, fast_qname_len(b, qn), static_cast<uint8_t>(raw_mq), has_mi, mih, mis);
        }
    };

    // Collect candidate positions from any ultra-deep tile that exceeds kMaxTileCacheBytes and stream them after iterators close.
    std::vector<int64_t> def_snv_cands, def_ind_cands, def_lclip_cands;
    LocusCollapsed t_lc, n_lc;
    std::vector<int64_t> tile_snv, tile_ind, tile_lclip, tile_all;
    std::vector<std::vector<RawReadObs>> t_snv_obs, n_snv_obs, t_ind_obs, n_ind_obs;
    std::vector<IndelTable> ind_tables;
    int64_t t_max_rend = iv.start0;

    auto process_snv_ind_batch = [&](
        const std::vector<int64_t>& snv_cands,
        const std::vector<int64_t>& ind_cands,
        const ChunkReadCache& t_cache_use,
        const ChunkReadCache& n_cache_use,
        int64_t id_base,
        int64_t id_len_snv,
        int64_t id_len_ind,
        bool save_tail_ind
    ) {
        tile_all.clear();
        tile_all.reserve(snv_cands.size() + ind_cands.size());
        tile_all.insert(tile_all.end(), snv_cands.begin(), snv_cands.end());
        tile_all.insert(tile_all.end(), ind_cands.begin(), ind_cands.end());
        std::sort(tile_all.begin(), tile_all.end());
        tile_all.erase(std::unique(tile_all.begin(), tile_all.end()), tile_all.end());
        if (tile_all.empty()) return;

        std::vector<std::pair<int64_t, int64_t>> fetch_wins;
        if (tile_all.size() <= 160 && !t_cache_use.active) {
            for (int64_t p : tile_all) {
                if (!fetch_wins.empty() && p <= fetch_wins.back().second + 250) {
                    fetch_wins.back().second = std::max(fetch_wins.back().second, p + 1);
                } else {
                    fetch_wins.emplace_back(p, p + 1);
                }
            }
        } else {
            fetch_wins.emplace_back(tile_all.front(), tile_all.back() + 1);
        }

        if (sc.snv_id.size() < static_cast<std::size_t>(id_len_snv)) sc.snv_id.assign(static_cast<std::size_t>(id_len_snv), -1);
        if (sc.ind_id.size() < static_cast<std::size_t>(id_len_ind)) sc.ind_id.assign(static_cast<std::size_t>(id_len_ind), -1);
        int32_t* snv_id_p = sc.snv_id.data();
        int32_t* ind_id_p = sc.ind_id.data();
        for (std::size_t i = 0; i < snv_cands.size(); ++i) snv_id_p[static_cast<std::size_t>(snv_cands[i] - id_base)] = static_cast<int32_t>(i);
        for (std::size_t i = 0; i < ind_cands.size(); ++i) ind_id_p[static_cast<std::size_t>(ind_cands[i] - id_base)] = static_cast<int32_t>(i);

        t_snv_obs.resize(snv_cands.size());
        for (auto& v : t_snv_obs) v.clear();
        n_snv_obs.resize(has_normal ? snv_cands.size() : 0);
        for (auto& v : n_snv_obs) v.clear();
        ind_tables.assign(ind_cands.size(), IndelTable{});
        t_ind_obs.resize(ind_cands.size());
        for (auto& v : t_ind_obs) v.clear();
        n_ind_obs.resize(has_normal ? ind_cands.size() : 0);
        for (auto& v : n_ind_obs) v.clear();

        auto collect_one = [&](const ChunkReadCache& cache, samFile* sf, hts_idx_t* idx, int qtid, bool is_tumor) {
            if (qtid < 0) return;
            const int64_t* ap_p = tile_all.data();
            const std::size_t ap_n = tile_all.size();
            for (const auto& w : fetch_wins) {
                std::size_t pos_cur = static_cast<std::size_t>(std::lower_bound(ap_p, ap_p + ap_n, w.first) - ap_p);
                for_each_read_window(cache, sf, idx, qtid, use_umi, fb, w.first, w.second, [&](const ReadView& rv) -> bool {
                    const int64_t rstart = rv.pos;
                    const int64_t rend = rv.rend;
                    const int64_t lo = (rstart > w.first) ? rstart : w.first;
                    const int64_t hi = (rend < w.second) ? rend : w.second;
                    if (lo >= hi) return true;
                    while (pos_cur < ap_n && ap_p[pos_cur] < lo) ++pos_cur;
                    if (pos_cur >= ap_n) return false;
                    if (ap_p[pos_cur] >= hi) return true;

                    const uint16_t fl = rv.flag;
                    const bool has_mi = (rv.has_mi != 0);
                    const Hash128 mih = rv.mih;
                    const uint8_t mis = rv.mi_strand;
                    const int32_t qlen = rv.qlen;
                    const uint8_t* seq = rv.seq;
                    const uint8_t* qual = rv.qual;
                    const bool has_qual = (rv.has_qual != 0);
                    const uint32_t* cigar = rv.cigar;
                    const uint32_t nc = rv.n_cigar;
                    const uint8_t mq = rv.resolve_mq(is_tumor);
                    const uint8_t f1r2 = static_cast<uint8_t>(is_f1r2_read(fl));
                    const uint8_t is_rev = static_cast<uint8_t>((fl & BAM_FREVERSE) != 0);
                    const uint8_t is_r2 = static_cast<uint8_t>((fl & BAM_FREAD2) != 0);
                    const Hash128 qh = hash_bytes_128(rv.qname, rv.qn_len);
                    const Hash128 mol_h = has_mi ? mih : qh;

                    int64_t sc_left = -1, sc_right = -1;
                    bool has_clip = false;
                    int nm_tot = 0, aln_len = 0;
                    scan_read_nm(seq, qlen, cigar, nc, rstart, is_tumor, sc_left, sc_right, has_clip, nm_tot, aln_len);

                    int64_t rp = rstart;
                    int32_t qp = 0;
                    std::size_t ip = pos_cur;
                    for (uint32_t ci = 0; ci < nc; ++ci) {
                        const int op = bam_cigar_op(cigar[ci]);
                        const int ln = bam_cigar_oplen(cigar[ci]);
                        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                            const int64_t k_s = std::max<int64_t>(0, lo - rp);
                            const int64_t k_e = std::min<int64_t>(ln, hi - rp);
                            if (k_s < k_e) {
                                const int64_t seg_lo = rp + k_s;
                                const int64_t seg_hi = rp + k_e;
                                while (ip < ap_n && ap_p[ip] < seg_lo) ++ip;
                                while (ip < ap_n && ap_p[ip] < seg_hi) {
                                    const int64_t g = ap_p[ip];
                                    const int32_t k = static_cast<int32_t>(g - rp);
                                    const int64_t loff = g - id_base;
                                    if (loff >= 0 && loff < id_len_snv && qp + k < qlen) {
                                        const int32_t sid = snv_id_p[static_cast<std::size_t>(loff)];
                                        if (sid >= 0) {
                                            const int qb = seq4_to_idx(bam_seqi(seq, qp + k));
                                            if (qb >= 0) {
                                                const int rb = static_cast<int>(ref_idx_p[g - rs0]);
                                                const uint8_t bq = bam_bq_at(qual, qp + k, qlen, has_qual);
                                                const int ed = std::min(qp + k, qlen - 1 - (qp + k));
                                                int cd = 999;
                                                if (sc_left >= 0) cd = std::min(cd, static_cast<int>(std::abs(g - sc_left)));
                                                if (sc_right >= 0) cd = std::min(cd, static_cast<int>(std::abs(g - sc_right)));
                                                const int ex_nm = std::max(0, nm_tot - (qb != rb ? 1 : 0));
                                                RawReadObs obs{mol_h, qh, qb, mis, static_cast<uint8_t>(has_mi), bq, mq, f1r2, is_rev,
                                                    bin_end(ed), bin_clip(cd, has_clip), bin_nm(ex_nm, aln_len), is_r2, static_cast<uint8_t>(!has_qual)};
                                                if (is_tumor) t_snv_obs[static_cast<std::size_t>(sid)].push_back(obs);
                                                else n_snv_obs[static_cast<std::size_t>(sid)].push_back(obs);
                                            }
                                        }
                                    }
                                    if (loff >= 0 && loff < id_len_ind && qp + k < qlen) {
                                        const int32_t iid = ind_id_p[static_cast<std::size_t>(loff)];
                                        if (iid >= 0) {
                                            int32_t ial = 0;
                                            uint8_t bq = bam_bq_at(qual, qp + k, qlen, has_qual);
                                            bool resolved_rclip = false;
                                            int clip_mm = 0, clip_chk = 0;
                                            if (k == ln - 1 && ci + 1 < nc) {
                                                int nop = bam_cigar_op(cigar[ci + 1]);
                                                int nln = bam_cigar_oplen(cigar[ci + 1]);
                                                if (nop == BAM_CINS && nln >= 1 && nln <= kMaxIndelLen) {
                                                    if (qp + ln + nln > qlen) {
                                                        ial = -1;
                                                    } else {
                                                        std::string key = "I:";
                                                        key.reserve(2 + static_cast<std::size_t>(nln));
                                                        int bq_sum = 0; bool ok = true;
                                                        for (int j = 0; j < nln; ++j) {
                                                            int ib = seq4_to_idx(bam_seqi(seq, qp + ln + j));
                                                            if (ib < 0) { ok = false; break; }
                                                            key.push_back(idx_to_base(ib));
                                                            bq_sum += bam_bq_at(qual, qp + ln + j, qlen, has_qual);
                                                        }
                                                        if (ok) {
                                                            ial = ind_tables[static_cast<std::size_t>(iid)].intern(key);
                                                            bq = static_cast<uint8_t>(std::clamp(bq_sum / nln, 0, kMaxPhredScore));
                                                        }
                                                    }
                                                } else if (nop == BAM_CDEL && nln >= 1 && nln <= kMaxIndelLen) {
                                                    ial = ind_tables[static_cast<std::size_t>(iid)].intern("D:" + std::to_string(nln));
                                                } else if (nop == BAM_CSOFT_CLIP && nln >= kMinClipLen && mq >= 5
                                                           && (ci + 2 == nc || (ci + 3 == nc && bam_cigar_op(cigar[ci + 2]) == BAM_CHARD_CLIP))) {
                                                    if (qp + ln + nln > qlen) {
                                                        ial = -1;
                                                    } else {
                                                        sc.cseq_buf.assign(static_cast<std::size_t>(nln), 'N');
                                                        for (int j = 0; j < nln; ++j) {
                                                            int ib = seq4_to_idx(bam_seqi(seq, qp + ln + j));
                                                            if (ib >= 0) sc.cseq_buf[static_cast<std::size_t>(j)] = idx_to_base(ib);
                                                        }
                                                        auto hit = resolve_right_clip_indel(sc.cseq_buf.data(), nln, ref, (g + 1) - rs0);
                                                        if (hit.valid) {
                                                            std::string key; int bq_len = 0; bool ok = true;
                                                            if (hit.is_del) {
                                                                key = "D:" + std::to_string(hit.len);
                                                                bq_len = hit.checked;
                                                            } else {
                                                                for (int j = 0; j < hit.len; ++j) {
                                                                    if (sc.cseq_buf[static_cast<std::size_t>(j)] == 'N') { ok = false; break; }
                                                                }
                                                                if (ok) {
                                                                    key = "I:" + sc.cseq_buf.substr(0, static_cast<std::size_t>(hit.len));
                                                                    bq_len = hit.len + hit.checked;
                                                                }
                                                            }
                                                            if (ok) {
                                                                ial = ind_tables[static_cast<std::size_t>(iid)].intern(key);
                                                                if (ial > 0 && bq_len > 0) {
                                                                    int bq_sum = 0;
                                                                    for (int j = 0; j < bq_len; ++j) bq_sum += bam_bq_at(qual, qp + ln + j, qlen, has_qual);
                                                                    bq = static_cast<uint8_t>(std::clamp(bq_sum / bq_len, 0, 60));
                                                                    resolved_rclip = true;
                                                                    clip_mm = hit.checked - hit.matches;
                                                                    clip_chk = hit.checked;
                                                                }
                                                            }
                                                        }
                                                    }
                                                }
                                            }
                                            if (ial >= 0) {
                                                int ed = std::min(qp + k, qlen - 1 - (qp + k));
                                                int cd = 999; bool eff_clip = has_clip; int ex_nm = nm_tot; int eff_aln = aln_len;
                                                if (resolved_rclip) {
                                                    if (sc_left >= 0) cd = static_cast<int>(std::abs(g - sc_left));
                                                    eff_clip = (sc_left >= 0);
                                                    ex_nm = nm_tot + clip_mm;
                                                    eff_aln = aln_len + clip_chk;
                                                } else {
                                                    int own_len = (ial > 0 && k == ln - 1 && ci + 1 < nc) ? bam_cigar_oplen(cigar[ci + 1]) : 0;
                                                    if (sc_left >= 0) cd = std::min(cd, static_cast<int>(std::abs(g - sc_left)));
                                                    if (sc_right >= 0) cd = std::min(cd, static_cast<int>(std::abs(g - sc_right)));
                                                    ex_nm = std::max(0, nm_tot - own_len);
                                                }
                                                RawReadObs obs{mol_h, qh, ial, mis, static_cast<uint8_t>(has_mi), bq, mq, f1r2, is_rev,
                                                    bin_end(ed), bin_clip(cd, eff_clip), bin_nm(ex_nm, eff_aln), is_r2, static_cast<uint8_t>(!has_qual)};
                                                if (is_tumor) t_ind_obs[static_cast<std::size_t>(iid)].push_back(obs);
                                                else n_ind_obs[static_cast<std::size_t>(iid)].push_back(obs);
                                            }
                                        }
                                    }
                                    ++ip;
                                }
                            }
                            rp += ln; qp += ln;
                        } else if (op == BAM_CINS || op == BAM_CSOFT_CLIP) {
                            qp += ln;
                        } else if (op == BAM_CDEL || op == BAM_CREF_SKIP) {
                            rp += ln;
                        }
                    }
                    return true;
                });
            }
        };

        collect_one(t_cache_use, h.tf.get(), h.ti.get(), tid, true);
        if (has_normal && h.nf && h.ni) {
            collect_one(n_cache_use, h.nf.get(), h.ni.get(), ntid_chunk, false);
        }

        // Clear only touched slots in snv_id / ind_id
        for (int64_t p : snv_cands) snv_id_p[static_cast<std::size_t>(p - id_base)] = -1;
        for (int64_t p : ind_cands) ind_id_p[static_cast<std::size_t>(p - id_base)] = -1;

        // Build SNV CandidateCalls immediately (freeing t_snv_obs/n_snv_obs per tile)
        for (std::size_t sid = 0; sid < snv_cands.size(); ++sid) {
            const int64_t g = snv_cands[sid];
            const int rb = static_cast<int>(ref_idx_p[g - rs0]);
            if (rb < 0) continue;
            collapse_observations(t_snv_obs[sid], 4, t_lc);
            int cnt_dup[4] = {0, 0, 0, 0};
            int cnt_all[4] = {0, 0, 0, 0};
            for (const auto& o : t_lc.obs) {
                if (o.allele >= 0 && o.allele < 4) {
                    cnt_all[o.allele]++;
                    if (o.is_duplex) cnt_dup[o.allele]++;
                }
            }
            int best_a = -1;
            for (int a = 0; a < 4; ++a) {
                if (a == rb) continue;
                if (best_a < 0 || cnt_dup[a] > cnt_dup[best_a]
                    || (cnt_dup[a] == cnt_dup[best_a] && cnt_all[a] > cnt_all[best_a])) {
                    best_a = a;
                }
            }
            if (best_a < 0 || cnt_all[best_a] < 2) continue;
            LocusCounts lc;
            lc.is_indel = false;
            lc.has_normal = has_normal;
            lc.ref_idx = rb;
            lc.alt_idx = best_a;
            lc.hplen = homopolymer_len(ref, g - rs0);
            lc.rep_bin = tandem_repeat_bin(ref, g - rs0);
            lc.t_n_dup_tot = t_lc.n_dup_tot;
            for (int32_t da : t_lc.disc_alleles) if (da == best_a) lc.t_k_disc++;
            int n_all[4] = {0, 0, 0, 0};
            if (has_normal) {
                collapse_observations(n_snv_obs[sid], 4, n_lc);
                for (const auto& o : n_lc.obs) {
                    if (o.allele >= 0 && o.allele < 4 && (o.is_duplex || ((o.no_qual || o.bq >= kMinNormalSnvBq) && o.mq >= 5))) n_all[o.allele]++;
                }
                lc.n_dp = n_all[0] + n_all[1] + n_all[2] + n_all[3];
                lc.n_alt = n_all[best_a];
            }
            for (const auto& o : t_lc.obs) {
                if (o.allele == best_a) accumulate_cov(lc, o, true);
                else if (o.allele == rb) accumulate_cov(lc, o, false);
                else if (o.allele >= 0 && o.allele < 4) {
                    bool is_germ_other = has_normal && lc.n_dp >= 10 && n_all[o.allele] * 5 >= lc.n_dp;
                    if (!is_germ_other && o.bq >= 20 && o.mq >= 20) lc.t_other_alt++;
                }
            }
            CandidateCall cc;
            cc.chrom = iv.chrom;
            cc.pos0 = g;
            cc.seg_id = iv.seg_id;
            cc.ref = std::string(1, idx_to_base(rb));
            cc.alt = std::string(1, idx_to_base(best_a));
            cc.counts = lc;
            out.candidates.push_back(std::move(cc));
        }

        // Ingest ind_cands: short indels -> norm_indels, long indels -> raw_indels
        for (std::size_t iid = 0; iid < ind_cands.size(); ++iid) {
            const auto& tbl = ind_tables[iid];
            if (tbl.keys.empty()) continue;
            const int64_t anc = ind_cands[iid];
            if (anc < rs0 || anc >= rs0 + rlen) continue;
            const int n_al = static_cast<int>(tbl.keys.size()) + 1;
            std::vector<int> t_raw_cnt(static_cast<std::size_t>(n_al), 0);
            for (const auto& o : t_ind_obs[iid]) {
                if (o.allele >= 0 && o.allele < n_al) ++t_raw_cnt[static_cast<std::size_t>(o.allele)];
            }
            bool has_short = false, has_long = false;
            for (int a = 1; a < n_al; ++a) {
                if (t_raw_cnt[static_cast<std::size_t>(a)] < 1) continue;
                const std::string& key = tbl.keys[static_cast<std::size_t>(a - 1)];
                int idiff_a = (key[0] == 'D') ? std::stoi(key.substr(2)) : static_cast<int>(key.size() - 2);
                if (idiff_a < kMinClipIndelLen) {
                    if (t_raw_cnt[static_cast<std::size_t>(a)] >= 2) has_short = true;
                } else {
                    has_long = true;
                }
            }
            if (has_short || has_long) {
                int32_t n_near_anc = nearby_n_indel(anc);
                if (has_short) {
                    collapse_observations(t_ind_obs[iid], n_al, t_lc);
                    std::vector<int> n_al_cnt;
                    int n_dp_loc = 0, n_any_ind = n_near_anc;
                    if (has_normal) {
                        collapse_observations(n_ind_obs[iid], n_al, n_lc);
                        n_al_cnt.assign(static_cast<std::size_t>(n_al), 0);
                        int n_nonref = 0;
                        for (const auto& o : n_lc.obs) {
                            if (o.allele >= 0 && o.allele < n_al) {
                                n_al_cnt[static_cast<std::size_t>(o.allele)]++;
                                n_dp_loc++;
                                if (o.allele > 0) ++n_nonref;
                            }
                        }
                        n_any_ind = std::max(n_any_ind, n_nonref);
                    }
                    std::vector<int> t_al_cnt(static_cast<std::size_t>(n_al), 0);
                    for (const auto& o : t_lc.obs) if (o.allele >= 0 && o.allele < n_al) t_al_cnt[static_cast<std::size_t>(o.allele)]++;
                    int tot_alt_ind = 0;
                    for (int a = 1; a < n_al; ++a) tot_alt_ind += t_al_cnt[static_cast<std::size_t>(a)];
                    for (int a = 1; a < n_al; ++a) {
                        if (t_al_cnt[static_cast<std::size_t>(a)] < 2) continue;
                        const std::string& key = tbl.keys[static_cast<std::size_t>(a - 1)];
                        bool is_del = (key[0] == 'D');
                        int dlen = is_del ? std::stoi(key.substr(2)) : 0;
                        std::string iseq = is_del ? std::string{} : key.substr(2);
                        int idiff_a = is_del ? dlen : static_cast<int>(iseq.size());
                        if (idiff_a >= kMinClipIndelLen) continue;
                        NormIndelKey nk;
                        if (!make_norm_key(anc, is_del, dlen, iseq, nk)) continue;
                        auto& lc = norm_indels[nk];
                        bool first = (lc.t_ss_alt + lc.t_k_dup == 0);
                        if (first) {
                            lc.is_indel = true;
                            lc.is_del = is_del;
                            lc.has_normal = has_normal;
                            lc.hplen = homopolymer_len(ref, nk.pos0 - rs0);
                            lc.rep_bin = tandem_repeat_bin(ref, nk.pos0 - rs0, 4);
                            lc.indel_len = std::max(1, std::abs(static_cast<int>(nk.alt.size()) - static_cast<int>(nk.ref.size())));
                            lc.t_n_dup_tot = t_lc.n_dup_tot;
                            lc.n_dp = n_dp_loc;
                            lc.n_alt = has_normal ? n_al_cnt[static_cast<std::size_t>(a)] : 0;
                            lc.n_nearby_indel = n_any_ind;
                            lc.t_other_alt = std::max(0, tot_alt_ind - t_al_cnt[static_cast<std::size_t>(a)]);
                            for (const auto& o : t_lc.obs) {
                                if (o.allele == a) accumulate_cov(lc, o, true);
                                else if (o.allele == 0) accumulate_cov(lc, o, false);
                            }
                        } else {
                            for (const auto& o : t_lc.obs) if (o.allele == a) accumulate_cov(lc, o, true);
                            if (has_normal) lc.n_alt += n_al_cnt[static_cast<std::size_t>(a)];
                        }
                        if (t_cache_use.active) {
                            const int64_t qbeg = std::max<int64_t>(0, nk.pos0 - 2);
                            sc.ra_t_pool.snapshot_window(nk.pos0, t_cache_use, qbeg, nk.pos0 + 3);
                            if (has_normal && n_cache_use.active) {
                                sc.ra_n_pool.snapshot_window(nk.pos0, n_cache_use, qbeg, nk.pos0 + 3);
                            }
                        }
                    }
                }
                if (has_long) {
                    for (int a = 1; a < n_al; ++a) {
                        if (t_raw_cnt[static_cast<std::size_t>(a)] < 1) continue;
                        const std::string& key = tbl.keys[static_cast<std::size_t>(a - 1)];
                        bool is_del = (key[0] == 'D');
                        int dlen = is_del ? std::stoi(key.substr(2)) : 0;
                        std::string iseq = is_del ? std::string{} : key.substr(2);
                        int idiff_a = is_del ? dlen : static_cast<int>(iseq.size());
                        if (idiff_a < kMinClipIndelLen) continue;
                        NormIndelKey nk;
                        if (!make_norm_key(anc, is_del, dlen, iseq, nk)) continue;
                        auto& ri = raw_indels[nk];
                        ri.is_del = is_del;
                        ri.t_alt_raw += t_raw_cnt[static_cast<std::size_t>(a)];
                        ri.n_nearby_indel = std::max(ri.n_nearby_indel, std::max(n_near_anc, nearby_n_indel(nk.pos0)));
                        const int64_t noff = nk.pos0 - iv.start0;
                        const bool canon_in_cands = (noff >= 0 && noff < Lext && ind_is_cand[static_cast<std::size_t>(noff)] != 0);
                        const bool copy_ref = !ri.has_ref_obs && (anc == nk.pos0 || !canon_in_cands);
                        if (copy_ref) ri.has_ref_obs = true;
                        for (const auto& o : t_ind_obs[iid]) {
                            if (o.allele == a) { RawReadObs c = o; c.allele = 1; ri.t_obs.push_back(c); }
                            else if (copy_ref && o.allele == 0) ri.t_obs.push_back(o);
                            else if (copy_ref && o.allele > 0) { RawReadObs c = o; c.allele = 2; ri.t_obs.push_back(c); }
                        }
                        if (has_normal) {
                            for (const auto& o : n_ind_obs[iid]) {
                                if (o.allele == a) { RawReadObs c = o; c.allele = 1; ri.n_obs.push_back(c); }
                                else if (copy_ref && o.allele == 0) ri.n_obs.push_back(o);
                                else if (copy_ref && o.allele > 0) { RawReadObs c = o; c.allele = 2; ri.n_obs.push_back(c); }
                            }
                        }
                        if (t_cache_use.active) {
                            const int64_t qbeg = std::max<int64_t>(0, nk.pos0 - 2);
                            sc.ra_t_pool.snapshot_window(nk.pos0, t_cache_use, qbeg, nk.pos0 + 3);
                            if (has_normal && n_cache_use.active) {
                                sc.ra_n_pool.snapshot_window(nk.pos0, n_cache_use, qbeg, nk.pos0 + 3);
                            }
                        }
                    }
                }
            }
            if (save_tail_ind && !t_ind_obs[iid].empty()) {
                saved_ind_obs[anc] = SavedIndObs{std::move(ind_tables[iid]), std::move(t_ind_obs[iid]),
                                                 has_normal ? std::move(n_ind_obs[iid]) : std::vector<RawReadObs>{}};
            }
        }
    };

    auto scan_lclip_batch = [&](
        const std::vector<int64_t>& lc_pos,
        const ChunkReadCache& cache,
        samFile* sf, hts_idx_t* idx, int qtid,
        bool is_tumor
    ) {
        if (lc_pos.empty() || qtid < 0) return;
        auto handle_rv = [&](const ReadView& rv) -> bool {
            const int64_t rstart = rv.pos;
            const uint32_t* cig = rv.cigar;
            const uint32_t nc = rv.n_cigar;
            if (nc == 0) return true;
            const uint32_t sc_ci = (bam_cigar_op(cig[0]) == BAM_CHARD_CLIP && nc > 1) ? 1u : 0u;
            if (bam_cigar_op(cig[sc_ci]) != BAM_CSOFT_CLIP) return true;
            const int slen = bam_cigar_oplen(cig[sc_ci]);
            if (slen < kMinClipLen) return true;
            const int32_t qlen = rv.qlen;
            if (qlen < slen) return true;
            const int mq_i = static_cast<int>(rv.resolve_mq(is_tumor));
            if (mq_i < 5) return true;
            const uint8_t* seq = rv.seq;
            const uint8_t* qual = rv.qual;
            const bool has_qual = (rv.has_qual != 0);
            sc.cseq_buf.assign(static_cast<std::size_t>(slen), 'N');
            for (int j = 0; j < slen; ++j) {
                int ib = seq4_to_idx(bam_seqi(seq, j));
                if (ib >= 0) sc.cseq_buf[static_cast<std::size_t>(j)] = idx_to_base(ib);
            }
            auto hit = resolve_left_clip_indel(sc.cseq_buf.data(), slen, ref, rstart - rs0);
            if (!hit.valid) return true;
            const int64_t anc = hit.is_del ? (rstart - hit.len - 1) : (rstart - 1);
            const std::string iseq = hit.is_del ? std::string{} : sc.cseq_buf.substr(static_cast<std::size_t>(slen - hit.len), static_cast<std::size_t>(hit.len));
            NormIndelKey nk;
            if (!make_norm_key(anc, hit.is_del, hit.is_del ? hit.len : 0, iseq, nk)) return true;
            if (!is_tumor && !cache.active && raw_indels.find(nk) == raw_indels.end()) return true;
            bool has_mi = false; Hash128 mih{}; uint8_t mis = 0;
            Hash128 qh{}, mol_h{}; uint8_t mq = 0, f1r2 = 0, is_rev = 0, is_r2 = 0;
            int64_t sc_left = -1, sc_right = -1; bool has_clip = false; int nm_tot = 0, aln_len = 0;
            build_read_meta(rv, is_tumor, has_mi, mih, mis, qh, mol_h, mq, f1r2, is_rev, is_r2, sc_left, sc_right, has_clip, nm_tot, aln_len);
            const int bq_start = hit.is_del ? (slen - hit.checked) : (slen - hit.len - hit.checked);
            int bq_sum = 0;
            for (int j = std::max(0, bq_start); j < slen; ++j) bq_sum += bam_bq_at(qual, j, qlen, has_qual);
            const int bq_cnt = std::max(1, slen - std::max(0, bq_start));
            const uint8_t bq = static_cast<uint8_t>(std::clamp(bq_sum / bq_cnt, 0, 60));
            const int ed = std::min(slen, std::max(0, qlen - 1 - slen));
            const int cd = (sc_right >= 0) ? static_cast<int>(std::abs(rstart - sc_right)) : 999;
            const int ex_nm = nm_tot + (hit.checked - hit.matches);
            RawReadObs obs{mol_h, qh, 1, mis, static_cast<uint8_t>(has_mi), bq, mq, f1r2, is_rev,
                bin_end(ed), bin_clip(cd, sc_right >= 0), bin_nm(ex_nm, aln_len + hit.checked), is_r2, static_cast<uint8_t>(!has_qual)};
            if (is_tumor) {
                auto& ri = raw_indels[nk];
                ri.is_del = hit.is_del;
                ri.t_alt_raw += 1;
                ri.n_nearby_indel = std::max(ri.n_nearby_indel, nearby_n_indel(nk.pos0));
                ri.t_obs.push_back(obs);
                if (cache.active) {
                    const int64_t qbeg = std::max<int64_t>(0, nk.pos0 - 2);
                    sc.ra_t_pool.snapshot_window(nk.pos0, cache, qbeg, nk.pos0 + 3);
                }
            } else if (cache.active) {
                pending_n_lclip.emplace_back(std::move(nk), obs);
            } else {
                raw_indels[nk].n_obs.push_back(obs);
            }
            return true;
        };
        if (cache.covers(lc_pos.front(), lc_pos.back() + 1)) {
            const auto& reads = cache.reads;
            auto rit_beg = reads.begin();
            for (int64_t p : lc_pos) {
                auto it = std::lower_bound(rit_beg, reads.end(), p,
                    [](const CachedRead& cr, int64_t v) { return cr.pos < v; });
                rit_beg = it;
                for (; it != reads.end() && it->pos == p; ++it) {
                    handle_rv(cache.view(static_cast<std::size_t>(it - reads.begin())));
                }
            }
        } else {
            std::vector<std::pair<int64_t, int64_t>> wins;
            if (lc_pos.size() <= 160) {
                for (int64_t p : lc_pos) {
                    if (!wins.empty() && p <= wins.back().second + 250) wins.back().second = std::max(wins.back().second, p + 1);
                    else wins.emplace_back(p, p + 1);
                }
            } else {
                wins.emplace_back(lc_pos.front(), lc_pos.back() + 1);
            }
            for (const auto& w : wins) {
                for_each_read_window(cache, sf, idx, qtid, use_umi, fb, w.first, w.second, [&](const ReadView& rv) -> bool {
                    if (rv.pos < w.first || rv.pos >= w.second) return true;
                    if (!std::binary_search(lc_pos.begin(), lc_pos.end(), rv.pos)) return true;
                    return handle_rv(rv);
                });
            }
        }
    };

    // Main kTileBp (8-kb) lock-step tiled streaming loop
    for (int64_t tile_s = iv.start0; tile_s < iv.start0 + Lclip; tile_s += kTileBp) {
        const int64_t tile_e = std::min(iv.start0 + Lclip, tile_s + kTileBp);
        const int64_t tile_e_L = std::min(iv.end0, tile_e);
        const int64_t tile_e_Lext = std::min(iv.start0 + Lext, tile_e);

        // (a) Advance tumor iterator past tile_e
        while (t_has && tb->core.pos < tile_e) {
            ingest_tumor_read(tb, t_max_rend, true);
            t_has = (safe_sam_itr_next(h.tf.get(), t_itr.get(), tb) >= 0);
        }
        const int64_t t_frontier = t_has ? tb->core.pos : (iv.start0 + Lsv);
        sc.t_win.end0 = t_frontier;

        // (b) Advance normal iterator past max(tile_e + 4, t_max_rend) for is_germ_alt & nearby_n_indel
        int64_t n_frontier = iv.start0 + Lclip;
        if (ntid_chunk >= 0) {
            const int64_t n_target = std::max(tile_e + 4, t_max_rend);
            while (n_has && nb->core.pos < n_target) {
                ingest_normal_read(nb);
                n_has = (safe_sam_itr_next(h.nf.get(), n_itr.get(), nb) >= 0);
            }
            n_frontier = n_has ? nb->core.pos : (iv.start0 + Lclip);
            sc.n_win.end0 = n_frontier;

            // (c) Non-destructively finalize is_germ_alt up to min(L, n_frontier - iv.start0)
            const int64_t germ_lim = std::min(L, n_frontier - iv.start0);
            const uint16_t* n_cnt_p = sc.r_n_cnt.data();
            const int32_t* n_dr_p = sc.r_n_dref_hi.data();
            for (; n_germ_done < germ_lim; ++n_germ_done) {
                const std::size_t sl = static_cast<std::size_t>(n_germ_done) & n_rmask;
                cur_n_germ_ref += n_dr_p[sl];
                const int rb = static_cast<int>(ref_idx_p[ref_off0 + n_germ_done]);
                if (rb < 0) continue;
                const std::size_t s4 = sl * 4;
                const uint32_t nref = sat16(n_cnt_p[s4 + rb] + static_cast<uint32_t>(cur_n_germ_ref));
                uint32_t ndp_c = nref;
                int ga = -1; uint32_t gc = 0;
                for (int a = 0; a < 4; ++a) {
                    if (a == rb) continue;
                    const uint32_t c = n_cnt_p[s4 + a];
                    ndp_c += c;
                    if (c > gc) { gc = c; ga = a; }
                }
                if (ndp_c >= 12u && ga >= 0 && gc * 4u >= ndp_c) {
                    is_germ_alt[static_cast<std::size_t>(n_germ_done)] = static_cast<uint8_t>(ga);
                }
            }
        }

        // (d) Flush & zero tumor/normal rings over [tile_s, tile_e_L) while collecting candidates & het SNPs
        tile_snv.clear();
        tile_ind.clear();
        tile_lclip.clear();
        {
            uint16_t* t_cnt_p = sc.r_t_cnt.data();
            uint16_t* t_cl_p = sc.r_t_clean.data();
            uint16_t* t_hq_p = sc.r_t_hq_alt.data();
            int32_t* t_dr_p = sc.r_t_dref_hi.data();
            uint16_t* n_cnt_p = has_normal ? sc.r_n_cnt.data() : nullptr;
            uint16_t* n_cl_p = has_normal ? sc.r_n_clean.data() : nullptr;
            int32_t* n_dr_p = has_normal ? sc.r_n_dref_hi.data() : nullptr;
            const int64_t off_end_L = tile_e_L - iv.start0;
            for (; t_flush < off_end_L; ++t_flush) {
                const std::size_t ts = static_cast<std::size_t>(t_flush) & t_rmask;
                const std::size_t ts4 = ts * 4;
                cur_t_ref_hi += t_dr_p[ts];
                const uint32_t add_t = static_cast<uint32_t>(cur_t_ref_hi);
                uint32_t add_n = 0;
                std::size_t ns = 0, ns4 = 0;
                if (has_normal) {
                    ns = static_cast<std::size_t>(n_flush) & n_rmask;
                    ns4 = ns * 4;
                    cur_n_ref_hi += n_dr_p[ns];
                    add_n = static_cast<uint32_t>(cur_n_ref_hi);
                }
                const int rb = static_cast<int>(ref_idx_p[ref_off0 + t_flush]);
                if (rb >= 0) {
                    const uint32_t t_alt_sum = static_cast<uint32_t>(t_cnt_p[ts4]) + t_cnt_p[ts4 + 1] + t_cnt_p[ts4 + 2] + t_cnt_p[ts4 + 3] - t_cnt_p[ts4 + rb];
                    const uint32_t tdp_c = sat16(t_cnt_p[ts4 + rb] + add_t) + t_alt_sum;
                    uint32_t ndp_c = 10u;
                    uint32_t nalt_max = 0u;
                    if (has_normal) {
                        uint32_t n_alt_sum = 0u;
                        for (int a = 0; a < 4; ++a) {
                            if (a == rb) continue;
                            const uint32_t c = n_cnt_p[ns4 + a];
                            n_alt_sum += c;
                            if (c > nalt_max) nalt_max = c;
                        }
                        ndp_c = sat16(n_cnt_p[ns4 + rb] + add_n) + n_alt_sum;
                    }
                    if (tdp_c >= 5u && ndp_c >= 5u) { ++out.callable_bp; if (call_tdp_hist) ++call_tdp_hist[std::min<uint32_t>(tdp_c, 511u)]; }
                    if (has_normal && t_indel[t_flush] == 0 && n_indel[t_flush] == 0) {
                        const uint32_t nref_cl = sat16(n_cl_p[ns4 + rb] + add_n);
                        int best_a = -1; uint32_t nalt = 0, noth = 0;
                        for (int a = 0; a < 4; ++a) {
                            if (a == rb) continue;
                            const uint32_t c = n_cl_p[ns4 + a];
                            if (c > nalt) { noth += nalt; nalt = c; best_a = a; }
                            else { noth += c; }
                        }
                        const uint32_t ndp = nref_cl + nalt + noth;
                        if (ndp >= 15u && best_a >= 0 && noth == 0 && nalt * 20u >= ndp * 7u && nalt * 20u <= ndp * 13u && nref_cl >= 5u
                            && (do_cal ? (cal_st.rb1_p[static_cast<std::size_t>(t_flush)] == 0u) : (tandem_repeat_bin(ref, ref_off0 + t_flush) == 0))) {
                            const uint32_t talt = t_cl_p[ts4 + best_a];
                            const uint32_t tdp = sat16(t_cl_p[ts4 + rb] + add_t) + talt;
                            if (tdp >= 8u) {
                                out.het_snps.push_back({iv.seg_id, iv.start0 + t_flush,
                                    static_cast<int32_t>(tdp), static_cast<int32_t>(talt),
                                    static_cast<int32_t>(ndp), static_cast<int32_t>(nalt)});
                            }
                        }
                    }
                    if (t_hq_p[ts] >= 2) {
                        if (!(has_normal && ndp_c >= 15u && nalt_max * 10u >= ndp_c * 3u)) {
                            tile_snv.push_back(iv.start0 + t_flush);
                        }
                    }
                    if (static_cast<uint32_t>(t_indel[t_flush]) + static_cast<uint32_t>(t_rclip[static_cast<std::size_t>(t_flush)]) >= 2u) {
                        if (!(has_normal && ndp_c >= 15u && static_cast<uint32_t>(n_indel[t_flush]) * 10u >= ndp_c * 3u)) {
                            ind_is_cand[static_cast<std::size_t>(t_flush)] = 1;
                            tile_ind.push_back(iv.start0 + t_flush);
                        }
                    }
                } else {
                    if (static_cast<uint32_t>(t_indel[t_flush]) + static_cast<uint32_t>(t_rclip[static_cast<std::size_t>(t_flush)]) >= 2u) {
                        uint32_t ndp_c = has_normal ? (static_cast<uint32_t>(n_cnt_p[ns4]) + n_cnt_p[ns4 + 1] + n_cnt_p[ns4 + 2] + n_cnt_p[ns4 + 3]) : 0u;
                        if (!(has_normal && ndp_c >= 15u && static_cast<uint32_t>(n_indel[t_flush]) * 10u >= ndp_c * 3u)) {
                            ind_is_cand[static_cast<std::size_t>(t_flush)] = 1;
                            tile_ind.push_back(iv.start0 + t_flush);
                        }
                    }
                }
                std::memset(&t_cnt_p[ts4], 0, 8);
                std::memset(&t_cl_p[ts4], 0, 8);
                t_hq_p[ts] = 0;
                t_dr_p[ts] = 0;
                if (has_normal) {
                    std::memset(&n_cnt_p[ns4], 0, 8);
                    std::memset(&n_cl_p[ns4], 0, 8);
                    n_dr_p[ns] = 0;
                    ++n_flush;
                }
            }
        }
        for (int64_t g = std::max(tile_s, iv.end0); g < tile_e_Lext; ++g) {
            const std::size_t u = static_cast<std::size_t>(g - iv.start0);
            if (static_cast<uint32_t>(t_indel[u]) + static_cast<uint32_t>(t_rclip[u]) >= 2u) {
                ind_is_cand[u] = 1;
                tile_ind.push_back(g);
            }
        }
        for (int64_t g = tile_s; g < tile_e; ++g) {
            if (t_lclip[static_cast<std::size_t>(g - iv.start0)] >= 2) {
                tile_lclip.push_back(g);
                lclip_cands.push_back(g);
            }
        }

        // (e) Process tile candidates straight from t_win / n_win (or defer if tile cache truncated)
        const bool t_ok = sc.t_win.covers(tile_s, tile_e);
        const bool n_ok = (!has_normal || ntid_chunk < 0 || sc.n_win.covers(tile_s, tile_e));
        if (t_ok && n_ok) {
            if (!tile_snv.empty() || !tile_ind.empty()) {
                process_snv_ind_batch(tile_snv, tile_ind, sc.t_win, sc.n_win, tile_s, std::max<int64_t>(0, tile_e_L - tile_s), std::max<int64_t>(0, tile_e_Lext - tile_s), true);
            }
            if (!tile_lclip.empty()) {
                scan_lclip_batch(tile_lclip, sc.t_win, h.tf.get(), h.ti.get(), tid, true);
                if (has_normal && ntid_chunk >= 0) {
                    scan_lclip_batch(tile_lclip, sc.n_win, h.nf.get(), h.ni.get(), ntid_chunk, false);
                    for (const auto& kv : raw_indels) {
                        const int64_t p0 = kv.first.pos0;
                        if (p0 >= tile_s - kTileCarryPad && p0 < tile_e) {
                            sc.ra_n_pool.snapshot_window(p0, sc.n_win, std::max<int64_t>(0, p0 - 2), p0 + 3);
                        }
                    }
                }
            }
        } else {
            def_snv_cands.insert(def_snv_cands.end(), tile_snv.begin(), tile_snv.end());
            def_ind_cands.insert(def_ind_cands.end(), tile_ind.begin(), tile_ind.end());
            def_lclip_cands.insert(def_lclip_cands.end(), tile_lclip.begin(), tile_lclip.end());
        }

        // (f) Compact t_win / n_win, retaining kTileCarryPad (256 bp) for cross-tile indel normalization realign snapshots
        const int64_t keep_after = tile_e - kTileCarryPad;
        sc.t_win.compact_keep_after(keep_after, t_frontier, sc.cache_tmp);
        if (ntid_chunk >= 0) {
            sc.n_win.compact_keep_after(keep_after, n_frontier, sc.cache_tmp);
        }
        // Fulfill need_ref on any raw_indels whose canonical anchor is in saved_ind_obs before pruning
        for (auto& kv : raw_indels) {
            auto& ri = kv.second;
            if (ri.has_ref_obs) continue;
            auto sit = saved_ind_obs.find(kv.first.pos0);
            if (sit != saved_ind_obs.end()) {
                const auto& so = sit->second;
                int idiff = std::abs(static_cast<int>(kv.first.alt.size()) - static_cast<int>(kv.first.ref.size()));
                for (const auto& o : so.t_obs) {
                    if (o.allele == 0) ri.t_obs.push_back(o);
                    else if (o.allele > 0) { RawReadObs c = o; c.allele = 2; ri.t_obs.push_back(c); }
                }
                if (has_normal) {
                    const std::string target_key = ri.is_del ? ("D:" + std::to_string(idiff)) : ("I:" + kv.first.alt.substr(1));
                    for (const auto& o : so.n_obs) {
                        if (o.allele == 0) ri.n_obs.push_back(o);
                        else if (o.allele > 0 && static_cast<std::size_t>(o.allele - 1) < so.tbl.keys.size()) {
                            RawReadObs c = o;
                            c.allele = (so.tbl.keys[static_cast<std::size_t>(o.allele - 1)] == target_key) ? 1 : 2;
                            ri.n_obs.push_back(c);
                        }
                    }
                }
                ri.has_ref_obs = true;
            }
        }
        while (!saved_ind_obs.empty() && saved_ind_obs.begin()->first < tile_e - (kMaxIndelLen + 256)) {
            saved_ind_obs.erase(saved_ind_obs.begin());
        }
    }

    // Drain remaining tumor reads in [iv.start0 + Lclip, iv.start0 + Lsv) for SV SA split reads
    while (t_has) {
        ingest_tumor_read(tb, t_max_rend, false);
        t_has = (safe_sam_itr_next(h.tf.get(), t_itr.get(), tb) >= 0);
    }
    t_itr.reset();
    n_itr.reset();
    if (do_cal) cal_st.finish();
    if (n_saw_mi_out) *n_saw_mi_out = local_n_saw_mi;
    sc.t_win.active = false;
    sc.n_win.active = false;

    // Process any deferred ultra-deep tiles using indexed htslib streaming now that t_itr/n_itr are closed
    ChunkReadCache empty_cache;
    if (!def_snv_cands.empty() || !def_ind_cands.empty()) {
        process_snv_ind_batch(def_snv_cands, def_ind_cands, empty_cache, empty_cache, iv.start0, L, Lext, true);
    }
    if (!def_lclip_cands.empty()) {
        scan_lclip_batch(def_lclip_cands, empty_cache, h.tf.get(), h.ti.get(), tid, true);
    }
    // Attach deferred normal left-clip observations strictly matching tumor-discovered raw_indels
    for (auto& kv : pending_n_lclip) {
        auto it = raw_indels.find(kv.first);
        if (it != raw_indels.end()) it->second.n_obs.push_back(kv.second);
    }
    if (!def_lclip_cands.empty() && has_normal && ntid_chunk >= 0 && !raw_indels.empty()) {
        scan_lclip_batch(def_lclip_cands, empty_cache, h.nf.get(), h.ni.get(), ntid_chunk, false);
    }
    if (out.candidates.empty() && norm_indels.empty() && raw_indels.empty() && t_sv_sa.empty()) return;

    bam1_t* b = h.b.get();
    // 3-4. Batched single-pass augmentation of split-read and canonical-anchor evidence for |idiff| >= kMinClipIndelLen
    if (!raw_indels.empty()) {
        struct AugTask {
            const NormIndelKey* nk = nullptr;
            NormIndelRaw* ri = nullptr;
            int idiff = 0;
            int mhom = 0;
            bool need_ref = false;
            bool do_left = false;
            bool need_cigar = false;
            bool do_right = false;
            int64_t rbp_lo = 0;
            int64_t rbp_hi = 0;
            int t_alt_cnt = 0;
            int t_oth_cnt = 0;
            int32_t t_n_dup_tot = 0;
            bool keep = false;
            std::vector<CollapsedObs> t_collapsed;
        };
        auto has_unseen_clip = [](const std::vector<uint16_t>& cnt, int64_t base, int64_t lo, int64_t hi,
                                  const auto& already_seen) -> bool {
            int64_t sz = static_cast<int64_t>(cnt.size());
            for (int64_t p = lo; p <= hi; ++p) {
                int64_t o = p - base;
                if (o >= 0 && o < sz && cnt[static_cast<size_t>(o)] > 0 && !already_seen(p, o)) return true;
            }
            return false;
        };
        auto seen_ind = [&](int64_t, int64_t o) { return ind_is_cand[static_cast<std::size_t>(o)] != 0; };
        auto seen_lc = [&](int64_t p, int64_t) { return std::binary_search(lclip_cands.begin(), lclip_cands.end(), p); };

        std::vector<AugTask> tasks;
        tasks.reserve(raw_indels.size());
        std::vector<AugTask*> t_batch;
        for (auto& kv : raw_indels) {
            const auto& nk = kv.first;
            auto& ri = kv.second;
            if (ri.t_alt_raw < 1) continue;
            int idiff = std::abs(static_cast<int>(nk.alt.size()) - static_cast<int>(nk.ref.size()));
            bool need_ref = !ri.has_ref_obs;
            int64_t noff = nk.pos0 - iv.start0;
            if (need_ref && noff >= 0 && noff < Lext && ind_is_cand[static_cast<std::size_t>(noff)] != 0) {
                auto sit = saved_ind_obs.find(nk.pos0);
                if (sit != saved_ind_obs.end()) {
                    const auto& so = sit->second;
                    for (const auto& o : so.t_obs) {
                        if (o.allele == 0) ri.t_obs.push_back(o);
                        else if (o.allele > 0) { RawReadObs c = o; c.allele = 2; ri.t_obs.push_back(c); }
                    }
                    if (has_normal) {
                        const std::string target_key = ri.is_del ? ("D:" + std::to_string(idiff)) : ("I:" + nk.alt.substr(1));
                        for (const auto& o : so.n_obs) {
                            if (o.allele == 0) ri.n_obs.push_back(o);
                            else if (o.allele > 0 && static_cast<std::size_t>(o.allele - 1) < so.tbl.keys.size()) {
                                RawReadObs c = o;
                                c.allele = (so.tbl.keys[static_cast<std::size_t>(o.allele - 1)] == target_key) ? 1 : 2;
                                ri.n_obs.push_back(c);
                            }
                        }
                    }
                    need_ref = false;
                    ri.has_ref_obs = true;
                }
            }
            int mhom = 0;
            if (ri.is_del) {
                while (mhom < idiff && nk.pos0 + 1 >= rs0 && nk.pos0 + 1 + mhom + idiff < rs0 + rlen
                       && ref[static_cast<size_t>(nk.pos0 + 1 + mhom - rs0)] == ref[static_cast<size_t>(nk.pos0 + 1 + idiff + mhom - rs0)]) {
                    ++mhom;
                }
            } else if (!ri.is_del && idiff > 0 && nk.alt.size() >= static_cast<size_t>(idiff) + 1) {
                const size_t isz = static_cast<size_t>(idiff);
                while (mhom < idiff && nk.pos0 + 1 >= rs0 && nk.pos0 + 1 + mhom < rs0 + rlen
                       && ref[static_cast<size_t>(nk.pos0 + 1 + mhom - rs0)] == nk.alt[1 + (static_cast<size_t>(mhom) % isz)]) {
                    ++mhom;
                }
            }
            const bool allow_split = ri.is_del || (idiff >= kMinClipIndelLen);
            const int64_t rbp_lo = ri.is_del ? (nk.pos0 + idiff + 1) : (nk.pos0 + 1);
            const int64_t rbp_hi = rbp_lo + mhom;
            bool t_has_rc = allow_split && has_unseen_clip(t_rclip, iv.start0, nk.pos0, nk.pos0 + mhom, seen_ind);
            bool t_has_lc = allow_split && has_unseen_clip(t_lclip, iv.start0, rbp_lo, rbp_hi, seen_lc);
            bool t_has_lone_ind = (noff >= 0 && noff < Lext && t_indel[static_cast<std::size_t>(noff)] > 0 && ind_is_cand[static_cast<std::size_t>(noff)] == 0);
            if (ri.t_alt_raw == 1 && !t_has_rc && !t_has_lc && !t_has_lone_ind) continue;
            AugTask tk;
            tk.nk = &nk;
            tk.ri = &ri;
            tk.idiff = idiff;
            tk.mhom = mhom;
            tk.need_ref = need_ref;
            tk.do_left = need_ref || t_has_rc || t_has_lone_ind;
            tk.need_cigar = t_has_lone_ind;
            tk.do_right = t_has_lc;
            tk.rbp_lo = rbp_lo;
            tk.rbp_hi = rbp_hi;
            tasks.push_back(tk);
        }
        for (auto& tk : tasks) {
            if (tk.do_left || tk.do_right) t_batch.push_back(&tk);
        }

        auto run_aug_batch = [&](samFile* sf, sam_hdr_t* hdr, hts_idx_t* idx, bool is_tumor, const std::vector<AugTask*>& batch) {
            if (batch.empty() || !sf || !hdr || !idx) return;
            int qtid = sam_hdr_name2tid(hdr, iv.chrom.c_str());
            if (qtid < 0) return;
            std::vector<AugTask*> ltasks, rtasks;
            std::vector<std::pair<int64_t, int64_t>> raw_wins;
            int max_lmhom = 0, max_rmhom = 0;
            for (AugTask* tk : batch) {
                if (tk->do_left) {
                    ltasks.push_back(tk);
                    max_lmhom = std::max(max_lmhom, tk->mhom);
                    raw_wins.emplace_back(tk->nk->pos0, tk->nk->pos0 + tk->mhom + 1);
                }
                if (tk->do_right) {
                    rtasks.push_back(tk);
                    max_rmhom = std::max(max_rmhom, tk->mhom);
                    raw_wins.emplace_back(tk->rbp_lo, tk->rbp_hi + 1);
                }
            }
            if (raw_wins.empty()) return;
            std::sort(ltasks.begin(), ltasks.end(), [](const AugTask* a, const AugTask* c) { return a->nk->pos0 < c->nk->pos0; });
            std::sort(rtasks.begin(), rtasks.end(), [](const AugTask* a, const AugTask* c) { return a->rbp_lo < c->rbp_lo; });
            std::sort(raw_wins.begin(), raw_wins.end());
            std::vector<std::pair<int64_t, int64_t>> wins;
            for (const auto& rw : raw_wins) {
                if (!wins.empty() && rw.first <= wins.back().second + 500) {
                    wins.back().second = std::max(wins.back().second, rw.second);
                } else {
                    wins.push_back(rw);
                }
            }
            if (wins.size() > 32) {
                int64_t lo = wins.front().first, hi = wins.back().second;
                wins.assign({{lo, hi}});
            }

            std::string& cseq = sc.cseq_buf;
            const ChunkReadCache& cache = empty_cache;
            for (const auto& w : wins) {
                for_each_read_window(cache, sf, idx, qtid, use_umi, b, w.first, w.second, [&](const ReadView& rv) -> bool {
                    bool has_mi = (rv.has_mi != 0); Hash128 mih = rv.mih; uint8_t mis = rv.mi_strand;
                    const int32_t qlen = rv.qlen;
                    const uint32_t nc = rv.n_cigar;
                    if (qlen <= 0 || nc == 0) return true;
                    const int64_t rstart = rv.pos;
                    const int64_t rend = rv.rend;

                    // Quick range lookups on sorted left/right tasks
                    auto lit = std::lower_bound(ltasks.begin(), ltasks.end(), rstart - max_lmhom,
                        [](const AugTask* tk, int64_t v) { return tk->nk->pos0 < v; });
                    bool any_left = (lit != ltasks.end() && (*lit)->nk->pos0 < rend);

                    const uint32_t* cig = rv.cigar;
                    uint32_t lsc_ci = (bam_cigar_op(cig[0]) == BAM_CHARD_CLIP && nc > 1) ? 1u : 0u;
                    int lead_slen = (bam_cigar_op(cig[lsc_ci]) == BAM_CSOFT_CLIP) ? static_cast<int>(bam_cigar_oplen(cig[lsc_ci])) : 0;
                    uint32_t rsc_ci = (bam_cigar_op(cig[nc - 1]) == BAM_CHARD_CLIP && nc > 1) ? (nc - 2u) : (nc - 1u);
                    int trail_slen = (bam_cigar_op(cig[rsc_ci]) == BAM_CSOFT_CLIP) ? static_cast<int>(bam_cigar_oplen(cig[rsc_ci])) : 0;

                    auto rit = (lead_slen >= kMinClipLen && !rtasks.empty())
                        ? std::lower_bound(rtasks.begin(), rtasks.end(), rstart - max_rmhom,
                            [](const AugTask* tk, int64_t v) { return tk->rbp_lo < v; })
                        : rtasks.end();
                    bool any_right = (rit != rtasks.end() && (*rit)->rbp_lo <= rstart);
                    if (!any_left && !any_right) return true;

                    // Lazy per-read metadata and soft-clip resolution (computed at most once per read)
                    bool meta_ready = false;
                    Hash128 qh{}, mol_h{}; uint8_t mq = 0, f1r2 = 0, is_rev = 0, is_r2 = 0;
                    int64_t sc_left = -1, sc_right = -1; bool has_clip = false; int nm_tot = 0, aln_len = 0;
                    auto ensure_meta = [&]() {
                        if (!meta_ready) {
                            build_read_meta(rv, is_tumor, has_mi, mih, mis, qh, mol_h, mq, f1r2, is_rev, is_r2, sc_left, sc_right, has_clip, nm_tot, aln_len);
                            meta_ready = true;
                        }
                    };
                    const uint8_t* seq = rv.seq;
                    const uint8_t* qual = rv.qual;
                    const bool has_qual = (rv.has_qual != 0);
                    int mq_cached = (rv.mq != 255) ? static_cast<int>(rv.mq) : -1;
                    auto get_mq = [&]() -> int {
                        if (mq_cached < 0) mq_cached = static_cast<int>(rv.resolve_mq(is_tumor));
                        return mq_cached;
                    };

                    if (any_right && get_mq() >= 5 && qlen >= lead_slen) {
                        bool lhit_done = false;
                        ClipIndelHit lhit{};
                        NormIndelKey lhit_nk{};
                        bool lhit_ok = false;
                        for (auto it2 = rit; it2 != rtasks.end() && (*it2)->rbp_lo <= rstart; ++it2) {
                            AugTask* tk = *it2;
                            if (rstart < tk->rbp_lo || rstart > tk->rbp_hi) continue;
                            if (!lhit_done) {
                                lhit_done = true;
                                cseq.assign(static_cast<size_t>(lead_slen), 'N');
                                for (int j = 0; j < lead_slen; ++j) {
                                    int ib = seq4_to_idx(bam_seqi(seq, j));
                                    if (ib >= 0) cseq[static_cast<size_t>(j)] = idx_to_base(ib);
                                }
                                lhit = resolve_left_clip_indel(cseq.data(), lead_slen, ref, rstart - rs0);
                                if (lhit.valid && lhit.checked >= 0) {
                                    const bool bounds_ok = lhit.is_del
                                        ? (lhit.checked <= lead_slen)
                                        : (lhit.len > 0 && lhit.len <= lead_slen && lhit.len + lhit.checked <= lead_slen);
                                    if (bounds_ok) {
                                        int64_t lanc = lhit.is_del ? (rstart - lhit.len - 1) : (rstart - 1);
                                        std::string liseq = lhit.is_del
                                            ? std::string{}
                                            : cseq.substr(static_cast<size_t>(lead_slen - lhit.len), static_cast<size_t>(lhit.len));
                                        lhit_ok = make_norm_key(lanc, lhit.is_del, lhit.is_del ? lhit.len : 0, liseq, lhit_nk);
                                    }
                                }
                            }
                            if (!lhit_ok || lhit.is_del != tk->ri->is_del || lhit.len != tk->idiff) continue;
                            if (lhit_nk.pos0 != tk->nk->pos0 || lhit_nk.ref != tk->nk->ref || lhit_nk.alt != tk->nk->alt) continue;
                            ensure_meta();
                            int bq_start = lhit.is_del ? (lead_slen - lhit.checked) : (lead_slen - lhit.len - lhit.checked);
                            int bqs = 0;
                            for (int j = bq_start; j < lead_slen; ++j) bqs += bam_bq_at(qual, j, qlen, has_qual);
                            int bq_cnt = std::max(1, lead_slen - bq_start);
                            uint8_t bq = static_cast<uint8_t>(std::clamp(bqs / bq_cnt, 0, 60));
                            int ed = std::min(lead_slen, std::max(0, qlen - 1 - lead_slen));
                            int cd = (sc_right >= 0) ? static_cast<int>(std::abs(rstart - sc_right)) : 999;
                            auto& dst = is_tumor ? tk->ri->t_obs : tk->ri->n_obs;
                            dst.push_back({mol_h, qh, 1, mis, static_cast<uint8_t>(has_mi), bq, mq, f1r2, is_rev,
                                bin_end(ed), bin_clip(cd, sc_right >= 0), bin_nm(nm_tot + (lhit.checked - lhit.matches), aln_len + lhit.checked), is_r2, static_cast<uint8_t>(!has_qual)});
                        }
                    }

                    if (any_left) {
                        bool rhit_done = false;
                        ClipIndelHit rhit{};
                        NormIndelKey rhit_nk{};
                        bool rhit_ok = false;
                        int rhit_qpos = 0;
                        int64_t rhit_anc = rend - 1;
                        bool has_indel_op = false;
                        bool scanned_ops = false;
                        auto check_read_has_indel = [&]() -> bool {
                            if (!scanned_ops) {
                                scanned_ops = true;
                                for (uint32_t ci = 0; ci < nc; ++ci) {
                                    int op = bam_cigar_op(cig[ci]);
                                    if (op == BAM_CINS || op == BAM_CDEL) { has_indel_op = true; break; }
                                }
                            }
                            return has_indel_op;
                        };
                        for (auto it2 = lit; it2 != ltasks.end() && (*it2)->nk->pos0 < rend; ++it2) {
                            AugTask* tk = *it2;
                            const int64_t pos0 = tk->nk->pos0;
                            if (pos0 + tk->mhom < rstart) continue;
                            const bool want_rc = (trail_slen >= kMinClipLen && rhit_anc >= pos0 && rhit_anc <= pos0 + tk->mhom);
                            const bool want_rc_or_ref = tk->need_ref || (tk->need_cigar && check_read_has_indel()) || want_rc;
                            if (!want_rc_or_ref) continue;

                            int32_t matched_al = -1;
                            int32_t matched_qidx = 0;
                            uint8_t matched_bq = 0;
                            bool resolved_rc = false;
                            int own_len = 0;
                            int64_t matched_g = pos0;

                            if (want_rc && get_mq() >= 5) {
                                if (!rhit_done) {
                                    rhit_done = true;
                                    // Compute query offset of trailing soft-clip
                                    int32_t qp = 0;
                                    for (uint32_t ci = 0; ci < rsc_ci; ++ci) {
                                        int op = bam_cigar_op(cig[ci]);
                                        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF || op == BAM_CINS || op == BAM_CSOFT_CLIP) {
                                            qp += bam_cigar_oplen(cig[ci]);
                                        }
                                    }
                                    rhit_qpos = qp;
                                    if (qp > 0 && qp + trail_slen <= qlen) {
                                        cseq.assign(static_cast<size_t>(trail_slen), 'N');
                                        for (int j = 0; j < trail_slen; ++j) {
                                            int ib = seq4_to_idx(bam_seqi(seq, qp + j));
                                            if (ib >= 0) cseq[static_cast<size_t>(j)] = idx_to_base(ib);
                                        }
                                        rhit = resolve_right_clip_indel(cseq.data(), trail_slen, ref, (rhit_anc + 1) - rs0);
                                        if (rhit.valid) {
                                            std::string iseq = rhit.is_del ? std::string{} : cseq.substr(0, static_cast<size_t>(rhit.len));
                                            rhit_ok = make_norm_key(rhit_anc, rhit.is_del, rhit.is_del ? rhit.len : 0, iseq, rhit_nk);
                                        }
                                    }
                                }
                                if (rhit_ok && rhit.is_del == tk->ri->is_del && rhit.len == tk->idiff
                                    && rhit_nk.pos0 == tk->nk->pos0 && rhit_nk.ref == tk->nk->ref && rhit_nk.alt == tk->nk->alt) {
                                    int bq_len = rhit.is_del ? rhit.checked : (rhit.len + rhit.checked);
                                    int bqs = 0;
                                    for (int j = 0; j < bq_len; ++j) bqs += bam_bq_at(qual, rhit_qpos + j, qlen, has_qual);
                                    matched_al = 1;
                                    matched_qidx = rhit_qpos - 1;
                                    matched_bq = static_cast<uint8_t>(std::clamp(bqs / std::max(1, bq_len), 0, 60));
                                    matched_g = rhit_anc;
                                    resolved_rc = true;
                                }
                            }
                            if (matched_al < 0 && (tk->need_ref || (tk->need_cigar && check_read_has_indel())) && pos0 >= rstart && pos0 < rend) {
                                int64_t rp = rstart;
                                int32_t qp = 0;
                                for (uint32_t ci = 0; ci < nc; ++ci) {
                                    int op = bam_cigar_op(cig[ci]);
                                    int ln = bam_cigar_oplen(cig[ci]);
                                    if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                                        if (pos0 >= rp && pos0 < rp + ln) {
                                            int32_t k = static_cast<int32_t>(pos0 - rp);
                                            if (qp + k >= qlen) break;
                                            if (tk->need_ref) matched_al = 0;
                                            matched_qidx = qp + k;
                                            matched_bq = bam_bq_at(qual, qp + k, qlen, has_qual);
                                            if (k == ln - 1 && ci + 1 < nc) {
                                                int nop = bam_cigar_op(cig[ci + 1]);
                                                int nln = bam_cigar_oplen(cig[ci + 1]);
                                                if (nop == BAM_CDEL && tk->ri->is_del && nln == tk->idiff) {
                                                    matched_al = 1; own_len = nln;
                                                } else if (nop == BAM_CINS && !tk->ri->is_del && nln == tk->idiff && qp + ln + nln <= qlen) {
                                                    bool ok = true; int bqs = 0;
                                                    for (int j = 0; j < nln; ++j) {
                                                        int ib = seq4_to_idx(bam_seqi(seq, qp + ln + j));
                                                        if (ib < 0 || idx_to_base(ib) != tk->nk->alt[static_cast<size_t>(1 + j)]) { ok = false; break; }
                                                        bqs += bam_bq_at(qual, qp + ln + j, qlen, has_qual);
                                                    }
                                                    if (ok) { matched_al = 1; own_len = nln; matched_bq = static_cast<uint8_t>(std::clamp(bqs / nln, 0, 60)); }
                                                    else { matched_al = 2; own_len = nln; }
                                                } else if (nop == BAM_CDEL || nop == BAM_CINS) {
                                                    matched_al = 2; own_len = nln;
                                                }
                                            }
                                            break;
                                        }
                                        rp += ln; qp += ln;
                                    } else if (op == BAM_CINS || op == BAM_CSOFT_CLIP) {
                                        qp += ln;
                                    } else if (op == BAM_CDEL || op == BAM_CREF_SKIP) {
                                        rp += ln;
                                    }
                                    if (rp > pos0) break;
                                }
                            }
                            if (matched_al >= 0) {
                                ensure_meta();
                                int ed = std::min(matched_qidx, std::max(0, qlen - 1 - matched_qidx));
                                int cd = 999; bool eff_clip = has_clip; int ex_nm = nm_tot; int eff_aln = aln_len;
                                if (resolved_rc) {
                                    if (sc_left >= 0) cd = static_cast<int>(std::abs(matched_g - sc_left));
                                    eff_clip = (sc_left >= 0);
                                    ex_nm = nm_tot + (rhit.checked - rhit.matches);
                                    eff_aln = aln_len + rhit.checked;
                                } else {
                                    if (sc_left >= 0) cd = std::min(cd, static_cast<int>(std::abs(matched_g - sc_left)));
                                    if (sc_right >= 0) cd = std::min(cd, static_cast<int>(std::abs(matched_g - sc_right)));
                                    ex_nm = std::max(0, nm_tot - own_len);
                                }
                                auto& dst = is_tumor ? tk->ri->t_obs : tk->ri->n_obs;
                                dst.push_back({mol_h, qh, matched_al, mis, static_cast<uint8_t>(has_mi), matched_bq, mq, f1r2, is_rev,
                                    bin_end(ed), bin_clip(cd, eff_clip), bin_nm(ex_nm, eff_aln), is_r2, static_cast<uint8_t>(!has_qual)});
                            }
                        }
                    }
                    return true;
                });
            }
        };

        run_aug_batch(h.tf.get(), h.th.get(), h.ti.get(), true, t_batch);

        std::vector<AugTask*> n_batch;
        for (auto& tk : tasks) {
            dedup_read_obs(tk.ri->t_obs);
            collapse_observations(tk.ri->t_obs, 3, t_lc);
            int ta = 0, to = 0;
            for (const auto& o : t_lc.obs) {
                if (o.allele == 1) ++ta;
                else if (o.allele == 2) ++to;
            }
            if (ta < 2) continue;
            tk.keep = true;
            tk.t_alt_cnt = ta;
            tk.t_oth_cnt = to;
            tk.t_n_dup_tot = t_lc.n_dup_tot;
            tk.t_collapsed = t_lc.obs;
            if (has_normal && h.nf && h.ni) {
                int64_t noff = tk.nk->pos0 - iv.start0;
                const bool allow_split = tk.ri->is_del || (tk.idiff >= kMinClipIndelLen);
                bool n_has_rc = allow_split && has_unseen_clip(n_rclip, iv.start0, tk.nk->pos0, tk.nk->pos0 + tk.mhom, seen_ind);
                bool n_has_lc = allow_split && has_unseen_clip(n_lclip, iv.start0, tk.rbp_lo, tk.rbp_hi, seen_lc);
                bool n_has_lone_ind = (noff >= 0 && noff < Lext && n_indel[static_cast<std::size_t>(noff)] > 0 && ind_is_cand[static_cast<std::size_t>(noff)] == 0);
                tk.do_left = tk.need_ref || n_has_rc || n_has_lone_ind;
                tk.need_cigar = n_has_lone_ind;
                tk.do_right = n_has_lc;
                if (tk.do_left || tk.do_right) n_batch.push_back(&tk);
            }
        }
        if (has_normal && !n_batch.empty()) {
            run_aug_batch(h.nf.get(), h.nh.get(), h.ni.get(), false, n_batch);
        }

        for (auto& tk : tasks) {
            if (!tk.keep) continue;
            const auto& nk = *tk.nk;
            auto& ri = *tk.ri;
            LocusCounts lc;
            lc.is_indel = true;
            lc.is_del = ri.is_del;
            lc.has_normal = has_normal;
            lc.hplen = homopolymer_len(ref, nk.pos0 - rs0);
            lc.rep_bin = tandem_repeat_bin(ref, nk.pos0 - rs0, 4);
            lc.indel_len = std::max(1, std::abs(static_cast<int>(nk.alt.size()) - static_cast<int>(nk.ref.size())));
            lc.t_n_dup_tot = tk.t_n_dup_tot;
            lc.t_other_alt = std::max(ri.t_other_alt, tk.t_oth_cnt);
            if (has_normal) {
                dedup_read_obs(ri.n_obs);
                collapse_observations(ri.n_obs, 3, n_lc);
                int n_dp_loc = 0, n_alt_loc = 0, n_nonref = 0;
                for (const auto& o : n_lc.obs) {
                    if (o.allele >= 0 && o.allele < 3) {
                        ++n_dp_loc;
                        if (o.allele == 1) ++n_alt_loc;
                        if (o.allele > 0) ++n_nonref;
                    }
                }
                lc.n_dp = n_dp_loc;
                lc.n_alt = n_alt_loc;
                lc.n_nearby_indel = std::max(ri.n_nearby_indel, n_nonref);
            }
            for (const auto& o : tk.t_collapsed) {
                if (o.allele == 1) accumulate_cov(lc, o, true);
                else if (o.allele == 0) accumulate_cov(lc, o, false);
            }
            norm_indels.emplace(nk, std::move(lc));
        }
    }


    if (deferred != nullptr) {
        deferred->t_sv_sa = std::move(t_sv_sa);
        deferred->norm_indels = std::move(norm_indels);
        deferred->ra_t_pool = std::move(sc.ra_t_pool);
        deferred->ra_n_pool = std::move(sc.ra_n_pool);
        deferred->tid = tid;
        deferred->ntid = ntid_chunk;
        return;
    }
    finish_chunk_post_ch(h, iv, ch, has_normal, tid, ntid_chunk, ref, rs0, t_sv_sa, norm_indels, sc.ra_t_pool, sc.ra_n_pool, out);
}

inline ScanResult scan_and_call_htslib(
    const std::string& tumor_bam,
    const std::string& normal_bam,
    const std::string& ref_fasta,
    const std::vector<Interval>& intervals,
    int requested_threads
) {
    ScanResult res;
    if (intervals.empty()) return res;
    bool has_normal = !normal_bam.empty();

    // Compute total span (determines fixed chunk size independent of thread count!)
    int64_t total_bp = 0;
    for (const auto& iv : intervals) {
        if (iv.end0 > iv.start0) total_bp += (iv.end0 - iv.start0);
    }
    res.total_bp = total_bp;
    int64_t chunk_bp = (total_bp <= 2000000) ? 100000 : 500000;

    std::vector<Interval> chunks;
    for (const auto& iv : intervals) {
        for (int64_t s = iv.start0; s < iv.end0; s += chunk_bp) {
            int64_t e = std::min(iv.end0, s + chunk_bp);
            chunks.push_back({iv.chrom, s, e, iv.seg_id});
        }
    }
    int n_chunks = static_cast<int>(chunks.size());
    int n_threads = std::min(effective_threads(requested_threads), std::max(1, n_chunks));
    (void)n_threads;

    // Deterministic full-region calibration: partition ALL chunks into up to kMaxCalChunks equal-bp buckets
    // so calibration uses 100% of the target region regardless of whether input is 1 chromosome or 250k BED intervals.
    int n_cal = std::min(n_chunks, kMaxCalChunks);
    std::vector<std::vector<int>> cal_buckets(static_cast<std::size_t>(n_cal));
    std::vector<int> cal_idx(static_cast<std::size_t>(n_cal), -1);
    std::vector<int> cal_slot(static_cast<std::size_t>(n_chunks), -1);
    const bool use_fused_cal = (n_chunks <= kMaxCalChunks * 2);
    if (n_cal > 0) {
        int64_t cum_bp = 0;
        const int64_t denom_bp = std::max<int64_t>(1, total_bp);
        for (int ci = 0; ci < n_chunks; ++ci) {
            int bi = static_cast<int>((cum_bp * n_cal) / denom_bp);
            if (bi >= n_cal) bi = n_cal - 1;
            cal_buckets[static_cast<std::size_t>(bi)].push_back(ci);
            cum_bp += std::max<int64_t>(0, chunks[static_cast<std::size_t>(ci)].end0 - chunks[static_cast<std::size_t>(ci)].start0);
        }
        // Keep fused single-pass calibration on the first chunk of each bucket when n_chunks is small (no defer blowup).
        if (use_fused_cal) {
            for (int bi = 0; bi < n_cal; ++bi) {
                if (!cal_buckets[static_cast<std::size_t>(bi)].empty()) {
                    const int ci0 = cal_buckets[static_cast<std::size_t>(bi)][0];
                    cal_idx[static_cast<std::size_t>(bi)] = ci0;
                    cal_slot[static_cast<std::size_t>(ci0)] = bi;
                }
            }
        }
    }
    std::vector<CalStats> cal_parts(static_cast<std::size_t>(n_cal));
    std::vector<DeferredChunk> cal_deferred(static_cast<std::size_t>(n_cal));
    std::vector<uint8_t> cal_n_saw_mi(static_cast<std::size_t>(n_cal), 0);
    std::array<uint64_t, 512> global_tdp_hist{};
    CalStats merged_cal;
    std::vector<ChunkOut> chunk_outs(static_cast<std::size_t>(n_chunks));
    std::vector<int> chunk_order(static_cast<std::size_t>(n_chunks));
    for (int i = 0; i < n_chunks; ++i) chunk_order[static_cast<std::size_t>(i)] = i;
    (void)chunk_order;
    std::string err_msg;
    bool cal_ok = true;
    bool cal_reusable = false;
    (void)cal_ok;
    const ChannelModel empty_ch{};

    auto run_finish_deferred = [&](ThreadHandles& th, int ci, int slot) {
        auto& def = cal_deferred[static_cast<std::size_t>(slot)];
        auto& co = chunk_outs[static_cast<std::size_t>(ci)];
        if (def.t_sv_sa.empty() && def.norm_indels.empty()) {
            std::sort(co.candidates.begin(), co.candidates.end(), [](const CandidateCall& a, const CandidateCall& b) {
                if (a.pos0 != b.pos0) return a.pos0 < b.pos0;
                if (a.ref != b.ref) return a.ref < b.ref;
                return a.alt < b.alt;
            });
            def.clear();
            return;
        }
        const auto& ivc = chunks[static_cast<std::size_t>(ci)];
        constexpr int64_t kPad = 512;
        constexpr int64_t kRightIndelPad = 260;
        const int64_t Lsv = (ivc.end0 - ivc.start0) + kRightIndelPad + kMaxSvDelLen;
        const int64_t rs0 = std::max<int64_t>(0, ivc.start0 - kPad);
        fetch_ref_and_idx(th.fai.get(), ivc.chrom, rs0, ivc.start0 + Lsv + kPad, th.sc.ref, th.sc.ref_idx);
        finish_chunk_post_ch(th, ivc, res.channel, has_normal, def.tid, def.ntid, th.sc.ref, rs0,
                             def.t_sv_sa, def.norm_indels, def.ra_t_pool, def.ra_n_pool, co);
        def.clear();
    };

#ifdef _OPENMP
    #pragma omp parallel num_threads(n_threads)
    {
        ThreadHandles th;
        bool ok = true;
        try {
            th.open(tumor_bam, normal_bam, ref_fasta);
        } catch (const std::exception& ex) {
            ok = false;
            #pragma omp critical
            { if (err_msg.empty()) err_msg = ex.what(); }
        }
        std::array<uint64_t, 512> loc_tdp_hist{};
        #pragma omp for schedule(dynamic, 1)
        for (int i = 0; i < n_cal; ++i) {
            if (!ok) continue;
            try {
                bool n_mi_any = false;
                const auto& bkt = cal_buckets[static_cast<std::size_t>(i)];
                for (std::size_t j = 0; j < bkt.size(); ++j) {
                    const int ci = bkt[j];
                    if (use_fused_cal && j == 0 && cal_slot[static_cast<std::size_t>(ci)] == i) {
                        bool n_mi = false;
                        process_chunk(th, chunks[static_cast<std::size_t>(ci)], empty_ch, has_normal,
                                      chunk_outs[static_cast<std::size_t>(ci)],
                                      &cal_parts[static_cast<std::size_t>(i)],
                                      &cal_deferred[static_cast<std::size_t>(i)], &n_mi, loc_tdp_hist.data());
                        if (n_mi) n_mi_any = true;
                    } else {
                        calibrate_chunk(th, chunks[static_cast<std::size_t>(ci)], cal_parts[static_cast<std::size_t>(i)]);
                    }
                }
                cal_n_saw_mi[static_cast<std::size_t>(i)] = static_cast<uint8_t>(n_mi_any);
            } catch (const std::exception& ex) {
                #pragma omp critical
                { if (err_msg.empty()) err_msg = ex.what(); }
            }
        }
        #pragma omp single
        {
            if (err_msg.empty()) {
                bool any_n_mi = false;
                for (int i = 0; i < n_cal; ++i) {
                    merged_cal.add(cal_parts[static_cast<std::size_t>(i)]);
                    if (cal_n_saw_mi[static_cast<std::size_t>(i)]) any_n_mi = true;
                }
                res.channel = fit_channel_model(merged_cal, &cal_parts);
                // Fused calibration pass parsed MI/RX unconditionally; exact iff ch.has_umi is true OR zero MI/RX tags appeared.
                cal_reusable = use_fused_cal && (res.channel.has_umi || (merged_cal.n_reads_mi == 0 && !any_n_mi));
                if (!cal_reusable) {
                    for (int i = 0; i < n_cal; ++i) {
                        const int ci = cal_idx[static_cast<std::size_t>(i)];
                        if (ci >= 0) {
                            chunk_outs[static_cast<std::size_t>(ci)] = ChunkOut{};
                            cal_deferred[static_cast<std::size_t>(i)].clear();
                        }
                    }
                }
                // Deterministic LPT scheduling by BGZF compressed byte span descending to avoid single-chunk tail stalls.
                // Already-calibrated deferred chunks get weight 0 so full-scan chunks launch first.
                if (ok && n_threads > 1 && n_chunks > n_threads) {
                    auto span_bytes = [](hts_idx_t* idx, int qtid, int64_t s0, int64_t e0) -> uint64_t {
                        if (!idx || qtid < 0) return 0;
                        HtsItrPtr it(sam_itr_queryi(idx, qtid, static_cast<hts_pos_t>(s0), static_cast<hts_pos_t>(e0)));
                        if (!it || !it->off || it->n_off <= 0) return 0;
                        uint64_t tot = 0;
                        for (int k = 0; k < it->n_off; ++k) {
                            uint64_t u = it->off[k].u >> 16;
                            uint64_t v = it->off[k].v >> 16;
                            if (v >= u) tot += (v - u);
                        }
                        return tot;
                    };
                    std::vector<std::pair<uint64_t, int>> weights(static_cast<std::size_t>(n_chunks));
                    for (int ci = 0; ci < n_chunks; ++ci) {
                        uint64_t w = 0;
                        if (!(cal_reusable && cal_slot[static_cast<std::size_t>(ci)] >= 0)) {
                            const auto& ivc = chunks[static_cast<std::size_t>(ci)];
                            int qtt = sam_hdr_name2tid(th.th.get(), ivc.chrom.c_str());
                            w = span_bytes(th.ti.get(), qtt, ivc.start0, ivc.end0);
                            if (has_normal && th.ni && th.nh) {
                                int qtn = sam_hdr_name2tid(th.nh.get(), ivc.chrom.c_str());
                                w += span_bytes(th.ni.get(), qtn, ivc.start0, ivc.end0);
                            }
                            if (w == 0) w = 1;
                        }
                        weights[static_cast<std::size_t>(ci)] = {w, ci};
                    }
                    std::sort(weights.begin(), weights.end(), [](const auto& a, const auto& c) {
                        if (a.first != c.first) return a.first > c.first;
                        return a.second < c.second;
                    });
                    for (int ci = 0; ci < n_chunks; ++ci) chunk_order[static_cast<std::size_t>(ci)] = weights[static_cast<std::size_t>(ci)].second;
                }
            } else {
                cal_ok = false;
            }
        }
        if (!cal_reusable) loc_tdp_hist.fill(0);
        #pragma omp for schedule(dynamic, 1)
        for (int oi = 0; oi < n_chunks; ++oi) {
            if (!ok || !cal_ok) continue;
            const int i = chunk_order[static_cast<std::size_t>(oi)];
            try {
                const int slot = cal_reusable ? cal_slot[static_cast<std::size_t>(i)] : -1;
                if (slot >= 0) {
                    run_finish_deferred(th, i, slot);
                } else {
                    process_chunk(th, chunks[static_cast<std::size_t>(i)], res.channel, has_normal,
                                  chunk_outs[static_cast<std::size_t>(i)], nullptr, nullptr, nullptr, loc_tdp_hist.data());
                }
            } catch (const std::exception& ex) {
                #pragma omp critical
                { if (err_msg.empty()) err_msg = ex.what(); }
            }
        }
        #pragma omp critical
        {
            for (std::size_t b = 0; b < 512; ++b) global_tdp_hist[b] += loc_tdp_hist[b];
        }
    }
#else
    {
        ThreadHandles th;
        th.open(tumor_bam, normal_bam, ref_fasta);
        bool any_n_mi = false;
        for (int i = 0; i < n_cal; ++i) {
            const auto& bkt = cal_buckets[static_cast<std::size_t>(i)];
            for (std::size_t j = 0; j < bkt.size(); ++j) {
                const int ci = bkt[j];
                if (use_fused_cal && j == 0 && cal_slot[static_cast<std::size_t>(ci)] == i) {
                    bool n_mi = false;
                    process_chunk(th, chunks[static_cast<std::size_t>(ci)], empty_ch, has_normal,
                                  chunk_outs[static_cast<std::size_t>(ci)],
                                  &cal_parts[static_cast<std::size_t>(i)],
                                  &cal_deferred[static_cast<std::size_t>(i)], &n_mi, global_tdp_hist.data());
                    if (n_mi) any_n_mi = true;
                } else {
                    calibrate_chunk(th, chunks[static_cast<std::size_t>(ci)], cal_parts[static_cast<std::size_t>(i)]);
                }
            }
            merged_cal.add(cal_parts[static_cast<std::size_t>(i)]);
        }
        res.channel = fit_channel_model(merged_cal, &cal_parts);
        cal_reusable = use_fused_cal && (res.channel.has_umi || (merged_cal.n_reads_mi == 0 && !any_n_mi));
        if (!cal_reusable) global_tdp_hist.fill(0);
        for (int i = 0; i < n_chunks; ++i) {
            const int slot = cal_reusable ? cal_slot[static_cast<std::size_t>(i)] : -1;
            if (slot >= 0) {
                run_finish_deferred(th, i, slot);
            } else {
                if (cal_slot[static_cast<std::size_t>(i)] >= 0) {
                    chunk_outs[static_cast<std::size_t>(i)] = ChunkOut{};
                    cal_deferred[static_cast<std::size_t>(cal_slot[static_cast<std::size_t>(i)])].clear();
                }
                process_chunk(th, chunks[static_cast<std::size_t>(i)], res.channel, has_normal,
                              chunk_outs[static_cast<std::size_t>(i)], nullptr, nullptr, nullptr, global_tdp_hist.data());
            }
        }
    }
#endif
    if (!err_msg.empty()) throw std::runtime_error(err_msg);

    // Concatenate in canonical chunk order (strictly 1t == Nt invariant!)
    size_t tot_c = 0, tot_h = 0, tot_b = 0;
    for (const auto& co : chunk_outs) {
        tot_c += co.candidates.size();
        tot_h += co.het_snps.size();
        tot_b += co.depth_bins.size();
    }
    res.candidates.reserve(tot_c);
    res.het_snps.reserve(tot_h);
    res.depth_bins.reserve(tot_b);
    for (auto& co : chunk_outs) {
        for (auto& c : co.candidates) res.candidates.push_back(std::move(c));
        for (auto& hs : co.het_snps) res.het_snps.push_back(hs);
        for (auto& db : co.depth_bins) res.depth_bins.push_back(std::move(db));
        res.callable_bp += co.callable_bp;
    }

    // Refine duplex error rate from candidate sites if calibration probes saw few duplex pairs
    if (res.channel.duplex_detected && merged_cal.dup_site_pairs < 10000) {
        uint64_t dp_p = merged_cal.dup_site_pairs;
        uint64_t dp_disc = merged_cal.dup_site_disc;
        uint64_t dp_alt1 = merged_cal.dup_site_alt_bg;
        for (const auto& cc : res.candidates) {
            if (cc.counts.t_n_dup_tot > 0) {
                dp_p += static_cast<uint64_t>(cc.counts.t_n_dup_tot);
                dp_disc += static_cast<uint64_t>(cc.counts.t_k_disc);
                if (cc.counts.t_k_dup == 1) dp_alt1 += 1;
            }
        }
        if (dp_p > 0) {
            res.channel.eps_ss = std::clamp((static_cast<double>(dp_disc) + 2.0) / (2.0 * static_cast<double>(dp_p) + 1000.0), 1e-4, 0.05);
            double mu_d = std::max(1e-7, (res.channel.eps_ss * res.channel.eps_ss) / 3.0);
            res.channel.eps_dup = std::clamp((static_cast<double>(dp_alt1) + 0.05) / (static_cast<double>(dp_p) + 0.05 / mu_d), 1e-7, 1e-3);
        }
    }

    (void)lgamma_int_table();
    (void)vaf_lw_art();
    (void)vaf_lw_ghet_t();
    (void)vaf_lw_ghet_to();
    (void)vaf_lw_ghom();
    const int64_t nc_tot = static_cast<int64_t>(res.candidates.size());
    std::vector<SomaticLocusCache> loc_caches(static_cast<std::size_t>(nc_tot));
    auto score_all_candidates = [&]() {
        const ChannelLogPriors pr = ChannelLogPriors::from(res.channel);
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(n_threads) if(nc_tot >= 256)
#endif
        for (int64_t i = 0; i < nc_tot; ++i) {
            res.candidates[static_cast<std::size_t>(i)].score =
                score_from_cache(loc_caches[static_cast<std::size_t>(i)], res.channel.lw_som, pr);
        }
    };
    // Pass 1: build per-locus likelihood caches once and score at tin_fraction = 0
    {
        const ChannelLogPriors pr = ChannelLogPriors::from(res.channel);
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(n_threads) if(nc_tot >= 256)
#endif
        for (int64_t i = 0; i < nc_tot; ++i) {
            auto& cc = res.candidates[static_cast<std::size_t>(i)];
            auto& ca = loc_caches[static_cast<std::size_t>(i)];
            build_somatic_cache(cc.counts, res.channel, ca);
            cc.score = score_from_cache(ca, res.channel.lw_som, pr);
        }
    }

    // Empirical-Bayes EM for continuous Tumor-in-Normal (alpha_TiN in [0, 0.25])
    int n_iter = 1;
    if (has_normal && !res.candidates.empty()) {
        // Identify candidates with strong tumor-only somatic support and low normal VAF (<= 0.15)
        std::vector<size_t> tin_pool;
        for (size_t i = 0; i < res.candidates.size(); ++i) {
            const auto& cc = res.candidates[i];
            const auto& c = cc.counts;
            int32_t t_alt = c.t_ss_alt + c.t_k_dup;
            int32_t t_dp = t_alt + c.t_ss_ref + (c.t_n_dup - c.t_k_dup);
            if (c.is_indel || t_alt < 6 || t_dp < 20 || c.n_dp < 15) continue;
            double f_t = static_cast<double>(t_alt) / static_cast<double>(t_dp);
            if (f_t < 0.08) continue;
            if (static_cast<double>(c.n_alt) > 0.15 * static_cast<double>(c.n_dp)) continue;
            // Check clean tumor-only covariates (no orientation/strand/end/clip/bq/mq/nm/multi artifact)
            if (cc.score.filter == FilterCode::PASS
                || cc.score.filter == FilterCode::ARTIFACT_SHARED
                || cc.score.filter == FilterCode::LOW_EV) {
                double ll_som_to = kNegInf, ll_null_to = kNegInf, ll_art_to = kNegInf;
                tumor_only_lls_from_cache(loc_caches[i], res.channel.lw_som, ll_som_to, ll_null_to, ll_art_to);
                // Require strong tumor somatic-vs-null & somatic-vs-artifact support
                if (ll_som_to - ll_null_to > 18.0 && ll_som_to - ll_art_to > 2.0) {
                    tin_pool.push_back(i);
                }
            }
        }
        if (tin_pool.size() >= 3) {
            double alpha = 0.0;
            bool tin_conv = false;
            for (int it = 0; it < 20; ++it) {
                ++n_iter;
                double num = 0.0;
                double den = 0.0;
                for (size_t idx : tin_pool) {
                    const auto& c = res.candidates[idx].counts;
                    int32_t t_alt = c.t_ss_alt + c.t_k_dup;
                    int32_t t_dp = t_alt + c.t_ss_ref + (c.t_n_dup - c.t_k_dup);
                    double f_t = static_cast<double>(t_alt) / static_cast<double>(t_dp);
                    double e_n = res.channel.eps_n[sub_idx(c.ref_idx, c.alt_idx)];
                    // Responsibility that site is true somatic+TiN (vs shared artifact)
                    double pn = clamp_prob(e_n + std::max(alpha, 0.005) * f_t, 1e-6);
                    double ll_s = log_betabinom(c.n_alt, c.n_dp, 250.0 * pn, 250.0 * (1.0 - pn))
                                + std::log(res.channel.pi_som);
                    double ll_a = log_betabinom(c.n_alt, c.n_dp, 0.05 + 40.0 * f_t, 0.05 + 40.0 * (1.0 - f_t))
                                + std::log(res.channel.pi_art_shared);
                    double r_s = std::exp(ll_s - logsumexp2(ll_s, ll_a));
                    // Excess normal alt reads attributable to TiN (above background e_n)
                    double excess = std::max(0.0, static_cast<double>(c.n_alt) - static_cast<double>(c.n_dp) * e_n);
                    num += r_s * excess;
                    den += r_s * static_cast<double>(c.n_dp) * f_t;
                }
                // Sparsity-preserving shrinkage (Beta(0.5, 40) style) so single-read noise stays 0
                double new_alpha = (den > 50.0 && num > 1.5) ? std::clamp((num - 1.0) / (den + 40.0), 0.0, 0.25) : 0.0;
                if (std::abs(new_alpha - alpha) < 1e-5) { alpha = new_alpha; tin_conv = true; break; }
                alpha = new_alpha;
            }
            res.channel.tin_fraction = alpha;
            res.converged = res.converged && tin_conv;
            if (alpha > 1e-4) {
#ifdef _OPENMP
                #pragma omp parallel for schedule(static) num_threads(n_threads) if(nc_tot >= 256)
#endif
                for (int64_t i = 0; i < nc_tot; ++i) {
                    update_cache_tin(res.candidates[static_cast<std::size_t>(i)].counts, res.channel, loc_caches[static_cast<std::size_t>(i)]);
                }
                score_all_candidates();
            }
        }
    }
    // Joint Empirical-Bayes EM for SNV mixture priors (pi_som, pi_art_orient, pi_art_strand, pi_art_end, pi_art_shared;
    // conjugate Beta shrinkage toward {1.5e-6, 1e-7, 5e-7}) and Hierarchical-Bayes (BMA) somatic VAF prior.
    // Instead of method-of-moments shrinkage with a fixed pseudo-count w0 (which can collapse on sparse nulls) or
    // floored Horvitz-Thompson weights for SNVs (which bias ultra-low-VAF pi_som downward; pi_som_indel retains the floored update below), we average over a canonical
    // grid of Beta(mu * conc, (1 - mu) * conc) priors plus the broad Beta(0.7, 1.4) baseline under a unit-information
    // conjugate KL prior (kVafPriorInfo = 2.0) using exact Gamma-Poisson thinned-process marginal evidence,
    // and update pi_som with the exact conjugate posterior mean (S + a0_pi) / (N * p_det_bar + n0_pi).
    // pi_som_indel and pi_art_shared_indel are updated jointly on uniquely mappable (rep_bin == 0) indels.
    if (res.callable_bp > 0) {
        const double n0_pi = 2.0e6;
        const double n_call = static_cast<double>(res.callable_bp);
        constexpr int kNumMu = 9;                        // Number of log-spaced mean nodes in the BMA Beta VAF-prior grid.
        constexpr int kNumConc = 4;                      // Number of log-spaced concentration nodes in the BMA Beta VAF-prior grid.
        constexpr int kNumVafModels = 1 + kNumMu * kNumConc; // Total BMA models: broad baseline Beta(0.7, 1.4) plus 9 x 4 grid.
        static constexpr std::array<double, kNumMu> kVafMuGrid = {
            0.005, 0.012, 0.025, 0.05, 0.10, 0.18, 0.30, 0.48, 0.70
        };
        static constexpr std::array<double, kNumConc> kVafConcGrid = {
            2.5, 6.0, 15.0, 40.0
        };
        std::array<std::array<double, kVafGrid>, kNumVafModels> lw_models{};
        std::array<std::array<double, kVafGrid>, kNumVafModels> w_models{};
        std::array<double, kNumVafModels> log_p0{};
        // Unit-information conjugate prior (1 pseudo-observation per free Beta parameter alpha, beta).
        constexpr double kVafPriorInfo = 2.0;            // Unit-information conjugate prior weight (dim = 2 for Beta alpha, beta).
        lw_models[0] = make_vaf_logw(0.7, 1.4);
        int mi = 1;
        for (int imu = 0; imu < kNumMu; ++imu) {
            for (int ic = 0; ic < kNumConc; ++ic) {
                double a_m = kVafMuGrid[imu] * kVafConcGrid[ic];
                double b_m = (1.0 - kVafMuGrid[imu]) * kVafConcGrid[ic];
                lw_models[mi] = make_vaf_logw(a_m, b_m);
                ++mi;
            }
        }
        for (int m = 0; m < kNumVafModels; ++m) {
            for (int g = 0; g < kVafGrid; ++g) w_models[m][g] = std::exp(lw_models[m][g]);
        }
        for (int m = 0; m < kNumVafModels; ++m) {
            double kl = 0.0;
            for (int g = 0; g < kVafGrid; ++g) {
                kl += w_models[0][g] * (lw_models[0][g] - lw_models[m][g]);
            }
            log_p0[m] = -kVafPriorInfo * std::max(0.0, kl);
        }
        auto binom_ge2 = [](double dn, double f) -> double {
            if (dn < 2.0) return 1.0;
            double lq = std::log1p(-f);
            double x = -dn * lq;
            double p1 = dn * f * std::exp((dn - 1.0) * lq);
            return std::clamp(-std::expm1(-x) - p1, 1e-12, 1.0);
        };
        // Jeffreys prior shape a0 = 0.5 for the Poisson somatic mutation rate pi_som ~ Gamma(0.5, n0_pi).
        const double a0_pi = 0.5;
        uint64_t hist_tot = 0;
        for (int d = 5; d < 512; ++d) hist_tot += global_tdp_hist[static_cast<std::size_t>(d)];
        std::array<double, kVafGrid> pdet_bar_g{};
        if (hist_tot > 0) {
            const double inv_ht = 1.0 / static_cast<double>(hist_tot);
            for (int g = 0; g < kVafGrid; ++g) {
                double s = 0.0;
                for (int d = 5; d < 512; ++d) {
                    const uint64_t cnt = global_tdp_hist[static_cast<std::size_t>(d)];
                    if (cnt > 0) s += static_cast<double>(cnt) * binom_ge2(static_cast<double>(d), kVafPts[g]);
                }
                pdet_bar_g[g] = std::clamp(s * inv_ht, 1e-12, 1.0);
            }
        }
        std::array<double, kNumVafModels> pdet_bar_m{};
        for (int m = 0; m < kNumVafModels; ++m) {
            double s = 0.0;
            for (int g = 0; g < kVafGrid; ++g) s += w_models[m][g] * pdet_bar_g[g];
            pdet_bar_m[m] = std::clamp(s, 1e-12, 1.0);
        }

        double hp_all_sum = static_cast<double>(merged_cal.hp_tot[0] + merged_cal.hp_tot[1] + merged_cal.hp_tot[2] + merged_cal.hp_tot[3]);
        const double rb0_ind_frac = (hp_all_sum > 100.0) ? std::clamp(static_cast<double>(merged_cal.hp_tot[0]) / hp_all_sum, 0.5, 1.0) : 1.0;
        std::array<double, kVafGrid> vp{};
        std::array<double, kVafGrid> lvp_minus_old{};
        bool eb_conv = false;
        for (int it = 0; it < 100; ++it) {
            const auto lw_old = res.channel.lw_som;
            const ChannelLogPriors pr_old = ChannelLogPriors::from(res.channel);
            std::array<double, kNumVafModels> log_ev = log_p0;
            double sum_r_or = 0.0;
            double sum_r_str = 0.0;
            double sum_r_end = 0.0;
            double sum_r_sh = 0.0;
            double sum_r_rb0 = 0.0;
            double sum_r_ind_rb0 = 0.0;
            double sum_r_ind_sh = 0.0;
            double sum_w_ind = 0.0;
            for (std::size_t ci = 0; ci < res.candidates.size(); ++ci) {
                const auto& cc = res.candidates[ci];
                const auto& c = cc.counts;
                if (c.rep_bin != 0) continue;
                // Estimate mixture priors on uniquely mapped loci so paralogous/segdup regions do not inflate artifact priors.
                if (c.mq_alt[2] <= c.mq_alt[0] + c.mq_alt[1]) continue;
                const int32_t td_eb = c.t_ss_alt + c.t_k_dup + c.t_ss_ref + (c.t_n_dup - c.t_k_dup);
                if (td_eb < 5 || (has_normal && c.n_dp < 5)) continue;
                if (c.is_indel) {
                    double ri = cc.score.post;
                    sum_r_ind_rb0 += ri;
                    if (c.n_alt > 0 && (c.n_dp == 0 || c.n_alt * 20 < c.n_dp * 3)) {
                        sum_r_ind_sh += static_cast<double>(cc.score.post_shared);
                    }
                    if (ri >= 1e-4) {
                        int32_t ta = c.t_ss_alt + c.t_k_dup;
                        int32_t td = ta + c.t_ss_ref + (c.t_n_dup - c.t_k_dup);
                        (void)score_from_cache(loc_caches[ci], lw_old, pr_old, vp.data());
                        double dn = static_cast<double>(std::max(1, td));
                        for (int g = 0; g < kVafGrid; ++g) {
                            double q_det = 1.0;
                            if (td >= 2) {
                                double f = kVafPts[g];
                                double log_q = std::log1p(-f);
                                double p0 = std::exp(dn * log_q);
                                double p1 = dn * f * std::exp((dn - 1.0) * log_q);
                                q_det = std::clamp(1.0 - p0 - p1, 0.20, 1.0);
                            }
                            sum_w_ind += (ri * vp[g]) / q_det;
                        }
                    }
                    continue;
                }
                double r = cc.score.post;
                sum_r_rb0 += r;
                sum_r_or += static_cast<double>(cc.score.post_orient);
                sum_r_str += static_cast<double>(cc.score.post_strand);
                sum_r_end += static_cast<double>(cc.score.post_end);
                // Exclude germline-level normal VAF (>= 0.15) already modeled by H_ghet.
                if (c.n_alt > 0 && (c.n_dp == 0 || c.n_alt * 20 < c.n_dp * 3)) {
                    sum_r_sh += static_cast<double>(cc.score.post_shared);
                }
                if (r < 1e-4) continue;
                int32_t ta = c.t_ss_alt + c.t_k_dup;
                int32_t td = ta + c.t_ss_ref + (c.t_n_dup - c.t_k_dup);
                if (td < 2) continue;
                (void)score_from_cache(loc_caches[ci], lw_old, pr_old, vp.data());
                int n_act = 0;
                int act_idx[kVafGrid];
                for (int g = 0; g < kVafGrid; ++g) {
                    if (vp[g] > 1e-250) {
                        lvp_minus_old[n_act] = std::log(vp[g]) - lw_old[g];
                        act_idx[n_act] = g;
                        ++n_act;
                    }
                }
                if (n_act == 0) continue;
                for (int m = 0; m < kNumVafModels; ++m) {
                    double mx = kNegInf;
                    for (int ai = 0; ai < n_act; ++ai) {
                        double t = lvp_minus_old[ai] + lw_models[m][act_idx[ai]];
                        if (t > mx) mx = t;
                    }
                    double s = 0.0;
                    for (int ai = 0; ai < n_act; ++ai) {
                        s += std::exp(lvp_minus_old[ai] + lw_models[m][act_idx[ai]] - mx);
                    }
                    log_ev[m] += r * (mx + std::log(s));
                }
            }
            // Exact Gamma-Poisson thinned-process marginal evidence:
            // integral pi^(S + a0 - 1) exp(-(n0_pi + n_call * p_det_m) * pi) dpi = Gamma(S + a0) / (n0_pi + n_call * p_det_m)^(S + a0)
            for (int m = 0; m < kNumVafModels; ++m) {
                log_ev[m] -= (sum_r_rb0 + a0_pi) * std::log(n0_pi + n_call * pdet_bar_m[m]);
            }
            double lz_ev = logsumexp_arr(log_ev.data(), kNumVafModels);
            std::array<double, kNumVafModels> lpost_m{};
            for (int m = 0; m < kNumVafModels; ++m) lpost_m[m] = log_ev[m] - lz_ev;
            std::array<double, kVafGrid> lw_new{};
            for (int g = 0; g < kVafGrid; ++g) {
                double buf[kNumVafModels];
                for (int m = 0; m < kNumVafModels; ++m) buf[m] = lpost_m[m] + lw_models[m][g];
                lw_new[g] = logsumexp_arr(buf, kNumVafModels);
            }
            double lz_w = logsumexp_arr(lw_new.data(), kVafGrid);
            double mean_v = 0.0, var_v = 0.0, p_det_bar = 0.0;
            for (int g = 0; g < kVafGrid; ++g) {
                lw_new[g] -= lz_w;
                double wg = std::exp(lw_new[g]);
                mean_v += wg * kVafPts[g];
                p_det_bar += wg * pdet_bar_g[g];
            }
            for (int g = 0; g < kVafGrid; ++g) {
                double wg = std::exp(lw_new[g]);
                double d = kVafPts[g] - mean_v;
                var_v += wg * d * d;
            }
            p_det_bar = std::clamp(p_det_bar, 1e-6, 1.0);
            double conc_v = std::clamp(mean_v * (1.0 - mean_v) / std::max(1e-6, var_v) - 1.0, 1.0, kVafConcGrid.back());
            double new_a = mean_v * conc_v;
            double new_b = (1.0 - mean_v) * conc_v;

            // Jeffreys Gamma(0.5, n0_pi) posterior mean is strictly positive for any count (including zero); 1e-12 guards log(0) only.
            double new_pi = std::clamp((sum_r_rb0 + a0_pi) / (n_call * p_det_bar + n0_pi), 1.0e-12, 2.0e-3);
            double new_pi_or = std::clamp((0.5 * sum_r_or + 0.2) / (n_call + n0_pi), 1.0e-7, 2.0e-4);
            double new_pi_str = std::clamp((0.5 * sum_r_str + 0.2) / (n_call + n0_pi), 1.0e-7, 2.0e-4);
            double new_pi_end = std::clamp((sum_r_end + 0.2) / (n_call + n0_pi), 1.0e-7, 2.0e-4);
            double new_pi_sh = std::clamp((sum_r_sh + 1.0) / (n_call + n0_pi), 5.0e-7, 2.0e-4);
            double p_det_ind = (sum_w_ind > 1e-6) ? std::clamp(sum_r_ind_rb0 / sum_w_ind, 0.35, 1.0) : 1.0;
            double n_call_ind0 = n_call * rb0_ind_frac;
            double new_pi_ind = std::clamp((sum_r_ind_rb0 / p_det_ind + 3.0) / (n_call_ind0 + n0_pi), 1.0e-12, 2.0e-3);
            double new_pi_sh_ind = std::clamp((sum_r_ind_sh + 1.0) / (n_call + n0_pi), 5.0e-7, 2.0e-4);
            double dlp = std::abs(std::log(new_pi) - std::log(res.channel.pi_som));
            double dlpo = std::abs(std::log(new_pi_or) - std::log(res.channel.pi_art_orient));
            double dlpst = std::abs(std::log(new_pi_str) - std::log(res.channel.pi_art_strand));
            double dlpe = std::abs(std::log(new_pi_end) - std::log(res.channel.pi_art_end));
            double dlps = std::abs(std::log(new_pi_sh) - std::log(res.channel.pi_art_shared));
            double dlpi = std::abs(std::log(new_pi_ind) - std::log(res.channel.pi_som_indel));
            double dlpsi = std::abs(std::log(new_pi_sh_ind) - std::log(res.channel.pi_art_shared_indel));
            double dlw = 0.0;
            for (int g = 0; g < kVafGrid; ++g) dlw = std::max(dlw, std::abs(lw_new[g] - lw_old[g]));
            res.channel.pi_som = new_pi;
            res.channel.pi_art_orient = new_pi_or;
            res.channel.pi_art_strand = new_pi_str;
            res.channel.pi_art_end = new_pi_end;
            res.channel.pi_art_shared = new_pi_sh;
            res.channel.pi_som_indel = new_pi_ind;
            res.channel.pi_art_shared_indel = new_pi_sh_ind;
            res.channel.vaf_alpha = new_a;
            res.channel.vaf_beta = new_b;
            res.channel.lw_som = lw_new;
            if (dlp < 0.02 && dlpo < 0.05 && dlpst < 0.05 && dlpe < 0.05 && dlps < 0.05 && dlpi < 0.02 && dlpsi < 0.05 && dlw < 0.03) {
                score_all_candidates();
                eb_conv = true;
                break;
            }
            ++n_iter;
            score_all_candidates();
        }
        res.converged = res.converged && eb_conv;
    }

    res.n_iter = n_iter;
    return res;
}

// ---------------------------------------------------------------------------
// Read-backed normal micro-haplotype phasing & QNAME-deduplicated tumor counts
// ---------------------------------------------------------------------------
// Phases adjacent germline het SNPs strictly from the normal BAM using
// concordant paired-end fragments (>= kMicrohapMinLinks fragments, zero
// discordant), drops any cycle with a phase-parity conflict, then counts each
// tumor DNA fragment (QNAME) at most once per phase block so overlapping reads
// spanning multiple linked SNPs are never double-counted.

struct MicrohapResult {
    std::vector<int32_t> seg;
    std::vector<int32_t> t_dp;
    std::vector<int32_t> t_alt;
};

namespace detail_microhap {

inline constexpr int kMinMapq = 30;                 // Matches n_clean_cnt / t_clean_cnt MAPQ floor.
inline constexpr int kMinBq = 20;                   // Matches n_clean_cnt / t_clean_cnt Phred BQ floor.
inline constexpr int32_t kMinLinks = 2;             // Minimum concordant normal fragments per phase edge.
inline constexpr int32_t kMinBlockDp = 8;           // Matches germline het-SNP minimum tumor depth floor.
inline constexpr int64_t kMaxSpanBp = 2'000'000;    // Target window span before splitting at a wide gap.
inline constexpr int64_t kSplitGapBp = 10'000;      // Gap threshold for bounded-memory window splits.
inline constexpr int64_t kHardSpanBp = 8'000'000;   // Hard window span cap for bounded per-thread RAM.
inline constexpr uint16_t kSkipFlags =
    BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY | BAM_FDUP;

struct FragObs {
    std::string qname;
    int32_t idx;
    uint8_t val;  // normal: base 0..3; tumor: haplotype bit (1=hap0, 2=hap1)
};

struct EdgeVote {
    int32_t u;
    int32_t v;
    uint8_t rel;  // 0=cis, 1=trans
};

struct Task {
    int32_t seg_id;
    std::string chrom;
    std::vector<int64_t> pos;
    std::vector<int32_t> raw_dp;
    std::vector<int32_t> raw_alt;
};

template <typename Fn>
inline void visit_clean_snp_bases(
    samFile* fp,
    hts_idx_t* idx,
    int tid,
    const std::vector<int64_t>& sorted_pos,
    bam1_t* b,
    Fn&& on_base
) {
    if (tid < 0 || sorted_pos.empty()) return;
    HtsItrPtr itr(sam_itr_queryi(
        idx, tid,
        static_cast<hts_pos_t>(sorted_pos.front()),
        static_cast<hts_pos_t>(sorted_pos.back() + 1)
    ));
    while (itr && safe_sam_itr_next(fp, itr.get(), b) >= 0) {
        if (b->core.flag & kSkipFlags) continue;
        if (effective_mapq(b) < kMinMapq) continue;
        const int32_t qlen = b->core.l_qseq;
        if (qlen <= 0) continue;
        const uint8_t* qual = bam_get_qual(b);
        const bool has_qual = bam_has_qual(qual, qlen);
        if (!has_qual) continue;
        const int64_t rs = b->core.pos;
        const int64_t re = bam_endpos(b);
        auto it_lo = std::lower_bound(sorted_pos.begin(), sorted_pos.end(), rs);
        if (it_lo == sorted_pos.end() || *it_lo >= re) continue;
        std::size_t cur = static_cast<std::size_t>(it_lo - sorted_pos.begin());
        const std::size_t n_pos = sorted_pos.size();
        const uint8_t* seq = bam_get_seq(b);
        const uint32_t* cigar = bam_get_cigar(b);
        const char* qn = bam_get_qname(b);
        int64_t rp = rs;
        int32_t qp = 0;
        for (uint32_t ci = 0; ci < b->core.n_cigar && cur < n_pos && sorted_pos[cur] < re; ++ci) {
            const int op = bam_cigar_op(cigar[ci]);
            const int64_t ln = static_cast<int64_t>(bam_cigar_oplen(cigar[ci]));
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                const int64_t rend = rp + ln;
                while (cur < n_pos && sorted_pos[cur] < rp) ++cur;
                while (cur < n_pos && sorted_pos[cur] < rend) {
                    const int32_t qidx = qp + static_cast<int32_t>(sorted_pos[cur] - rp);
                    if (qidx >= 0 && qidx < qlen) {
                        if (static_cast<int>(bam_bq_at(qual, qidx, qlen, true)) >= kMinBq) {
                            const int qb = seq4_to_idx(bam_seqi(seq, qidx));
                            if (qb >= 0) on_base(qn, static_cast<int32_t>(cur), static_cast<uint8_t>(qb));
                        }
                    }
                    ++cur;
                }
                rp = rend;
                qp += static_cast<int32_t>(ln);
            } else if (op == BAM_CINS || op == BAM_CSOFT_CLIP) {
                qp += static_cast<int32_t>(ln);
            } else if (op == BAM_CDEL || op == BAM_CREF_SKIP) {
                rp += ln;
            }
        }
    }
}

inline void run_task(
    const Task& task,
    ThreadHandles& h,
    std::vector<int32_t>& out_dp,
    std::vector<int32_t>& out_alt
) {
    const std::size_t m = task.pos.size();
    auto emit_raw = [&]() {
        out_dp.insert(out_dp.end(), task.raw_dp.begin(), task.raw_dp.end());
        out_alt.insert(out_alt.end(), task.raw_alt.begin(), task.raw_alt.end());
    };
    if (m < 2) { emit_raw(); return; }
    const int ntid = sam_hdr_name2tid(h.nh.get(), task.chrom.c_str());
    const int ttid = sam_hdr_name2tid(h.th.get(), task.chrom.c_str());
    if (ntid < 0 || ttid < 0) { emit_raw(); return; }

    const int64_t s0 = task.pos.front();
    const int64_t e0 = task.pos.back() + 1;
    const std::string rseq = fetch_ref_upper(h.fai.get(), task.chrom, s0, e0);
    std::vector<int8_t> ref_b(m, -1);
    for (std::size_t i = 0; i < m; ++i) {
        const std::size_t off = static_cast<std::size_t>(task.pos[i] - s0);
        if (off < rseq.size()) ref_b[i] = static_cast<int8_t>(base_to_idx(rseq[off]));
    }

    // 1. Collect normal fragment base observations at germline het SNPs
    std::vector<FragObs> nobs;
    nobs.reserve(m * 16);
    std::vector<std::array<uint32_t, 4>> alt_cnt(m, {0, 0, 0, 0});
    visit_clean_snp_bases(
        h.nf.get(), h.ni.get(), ntid, task.pos, h.b.get(),
        [&](const char* qn, int32_t li, uint8_t qb) {
            if (ref_b[static_cast<std::size_t>(li)] >= 0 && static_cast<int8_t>(qb) != ref_b[static_cast<std::size_t>(li)]) {
                ++alt_cnt[static_cast<std::size_t>(li)][qb];
            }
            nobs.push_back({qn, li, qb});
        }
    );
    std::vector<int8_t> alt_b(m, -1);
    for (std::size_t i = 0; i < m; ++i) {
        uint32_t best_c = 0;
        for (int a = 0; a < 4; ++a) {
            if (alt_cnt[i][static_cast<std::size_t>(a)] > best_c) {
                best_c = alt_cnt[i][static_cast<std::size_t>(a)];
                alt_b[i] = static_cast<int8_t>(a);
            }
        }
    }

    // 2. Build concordant cis/trans phase edges from normal fragments (sorted for determinism)
    std::sort(nobs.begin(), nobs.end(), [](const FragObs& a, const FragObs& b) {
        if (a.qname != b.qname) return a.qname < b.qname;
        if (a.idx != b.idx) return a.idx < b.idx;
        return a.val < b.val;
    });
    std::vector<EdgeVote> votes;
    std::vector<std::pair<int32_t, uint8_t>> uniq;
    for (std::size_t a = 0; a < nobs.size(); ) {
        std::size_t c = a + 1;
        while (c < nobs.size() && nobs[c].qname == nobs[a].qname) ++c;
        if (c - a >= 2) {
            uniq.clear();
            bool ok_frag = true;
            for (std::size_t k = a; k < c; ++k) {
                if (!uniq.empty() && uniq.back().first == nobs[k].idx) {
                    if (uniq.back().second != nobs[k].val) { ok_frag = false; break; }
                } else {
                    uniq.emplace_back(nobs[k].idx, nobs[k].val);
                }
            }
            if (ok_frag && uniq.size() >= 2) {
                for (std::size_t i = 0; i < uniq.size(); ++i) {
                    const int32_t ui = uniq[i].first;
                    const int8_t bu = static_cast<int8_t>(uniq[i].second);
                    const int gu = (bu == ref_b[static_cast<std::size_t>(ui)]) ? 0
                                 : (bu == alt_b[static_cast<std::size_t>(ui)] ? 1 : -1);
                    if (gu < 0) continue;
                    for (std::size_t j = i + 1; j < uniq.size(); ++j) {
                        const int32_t vi = uniq[j].first;
                        const int8_t bv = static_cast<int8_t>(uniq[j].second);
                        const int gv = (bv == ref_b[static_cast<std::size_t>(vi)]) ? 0
                                     : (bv == alt_b[static_cast<std::size_t>(vi)] ? 1 : -1);
                        if (gv < 0) continue;
                        votes.push_back({ui, vi, static_cast<uint8_t>(gu != gv)});
                    }
                }
            }
        }
        a = c;
    }
    nobs.clear();
    nobs.shrink_to_fit();

    if (votes.empty()) { emit_raw(); return; }
    std::sort(votes.begin(), votes.end(), [](const EdgeVote& a, const EdgeVote& b) {
        if (a.u != b.u) return a.u < b.u;
        return a.v < b.v;
    });
    std::vector<std::vector<std::pair<int32_t, uint8_t>>> adj(m);
    for (std::size_t a = 0; a < votes.size(); ) {
        std::size_t c = a + 1;
        int32_t cis = 0, trs = 0;
        while (c < votes.size() && votes[c].u == votes[a].u && votes[c].v == votes[a].v) ++c;
        for (std::size_t k = a; k < c; ++k) {
            if (votes[k].rel == 0) ++cis;
            else ++trs;
        }
        if ((cis >= kMinLinks && trs == 0) || (trs >= kMinLinks && cis == 0)) {
            const uint8_t rel = (cis > trs) ? 0u : 1u;
            adj[static_cast<std::size_t>(votes[a].u)].emplace_back(votes[a].v, rel);
            adj[static_cast<std::size_t>(votes[a].v)].emplace_back(votes[a].u, rel);
        }
        a = c;
    }
    votes.clear();
    votes.shrink_to_fit();

    // 3. Connected-component 2-coloring (drop any component with a parity conflict)
    std::vector<int32_t> blk_id(m, -1);
    std::vector<uint8_t> phase(m, 0);
    std::vector<int8_t> col(m, -1);
    std::vector<int32_t> comp_nodes;
    int32_t n_blocks = 0;
    for (std::size_t i = 0; i < m; ++i) {
        if (col[i] >= 0 || adj[i].empty()) continue;
        comp_nodes.clear();
        col[i] = 0;
        comp_nodes.push_back(static_cast<int32_t>(i));
        bool conflict = false;
        for (std::size_t qi = 0; qi < comp_nodes.size(); ++qi) {
            const int32_t u = comp_nodes[qi];
            const int8_t cu = col[static_cast<std::size_t>(u)];
            for (const auto& [v, rel] : adj[static_cast<std::size_t>(u)]) {
                const int8_t exp_c = static_cast<int8_t>(cu ^ static_cast<int8_t>(rel));
                int8_t& cv = col[static_cast<std::size_t>(v)];
                if (cv < 0) {
                    cv = exp_c;
                    comp_nodes.push_back(v);
                } else if (cv != exp_c) {
                    conflict = true;
                }
            }
        }
        if (!conflict && comp_nodes.size() >= 2) {
            for (int32_t u : comp_nodes) {
                blk_id[static_cast<std::size_t>(u)] = n_blocks;
                phase[static_cast<std::size_t>(u)] = static_cast<uint8_t>(col[static_cast<std::size_t>(u)]);
            }
            ++n_blocks;
        }
    }
    if (n_blocks == 0) { emit_raw(); return; }

    // 4. Count each tumor DNA fragment (QNAME) at most once per phase block
    std::vector<int64_t> p_blk;
    std::vector<int32_t> p_orig;
    p_blk.reserve(m);
    p_orig.reserve(m);
    for (std::size_t i = 0; i < m; ++i) {
        if (blk_id[i] >= 0) {
            p_blk.push_back(task.pos[i]);
            p_orig.push_back(static_cast<int32_t>(i));
        } else {
            out_dp.push_back(task.raw_dp[i]);
            out_alt.push_back(task.raw_alt[i]);
        }
    }

    std::vector<FragObs> tobs;
    tobs.reserve(p_blk.size() * 16);
    visit_clean_snp_bases(
        h.tf.get(), h.ti.get(), ttid, p_blk, h.b.get(),
        [&](const char* qn, int32_t bi, uint8_t qb) {
            const std::size_t oi = static_cast<std::size_t>(p_orig[static_cast<std::size_t>(bi)]);
            const int8_t bv = static_cast<int8_t>(qb);
            const int al = (bv == ref_b[oi]) ? 0 : (bv == alt_b[oi] ? 1 : -1);
            if (al < 0) return;
            const uint8_t hap = static_cast<uint8_t>(al) ^ phase[oi];
            tobs.push_back({qn, blk_id[oi], static_cast<uint8_t>(1u << hap)});
        }
    );
    std::sort(tobs.begin(), tobs.end(), [](const FragObs& a, const FragObs& b) {
        if (a.idx != b.idx) return a.idx < b.idx;
        return a.qname < b.qname;
    });
    std::vector<int32_t> h0(static_cast<std::size_t>(n_blocks), 0);
    std::vector<int32_t> h1(static_cast<std::size_t>(n_blocks), 0);
    for (std::size_t a = 0; a < tobs.size(); ) {
        std::size_t c = a + 1;
        uint8_t mask = tobs[a].val;
        while (c < tobs.size() && tobs[c].idx == tobs[a].idx && tobs[c].qname == tobs[a].qname) {
            mask |= tobs[c].val;
            ++c;
        }
        const std::size_t bi = static_cast<std::size_t>(tobs[a].idx);
        if (mask == 1u) ++h0[bi];
        else if (mask == 2u) ++h1[bi];
        a = c;
    }
    for (int32_t bi = 0; bi < n_blocks; ++bi) {
        const std::size_t u = static_cast<std::size_t>(bi);
        const int32_t tot = h0[u] + h1[u];
        if (tot >= kMinBlockDp) {
            out_dp.push_back(tot);
            out_alt.push_back(h1[u]);
        }
    }
}

}  // namespace detail_microhap

inline MicrohapResult collapse_microhaplotypes_htslib(
    const std::string& tumor_bam,
    const std::string& normal_bam,
    const std::string& ref_fasta,
    const std::vector<std::string>& seg_chroms,
    const int32_t* het_seg,
    const int64_t* het_pos,
    const int32_t* het_t_dp,
    const int32_t* het_t_alt,
    std::size_t n_het,
    int threads
) {
    MicrohapResult res;
    if (n_het == 0 || normal_bam.empty()) {
        res.seg.assign(het_seg, het_seg + n_het);
        res.t_dp.assign(het_t_dp, het_t_dp + n_het);
        res.t_alt.assign(het_t_alt, het_t_alt + n_het);
        return res;
    }
    const int32_t n_segs = static_cast<int32_t>(seg_chroms.size());
    std::vector<std::size_t> order(n_het);
    for (std::size_t i = 0; i < n_het; ++i) order[i] = i;
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        if (het_seg[a] != het_seg[b]) return het_seg[a] < het_seg[b];
        return het_pos[a] < het_pos[b];
    });

    std::vector<detail_microhap::Task> tasks;
    for (std::size_t a = 0; a < n_het; ) {
        const int32_t sid = het_seg[order[a]];
        std::size_t c = a + 1;
        while (c < n_het && het_seg[order[c]] == sid) ++c;
        const std::string ch = (sid >= 0 && sid < n_segs) ? seg_chroms[static_cast<std::size_t>(sid)] : std::string{};
        std::size_t ws = a;
        for (std::size_t k = a + 1; k <= c; ++k) {
            bool split = (k == c);
            if (!split) {
                const int64_t span = het_pos[order[k]] - het_pos[order[ws]];
                const int64_t gap = het_pos[order[k]] - het_pos[order[k - 1]];
                if ((span >= detail_microhap::kMaxSpanBp && gap > detail_microhap::kSplitGapBp)
                    || span >= detail_microhap::kHardSpanBp) {
                    split = true;
                }
            }
            if (split) {
                detail_microhap::Task t;
                t.seg_id = sid;
                t.chrom = ch;
                const std::size_t cnt = k - ws;
                t.pos.reserve(cnt);
                t.raw_dp.reserve(cnt);
                t.raw_alt.reserve(cnt);
                for (std::size_t j = ws; j < k; ++j) {
                    const std::size_t oi = order[j];
                    t.pos.push_back(het_pos[oi]);
                    t.raw_dp.push_back(het_t_dp[oi]);
                    t.raw_alt.push_back(het_t_alt[oi]);
                }
                tasks.push_back(std::move(t));
                ws = k;
            }
        }
        a = c;
    }

    const std::size_t n_tasks = tasks.size();
    std::vector<std::vector<int32_t>> t_dp(n_tasks);
    std::vector<std::vector<int32_t>> t_alt(n_tasks);
    std::string err_msg;
    bool failed = false;

#ifdef _OPENMP
    const int nt = solvus::effective_threads(threads);
#pragma omp parallel num_threads(nt)
#else
    (void)threads;
#endif
    {
        ThreadHandles h;
        bool open_ok = false;
        try {
            h.open(tumor_bam, normal_bam, ref_fasta);
            open_ok = true;
        } catch (const std::exception& ex) {
#ifdef _OPENMP
#pragma omp critical
#endif
            {
                if (!failed) { failed = true; err_msg = ex.what(); }
            }
        }
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
        for (std::ptrdiff_t ti = 0; ti < static_cast<std::ptrdiff_t>(n_tasks); ++ti) {
            if (!open_ok || failed) continue;
            try {
                const std::size_t u = static_cast<std::size_t>(ti);
                detail_microhap::run_task(tasks[u], h, t_dp[u], t_alt[u]);
            } catch (const std::exception& ex) {
#ifdef _OPENMP
#pragma omp critical
#endif
                {
                    if (!failed) { failed = true; err_msg = ex.what(); }
                }
            }
        }
    }
    if (failed) throw std::runtime_error(err_msg);

    std::size_t total = 0;
    for (std::size_t u = 0; u < n_tasks; ++u) total += t_dp[u].size();
    res.seg.reserve(total);
    res.t_dp.reserve(total);
    res.t_alt.reserve(total);
    for (std::size_t u = 0; u < n_tasks; ++u) {
        res.seg.insert(res.seg.end(), t_dp[u].size(), tasks[u].seg_id);
        res.t_dp.insert(res.t_dp.end(), t_dp[u].begin(), t_dp[u].end());
        res.t_alt.insert(res.t_alt.end(), t_alt[u].begin(), t_alt[u].end());
    }
    return res;
}

#endif  // SOLVUS_HAVE_HTSLIB

}  // namespace solvus
