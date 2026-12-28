#pragma once
// What the two inherited copies of a chromosome tell about a changed base. A new base is on one of them in the tumour and
// missing from the same one in the normal; an inherited one is on all molecules of a copy, in both. Counts alone do not tell
// the two apart where the normal has few molecules: they may all be from the other copy.
#include "solvus_core/gap_laws.hpp"
#include "solvus_core/snv_caller.hpp"

namespace solvus::gap {

// How much likelier the copies of the molecules are than if they were given to them blindly, for each way in which a change
// can be on them. Which molecules show it is given: that is what the base caller has judged
class OnCopies {
  public:
    // wrong_copy: how often a molecule is given to the wrong copy, by how sure it is; wrong_base: how often it shows one given
    // base that it does not carry, by quality
    OnCopies(const double (&wrong_copy)[3], const std::array<double, kQualities>& wrong_base) {
        for (size_t s = 0; s < kStates; ++s)
            for (size_t w = 0; w <= kWeights; ++w)
                for (size_t q = 0; q < kQualities; ++q) {
                    const double first = w < kWeights ? (static_cast<double>(w) + .5) / kWeights : .5, wrong = wrong_base[q];
                    const double on = s == kBlind ? .5 : wrong + (s < kShares ? kShare[s] : s == kAll) * (1 - 4 * wrong);
                    const double off = s == kBlind ? .5 : wrong;
                    for (size_t v = 0; v < 3; ++v) {
                        const double e = wrong_copy[v], here[3] = {1, 1 - e, e}, there[3] = {1, e, 1 - e};  // not known, this copy, the other one
                        for (size_t c = 0; c < 3; ++c) {
                            log_[s][w][c][v][q][1] = static_cast<float>(std::log(first * here[c] * on + (1 - first) * there[c] * off));
                            log_[s][w][c][v][q][0] = static_cast<float>(std::log(first * here[c] * (1 - on) + (1 - first) * there[c] * (1 - off)));
                        }
                    }
                }
    }

    CopyGain operator()(const std::vector<Alike>& x) const {
        const std::array<double, 4> a = of(x, 1), b = of(x, 2), blind = of(x, 0);
        const auto gain = [&](size_t k) { return static_cast<float>(log_sum(a[k], b[k]) - M_LN2 - blind[k]); };
        return {gain(0), gain(1), gain(2), gain(3)};
    }

  private:
    static constexpr size_t kAll = kShares, kNone = kAll + 1, kBlind = kAll + 2, kStates = kAll + 3, kWeights = 24;
    template <size_t N>
    static double mean(const std::array<double, N>& a) {
        const double most = *std::max_element(a.begin(), a.end());
        double sum = 0;
        for (const double x : a) sum += std::exp(x - most);
        return most + std::log(sum / N);
    }

    // log chances of all molecules if the change is on this copy (0: as if no copy were known): new, inherited, in both
    // libraries at some share, whatever the copy. How much of the tumour is from this copy is not known; of the normal, half
    std::array<double, 4> of(const std::vector<Alike>& x, size_t copy) const {
        const auto all = [&](size_t l, size_t state, size_t w) {
            double sum = 0;
            for (const Alike& m : x)
                if (m.library == l) sum += m.n * static_cast<double>(log_[state][w][!copy || !m.copy ? 0 : m.copy == copy ? 1 : 2][m.sure][m.quality][m.changed]);
            return sum;
        };
        const auto tumour = [&](size_t state) {
            std::array<double, kWeights> a;
            for (size_t w = 0; w < kWeights; ++w) a[w] = all(0, state, w);
            return mean(a);
        };
        std::array<double, kShares> in_tumour, in_normal;
        for (size_t s = 0; s < kShares; ++s) {
            in_tumour[s] = tumour(s);
            in_normal[s] = all(1, s, kWeights);
        }
        const double some = mean(in_tumour);
        return {some + all(1, kNone, kWeights), tumour(kAll) + all(1, kAll, kWeights), some + mean(in_normal), tumour(kBlind) + all(1, kBlind, kWeights)};
    }

    float log_[kStates][kWeights + 1][3][3][kQualities][2];  // of a molecule's copy and base together
};

}  // namespace solvus::gap
