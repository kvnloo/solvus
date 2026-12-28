#pragma once
// Which changes of length in a tumour are new.
//
// At every place each inherited copy of the chromosome carries one allele, and each molecule shows the allele of its
// copy or errs. Explanations that are compared, every sum over what is not known taken in full:
//   inherited   both libraries show the two inherited alleles; or the normal has lost one of them
//   new         a share of the tumour's copies of one chromosome carries a further allele
//   hidden      a second place of the genome is mapped here and brings its allele into both libraries
//   alike       what looks like a new allele is found in both libraries at one share, whatever its cause
// How often each happens is learned from all places at once. The shares of new alleles are told by the single bases.
#include "solvus_core/gap_places.hpp"

namespace solvus::gap {

// ---------------------------------------------------------------------------------------------------- sums
// Logarithm of the product of p over molecules, n of them in each group
GAP_WIDE inline double add_up(const float* p, const float* n, int groups) {
    float s[16] = {};
    int i = 0;
    for (; i + 16 <= groups; i += 16)
        for (int j = 0; j < 16; ++j) s[j] += n[i + j] * quick_log(std::max(p[i + j], 1e-30f));
    float t = 0;
    for (; i < groups; ++i) t += n[i] * quick_log(std::max(p[i], 1e-30f));
    for (float x : s) t += x;
    return static_cast<double>(t);
}
// The same of p + share * q for every share: the greatest of them, and the others against it
struct ByShare {
    double peak = kNo;
    std::array<double, kShares> at{};
};
GAP_WIDE inline ByShare add_up(const float* p, const float* q, const float* n, int groups) {
    alignas(64) float share[kShares], sum[kShares];
    for (int k = 0; k < kShares; ++k) {
        share[k] = static_cast<float>(kShare[k]);
        sum[k] = 0;
    }
    for (int i = 0; i < groups; ++i)
        for (int k = 0; k < kShares; ++k) sum[k] += n[i] * quick_log(std::max(p[i] + share[k] * q[i], 1e-30f));
    float most = sum[0];
    for (float x : sum) most = std::max(most, x);
    for (float& x : sum) x = quick_exp(x - most);
    ByShare out;
    out.peak = static_cast<double>(most);
    for (size_t k = 0; k < kShares; ++k) out.at[k] = static_cast<double>(sum[k]);
    return out;
}
inline void add_to(ByShare& to, double log_w, const std::array<double, kShares>& x) {
    if (log_w > to.peak) {
        const double f = to.peak > kNo / 10 ? std::exp(to.peak - log_w) : 0;
        for (double& y : to.at) y *= f;
        to.peak = log_w;
    }
    const double f = std::exp(log_w - to.peak);
    for (size_t k = 0; k < kShares; ++k) to.at[k] += f * x[k];
}
inline double log_under(const ByShare& x, const double* law) {  // logarithm of the sum, each share as often as the law says
    double sum = 0;
    for (size_t k = 0; k < kShares; ++k) sum += law[k] * x.at[k];
    return sum > 0 && x.peak > kNo / 10 ? x.peak + std::log(sum) : kNo;
}

// How likely the cells of a tumour have a copy of a chromosome that makes up this share of both: the other one is there so
// many times, and how often that is so falls with the square of the number
inline double present(double share) { return share < .5 ? share * share / ((1 - share) * (1 - share)) : 1; }

// ---------------------------------------------------------------------------------------------------- verdicts
struct Verdict {  // on a site: logarithms of the likelihood times what is known beforehand
    double inherited = kNo;                     // nothing new; the normal may have lost an allele
    ByShare fresh, hidden, alike[3];            // without how often they are at each share: a new allele; a hidden copy; what looks new but is in both libraries: in repeats as often as they change, outside of them, in repeats as often as molecules err there
    double sister = kNo;                        // the allele of the other copy: as likely as any new one, but the person had it
    double spliced = kNo;                       // molecules copied from messenger RNA lack an intron
    std::array<double, kMistakes> mistake = none();  // molecules show the same long gap by mistake, by how often they do
    int elsewhere = 0;                          // see Window
    static std::array<double, kMistakes> none() {
        std::array<double, kMistakes> x;
        x.fill(kNo);
        return x;
    }
    double normal_inherited = kNo;              // the first and the third as the normal alone sees them
    ByShare normal_hidden;
    double hidden_chance = 0;                   // that a second place, if mapped here, differs from this one
    bool more = false;                          // whether molecules show more than the likeliest inherited alleles
    int pair[2] = {0, 0};                       // these
    int own[2] = {0, 0}, changed = -1, to = 0;  // for the likeliest new allele: the inherited ones, which of them has changed, into what
};

struct Hints {  // what the single bases of the same pair tell
    double rate = 0;                         // new bases for every inherited one
    double leak = 0;                         // share of the tumour's DNA in the normal
    double spliced = 0;                      // places where molecules lack an intron, from the gaps themselves
    std::vector<double> fraction, found;     // allele fractions, and how many new bases have each
    std::vector<Span> lost;                  // where the normal has lost one of the two copies
};

constexpr double kChangedBase = 1e-3;  // chance of a changed base that is left in a string

// ---------------------------------------------------------------------------------------------------- what is known beforehand
// The laws applied to one site: what each molecule shows if it comes from an allele, and how likely alleles are
class Beforehand {
  public:
    Laws law;

    template <class F>
    static double sum_over_repeats(const Text& t, F&& f) {
        double sum = t.slots() * f(static_cast<int>(kPlain), 1);
        for (const Repeat& r : t.repeats) sum += f(static_cast<int>(r.kind), static_cast<int>(r.copies));
        return sum;
    }
    double chance_of_new(const Site& s) const {  // new gaps on one copy, if they were as common as inherited ones
        return s.lost ? 0 : sum_over_repeats(s.allele[0], [&](int c, int n) { return law.fresh_rate(c, n); });
    }
    double chance_outside(const Site& s) const { return s.lost ? 0 : s.allele[0].slots() * law.fresh_rate(kPlain, 1); }  // of them outside of repeats
    double chance_of_slip(const Site& s) const {  // that a molecule shows a change in one of the repeats
        double sum = 0;
        for (const Repeat& r : s.allele[0].repeats) {
            const double* x = law.slip(r.kind, r.copies);
            sum += std::accumulate(x, x + kSteps, 0.);
        }
        return sum;
    }

    // ---- what a molecule of one group shows if it comes from one allele
    float likelihood(const Site& s, int a, size_t i) const {
        const float p = shown_by(s, a, i);
        return a && s.group[i].inside ? .5f * (p + shown_by(s, 0, i)) : p;  // from the copy that came in, or from the one that was there
    }
    float shown_by(const Site& s, int a, size_t i) const {
        const Text& t = s.allele[static_cast<size_t>(a)];
        const Group& g = s.group[i];
        const Difference& d = s.from(a, g.text);
        const uint8_t* q = s.trust(i, a);
        const float junk = junk_of(s, a, g, d);
        if (d.n < 0) return junk;
        double z = t.slots() * static_cast<double>(*law.log_all(g.library, 2 * kPlain + g.reverse, 1, kAverage)), c = s.window->stands_out ? 1 - law.junk[g.library][g.kin] : 1;
        for (size_t k = 0; k < t.repeats.size(); ++k) z += static_cast<double>(*law.log_all(g.library, t.repeats[k].context[g.reverse], t.repeats[k].copies, q[k]));
        for (int j = 0; j < d.n; ++j) {
            const Change& x = d.change[static_cast<size_t>(j)];
            const Slip e = slip_of(t, x, g, q, j);
            c *= x.size ? static_cast<double>(size_within(x.size, e.unit) * law.odds(g.library, e.context, e.copies, e.tier)[e.step]) : kChangedBase;
        }
        return static_cast<float>(c * std::exp(-z)) + junk;
    }
    // Misplaced molecules gather where windows stand out; how many there are is learned there and counts there
    float junk_of(const Site& s, int a, const Group& g, const Difference& d) const {
        if (!s.window->stands_out) return 1e-30f;
        const double e = law.junk_errors, log_p = std::log(law.junk[g.library][g.kin]) + s.allele[static_cast<size_t>(a)].size() * std::log1p(-e) + d.events * std::log(e / 8) - kTail * static_cast<double>(d.spread);
        return static_cast<float>(std::max(1e-30, std::exp(log_p)));
    }
    struct Slip {
        int context, copies, unit, tier, step;
    };
    static Slip slip_of(const Text& t, const Change& x, const Group& g, const uint8_t* trust, int number) {
        if (x.repeat < 0) return {2 * kPlain + g.reverse, 1, 1, trust[t.repeats.size() + static_cast<size_t>(number)], x.size ? step_of(x.size, 1) : kSame};
        const Repeat& r = t.repeats[static_cast<size_t>(x.repeat)];
        return {r.context[g.reverse], r.copies, r.unit, trust[x.repeat], step_of(x.size, r.unit)};
    }

    // ---- how likely alleles are
    // What changes an allele at one place changes it at another one nearby in one case of fifty: that is no second event
    static constexpr double kNearby = .02;
    double log_differs(const Site& s, int a, int b) const {  // that an inherited copy shows b where another shows a, one change after the other
        const auto born = [&](int c, int n) { return law.born[c][n]; };
        if (a == b) return std::log1p(-std::min(.75, sum_over_repeats(s.allele[static_cast<size_t>(a)], born)));
        const auto way = [&](int x, int y) {
            const Difference& d = s.between(x, y);
            if (d.n < 0) return -25. - 2 * d.events;
            const Text& t = s.allele[static_cast<size_t>(x)];
            double sum = 0;
            int gaps = 0;
            for (int j = 0; j < d.n; ++j) {
                gaps += d.change[static_cast<size_t>(j)].size != 0;
                sum += log_change(t, d.change[static_cast<size_t>(j)], law.inherited, born);
            }
            return gaps > 1 ? sum + (gaps - 1) * std::log1p(kNearby / sum_over_repeats(t, born)) : sum;
        };
        return log_sum(way(a, b), way(b, a)) - M_LN2;  // either may be the older one
    }
    // Chance of a new allele b on a copy that carries a, for a rate of one
    double log_new(const Site& s, int a, int b) const {
        const Text& t = s.allele[static_cast<size_t>(a)];
        const Difference& d = s.between(a, b);
        if (d.n <= 0) return kNo;
        const auto rate = [&](int c, int n) { return law.fresh_rate(c, n); };
        double sum = 0;
        int gaps = 0;
        for (int j = 0; j < d.n; ++j) {
            gaps += d.change[static_cast<size_t>(j)].size != 0;
            sum += log_change(t, d.change[static_cast<size_t>(j)], law.fresh, rate);
        }
        return gaps ? sum + (gaps - 1) * std::log(kNearby / sum_over_repeats(t, rate)) : kNo;
    }

    // The same for what is in both libraries: in repeats it is as much more common as molecules err more often there
    double log_slip(const Site& s, int a, int b) const {
        const Text& t = s.allele[static_cast<size_t>(a)];
        const Difference& d = s.between(a, b);
        double sum = 0;
        for (int j = 0; j < d.n; ++j) {
            const Change& x = d.change[static_cast<size_t>(j)];
            if (!x.size) {
                sum += std::log(kChangedBase / 3);
            } else {
                const Repeat& r = t.repeats[static_cast<size_t>(x.repeat)];
                sum += std::log(size_within(x.size, r.unit) * law.slip(r.kind, r.copies)[step_of(x.size, r.unit)]);
            }
        }
        return sum;
    }

    // ---- logarithms of likelihood and prior together
    double as_new(const Verdict& v) const { return log_under(v.fresh, law.share) + std::log(law.rate); }
    double as_hidden(const Verdict& v) const { return log_under(v.hidden, law.hidden); }
    double as_alike(const Verdict& v) const { return log_sum(log_sum(log_under(v.alike[0], law.alike[0]), log_under(v.alike[1], law.alike[1])), log_under(v.alike[2], law.alike[2])); }
    double as_sister(const Verdict& v) const { return v.sister + std::log(law.rate); }
    double as_spliced(const Verdict& v) const { return law.spliced > 0 ? v.spliced + std::log(law.spliced) : kNo; }
    double as_mistake(const Verdict& v) const {
        double sum = kNo;
        for (size_t k = 0; k < kMistakes; ++k) sum = log_sum(sum, v.mistake[k] + std::log(law.mistake[v.elsewhere][k]));
        return sum;
    }
    double as_noise(const Verdict& v) const { return log_sum(log_sum(log_sum(as_hidden(v), as_alike(v)), as_spliced(v)), as_mistake(v)); }
    double as_old(const Verdict& v) const { return log_sum(log_sum(v.inherited, as_sister(v)), as_noise(v)); }
    double log_odds(const Verdict& v) const { return v.changed < 0 ? kNo : as_new(v) - as_old(v); }  // that the likeliest new allele is one
    double posterior(const Verdict& v) const { return v.changed < 0 ? 0 : 1 / (1 + std::exp(std::clamp(-log_odds(v), -700., 700.))); }

  private:
    template <class F>
    static double log_change(const Text& t, const Change& x, const Sizes& sizes, F&& rate) {
        if (!x.size) return std::log(kChangedBase / 3);
        if (x.repeat < 0) return std::log(rate(static_cast<int>(kPlain), 1)) + sizes.log_p(x.size, 1, kPlain);
        const Repeat& r = t.repeats[static_cast<size_t>(x.repeat)];
        return std::log(rate(static_cast<int>(r.kind), static_cast<int>(r.copies))) + sizes.log_p(x.size, r.unit, r.kind);
    }
};

// ---------------------------------------------------------------------------------------------------- one site
class Case {  // a site under every explanation
  public:
    Verdict verdict;

    // may_be_more: whether anything can be new, hidden or alike
    Case(const Beforehand& known, const Site& s, bool may_be_more) : known_(known), law_(known.law), s_(s), w_(scratch()), ng_(s.group.size()), n_tumour_(s.first[2]), n_normal_(static_cast<int>(s.group.size()) - s.first[2]), alleles_(static_cast<int>(s.allele.size())), no_labels_(s.no_labels()) {
        count();
        pairs();
        origins();
        two_alleles();
        if (may_be_more) one_more();
    }

    // What the site tells about the laws, as far as nothing is new
    void teach(Counts& told) const {
        const double all = log_sum(known_.as_old(verdict), known_.as_new(verdict));
        for (const Pair& q : pair_)
            for (int z = 0; z < kConfigs; ++z) {
                if (!counts(q, z)) continue;
                const double weight = std::exp(q.log_p + log_origin(q, z) + q.tumour[at(z)] + q.normal[at(z)] - all);
                if (!q.same() && !no_labels_) {
                    told.split += Counts::whole(s_.weight * weight);
                    if (z >= 2) told.unlabelled += Counts::whole(s_.weight * weight);
                }
                if (weight >= 1e-3) teach_noise(q, z, s_.weight * weight, told);
            }
    }

  private:
    static constexpr int kConfigs = 4;  // labels that mean something or nothing, two values of the tumour's share for each
    static constexpr double kCopiesDiffer = 2.5;  // by how much more two places of the genome differ than two people
    struct Pair {                       // of inherited alleles
        int a[2] = {0, 0};
        double log_p = 0, all = kNo, of_normal = kNo;  // its chance; that times the likelihood, and times that of the normal alone
        std::array<double, kConfigs> tumour{}, normal{};  // log likelihoods
        bool same() const { return a[0] == a[1]; }
    };
    struct Scratch {
        std::vector<float> like, n, to_first, to_second, p, q, r;
        std::vector<char> has;
    };
    static Scratch& scratch() {
        static thread_local Scratch w;
        return w;
    }

    const Beforehand& known_;
    const Laws& law_;
    const Site& s_;
    Scratch& w_;
    const size_t ng_;
    const int n_tumour_, n_normal_, alleles_;
    const bool no_labels_;
    std::vector<std::array<double, 6>> count_;    // molecules that show an allele, by library and copy
    std::vector<Pair> pair_;
    std::vector<double> differs_;
    double log_z_[kConfigs] = {};

    static size_t at(int z) { return static_cast<size_t>(z); }
    bool used(int z) const { return log_z_[z] > kNo / 10; }
    // with two alleles alike the origin of the molecules does not matter: the first configuration stands for all
    bool counts(const Pair& q, int z) const {
        if (!used(z)) return false;
        for (int y = 0; y < z && q.same(); ++y)
            if (used(y)) return false;
        return true;
    }
    double log_origin(const Pair& q, int z) const {
        double x = log_z_[z];
        for (int y = z + 1; y < kConfigs && q.same(); ++y)
            if (used(y)) x = log_sum(x, log_z_[y]);
        return x;
    }
    double differ(int a, int b) {
        double& x = differs_[static_cast<size_t>(a * alleles_ + b)];
        if (x > 0) x = known_.log_differs(s_, a, b);
        return x;
    }
    const float* like(int a) {
        float* x = &w_.like[static_cast<size_t>(a) * ng_];
        if (!w_.has[static_cast<size_t>(a)])
            for (size_t i = 0; i < ng_; ++i) x[i] = known_.likelihood(s_, a, i);
        w_.has[static_cast<size_t>(a)] = 1;
        return x;
    }

    void count() {
        w_.n.resize(ng_);
        w_.p.resize(ng_);
        w_.q.resize(ng_);
        w_.r.resize(ng_);
        w_.like.resize(static_cast<size_t>(alleles_) * ng_);
        w_.has.assign(static_cast<size_t>(alleles_), 0);
        count_.assign(static_cast<size_t>(alleles_), {});
        for (size_t i = 0; i < ng_; ++i) {
            const Group& g = s_.group[i];
            w_.n[i] = g.n;
            if (const int a = s_.allele_of[g.text]; a >= 0) count_[static_cast<size_t>(a)][static_cast<size_t>(g.library * 3 + g.copy)] += static_cast<double>(g.n);
        }
    }

    // The inherited alleles that a copy of the chromosome may carry
    std::vector<int> candidates(int c) const {
        std::vector<int> v;
        const auto put = [&](int a) {
            if (v.size() < 10 && std::find(v.begin(), v.end(), a) == v.end()) v.push_back(a);
        };
        const auto top = [&](int l, int copy, double least, size_t most) {
            std::vector<std::pair<double, int>> x;
            for (int a = 0; a < alleles_; ++a)
                if (const double n = count_[static_cast<size_t>(a)][static_cast<size_t>(l * 3 + copy)]; n > 0) x.push_back({-n, a});
            std::sort(x.begin(), x.end());
            for (size_t i = 0; i < x.size() && i < most; ++i)
                if (!i || -x[i].first >= least * s_.depth[l][copy]) put(x[i].second);
        };
        top(1, c, .15, 3);
        top(0, c, .15, 2);
        if (s_.depth[1][c]) put(s_.middle[1][c]);
        if (s_.depth[0][c]) put(s_.middle[0][c]);
        top(1, 0, .15, 3);
        top(0, 0, .15, 2);
        if (!s_.depth[1][c] && !s_.depth[0][c] && s_.depth[0][0]) put(s_.middle[0][0]);
        if (v.empty()) {
            top(1, 3 - c, .25, 2);
            top(0, 3 - c, .3, 1);
            put(0);
        }
        return v;
    }
    void pairs() {
        differs_.assign(static_cast<size_t>(alleles_) * static_cast<size_t>(alleles_), 1);
        const std::vector<int> first = candidates(1), second = no_labels_ ? first : candidates(2);
        for (int a : first)
            for (int b : second) {
                if (no_labels_ && b < a) continue;
                Pair p;
                p.a[0] = a;
                p.a[1] = b;
                const double la = differ(0, a), lb = differ(0, b);
                if (a == b)
                    p.log_p = la + std::log(law_.both_alike + (1 - law_.both_alike) * std::exp(la));
                else  // the second copy comes from the reference or from the first one, whichever is likelier
                    p.log_p = log_sum(la + log_sum(lb, differ(a, b)), lb + log_sum(la, differ(b, a))) - 2 * M_LN2 + std::log(1 - law_.both_alike) + (no_labels_ ? M_LN2 : 0);
                pair_.push_back(p);
            }
    }

    // How likely each copy is the origin of a molecule, given its label
    void origins() {
        w_.to_first.resize(kConfigs * ng_);
        w_.to_second.resize(kConfigs * ng_);
        for (int z = 0; z < kConfigs; ++z) {
            const Shares& x = z < 2 ? s_.labelled : s_.unlabelled;
            log_z_[z] = z % 2 < x.n && x.log_weight[z % 2] > -14 ? x.log_weight[z % 2] : kNo;
            if (!used(z)) continue;
            for (size_t i = 0; i < ng_; ++i) {
                const Group& g = s_.group[i];
                const double p = g.library ? s_.normal_share : x.at[z % 2], e = z < 2 ? law_.wrong_label[g.votes] : .5;
                const double a = (g.copy == 0 ? 1 : g.copy == 1 ? 1 - e : e) * p, b = (g.copy == 0 ? 1 : g.copy == 2 ? 1 - e : e) * (1 - p);
                w_.to_first[at(z) * ng_ + i] = static_cast<float>(a / (a + b));
                w_.to_second[at(z) * ng_ + i] = static_cast<float>(b / (a + b));
            }
        }
    }
    const float* toward(int copy, int z) const { return &(copy ? w_.to_second : w_.to_first)[at(z) * ng_]; }
    double log_kept(int copy, int z) const {  // of the tumour's copies, twice the share of this one
        if (no_labels_) return 0;
        const double share = z < 2 ? s_.labelled.at[z] : s_.unlabelled.at[z - 2];
        return std::log(2 * std::clamp(copy ? 1 - share : share, .002, .998));
    }
    // Changes arise on copies that tumour cells have. If this one is rarer than the other, either cells have lost it, and then
    // what is left of it is not theirs, or they have the other one that many times: the more, the less often
    double log_present(int copy, int z) const {
        const double share = z < 2 ? s_.labelled.at[z] : s_.unlabelled.at[z - 2];
        return std::log(present(std::clamp(copy ? 1 - share : share, .002, .998)));
    }
    void nothing_more(const Pair& q, int z) {  // p: what molecules show if there are two alleles
        const float *a = like(q.a[0]), *b = like(q.a[1]), *f = toward(0, z), *g = toward(1, z);
        for (size_t i = 0; i < ng_; ++i) w_.p[i] = f[i] * a[i] + g[i] * b[i];
    }

    void two_alleles() {
        double likeliest = kNo, lost = kNo;
        for (Pair& q : pair_) {
            for (int z = 0; z < kConfigs; ++z) {
                if (!counts(q, z)) continue;
                nothing_more(q, z);
                q.tumour[at(z)] = add_up(w_.p.data(), w_.n.data(), n_tumour_);
                q.normal[at(z)] = add_up(w_.p.data() + n_tumour_, w_.n.data() + n_tumour_, n_normal_);
                for (int y = z + 1; y < kConfigs && q.same(); ++y) {
                    q.tumour[at(y)] = q.tumour[at(z)];
                    q.normal[at(y)] = q.normal[at(z)];
                }
                const double log_w = q.log_p + log_origin(q, z) + q.normal[at(z)];
                q.of_normal = log_sum(q.of_normal, log_w);
                q.all = log_sum(q.all, log_w + q.tumour[at(z)]);
            }
            verdict.normal_inherited = log_sum(verdict.normal_inherited, q.of_normal);
            verdict.inherited = log_sum(verdict.inherited, q.all);
            if (q.all > likeliest) {
                likeliest = q.all;
                std::copy(q.a, q.a + 2, verdict.pair);
            }
            if (!s_.lost || !q.same()) continue;
            for (const int b : s_.fresh) {  // the tumour still has the copy that the normal has lost: its allele looks new
                if (b == q.a[0]) continue;
                const float *x = like(b), *y = like(q.a[0]);
                for (size_t i = 0; i < static_cast<size_t>(n_tumour_); ++i) w_.q[i] = x[i] - y[i];
                const ByShare t = add_up(y, w_.q.data(), w_.n.data(), n_tumour_);
                lost = log_sum(lost, q.of_normal + differ(q.a[0], b) + t.peak + std::log(std::accumulate(t.at.begin(), t.at.end(), 0.) / kShares));
            }
        }
        verdict.inherited = log_sum(verdict.inherited, lost);
    }

    // ---- one more allele on one of the copies: in the tumour, in both libraries at one share, or from another place of the genome
    void one_more() {
        struct Other {
            int allele;
            bool may_be_new;
        };
        std::vector<Other> other;
        for (const int a : s_.fresh) other.push_back({a, true});
        const double normal = s_.depth[1][0] + s_.depth[1][1] + s_.depth[1][2];
        for (int a = 0; a < alleles_; ++a) {
            const auto& c = count_[static_cast<size_t>(a)];
            if (c[3] + c[4] + c[5] >= std::max(3., .12 * normal) && std::find(s_.fresh.begin(), s_.fresh.end(), a) == s_.fresh.end()) other.push_back({a, false});
        }
        const double changes = Beforehand::sum_over_repeats(s_.allele[0], [&](int c, int n) { return law_.born[c][n]; });
        verdict.elsewhere = s_.window->elsewhere;
        verdict.hidden_chance = 1 - std::exp(-kCopiesDiffer * Beforehand::sum_over_repeats(s_.allele[0], [&](int c, int n) { return law_.turnover[c][n]; }));
        const double log_changes = std::log(std::min(.75, changes)), log_hidden = std::log(verdict.hidden_chance / 2);
        double best_of_normal = kNo, greatest = kNo;
        for (const Pair& q : pair_) best_of_normal = std::max(best_of_normal, q.of_normal);
        std::vector<More> more;
        for (const Pair& q : pair_) {
            if (law_.leak <= 0 && q.of_normal < best_of_normal - 16) continue;  // the normal does not have these alleles
            const bool twice = no_labels_ && q.same();        // either copy may be the one
            more.clear();
            for (int of = 0; of < (twice ? 1 : 2); ++of)
                for (const auto& [b, may_be_new] : other) {
                    if (b == q.a[of]) continue;
                    More m;
                    m.of = of;
                    m.to = b;
                    m.sister = b == q.a[1 - of];
                    m.may_be_new = may_be_new;
                    m.log_new = known_.log_new(s_, q.a[of], b);
                    m.log_hidden = log_hidden - M_LN2 + (b == 0 ? 0 : log_sum(differ(0, b), differ(q.a[of], b)) - log_changes);
                    const Difference& d = s_.between(q.a[of], b);
                    m.outside = std::any_of(d.change.begin(), d.change.begin() + std::max<int>(0, d.n), [](const Change& c) { return c.size && c.repeat < 0; });
                    m.log_slip = m.outside || m.log_new < kNo / 10 ? kNo : known_.log_slip(s_, q.a[of], b);
                    m.log_spliced = m.log_new + log_intron(s_.allele[static_cast<size_t>(q.a[of])].s, s_.allele[static_cast<size_t>(b)].s);
                    more.push_back(m);
                }
            for (int z = 0; z < kConfigs; ++z) {
                if (!used(z)) continue;
                nothing_more(q, z);
                for (More& m : more) see(q, z, m, q.log_p + (twice ? M_LN2 : 0) + log_z_[z]);
            }
            for (const More& m : more) {
                if (m.sister) {
                    verdict.sister = log_sum(verdict.sister, m.as_new);
                } else if (m.as_new > greatest) {
                    greatest = m.as_new;
                    std::copy(q.a, q.a + 2, verdict.own);
                    verdict.changed = m.of;
                    verdict.to = m.to;
                }
            }
        }
        verdict.more = !other.empty();
    }
    // How much likelier a gap of these bases is among introns than among long deletions
    static double log_intron(std::string_view from, std::string_view to) {
        const int gone = static_cast<int>(from.size()) - static_cast<int>(to.size());
        if (gone < kLeastIntron) return kNo;
        const auto alike = [&](auto a, auto b) { return static_cast<int>(std::mismatch(b, b + static_cast<ptrdiff_t>(to.size()), a).first - b); };
        const int before = alike(from.begin(), to.begin()), behind = alike(from.rbegin(), to.rbegin()), first = static_cast<int>(to.size()) - behind, ways = before - first + 1;
        return ways > 0 && ways <= kWays && ends_like_intron(from, first, before + gone, gone) ? -std::log(ends_by_chance(ways)) : kNo;
    }
    struct More {
        int of = 0, to = 0;                                  // the copy that carries it, the allele
        bool sister = false, may_be_new = false, outside = false;  // the allele of the other copy; whether the tumour shows it; no change of a repeat
        double log_new = kNo, log_slip = kNo, log_hidden = kNo, log_spliced = kNo;  // chance of the change, as a new one and as an error, of the allele of another place of the genome, and of an intron
        double as_new = kNo;                                 // what it comes to as a new one
    };
    void see(const Pair& q, int z, More& m, double log_w) {  // on top of p
        const float *x = like(m.to), *y = like(q.a[m.of]), *t = toward(m.of, z);
        for (size_t i = 0; i < ng_; ++i) w_.q[i] = t[i] * (x[i] - y[i]);
        const auto on_top = [&](const std::vector<float>& of, bool of_normal) { return add_up(w_.p.data() + (of_normal ? n_tumour_ : 0), of.data() + (of_normal ? n_tumour_ : 0), w_.n.data() + (of_normal ? n_tumour_ : 0), of_normal ? n_normal_ : n_tumour_); };
        const ByShare tumour = on_top(w_.q, false), normal = on_top(w_.q, true);
        const double kept = log_kept(m.of, z);
        if (s_.window->long_gap && !(m.of && q.same())) by_mistake(x, log_w);
        // molecules of another place may look the way misplaced ones do, unlike the others here. But those of one place look like
        // each other: what the first of them tells, the next ones only repeat
        constexpr double kPlaceLikeAll = 10;  // molecules: how much places are alike in the looks of what belongs to them
        std::array<std::array<double, kKin>, 2> here{}, there{};
        double all[2] = {kPlaceLikeAll, kPlaceLikeAll}, others[2] = {0, 0};
        for (size_t i = 0; i < ng_; ++i) {
            const size_t l = s_.group[i].library, k = s_.group[i].kin;
            const bool old = x[i] <= w_.p[i];
            (old ? here : there)[l][k] += static_cast<double>(w_.n[i]);
            (old ? all : others)[l] += static_cast<double>(w_.n[i]);
        }
        const auto each = [](double a, double b, double n) {  // log of a (a + 1) ... over b (b + 1) ..., n factors each, for one of the n
            return n > 1 ? (noise::gamma_log(a + n) - noise::gamma_log(a) - noise::gamma_log(b + n) + noise::gamma_log(b)) / n : std::log(a / b);
        };
        std::array<std::array<float, kKin>, 2> odds{};
        for (size_t i = 0; i < ng_; ++i) {
            const size_t l = s_.group[i].library, k = s_.group[i].kin;
            float& r = odds[l][k];
            if (r <= 0) r = static_cast<float>(std::exp(each(all[l], kPlaceLikeAll, others[l]) + each(kPlaceLikeAll * law_.strange[l][k], here[l][k] + kPlaceLikeAll * law_.looks[l][k], there[l][k])));
            w_.r[i] = t[i] * (x[i] * r - y[i]);
        }
        const ByShare tumour_there = on_top(w_.r, false), normal_there = on_top(w_.r, true);
        std::array<double, kShares> both, with, looking;
        // the copy elsewhere keeps its number, or changes it by some: its share in the tumour goes with that in the normal, but
        // for the copies that the tumour has kept of this chromosome, within about two steps
        for (int k = 0; k < kShares; ++k) {
            const int partner = nearest(log_odds_of(k) - kept);
            double sum = 0;
            for (int j = 0; j < kShares; ++j) sum += step_away(partner, j) * tumour.at[static_cast<size_t>(j)];
            with[static_cast<size_t>(k)] = normal.at[static_cast<size_t>(k)] * sum;
            sum = 0;
            for (int j = 0; j < kShares; ++j) sum += step_away(partner, j) * tumour_there.at[static_cast<size_t>(j)];
            looking[static_cast<size_t>(k)] = normal_there.at[static_cast<size_t>(k)] * sum;
            both[static_cast<size_t>(k)] = normal.at[static_cast<size_t>(k)] * tumour.at[static_cast<size_t>(k)];
        }
        add_to(verdict.hidden, log_w + m.log_hidden - M_LN2 + tumour.peak + normal.peak, with);
        add_to(verdict.hidden, log_w + m.log_hidden - M_LN2 + tumour_there.peak + normal_there.peak, looking);
        add_to(verdict.normal_hidden, log_w + m.log_hidden - M_LN2 + normal.peak, normal.at);
        add_to(verdict.normal_hidden, log_w + m.log_hidden - M_LN2 + normal_there.peak, normal_there.at);
        if (m.log_new < kNo / 10) return;
        if (!m.sister) {
            add_to(verdict.alike[m.outside], log_w + m.log_new + tumour.peak + normal.peak, both);
            if (!m.outside) add_to(verdict.alike[2], log_w + m.log_slip + tumour.peak + normal.peak, both);
        }
        if (!m.may_be_new) return;
        const auto at_any = [](const ByShare& x) { return x.peak + std::log(std::accumulate(x.at.begin(), x.at.end(), 0.) / kShares); };
        if (m.log_spliced > kNo / 10) verdict.spliced = log_sum(verdict.spliced, log_w + m.log_spliced + at_any(tumour) + log_sum(q.normal[at(z)], at_any(normal)) - M_LN2);
        ByShare fresh = tumour;
        double in_normal = q.normal[at(z)];
        if (law_.leak > 0) {  // the normal has a little of it, too
            for (size_t i = static_cast<size_t>(n_tumour_); i < ng_; ++i) w_.q[i] *= static_cast<float>(law_.leak);
            const ByShare leaked = on_top(w_.q, true);
            in_normal = leaked.peak;
            for (size_t k = 0; k < kShares; ++k) fresh.at[k] *= leaked.at[k];
        }
        log_w += m.log_new + log_present(m.of, z) + tumour.peak + in_normal;
        if (!m.sister) add_to(verdict.fresh, log_w, fresh.at);
        double sum = 1e-300;
        for (size_t k = 0; k < kShares; ++k) sum += law_.share[k] * fresh.at[k];
        m.as_new = log_sum(m.as_new, log_w + std::log(sum));
    }
    // Molecules of either library show a long gap by mistake, in both about as often, within a factor of three or so. Mistakes of
    // any size are as likely
    void by_mistake(const float* x, double log_w) {
        std::array<double, kMistakes> of[2] = {};
        for (size_t i = 0; i < ng_; ++i)
            for (size_t k = 0; k < kMistakes; ++k) of[s_.group[i].library][k] += static_cast<double>(w_.n[i]) * std::log(static_cast<double>(w_.p[i]) + kMistake[k] * static_cast<double>(x[i] - w_.p[i]));
        for (size_t k = 0; k < kMistakes; ++k) {
            double sum = kNo, all = 0;
            for (size_t j = 0; j < kMistakes; ++j) {
                const double d = static_cast<double>(j) - static_cast<double>(k), near = std::exp(-.5 * d * d);
                sum = log_sum(sum, of[0][j] + std::log(near));
                all += near;
            }
            verdict.mistake[k] = log_sum(verdict.mistake[k], log_w + of[1][k] + sum - std::log(all) - std::log(2. * Sizes::kAny));
        }
    }
    static double log_odds_of(int k) {
        static const auto table = [] {
            std::array<double, kShares> t;
            for (size_t j = 0; j < kShares; ++j) t[j] = std::log(kShare[j] / (1 - kShare[j]));
            return t;
        }();
        return table[static_cast<size_t>(k)];
    }
    static int nearest(double log_odds) {
        int k = 0;
        while (k + 1 < kShares && log_odds > .5 * (log_odds_of(k) + log_odds_of(k + 1))) ++k;
        return k;
    }
    static double step_away(int from, int to) {
        static const auto table = [] {
            std::array<std::array<double, kShares>, kShares> t;
            for (int i = 0; i < kShares; ++i) {
                double all = 0;
                for (int j = 0; j < kShares; ++j) all += t[static_cast<size_t>(i)][static_cast<size_t>(j)] = std::exp(-.125 * (j - i) * (j - i));
                for (double& x : t[static_cast<size_t>(i)]) x /= all;
            }
            return t;
        }();
        return table[static_cast<size_t>(from)][static_cast<size_t>(to)];
    }

    // Changes that molecules show, those that show none, and those that do not belong here, given two inherited alleles and the
    // likely origin of every molecule
    void teach_noise(const Pair& q, int z, double weight, Counts& told) const {
        const float *a = &w_.like[static_cast<size_t>(q.a[0]) * ng_], *b = &w_.like[static_cast<size_t>(q.a[1]) * ng_], *f = toward(0, z), *h = toward(1, z);
        for (int c = 0; c < (q.same() ? 1 : 2); ++c) {
            const Text& t = s_.allele[static_cast<size_t>(q.a[c])];
            const float *shown = c ? b : a, *to = c ? h : f;
            for (size_t i = 0; i < ng_; ++i) {
                const Group& g = s_.group[i];
                if (g.inside) continue;  // what it shows may be no error
                const Difference& d = s_.from(q.a[c], g.text);
                double n = weight * static_cast<double>(g.n);
                if (!q.same()) n *= static_cast<double>(to[i] * shown[i] / std::max(f[i] * a[i] + h[i] * b[i], 1e-30f));
                const double junk = n * static_cast<double>(std::min(1.f, known_.junk_of(s_, q.a[c], g, d) / shown[i]));
                if (s_.window->stands_out) {
                    told.junk[g.library][g.kin][0] += Counts::whole(junk);
                    told.junk[g.library][g.kin][1] += Counts::whole(n);
                    told.junk_errors[0] += Counts::whole(junk * d.events);
                    told.junk_errors[1] += Counts::whole(junk * t.size());
                }
                n -= junk;
                if (d.n < 0 || n < 1e-6) continue;
                const uint8_t* trust = s_.trust(i, q.a[c]);
                for (int j = 0; j < d.n; ++j) {
                    const Change& x = d.change[static_cast<size_t>(j)];
                    if (!x.size) continue;
                    const Beforehand::Slip e = Beforehand::slip_of(t, x, g, trust, j);
                    told.changed(g.library, e.context, e.copies, e.tier)[e.step] += Counts::whole(n);
                }
                for (size_t k = 0; k < t.repeats.size(); ++k)
                    if (std::none_of(d.change.begin(), d.change.begin() + d.n, [&](const Change& x) { return x.repeat == static_cast<int>(k); })) *told.same(g.library, t.repeats[k].context[g.reverse], t.repeats[k].copies, trust[k]) += Counts::whole(n);
                // bases outside of repeats are counted together, whatever their qualities
                const double* usage = law_.usage(g.library, static_cast<int>(kPlain));
                for (int tier = 0; tier < kTiers; ++tier) *told.same(g.library, 2 * kPlain + g.reverse, 1, tier) += Counts::whole(n * t.slots() * usage[tier]);
            }
        }
    }
};

// ---------------------------------------------------------------------------------------------------- all sites
namespace detail {
struct Dice {  // the same throws for the same place
    uint64_t state;
    double operator()() {
        state += 0x9E3779B97F4A7C15ULL;
        uint64_t z = state;
        z = (z ^ z >> 30) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ z >> 27) * 0x94D049BB133111EBULL;
        return static_cast<double>((z ^ z >> 31) >> 11) * 0x1.0p-53;
    }
};
inline double at_least_two(double f, int n) { return n < 2 ? 0 : 1 - std::pow(1 - f, n) - n * f * std::pow(1 - f, n - 1); }
}  // namespace detail

class Model : public Beforehand {
  public:
    int rounds = 0;

    Model(std::vector<Bin> bins, const Labels& labels, Hints hints, int threads) : map_(std::move(bins)), hints_(std::move(hints)), threads_(threads) {
        for (int v = 0; v < 3; ++v) law.wrong_label[v] = std::clamp((static_cast<double>(labels.wrong[v]) + 1) / (static_cast<double>(labels.wrong[v] + labels.right[v]) + 100), 1e-5, .3);
        map_.learn(law.wrong_label);
    }

    void learn(const std::vector<Window>& windows);

    // a site as the learned laws see it
    Site ready(const Window& w, Preparer& p) const {
        Site s = p.alleles(w);
        p.weigh(s, trust_);
        settle(s);
        return s;
    }
    Verdict judge(const Site& s) const { return Case(*this, s, true).verdict; }

  private:
    struct Planted {
        double fresh, other;  // log likelihoods, the first without its rate
        int kind;
    };
    Trust trust_;
    // The shares of new alleles follow those of new single bases, as far as gaps bear that out: else they may be any
    struct { std::array<double, kShares> told{}, any{}; double met_told = 1, met_any = 1, as_told = .5; } origin_;  // met: chance to see one, on average

    CopyMap map_;
    Hints hints_;
    int threads_;
    Stands stands_;

    void settle(Site& s) const {
        map_.place(s, law.no_labels);
        s.lost = std::any_of(hints_.lost.begin(), hints_.lost.end(), [&](const Span& x) { return x.chrom == s.window->chrom && x.from <= s.window->from && s.window->from < x.to; });
    }
    template <class F>
    void each(size_t n, F&& body) const {  // body(number, thread's own, number of the thread)
        NOISE_OMP(omp parallel num_threads(threads_)) {
#ifdef _OPENMP
            const int thread = omp_get_thread_num();
#else
            const int thread = 0;
#endif
            Preparer p;
            NOISE_OMP(omp for schedule(dynamic, 16))
            for (int64_t i = 0; i < static_cast<int64_t>(n); ++i) body(static_cast<size_t>(i), p, static_cast<size_t>(thread));
        }
    }
    static Counts& together(std::vector<Counts>& counts) {
        for (size_t t = 1; t < counts.size(); ++t) counts[0] += counts[t];
        return counts[0];
    }
    void first_laws(std::vector<Site>& site, std::vector<Counts>& counts);
    void shares(const std::vector<Site>& site);
    void mix_shares() {
        for (size_t k = 0; k < kShares; ++k) law.share[k] = origin_.as_told * origin_.told[k] + (1 - origin_.as_told) * origin_.any[k];
    }
    void whose_shares(const std::vector<Site>& site, const std::vector<Verdict>& verdict);
    void misplaced(const Counts& t);
    void differences(const std::vector<Site>& site, const std::vector<Verdict>& verdict, const std::vector<Planted>& planted, bool full);
    std::vector<Planted> plant(const std::vector<Site>& site, const std::vector<Verdict>& verdict, int n) const;
    void rates(const std::vector<Site>& site, const std::vector<Verdict>& verdict, const std::vector<Planted>& planted, int steps);
    void what_is_alike(const std::vector<Site>& site, const std::vector<Verdict>& verdict);
    void what_is_mistaken(const std::vector<Site>& site, const std::vector<Verdict>& verdict);
    static void put_commonest_first(Window& w) {  // the strings behind the reference in the order that Preparer expects
        std::vector<int> count(w.text.size(), 0), order(w.text.size()), number(w.text.size());
        for (const Molecule& m : w.molecule) count[m.text] += m.n;
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin() + 1, order.end(), [&](int a, int b) { return count[static_cast<size_t>(a)] > count[static_cast<size_t>(b)]; });
        std::vector<std::string> text;
        for (size_t i = 0; i < order.size(); ++i) {
            text.push_back(std::move(w.text[static_cast<size_t>(order[i])]));
            number[static_cast<size_t>(order[i])] = static_cast<int>(i);
        }
        w.text = std::move(text);
        for (Molecule& m : w.molecule) m.text = static_cast<uint32_t>(number[m.text]);
    }
    // Doubtful sites vouch for each other: the more there are the more common new gaps seem, and the surer each is called. So
    // a site counts by how convincing it is
    static double convincing(double p) { return std::pow(p, 8); }
};

inline void Model::learn(const std::vector<Window>& windows) {
    std::vector<const Window*> of;
    for (const Window& w : windows)
        if (w.weight > 0) of.push_back(&w);
    if (of.empty()) {
        std::vector<Site> empty_sites;
        shares(empty_sites);
        law.tabulate();
        return;
    }
    std::vector<Site> site(of.size());
    std::vector<Verdict> verdict(of.size());
    each(of.size(), [&](size_t i, Preparer& p, size_t) { site[i] = p.alleles(*of[i]); });
    std::array<std::array<std::array<double, kCopies>, kKinds>, Sampler::kStates> weight{};
    for (const Window* w : of) weight[static_cast<size_t>(w->sort / kCopies / kKinds)][static_cast<size_t>(w->sort / kCopies % kKinds)][static_cast<size_t>(w->sort % kCopies)] = w->weight;
    for (size_t c = 0; c < kKinds; ++c)
        for (size_t n = 0; n < kCopies; ++n) {
            const double some = weight[1][c][n], out = weight[2][c][n];
            stands_.gap[c][n] = some > 0 ? some : out > 0 ? out : 1;
            stands_.allele[c][n] = out > 0 ? out : some > 0 ? some : 1;
        }
    shares(site);
    std::vector<Counts> counts(static_cast<size_t>(threads_));
    first_laws(site, counts);
    Learner::odds(law, together(counts), stands_, threads_);
    for (Site& s : site) settle(s);

    constexpr int kRounds = 7, kFirst = 2;  // in the first ones there are but two alleles
    for (int round = 0; round <= kRounds; ++round) {
        const bool more = round >= kFirst, last = round == kRounds;
        law.tabulate();
        for (Counts& c : counts) c = Counts();
        each(site.size(), [&](size_t i, Preparer&, size_t thread) {
            const Case c(*this, site[i], more);
            if (!last) c.teach(counts[thread]);
            verdict[i] = c.verdict;
        });
        std::vector<Planted> planted;
        if (more) {
            planted = plant(site, verdict, last ? 2000 : 600);
            if (round == kFirst) law.rate = std::max(law.rate, law.prior_rate);
            whose_shares(site, verdict);
            rates(site, verdict, planted, last ? 400 : 100);
            what_is_alike(site, verdict);
            what_is_mistaken(site, verdict);
        }
        rounds = round + 1;
        if (last) break;
        const Counts& t = together(counts);
        Learner::odds(law, t, stands_, threads_);
        misplaced(t);
        law.no_labels = (Counts::part(t.unlabelled) + .5) / (Counts::part(t.split) + 300);
        differences(site, verdict, planted, more);
        each(site.size(), [&](size_t i, Preparer&, size_t) { settle(site[i]); });
    }
}

// How far each molecule can be trusted, and first laws: what molecules show against the middle of their library and copy
inline void Model::first_laws(std::vector<Site>& site, std::vector<Counts>& counts) {
    Table<int64_t> all{{2, kKinds, kCopies, Trust::kCells}, 0}, changed{{2, kKinds, kCopies, Trust::kCells}, 0}, usage{{2, kKinds, kTiers}, 0};
    const auto add = [](int64_t& x, int64_t w) { std::atomic_ref<int64_t>(x).fetch_add(w, std::memory_order_relaxed); };
    const auto look = [&](const Site& s, const Molecule& m, int a, const Difference& d, auto&& at_repeat, auto&& outside, auto&& change) {
        const Text& t = s.allele[static_cast<size_t>(a)];
        const uint8_t* q = &s.window->quality[m.quality];
        std::vector<char> repeat(static_cast<size_t>(t.size()), 0);
        for (const Repeat& r : t.repeats) std::fill(repeat.begin() + r.from, repeat.begin() + r.to, 1);
        Preparer::lowest_qualities(t, d, q, [&](size_t slot, int kind, int lowest) {
            if (slot < t.repeats.size())
                at_repeat(static_cast<int>(slot), kind, lowest);
            else
                change(static_cast<int>(slot - t.repeats.size()), lowest);
        });
        if (!t.plain) outside(static_cast<int>(std::min(q[0], q[1])));  // a gap can still arise beside the repeats
        int shift = 0, j = 0, length = t.size();
        for (int k = 0; k < d.n; ++k) length += d.change[static_cast<size_t>(k)].size;
        for (int i = 0; i < t.size(); ++i) {
            for (; j < d.n && d.change[static_cast<size_t>(j)].at <= i && (d.change[static_cast<size_t>(j)].size >= 0 || d.change[static_cast<size_t>(j)].at - d.change[static_cast<size_t>(j)].size <= i); ++j) shift += d.change[static_cast<size_t>(j)].size;
            if (repeat[static_cast<size_t>(i)] || (j < d.n && d.change[static_cast<size_t>(j)].size < 0 && d.change[static_cast<size_t>(j)].at <= i)) continue;
            const int b = std::clamp(i + shift, 0, std::max(0, length - 1));
            outside(static_cast<int>(std::min({q[b], q[b + 1], q[b + 2]})));
        }
    };
    const auto cell = [](int quality, const Molecule& m) { return static_cast<size_t>(quality * kLooks + m.look); };
    each(site.size(), [&](size_t i, Preparer& p, size_t) {
        const Site& s = site[i];
        const auto weight = static_cast<int64_t>(s.weight);
        p.against_the_middle(s, [&](const Molecule& m, int a, const Difference& d) {
            look(s, m, a, d,
                 [&](int k, int kind, int q) {
                     const int copies = s.allele[static_cast<size_t>(a)].repeats[static_cast<size_t>(k)].copies;
                     add(all(m.library, kind, copies)[cell(q, m)], weight * m.n);
                     if (std::any_of(d.change.begin(), d.change.begin() + d.n, [&](const Change& x) { return x.repeat == k; })) add(changed(m.library, kind, copies)[cell(q, m)], weight * m.n);
                 },
                 [&](int q) { add(all(m.library, static_cast<int>(kPlain), 1)[cell(q, m)], weight * m.n); },
                 [&](int j, int q) {
                     if (!d.change[static_cast<size_t>(j)].size) return;
                     add(all(m.library, static_cast<int>(kPlain), 1)[cell(q, m)], weight * m.n);
                     add(changed(m.library, static_cast<int>(kPlain), 1)[cell(q, m)], weight * m.n);
                 });
        });
    });
    trust_.learn(all.v.data(), changed.v.data(), stands_, threads_);
    each(site.size(), [&](size_t i, Preparer& p, size_t thread) {
        Site& s = site[i];
        Counts& t = counts[thread];
        const int64_t weight = Counts::whole(s.weight);
        p.against_the_middle(s, [&](const Molecule& m, int a, const Difference& d) {
            const Text& x = s.allele[static_cast<size_t>(a)];
            look(s, m, a, d,
                 [&](int k, int kind, int q) {
                     const Repeat& r = x.repeats[static_cast<size_t>(k)];
                     const int tier = trust_.tier(m.library, kind, q, m.look);
                     add(usage(m.library, kind)[tier], weight * m.n);
                     bool is_changed = false;
                     for (int j = 0; j < d.n; ++j)
                         if (const Change& y = d.change[static_cast<size_t>(j)]; y.repeat == k) {
                             is_changed = true;
                             t.changed(m.library, r.context[m.reverse], r.copies, tier)[step_of(y.size, r.unit)] += weight * m.n;
                         }
                     if (is_changed) return;
                     *t.same(m.library, r.context[m.reverse], r.copies, tier) += weight * m.n;
                 },
                 [&](int q) {
                     const int tier = trust_.tier(m.library, kPlain, q, m.look);
                     add(usage(m.library, static_cast<int>(kPlain))[tier], weight * m.n);
                     *t.same(m.library, 2 * kPlain + m.reverse, 1, tier) += weight * m.n;
                 },
                 [&](int j, int q) {
                     if (const int size = d.change[static_cast<size_t>(j)].size) t.changed(m.library, 2 * kPlain + m.reverse, 1, trust_.tier(m.library, kPlain, q, m.look))[step_of(size, 1)] += weight * m.n;
                 });
        });
        p.weigh(s, trust_);
    });
    for (int l = 0; l < 2; ++l)
        for (int c = 0; c < kKinds; ++c) {
            double sum = 1e-9;
            for (int q = 0; q < kTiers; ++q) sum += static_cast<double>(usage(l, c)[q]);
            for (int q = 0; q < kTiers; ++q) law.usage(l, c)[q] = static_cast<double>(usage(l, c)[q]) / sum;
        }
}

// Molecules that do not belong where they are mapped, by their looks, and how often their bases differ
inline void Model::misplaced(const Counts& t) {
    for (int l = 0; l < 2; ++l) {
        double a = 1, b = 1000;
        for (const auto& k : t.junk[l]) {
            a += Counts::part(k[0]);
            b += Counts::part(k[1]);
        }
        double all = 0;
        for (int k = 0; k < kKin; ++k) {
            const double x = (Counts::part(t.junk[l][k][0]) + 20 * a / b) / (Counts::part(t.junk[l][k][1]) + 20);
            law.junk[l][k] = std::clamp(x, 1e-7, .5);
            law.looks[l][k] = (Counts::part(t.junk[l][k][1]) + 1) / (b + kKin);
            all += law.strange[l][k] = x * law.looks[l][k];
        }
        for (double& x : law.strange[l]) x /= all;
    }
    law.junk_errors = std::clamp((Counts::part(t.junk_errors[0]) + 1) / (Counts::part(t.junk_errors[1]) + 10), .01, .4);
}

// The law of shares: what the calls of single bases found at every allele fraction, by the copies the tumour has kept
// where such a fraction can arise, over the chance to see it
inline void Model::shares(const std::vector<Site>& site) {
    double found[kShares] = {}, all = 0, seen[kShares] = {}, places = 1e-9;
    const auto& usual = map_.usual();
    const size_t n = std::min(hints_.fraction.size(), hints_.found.size());
    std::vector<std::array<double, kShares>> chance(n);  // of an allele fraction, for every share of the copies of a chromosome
    for (size_t i = 0; i < n; ++i)
        for (int k = 0; k < kShares; ++k) {
            const double kept = hints_.fraction[i] / kShare[k], z = kept * static_cast<double>(usual.size() - 1);
            const auto below = static_cast<size_t>(z);
            chance[i][static_cast<size_t>(k)] = 1e-9;
            if (below + 1 < usual.size()) chance[i][static_cast<size_t>(k)] += kept * present(kept) * std::lerp(usual[below], usual[below + 1], z - static_cast<double>(below));
        }
    double by[kShares];
    std::fill(by, by + kShares, 1.);
    for (int it = 0; it < 500; ++it) {
        std::fill(found, found + kShares, 0.);
        for (size_t i = 0; i < n; ++i) {
            double sum = 0;
            for (size_t k = 0; k < kShares; ++k) sum += by[k] * chance[i][k];
            for (size_t k = 0; k < kShares; ++k) found[k] += hints_.found[i] * by[k] * chance[i][k] / sum;
        }
        for (int k = 0; k < kShares; ++k) by[k] = found[k] + 1e-6;
    }
    for (size_t i = 0; i < n; ++i) all += hints_.found[i];
    if (site.empty()) {
        law.prior_rate = std::clamp(hints_.rate, 1e-9, 10.);
        law.rate = law.prior_rate;
        law.leak = hints_.leak;
        return;
    }
    for (const Site& s : site)
        for (int c = 1; c < 3; ++c) {
            const int depth = s.depth[0][c] + s.depth[0][0] / 2;
            for (int k = 0; k < kShares; ++k) seen[k] += s.weight * detail::at_least_two(kShare[k], depth);
            places += s.weight;
        }
    // where little could be found it is what the other shares say, by the weight of one event spread over all of them
    double width[kShares], widths = 0;
    for (int k = 0; k < kShares; ++k) {
        seen[k] /= places;
        widths += width[k] = .5 * ((k + 1 < kShares ? kShare[k + 1] : 1) - (k ? kShare[k - 1] : 0));
    }
    double seen_share = 0;
    for (int it = 0; it < 30; ++it) {
        seen_share = 0;
        for (int k = 0; k < kShares; ++k) seen_share += law.share[k] * seen[k];
        double sum = 0;
        for (int k = 0; k < kShares; ++k) sum += law.share[k] = (found[k] + width[k] / widths) / (seen[k] + seen_share / (all + 1e-2));
        for (double& x : law.share) x /= sum;
    }
    origin_.met_told = origin_.met_any = 1e-9;
    for (size_t k = 0; k < kShares; ++k) {
        origin_.told[k] = law.share[k];
        origin_.any[k] = width[k] / widths;
        origin_.met_told += origin_.told[k] * seen[k];
        origin_.met_any += origin_.any[k] * seen[k];
    }
    mix_shares();
    law.prior_rate = std::clamp(hints_.rate / std::max(seen_share, 1e-3), 1e-9, 10.);
    law.rate = law.prior_rate;
    law.leak = hints_.leak;
}

// Single bases may tell little of the shares of gaps: thousands of them at one share do not make a gap at another one rarer
// than it is. How many gaps go by them and how many by none, over the chance to see either, with half of one of each known
// beforehand
inline void Model::whose_shares(const std::vector<Site>& site, const std::vector<Verdict>& verdict) {
    struct One {
        double weight, told, any, old;
    };
    std::vector<One> one;
    for (size_t i = 0; i < site.size(); ++i) {
        const Verdict& v = verdict[i];
        if (v.changed < 0 || site[i].lost) continue;
        const double told = log_under(v.fresh, origin_.told.data()) + std::log(law.rate), any = log_under(v.fresh, origin_.any.data()) + std::log(law.rate), old = as_old(v), most = std::max({told, any, old});
        one.push_back({site[i].weight, std::exp(told - most), std::exp(any - most), std::exp(old - most)});
    }
    for (int it = 0; it < 200; ++it) {
        double by_told = .5, by_any = .5;
        for (const One& x : one) {
            const double a = origin_.as_told * x.told, b = (1 - origin_.as_told) * x.any, y = a + b > 0 ? x.weight * convincing((a + b) / (a + b + x.old)) / (a + b) : 0;
            by_told += y * a / origin_.met_told;
            by_any += y * b / origin_.met_any;
        }
        const double next = by_told / (by_told + by_any), moved = std::fabs(next - origin_.as_told);
        origin_.as_told = next;
        if (moved < 1e-6) break;
    }
    mix_shares();
}

// How often inherited copies differ and by how much, and which kinds of repeats a tumour changes more often than people do
inline void Model::differences(const std::vector<Site>& site, const std::vector<Verdict>& verdict, const std::vector<Planted>& planted, bool full) {
    double seen[kKinds][kCopies] = {}, chances[kKinds][kCopies] = {}, alike = 1, unlike = 1, fresh[kKinds] = {}, expected[kKinds] = {};
    for (size_t i = 0; i < site.size(); ++i) {
        const Site& s = site[i];
        const Verdict& v = verdict[i];
        const Text& ref = s.allele[0];
        if (v.pair[0] || v.pair[1]) (v.pair[0] == v.pair[1] ? alike : unlike) += s.weight;
        for (int a : v.pair) {
            chances[kPlain][1] += s.weight * ref.slots();
            for (const Repeat& r : ref.repeats) chances[r.kind][r.copies] += s.weight;
            const Difference& d = s.between(0, a);
            for (int j = 0; j < d.n; ++j) {
                const Change& x = d.change[static_cast<size_t>(j)];
                if (!x.size) continue;
                const Repeat outside, &r = x.repeat < 0 ? outside : ref.repeats[static_cast<size_t>(x.repeat)];
                seen[r.kind][r.copies] += s.weight;
                law.inherited.see(x.size, r.unit, r.kind, s.weight);
            }
        }
        if (!full || s.lost) continue;
        expected[kPlain] += 2 * s.weight * ref.slots() * law.turnover[kPlain][1];
        for (const Repeat& r : ref.repeats) expected[r.kind] += 2 * s.weight * law.turnover[r.kind][r.copies];
        if (v.changed < 0) continue;
        const double y = s.weight * convincing(posterior(v));
        if (y < 1e-9) continue;
        const int own = v.own[v.changed];
        const Difference& d = s.between(own, v.to);
        for (int j = 0; j < d.n; ++j) {
            const Change& x = d.change[static_cast<size_t>(j)];
            if (!x.size) continue;
            const Repeat outside, &r = x.repeat < 0 ? outside : s.allele[static_cast<size_t>(own)].repeats[static_cast<size_t>(x.repeat)];
            fresh[r.kind] += y;
            law.fresh.see(x.size, r.unit, r.kind, y);
        }
    }
    law.both_alike = alike / (alike + unlike);
    for (int c = 0; c < kPlain; ++c) {
        Learner::Curve start;
        for (int n = 0; n < kCopies; ++n) {
            start[static_cast<size_t>(n)] = std::log(std::min(.6, 3e-4 * std::exp(.4 * (n - 2))));
            seen[c][n] /= stands_.allele[c][n];
            chances[c][n] /= stands_.allele[c][n];
        }
        const Learner::Curve u = Learner::curve(seen[c], chances[c], start, Learner::kLikeOthers);
        for (int n = 0; n < kCopies; ++n) law.born[c][n] = std::clamp(std::exp(u[static_cast<size_t>(n)]), 1e-7, .75);
    }
    law.born[kPlain][1] = std::clamp((seen[kPlain][1] + .02 * stands_.allele[kPlain][1]) / (chances[kPlain][1] + 200 * stands_.allele[kPlain][1]), 1e-7, .75);
    law.inherited.learn(nullptr);
    if (full) {
        double shown[kKinds] = {}, tried[kKinds] = {}, a = 1, b = 1;
        for (const Planted& p : planted) {
            const double y = convincing(1 / (1 + std::exp(std::min(700., p.other - p.fresh - std::log(law.rate)))));
            shown[p.kind] += y;
            ++tried[p.kind];
            a += y;
            ++b;
        }
        for (int c = 0; c < kKinds; ++c) {  // the logarithm of the factor is known to be near zero as if one gap had been seen
            const double e = law.rate * expected[c] * (shown[c] + 5 * a / b) / (tried[c] + 5);
            double u = std::log(law.favour[c]);
            for (int it = 0; it < 50; ++it) u += std::clamp((fresh[c] - e * std::exp(u) - u) / (e * std::exp(u) + 1), -1., 1.);
            law.favour[c] = std::exp(u);
        }
        double all = 0, favoured = 0;  // the rate is that of all kinds together
        for (int c = 0; c < kKinds; ++c) {
            all += expected[c];
            favoured += expected[c] * law.favour[c];
        }
        if (favoured > 0) {  // unless nothing can be new anywhere
            for (double& x : law.favour) x *= all / favoured;
            law.rate *= favoured / all;
        }
        law.fresh.learn(&law.inherited);
    }
    law.settle_turnover();
}

// How common new gaps are. A site counts by how convincing it is, and the sum is held against what new gaps would give if
// they were as common as inherited ones: that is measured by planting some among the molecules and the noise that are there.
// With it: how often a second place of the genome is mapped to one, by its share in the normal. The normal alone is asked:
// else what is new in the tumour at a low share would pass for such copies
inline void Model::rates(const std::vector<Site>& site, const std::vector<Verdict>& verdict, const std::vector<Planted>& planted, int steps) {
    struct Copy {
        double weight, inherited, by[kShares];  // relative to the likeliest
    };
    std::vector<Copy> copy;
    double chances = 0, looked = 1000, outside = 0;
    for (size_t i = 0; i < site.size(); ++i) {
        const Site& s = site[i];
        const Verdict& v = verdict[i];
        chances += 2 * s.weight * chance_of_new(s);
        outside += 2 * s.weight * chance_outside(s);
        looked += s.weight * v.hidden_chance;
        if (!v.more) {  // no molecule shows anything more
            Copy x{s.weight, 1, {}};
            for (int c = 1; c < 3; ++c)
                for (int k = 0; k < kShares; ++k) x.by[k] += .5 * v.hidden_chance * std::pow(1 - kShare[k], s.depth[1][c] + .5 * s.depth[1][0]);
            copy.push_back(x);
            continue;
        }
        const double most = std::max(v.normal_inherited, v.normal_hidden.peak);
        Copy x{s.weight, std::exp(v.normal_inherited - most), {}};
        for (size_t k = 0; k < kShares; ++k) x.by[k] = v.normal_hidden.at[k] * std::exp(v.normal_hidden.peak - most);
        copy.push_back(x);
    }
    for (int it = 0; it < 200; ++it) {
        double sum[kShares] = {};
        for (const Copy& x : copy) {
            double all = x.inherited;
            for (int k = 0; k < kShares; ++k) all += law.hidden[k] * x.by[k];
            for (int k = 0; k < kShares; ++k) sum[k] += x.weight * law.hidden[k] * x.by[k] / all;
        }
        for (int k = 0; k < kShares; ++k) law.hidden[k] = std::clamp((sum[k] + 1. / kShares) / looked, 1e-9, .1);
    }
    double long_ones = 0;
    for (int n = kLeastIntron; n < 3000; ++n) long_ones += std::exp(law.fresh.log_any_size(-n));
    law.spliced = outside > 0 ? hints_.spliced / (outside * long_ones) : 0;
    struct One {
        double weight, other, fresh, sister;
    };
    std::vector<One> one;
    for (size_t i = 0; i < site.size(); ++i) {
        const Verdict& v = verdict[i];
        if (v.changed < 0 || site[i].lost) continue;
        const double fresh = log_under(v.fresh, law.share), other = log_sum(v.inherited, as_noise(v)), most = std::max(fresh, other);
        one.push_back({site[i].weight, std::exp(other - most), std::exp(fresh - most), std::exp(v.sister - most)});
    }
    for (int it = 0; it < steps; ++it) {
        double sum = 0, shown = 1;
        for (const One& x : one) sum += x.weight * convincing(law.rate * x.fresh / (x.other + law.rate * (x.sister + x.fresh)));
        for (const Planted& p : planted) shown += convincing(1 / (1 + std::exp(std::min(700., p.other - p.fresh - std::log(law.rate)))));
        const double k0 = law.prior_rate, next = k0 * (sum + 3) / (k0 * chances * shown / (static_cast<double>(planted.size()) + 1) + 3), before = law.rate;  // three gaps are known beforehand
        law.rate = std::clamp(std::sqrt(law.rate * next), 1e-12, 10.);
        if (std::fabs(std::log(law.rate / before)) < 1e-4) break;
    }
}

inline std::vector<Model::Planted> Model::plant(const std::vector<Site>& site, const std::vector<Verdict>& verdict, int n) const {
    std::vector<double> up_to(site.size() + 1, 0);
    for (size_t i = 0; i < site.size(); ++i) up_to[i + 1] = up_to[i] + site[i].weight * chance_of_new(site[i]);
    if (!(up_to.back() > 0)) return {};
    std::vector<Planted> out(static_cast<size_t>(n), {kNo, 0, kPlain});
    NOISE_OMP(omp parallel num_threads(threads_)) {
        Preparer preparer;
        NOISE_OMP(omp for schedule(dynamic, 4))
        for (int k = 0; k < n; ++k) {
            const auto at = std::upper_bound(up_to.begin(), up_to.end(), (k + .5) / n * up_to.back()) - up_to.begin() - 1;
            const auto i = static_cast<size_t>(std::min<int64_t>(static_cast<int64_t>(site.size()) - 1, at));
            const Site& s = site[i];
            const Window& w = *s.window;
            const Text& ref = s.allele[0];
            detail::Dice dice{(static_cast<uint64_t>(w.from) * 2 + 1) * 0xD6E8FEB86659FD93ULL + static_cast<uint64_t>(k)};
            // where, by how much and with what share
            double y = dice() * chance_of_new(s);
            Repeat r;
            r.from = -1;
            for (const Repeat& x : ref.repeats)
                if ((y -= law.fresh_rate(x.kind, x.copies)) < 0) {
                    r = x;
                    break;
                }
            if (r.from < 0) {
                std::vector<char> repeat(static_cast<size_t>(ref.size()) + 1, 0);
                for (const Repeat& x : ref.repeats) std::fill(repeat.begin() + x.from, repeat.begin() + x.to, 1);
                std::vector<int> outside;
                for (int j = 0; j <= ref.size(); ++j)
                    if (!repeat[static_cast<size_t>(j)]) outside.push_back(j);
                r.from = outside[static_cast<size_t>(dice() * static_cast<double>(outside.size()))];
            }
            constexpr int kMostPlanted = 60;
            double size_p[2 * kMostPlanted + 1], all = 0;
            for (int d = -kMostPlanted; d <= kMostPlanted; ++d) all += size_p[d + kMostPlanted] = d && r.from - d <= ref.size() ? std::exp(law.fresh.log_p(d, r.unit, r.kind)) : 0;
            y = dice() * all;
            int size = -kMostPlanted;
            while (size < kMostPlanted && (y -= size_p[size + kMostPlanted]) >= 0) ++size;
            if (!size) size = 1;
            y = dice();
            int f = 0;
            while (f < kShares - 1 && (y -= law.share[f]) >= 0) ++f;
            const int copy = dice() < .5 ? 1 : 2, own = verdict[i].pair[copy - 1], other = verdict[i].pair[2 - copy];
            const double kept = copy == 1 ? s.labelled.at[0] : 1 - s.labelled.at[0];
            std::string in;
            for (int j = 0; j < size; ++j) in += r.kind == kPlain ? "ACGT"[static_cast<int>(4 * dice())] : ref.s[static_cast<size_t>(r.from + j % r.unit)];
            // every molecule of that copy shows it with the chance of the share, on top of what it showed before
            Window planted = w;
            planted.text.assign(1, w.text[0]);
            planted.molecule.clear();
            planted.quality.clear();
            for (const Molecule& m : w.molecule) {
                std::string shown = w.text[m.text];
                std::vector<uint8_t> quality(w.quality.begin() + m.quality, w.quality.begin() + m.quality + static_cast<ptrdiff_t>(shown.size()) + 2);
                for (int one = 0; one < m.n; ++one) {
                    std::string t = shown;
                    std::vector<uint8_t> q = quality;
                    if (!m.library) {
                        double chance = m.copy == copy ? 1 : m.copy ? 0 : kept;
                        if (!m.copy && own != other) {
                            const auto gap = [&](int a) {
                                const Difference& d = s.from(a, s.left_of[m.text]);
                                return d.n < 0 ? 250 : static_cast<int>(d.events);
                            };
                            chance = gap(own) < gap(other) ? 1 : gap(own) > gap(other) ? 0 : kept;
                        }
                        if (dice() < chance * kShare[f]) {
                            int here = r.from;
                            const Difference& d = s.from(0, s.left_of[m.text]);
                            for (int j = 0; j < d.n; ++j)
                                if (d.change[static_cast<size_t>(j)].at < r.from) here += d.change[static_cast<size_t>(j)].size;
                            const auto v = static_cast<size_t>(std::clamp(here, 0, static_cast<int>(t.size())));
                            if (size > 0) {
                                t.insert(v, in);
                                q.insert(q.begin() + static_cast<ptrdiff_t>(v) + 1, static_cast<size_t>(size), std::min(q[v], q[v + 1]));
                            } else {
                                const size_t gone = std::min(static_cast<size_t>(-size), t.size() - v);
                                t.erase(v, gone);
                                q.erase(q.begin() + static_cast<ptrdiff_t>(v) + 1, q.begin() + static_cast<ptrdiff_t>(v + gone) + 1);
                            }
                        }
                    }
                    Molecule x = m;
                    x.n = 1;
                    const auto known = std::find(planted.text.begin(), planted.text.end(), t);
                    x.text = static_cast<uint32_t>(known - planted.text.begin());
                    if (known == planted.text.end()) planted.text.push_back(std::move(t));
                    x.quality = static_cast<uint32_t>(planted.quality.size());
                    planted.quality.insert(planted.quality.end(), q.begin(), q.end());
                    planted.molecule.push_back(x);
                }
            }
            put_commonest_first(planted);
            Site there = preparer.alleles(planted);
            preparer.weigh(there, trust_);
            there.labelled = s.labelled;
            there.unlabelled = s.unlabelled;
            there.normal_share = s.normal_share;
            there.lost = s.lost;
            const Verdict v = judge(there);
            out[static_cast<size_t>(k)] = {v.changed < 0 ? kNo : as_new(v) - std::log(law.rate), as_old(v), r.kind};
        }
    }
    return out;
}

// How many places have a long gap that molecules show by mistake: those that were found, over the positions at which two
// molecules would have shown one. It is held to what is found where any number of reads belongs to no one place as if by a
// hundred thousand positions, and this as if one had been found among a hundred million
inline void Model::what_is_mistaken(const std::vector<Site>& site, const std::vector<Verdict>& verdict) {
    using Rates = std::array<double, kMistakes>;
    std::array<Rates, kElsewhere> looked{};
    struct One {
        double weight, other;
        size_t level;
        Rates by;
    };
    std::vector<One> one;
    for (size_t i = 0; i < site.size(); ++i) {
        const Site& s = site[i];
        const Verdict& v = verdict[i];
        const auto level = static_cast<size_t>(v.elsewhere);
        if (!s.window->long_gap) {
            double depth = 0;
            for (const auto& l : s.depth) depth += l[0] + l[1] + l[2];
            for (size_t k = 0; k < kMistakes; ++k) looked[level][k] += s.weight * s.allele[0].slots() * (1 - (1 + kMistake[k] * depth) * std::exp(-kMistake[k] * depth));
            continue;
        }
        const double other = log_sum(log_sum(v.inherited, log_sum(log_sum(as_hidden(v), as_spliced(v)), as_alike(v))), log_sum(as_new(v), as_sister(v))), most = std::max(other, *std::max_element(v.mistake.begin(), v.mistake.end()));
        One x{s.weight, std::exp(other - most), level, {}};
        for (size_t k = 0; k < kMistakes; ++k) x.by[k] = std::exp(v.mistake[k] - most);
        one.push_back(x);
    }
    constexpr double kFew = 1e8, kAlike = 1e5;
    for (int it = 0; it < 200; ++it) {
        std::array<Rates, kElsewhere> found{};
        for (const One& x : one) {
            double all = x.other;
            for (size_t k = 0; k < kMistakes; ++k) all += law.mistake[x.level][k] * x.by[k];
            for (size_t k = 0; k < kMistakes; ++k) found[x.level][k] += x.weight * law.mistake[x.level][k] * x.by[k] / all;
        }
        for (size_t k = 0; k < kMistakes; ++k) {
            double n = 1. / kMistakes, of = kFew;
            for (size_t l = 0; l < kElsewhere; ++l) {
                n += found[l][k];
                of += looked[l][k];
            }
            for (size_t l = 0; l < kElsewhere; ++l) law.mistake[l][k] = (found[l][k] + kAlike * n / of) / (looked[l][k] + kAlike);
        }
    }
}

// Where nothing is new, molecules of one copy could as well have come from the other library: how often is the pattern of a
// new allele found at one share in both, whatever causes it? Learned share by share, for repeats and for what lies outside
// of them, from what is as common in both
inline void Model::what_is_alike(const std::vector<Site>& site, const std::vector<Verdict>& verdict) {
    constexpr size_t kCauses = 3;
    double chances[kCauses] = {};
    struct One {
        double weight, other, by[kCauses][kShares];
    };
    std::vector<One> one;
    for (size_t i = 0; i < site.size(); ++i) {
        const Site& s = site[i];
        const Verdict& v = verdict[i];
        const double outside = chance_outside(s), chance[kCauses] = {chance_of_new(s) - outside, outside, s.lost ? 0 : chance_of_slip(s)};
        for (size_t c = 0; c < kCauses; ++c) chances[c] += 2 * s.weight * chance[c];
        One x{s.weight, 1, {}};
        if (!v.more) {  // no molecule shows anything more
            for (int copy = 1; copy < 3; ++copy)
                for (int k = 0; k < kShares; ++k) {
                    const double silent = std::pow(1 - kShare[k], s.depth[0][copy] + s.depth[1][copy] + .5 * (s.depth[0][0] + s.depth[1][0]));
                    for (size_t c = 0; c < kCauses; ++c) x.by[c][k] += chance[c] * silent;
                }
        } else {
            const double other = log_sum(log_sum(v.inherited, log_sum(log_sum(as_hidden(v), as_spliced(v)), as_mistake(v))), log_sum(as_new(v), as_sister(v))), most = std::max({other, v.alike[0].peak, v.alike[1].peak, v.alike[2].peak});
            x.other = std::exp(other - most);
            for (size_t c = 0; c < kCauses; ++c)
                for (size_t k = 0; k < kShares; ++k) x.by[c][k] = v.alike[c].at[k] * std::exp(v.alike[c].peak - most);
        }
        one.push_back(x);
    }
    const double start[kCauses] = {.1 * law.rate / kShares, .1 * law.rate / kShares, .01 / kShares};
    for (int it = 0; it < 1000; ++it) {
        double sum[kCauses][kShares] = {}, total = 0, moved = 0;
        for (const One& x : one) {
            double p = x.other;
            for (size_t c = 0; c < kCauses; ++c)
                for (int k = 0; k < kShares; ++k) p += law.alike[c][k] * x.by[c][k];
            for (size_t c = 0; c < kCauses; ++c)
                for (int k = 0; k < kShares; ++k) sum[c][k] += x.weight * law.alike[c][k] * x.by[c][k] / p;
        }
        for (size_t c = 0; c < kCauses; ++c)
            for (int k = 0; k < kShares; ++k) {
                double z = 1e-3, e = 1e-3 / start[c];
                for (int d = -1; d <= 1; ++d)
                    if (k + d >= 0 && k + d < kShares) {
                        z += (d ? .5 : 1) * sum[c][k + d];
                        e += (d ? .5 : 1) * chances[c];
                    }
                moved += std::fabs(z / e - law.alike[c][k]) * chances[c];
                total += sum[c][k];
                law.alike[c][k] = z / e;
            }
        if (moved < 1e-3 * (1 + total)) break;
    }
}

}  // namespace solvus::gap
