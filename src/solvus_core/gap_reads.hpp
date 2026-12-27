#pragma once
// What the molecules of a tumour and of its normal show wherever some of them have a gap.
//
// A place is told as a window: the gap with every other way in which an aligner could have written it, the whole of each
// repeat it touches, and the gaps and changed bases next to it. Every molecule that spans a window shows one string
// there, with the quality of each of its bases. A molecule also carries the label of the inherited copy of the chromosome
// it comes from, by its bases at the inherited sites around the window.
//
// A window stands out where more molecules share a gap than err in such a place. All of those are judged. How molecules
// err is learned from a sample: of every sort of place about as many windows, each standing for those that were left out.
#include <atomic>
#include <bit>
#include <limits>
#include <map>
#include <mutex>
#include <numeric>

#include "solvus_core/gap_text.hpp"
#include "solvus_core/noise_reads.hpp"

namespace solvus::gap {

using noise::Alignments;
using noise::Handle;
using noise::Interval;
using noise::Reference;

constexpr int64_t kTile = 200000, kMargin = 1000;  // positions looked at in one go, and more around them
constexpr int kAnchor = 5;                         // aligned bases that a molecule needs on either side of a window
constexpr int kFar = 10;                           // the same beside a long deletion, and of what was cut off beside a gap
constexpr int kLongestPlace = 600;                 // bases of a repeat that is told as one place
constexpr int kBeside = 10;                        // gaps and changed bases so near to a window belong to it
constexpr int kLeastMapping = 5;                   // mapping quality of the reads that are looked at
constexpr int kLooks = 8 * 4 * 5;  // differences from the reference nearby, bases to the end of the alignment, sureness of the mapping
constexpr int kQualityLevels = 34;  // three phred units each; two mates that agree add theirs up

struct Molecule {
    uint16_t text = 0, n = 1;  // which of the window's strings it shows; how many are alike in all that follows
    uint8_t library = 0;       // tumour or normal
    uint8_t copy = 0;          // of the chromosome: one or two as the phase block numbers them, 0: not known
    uint8_t reverse = 0, votes = 0, look = 0;  // strand; how clearly its bases name the copy, 0 to 2; one of kLooks
    uint8_t second = 0;        // the second mate of its pair
    uint32_t quality = 0;  // where its qualities begin in the window's array: one for each base and one more on either side
};
struct Window {
    int chrom = 0;
    int64_t from = 0, to = 0;
    char before = 'N';                 // the base in front of it
    bool stands_out = false;
    int sort = 0, zeros = 0;           // see Sampler
    double weight = 0;                 // places for which it stands when the model learns; 0: for none
    int64_t block = -1;                // phase block that the labels refer to
    std::vector<std::string> text;     // what molecules show, the reference first
    std::vector<Molecule> molecule;
    std::vector<uint8_t> quality;
};
struct Bin {  // molecules in the middle of these 2,000 positions: of the tumour, then of the normal, by the copy they are labelled with and the votes
    int chrom = 0;
    int64_t at = 0, block = -1;
    std::array<int, 12> n{};
};
struct Labels {  // of molecules at inherited sites, by votes: labels from the other sites that fit what the molecule shows, and that do not
    int64_t right[3] = {}, wrong[3] = {};
};

// Places that do not stand out teach how often molecules err; those that do, how often a place differs between people.
// Of every sort about as many are kept, however frequent it is: those whose scattered position begins with enough zeros
class Sampler {
  public:
    static constexpr int kStates = 4;  // no molecule shows a gap, some do, more do than errors explain, and those far more in one library
    static int sort_of(int state, int kind, int copies) { return (state * kKinds + kind) * kCopies + copies; }
    static int zeros(int chrom, int64_t at) {
        uint64_t x = static_cast<uint64_t>(chrom) << 40 ^ static_cast<uint64_t>(at);
        x = (x ^ x >> 30) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ x >> 27) * 0x94d049bb133111ebULL;
        return std::countl_zero((x ^ x >> 31) | 1);
    }
    bool takes(int sort, int zeros) const { return zeros >= need_[static_cast<size_t>(sort)].load(std::memory_order_relaxed); }
    int least() const { return least_.load(std::memory_order_relaxed); }
    int need(int sort) const { return need_[static_cast<size_t>(sort)].load(std::memory_order_relaxed); }
    // places seen, by sort and leading zeros. What is needed in the end depends on their sums, not on the order
    void add(const std::map<std::pair<int, int>, int64_t>& seen) {
        const std::scoped_lock lock(guard_);
        for (const auto& [key, n] : seen) seen_[static_cast<size_t>(key.first) * 65 + static_cast<size_t>(key.second)] += n;
        int least = 64;
        for (int s = 0; s < kSorts; ++s) {
            const int64_t enough = s < sort_of(2, 0, 0) ? 128 : 512;
            int64_t n = 0;
            int z = 64;
            while (z > 0 && (n += seen_[static_cast<size_t>(s) * 65 + static_cast<size_t>(z)]) + seen_[static_cast<size_t>(s) * 65 + static_cast<size_t>(z) - 1] <= enough) --z;
            need_[static_cast<size_t>(s)].store(z, std::memory_order_relaxed);
            if (s < sort_of(2, 0, 0)) least = std::min(least, z);
        }
        least_.store(least, std::memory_order_relaxed);
    }

  private:
    static constexpr int kSorts = kStates * kKinds * kCopies;
    std::mutex guard_;
    std::vector<int64_t> seen_ = std::vector<int64_t>(static_cast<size_t>(kSorts) * 65, 0);
    std::vector<std::atomic<int>> need_ = std::vector<std::atomic<int>>(static_cast<size_t>(kSorts));
    std::atomic<int> least_{0};
};

struct Span {
    int chrom = 0;
    int64_t from = 0, to = 0;
};
using Known = std::vector<uint64_t>;  // variants of single bases, inherited or new, in order
inline uint64_t known_key(int chrom, int64_t at, int base) { return static_cast<uint64_t>(chrom) << 40 | static_cast<uint64_t>(at) << 2 | static_cast<uint64_t>(base); }

struct Told {  // of one tile
    std::vector<Window> window;
    std::vector<Bin> bin;
    Labels labels;
};

// Memory for the bases of reads, in blocks that every tile takes and gives back
class Blocks {
  public:
    static constexpr size_t kSize = size_t{1} << 21;
    using Block = std::unique_ptr<uint8_t[]>;
    Block take() {
        const std::scoped_lock lock(guard_);
        if (free_.empty()) return Block(new uint8_t[kSize]);
        Block b = std::move(free_.back());
        free_.pop_back();
        return b;
    }
    void give(std::vector<Block>& used) {
        const std::scoped_lock lock(guard_);
        std::move(used.begin(), used.end(), std::back_inserter(free_));
        used.clear();
    }

  private:
    std::mutex guard_;
    std::vector<Block> free_;
};

struct Worker {  // every thread opens its own files
    Alignments file[2];
    Handle<faidx_t> fasta;
    Handle<bam1_t> record = Handle<bam1_t>(bam_init1());
    Worker(const std::string& tumour, const std::string& normal, const std::string& reference, const Alignments* opened)
        : file{Alignments(tumour, reference, opened), Alignments(normal, reference, opened + 1)}, fasta(fai_load(reference.c_str())) {
        if (!fasta) throw std::runtime_error("cannot open reference " + reference);
    }
};

class Tile {
  public:
    // asked: the intervals of the chromosome that are to be looked at, in order
    Tile(const Span& span, const std::vector<Interval>& asked, const Known& known, Worker& w, Blocks& memory) : span_(span), chrom_(asked[0].chrom), asked_(asked), known_(known), memory_(memory) {
        ref_.fetch(w.fasta.get(), chrom_, std::max<int64_t>(0, span.from - kMargin), span.to + kMargin);
        width_ = static_cast<int>(ref_.code.size());
        first_ = static_cast<int>(span.from - ref_.start);
        last_ = static_cast<int>(std::min<int64_t>(span.to - ref_.start, width_));
        for (int l = 0; l < 2; ++l) {
            load(w, l);
        }
        lay_out_again();
        find_lit();
        for (int l = 0; l < 2; ++l) {
            count_bases(l);
        }
        forget_what_is_inherited();
        phase();
        find_gaps();
    }
    ~Tile() {
        for (Library& L : lib_) memory_.give(L.block);
    }
    Tile(const Tile&) = delete;
    Tile& operator=(const Tile&) = delete;

    // sampler: null where only the windows that stand out are wanted
    void tell(Sampler* sampler, Told& told) {
        choose(sampler);
        show(told);
        if (sampler) {
            count_copies(told);
            check_labels(told);
        }
    }

  private:
    struct Read {  // as much of it as lies in the tile
        int32_t from, to, length, insert, middle;  // positions within the tile, bases, distance to the far end of its pair; middle of the whole read
        const uint8_t* shown;                      // its bases, 0 to 4, and above the three lowest bits half their quality
        uint32_t cigar, n_cigar, odd, n_odd;
        uint64_t name;
        uint16_t flag;
        uint8_t mapping, cut_before, cut_after;  // sureness of the mapping; bases cut off by the aligner that are looked at
        bool reverse() const { return flag & BAM_FREVERSE; }
    };
    struct Library {
        std::vector<Read> read;
        std::vector<Blocks::Block> block, large;     // where the bases are; of reads longer than a block
        size_t used = Blocks::kSize;                 // of the last block
        std::vector<uint32_t> cigar;
        std::vector<int32_t> odd;                    // where reads differ from the reference, read by read
        std::vector<std::array<uint16_t, 5>> shown;  // at every position: molecules with each base, and with none
        int depth(int g) const {
            const auto& k = shown[static_cast<size_t>(g)];
            return k[0] + k[1] + k[2] + k[3] + k[4];
        }
    };
    struct Vote {  // of a molecule at an inherited site
        uint64_t name;
        int32_t site;
        uint8_t side, sure;  // which of the two bases; whether it was read without doubt
    };
    struct Seen {
        int32_t from, to, size;  // places where the gap could stand, bases added or lost
        int library;
    };
    struct Place {
        int from, to, state, sort, zeros, gone = 0;  // gone: length of a long deletion that the place is about
    };
    struct Shown {  // a read, or two of one molecule, over a place
        int32_t place;
        uint8_t library;
        uint64_t name;
        int32_t read, begin, end, mate = -1, mate_begin = 0;  // begin: -1 if it shows the reference without spanning the place
    };

    Span span_;
    std::string chrom_;
    const std::vector<Interval>& asked_;
    const Known& known_;
    Blocks& memory_;
    Reference ref_;
    int width_ = 0, first_ = 0, last_ = 0;
    std::vector<std::pair<int, int>> lit_;  // the parts of the tile that reads or intervals reach, and some more on either side
    Library lib_[2];
    std::vector<int32_t> site_;        // inherited sites: where the normal shows two bases
    std::vector<int8_t> site_base_;    // the one that is not the reference's
    std::vector<int> block_;           // of every site: phase block, -1: none
    std::vector<uint8_t> phase_;       // whether the reference's base is on the second copy
    int blocks_ = 0;
    std::vector<Vote> vote_;
    std::vector<Seen> seen_, long_;  // gaps; long deletions
    std::vector<Place> place_;

    int code(int g) const { return ref_.code[static_cast<size_t>(g)]; }
    int64_t next_asked(int64_t at) const {  // the first position from there on that is to be looked at
        const auto r = std::upper_bound(asked_.begin(), asked_.end(), at, [](int64_t v, const Interval& x) { return v < x.end; });
        return r == asked_.end() ? std::numeric_limits<int64_t>::max() : std::max(at, r->start);
    }
    bool is_ours(int a, int b) const {  // a place belongs to the tile with the first position of it that is to be looked at
        const int64_t g = next_asked(a + ref_.start);
        return g >= span_.from && g < span_.to && g <= b + ref_.start;
    }
    static bool aligned(int op) { return op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF; }
    static int base_of(uint8_t x) { return x & 7; }
    static int quality_of(uint8_t x) { return x >> 3 << 1; }
    static constexpr uint8_t kSeen = 10 / 2 << 3, kSure = 30 / 2 << 3;  // bases of quality 10 and 30 at the least are not under these

    // The aligner's word, but no more than twice the score by which the second best place falls short, and little if the
    // mate lies where it cannot
    static int sureness(const bam1_t* b) {
        int q = b->core.qual;
        if (!q) return 0;
        if (q == 255) q = 60;
        const uint8_t *as = bam_aux_get(b, "AS"), *xs = bam_aux_get(b, "XS");
        if (as && xs) q = static_cast<int>(std::min<int64_t>(q, 2 * std::max<int64_t>(0, bam_aux2i(as) - bam_aux2i(xs))));
        const uint16_t f = b->core.flag;
        const bool strange = (f & BAM_FMUNMAP) || b->core.mtid != b->core.tid || !(f & BAM_FREVERSE) == !(f & BAM_FMREVERSE) || std::llabs(static_cast<long long>(b->core.isize)) > 2000;
        if ((f & BAM_FPAIRED) && !(f & BAM_FPROPER_PAIR) && strange) q = std::min(q, 14);
        return q;
    }

    uint8_t* place_for(Library& L, size_t n) {
        if (n > Blocks::kSize) return L.large.emplace_back(new uint8_t[n]).get();
        if (L.used + n > Blocks::kSize) {
            L.block.push_back(memory_.take());
            L.used = 0;
        }
        L.used += n;
        return L.block.back().get() + (L.used - n);
    }

    void load(Worker& w, int l) {
        Alignments& file = w.file[l];
        Library& L = lib_[l];
        const int tid = bam_name2id(file.header.get(), chrom_.c_str());
        if (tid < 0) return;
        Handle<hts_itr_t> it(sam_itr_queryi(file.index.get(), tid, ref_.start, ref_.end()));
        if (!it) return;
        bam1_t* b = w.record.get();
        int r;
        while ((r = sam_itr_next(file.file.get(), it.get(), b)) >= 0) {
            const uint16_t flag = b->core.flag;
            if (flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP | BAM_FSUPPLEMENTARY)) continue;
            if (next_asked(b->core.pos - kMargin) >= bam_endpos(b) + kMargin) continue;  // reads between the intervals tell nothing
            if (b->core.qual < kLeastMapping || b->core.l_qseq <= 0 || *bam_get_qual(b) == 0xff) continue;  // without qualities a read does not say how sure it is
            Read q{};
            q.cigar = static_cast<uint32_t>(L.cigar.size());
            int p = static_cast<int>(b->core.pos - ref_.start), at = 0, first = -1;  // position in the tile and in the read; first base that is kept
            for (const uint32_t *c = bam_get_cigar(b), *end = c + b->core.n_cigar; c != end; ++c) {
                const int op = static_cast<int>(bam_cigar_op(*c)), n = static_cast<int>(bam_cigar_oplen(*c));
                if (op == BAM_CHARD_CLIP || op == BAM_CPAD) continue;
                const bool on_read = aligned(op) || op == BAM_CINS || op == BAM_CSOFT_CLIP, on_reference = op != BAM_CINS && op != BAM_CSOFT_CLIP;
                const int before = on_reference ? std::clamp(-p, 0, n) : 0, kept = on_reference ? std::min(n, width_ - p) - before : p >= 0 && p <= width_ ? n : 0;
                if (kept > 0) {
                    if (first < 0) {
                        first = at + (on_read ? before : 0);
                        q.from = q.to = p + before;
                    }
                    L.cigar.push_back(bam_cigar_gen(static_cast<uint32_t>(kept), static_cast<uint32_t>(op)));
                    if (on_read) q.length += kept;
                    if (on_reference) q.to += kept;
                }
                if (on_reference) p += n;
                if (on_read) at += n;
            }
            if (first < 0 || !q.length) {
                L.cigar.resize(q.cigar);
                continue;
            }
            q.n_cigar = static_cast<uint32_t>(L.cigar.size()) - q.cigar;
            q.middle = static_cast<int32_t>((b->core.pos + bam_endpos(b)) / 2 - ref_.start);
            uint64_t h = 1469598103934665603ULL;
            for (const char* c = bam_get_qname(b); *c; ++c) h = (h ^ static_cast<uint8_t>(*c)) * 1099511628211ULL;
            q.name = h ^ h >> 29;
            q.insert = static_cast<int32_t>(std::clamp<int64_t>(flag & BAM_FPROPER_PAIR ? b->core.isize : 0, -1000000, 1000000));
            q.flag = flag;
            q.mapping = static_cast<uint8_t>(std::min(255, sureness(b)));
            uint8_t* to = place_for(L, static_cast<size_t>(q.length));
            q.shown = to;
            const uint8_t *s = bam_get_seq(b), *y = bam_get_qual(b) + first;
            for (int i = 0; i < q.length; ++i) {
                const int8_t c = noise::kNibble[bam_seqi(s, first + i)];
                to[i] = c < 0 ? 4 : static_cast<uint8_t>(c);
            }
            for (int i = 0; i < q.length; ++i) to[i] = static_cast<uint8_t>(to[i] | std::min<uint8_t>(y[i], 60) >> 1 << 3);
            L.read.push_back(q);
        }
        if (r < -1) throw std::runtime_error("cannot read alignments of " + chrom_);
    }

    // op, position in the tile and in the read, length
    template <class F>
    static void walk(const Library& L, const Read& r, F&& f) {
        int p = r.from, q = 0;
        for (uint32_t i = 0; i < r.n_cigar; ++i) {
            const uint32_t c = L.cigar[r.cigar + i];
            const int op = static_cast<int>(bam_cigar_op(c)), n = static_cast<int>(bam_cigar_oplen(c));
            if (op == BAM_CHARD_CLIP || op == BAM_CPAD) continue;
            f(op, p, q, n);
            if (aligned(op) || op == BAM_CDEL || op == BAM_CREF_SKIP) p += n;
            if (aligned(op) || op == BAM_CINS || op == BAM_CSOFT_CLIP) q += n;
        }
    }

    // A read that ends soon behind a long gap is cut off there by the aligner. What was cut off fits the reference again:
    // some bases further on, if these are deleted, or only behind some of its own, if these are inserted. Where two reads or
    // more are cut off at one place, and one of them fits with one gap a thousand times better than chance, however many ways
    // were tried, and than with any other or none, it is laid out with that gap
    void lay_out_again() {
        constexpr int kFarthest = 50;
        struct Cut {
            int at, behind, library;
            size_t read;
        };
        std::vector<Cut> cut;
        const auto clip = [&](const Library& L, const Read& r, bool behind) {
            const uint32_t c = L.cigar[r.cigar + (behind ? r.n_cigar - 1 : 0)];
            return r.n_cigar > 1 && bam_cigar_op(c) == BAM_CSOFT_CLIP ? static_cast<int>(bam_cigar_oplen(c)) : 0;
        };
        for (int l = 0; l < 2; ++l)
            for (size_t i = 0; i < lib_[l].read.size(); ++i)
                for (int behind = 0; behind < 2; ++behind)
                    if (const Read& r = lib_[l].read[i]; clip(lib_[l], r, behind) >= kFar) cut.push_back({behind ? r.to : r.from, behind, l, i});
        std::sort(cut.begin(), cut.end(), [](const Cut& a, const Cut& b) { return std::tie(a.at, a.library, a.read, a.behind) < std::tie(b.at, b.library, b.read, b.behind); });
        std::vector<std::array<float, 2>> odds;  // of every base cut off, nearest first: if it is not the reference's, and if it is
        for (size_t i = 0, j; i < cut.size(); i = j) {
            for (j = i; j < cut.size() && cut[j].at == cut[i].at;) ++j;
            if (j - i < 2) continue;
            for (size_t k = i; k < j; ++k) {
                Library& L = lib_[cut[k].library];
                Read& r = L.read[cut[k].read];
                const bool behind = cut[k].behind;
                const int all = clip(L, r, behind), n = std::min(all, 2 * kFarthest), p = cut[k].at, way = behind ? 1 : -1;
                const uint8_t* near = r.shown + (behind ? r.length - all : all - 1);
                odds.resize(static_cast<size_t>(n));
                for (int d = 0; d < n; ++d) {
                    const double e = std::clamp(std::pow(10., -.1 * quality_of(near[way * d])), 1e-3, .7);
                    odds[static_cast<size_t>(d)] = {static_cast<float>(std::log(4 * e / 3)), static_cast<float>(std::log(4 * (1 - e)))};
                }
                const auto fit = [&](int deleted) {  // the best score of the bases next to the gap, and how many they are; inserted ones if negative
                    float sum = 0;
                    std::pair<float, int> best{0.f, 0};
                    for (int d = std::max(0, -deleted), g = behind ? p + std::max(0, deleted) : p - 1 - std::max(0, deleted); d < n && g >= 0 && g < width_ && sum > best.first - 12; ++d, g += way) {
                        const int b = base_of(near[way * d]);
                        if (b < 4 && code(g) >= 0) sum += odds[static_cast<size_t>(d)][b == code(g)];
                        if (sum > best.first) best = {sum, d + 1 + std::min(0, deleted)};
                    }
                    return best;
                };
                std::pair<float, int> best{0.f, 0};
                float second = fit(0).first;
                int gap = 0, tried = 0;
                for (int size = 1; size <= kFarthest; ++size)
                    for (const int d : {size, -size}) {
                        if (-d > n - kFar) continue;
                        ++tried;
                        const auto x = fit(d);
                        second = std::max(second, std::min(best.first, x.first));
                        if (x.first > best.first) {
                            best = x;
                            gap = d;
                        }
                    }
                if (!gap || best.second < kFar || best.first < std::log(1000.) + std::max(static_cast<double>(second), std::log(tried))) continue;
                if (best.second > std::abs(gap) + kFar) continue;  // with so many bases behind it the aligner would have found the gap itself, if there were one
                const int inserted = std::max(0, -gap), rest = all - inserted - best.second;
                std::vector<uint32_t> ops(L.cigar.begin() + r.cigar, L.cigar.begin() + r.cigar + r.n_cigar);
                if (behind) std::reverse(ops.begin(), ops.end());
                ops[0] = gap > 0 ? bam_cigar_gen(static_cast<uint32_t>(gap), BAM_CDEL) : bam_cigar_gen(static_cast<uint32_t>(inserted), BAM_CINS);
                ops.insert(ops.begin(), bam_cigar_gen(static_cast<uint32_t>(best.second), BAM_CMATCH));
                if (rest) ops.insert(ops.begin(), bam_cigar_gen(static_cast<uint32_t>(rest), BAM_CSOFT_CLIP));
                if (behind) std::reverse(ops.begin(), ops.end());
                r.cigar = static_cast<uint32_t>(L.cigar.size());
                r.n_cigar = static_cast<uint32_t>(ops.size());
                L.cigar.insert(L.cigar.end(), ops.begin(), ops.end());
                (behind ? r.to : r.from) += way * (std::max(0, gap) + best.second);
            }
        }
    }

    void find_lit() {
        std::vector<int> end(static_cast<size_t>(width_) + 1, 0);
        const auto reach = [&](int a, int b) {
            if (b > 0 && a < width_) end[static_cast<size_t>(std::max(0, a))] = std::max(end[static_cast<size_t>(std::max(0, a))], b);
        };
        for (const Library& L : lib_)
            for (const Read& r : L.read) reach(r.from, r.to);
        for (int64_t at = next_asked(ref_.start); at < ref_.end();) {
            const auto r = std::upper_bound(asked_.begin(), asked_.end(), at, [](int64_t v, const Interval& x) { return v < x.end; });
            reach(static_cast<int>(at - ref_.start), static_cast<int>(std::min(r->end, ref_.end()) - ref_.start));
            at = next_asked(r->end);
        }
        constexpr int kMore = 100;
        for (int g = 0; g < width_; ++g) {
            const int b = end[static_cast<size_t>(g)];
            if (!b) continue;
            if (lit_.empty() || g - kMore > lit_.back().second)
                lit_.push_back({std::max(0, g - kMore), std::min(width_, b + kMore)});
            else
                lit_.back().second = std::max(lit_.back().second, std::min(width_, b + kMore));
        }
    }
    template <class F>
    void each_lit(int from, int to, F&& f) const {  // the parts of [from, to)
        for (const auto& [a, b] : lit_)
            if (std::max(a, from) < std::min(b, to)) f(std::max(a, from), std::min(b, to));
    }

    void count_bases(int l) {
        Library& L = lib_[l];
        L.shown.assign(static_cast<size_t>(width_), {});
        std::vector<int32_t> cover(static_cast<size_t>(width_) + 1, 0);  // molecules that begin here, less those that end
        for (Read& r : L.read) {
            r.odd = static_cast<uint32_t>(L.odd.size());
            walk(L, r, [&](int op, int p, int q, int n) {
                if (aligned(op)) {
                    // most bases are the reference's and seen well: they are counted together, the others taken out one by one
                    ++cover[static_cast<size_t>(p)];
                    --cover[static_cast<size_t>(p + n)];
                    const uint8_t* s = r.shown + q;
                    const int8_t* c = &ref_.code[static_cast<size_t>(p)];
                    for (int j = 0, end; j < n; j = end) {
                        end = std::min(n, j + 32);
                        uint8_t odd = 0;
                        for (int k = j; k < end; ++k) odd = static_cast<uint8_t>(odd | ((s[k] & 7) ^ static_cast<uint8_t>(c[k])) | (s[k] < kSeen));
                        if (!odd) continue;
                        for (int k = j; k < end; ++k) {
                            const int b = base_of(s[k]);
                            const bool seen = s[k] >= kSeen;
                            if (b == c[k] && seen) continue;
                            auto& here = L.shown[static_cast<size_t>(p + k)];
                            if (b != c[k]) L.odd.push_back(p + k);
                            if (c[k] >= 0) --here[static_cast<size_t>(c[k])];
                            if (b < 4 && seen) ++here[static_cast<size_t>(b)];
                        }
                    }
                } else if (op == BAM_CINS) {
                    L.odd.push_back(p);
                } else if (op == BAM_CDEL) {
                    L.odd.push_back(p);
                    for (int g = std::max(0, p); g < std::min(width_, p + n); ++g) ++L.shown[static_cast<size_t>(g)][4];
                } else if (op == BAM_CSOFT_CLIP) {
                    // bases that the aligner cut off count as laid out along the reference: a tail that belongs elsewhere
                    // differs there. Not so where the fragment ends: what follows is the adapter
                    const bool before = q == 0;
                    const bool adapter = before ? r.reverse() && r.insert < 0 && r.from <= r.to + r.insert + 3 : !r.reverse() && r.insert > 0 && r.to >= r.from + r.insert - 3;
                    if (adapter) return;
                    const int m = std::min(n, 64);
                    for (int j = before ? n - m : 0; j < (before ? n : m); ++j) {
                        const int g = before ? p - n + j : p + j;
                        const int b = base_of(r.shown[q + j]);
                        if (g >= 0 && g < width_ && code(g) >= 0 && b < 4 && b != code(g)) L.odd.push_back(g);
                    }
                    (before ? r.cut_before : r.cut_after) = static_cast<uint8_t>(m);
                }
            });
            r.n_odd = static_cast<uint32_t>(L.odd.size()) - r.odd;
        }
        each_lit(0, width_, [&](int a, int b) {
            int all = 0;
            for (int g = a; g < b; ++g) {
                all += cover[static_cast<size_t>(g)];
                if (code(g) >= 0) L.shown[static_cast<size_t>(g)][static_cast<size_t>(code(g))] = static_cast<uint16_t>(L.shown[static_cast<size_t>(g)][static_cast<size_t>(code(g))] + all);
            }
        });
    }

    // A change that a tenth of a library's molecules show, three at the least, is an allele, and an inherited one if the
    // normal shows it at all. It says nothing against the molecules that carry it; nor does a known variant
    void forget_what_is_inherited() {
        std::vector<std::array<uint16_t, 2>> gaps(static_cast<size_t>(width_) + 1, {0, 0});
        for (size_t l = 0; l < 2; ++l)
            for (const Read& r : lib_[l].read)
                walk(lib_[l], r, [&](int op, int p, int, int) {
                    if ((op == BAM_CINS || op == BAM_CDEL) && p >= 0 && p <= width_ && gaps[static_cast<size_t>(p)][l] < 65535) ++gaps[static_cast<size_t>(p)][l];
                });
        std::vector<char> allele(static_cast<size_t>(width_) + 1, 0);
        each_lit(0, width_, [&](int from, int to) {
            for (int g = from; g < to; ++g) {
                const auto at = static_cast<size_t>(g);
                const int depth[2] = {lib_[0].depth(g), lib_[1].depth(g)};
                const auto inherited = [&](int t, int n) { return n && ((t >= 3 && 10 * t >= depth[0]) || (n >= 3 && 10 * n >= depth[1])); };
                bool yes = inherited(gaps[at][0], gaps[at][1]);
                for (int b = 0; b < 4; ++b) yes |= b != code(g) && inherited(lib_[0].shown[at][static_cast<size_t>(b)], lib_[1].shown[at][static_cast<size_t>(b)]);
                allele[at] = yes;
            }
        });
        each_known([&](int g) { allele[static_cast<size_t>(g)] = 1; });
        for (Library& L : lib_) {
            size_t to = 0;
            for (Read& r : L.read) {
                const size_t a = r.odd, b = a + r.n_odd;
                r.odd = static_cast<uint32_t>(to);
                for (size_t i = a; i < b; ++i) {
                    const int g = L.odd[i];
                    if (g < 0 || g > width_ || !allele[static_cast<size_t>(g)]) L.odd[to++] = g;
                }
                r.n_odd = static_cast<uint32_t>(to) - r.odd;
            }
            L.odd.resize(to);
        }
    }
    template <class F>
    void each_known(F&& f) const {
        for (auto it = std::lower_bound(known_.begin(), known_.end(), known_key(span_.chrom, ref_.start, 0)); it != known_.end() && *it < known_key(span_.chrom, ref_.end(), 0); ++it)
            f(static_cast<int>(static_cast<int64_t>((*it & ((uint64_t{1} << 40) - 1)) >> 2) - ref_.start));
    }

    // What sets apart a molecule that may be misplaced here: its differences for every 1,024 bases around [a, b), how
    // close the end of its alignment is, and how sure its mapping
    static uint8_t look_of(const Library& L, const Read& r, int a, int b) {
        const auto from = L.odd.begin() + r.odd, to = from + r.n_odd;
        const auto between = [&](int x, int y) { return y > x ? static_cast<int>(std::lower_bound(from, to, y) - std::lower_bound(from, to, x)) : 0; };
        const int x = std::max(r.from - r.cut_before, a - 512), y = std::min(r.to + r.cut_after, b + 512);
        const double n = 1024.0 * (between(x, a) + between(b + 1, y)) / std::max(64, (a - x) + (y - b));
        int level = 0;  // none, up to 1, 2, 4, ...
        while (level < 7 && n > (level ? std::ldexp(.5, level) * 1.5 : 0.0)) ++level;
        const int end = std::min(a - r.from, r.to - 1 - b);
        return static_cast<uint8_t>(level + 8 * ((end < 4 ? 3 : end < 8 ? 2 : end < 16 ? 1 : 0) + 4 * (r.mapping >= 50 ? 0 : r.mapping >= 30 ? 1 : r.mapping >= 15 ? 2 : r.mapping ? 3 : 4)));
    }

    // Where the normal shows two bases, and which of them belong together: molecules that show several such sites link them
    void phase() {
        const Library& N = lib_[1];
        std::vector<uint16_t> gaps(static_cast<size_t>(width_), 0);
        for (const Read& r : N.read)
            walk(N, r, [&](int op, int p, int, int) {
                if ((op == BAM_CINS || op == BAM_CDEL) && p > 0 && p <= width_) ++gaps[static_cast<size_t>(p) - 1];
            });
        each_lit(0, width_, [&](int from, int to) {
            for (int g = from; g < to; ++g) {
                if (code(g) < 0) continue;
                const auto& k = N.shown[static_cast<size_t>(g)];
                int n = 0, other = -1, m = 0;
                for (int b = 0; b < 4; ++b) {
                    n += k[static_cast<size_t>(b)];
                    if (b != code(g) && k[static_cast<size_t>(b)] > m) {
                        m = k[static_cast<size_t>(b)];
                        other = b;
                    }
                }
                const int same = k[static_cast<size_t>(code(g))];
                if (n >= 6 && m >= 3 && same >= 3 && 4 * m >= n && 4 * m <= 3 * n && 10 * (same + m) >= 9 * n && 5 * k[4] <= n && 5 * gaps[static_cast<size_t>(g)] <= n) {
                    site_.push_back(g);
                    site_base_.push_back(static_cast<int8_t>(other));
                }
            }
        });
        std::vector<std::array<int, 2>> seen(site_.size());  // votes of the normal
        for (int l = 0; l < 2; ++l) {
            const Library& L = lib_[l];
            for (const Read& r : L.read) {
                if (r.mapping < 20) continue;
                auto it = std::lower_bound(site_.begin(), site_.end(), std::max(0, r.from));
                if (it == site_.end() || *it >= r.to) continue;
                walk(L, r, [&](int op, int p, int q, int n) {
                    if (!aligned(op)) return;
                    while (it != site_.end() && *it < p) ++it;
                    for (; it != site_.end() && *it < p + n; ++it) {
                        const uint8_t x = r.shown[q + *it - p];
                        const int b = base_of(x), s = static_cast<int>(it - site_.begin());
                        if (x < kSeen) continue;
                        const uint8_t sure = x >= kSure, side = b != code(*it);
                        if (side && b != site_base_[static_cast<size_t>(s)]) continue;
                        vote_.push_back({r.name, s, side, sure});
                        if (l) ++seen[static_cast<size_t>(s)][side];
                    }
                });
            }
        }
        // molecules that are surely in place must show both bases as well: else one of them belongs elsewhere
        std::vector<int> now(site_.size(), -1);
        size_t left = 0;
        for (size_t s = 0; s < site_.size(); ++s) {
            const int fewer = std::min(seen[s][0], seen[s][1]);
            if (fewer < 3 || 4 * fewer < seen[s][0] + seen[s][1]) continue;
            site_[left] = site_[s];
            site_base_[left] = site_base_[s];
            now[s] = static_cast<int>(left++);
        }
        site_.resize(left);
        site_base_.resize(left);
        vote_.erase(std::remove_if(vote_.begin(), vote_.end(), [&](Vote& v) { return (v.site = now[static_cast<size_t>(v.site)]) < 0; }), vote_.end());
        std::sort(vote_.begin(), vote_.end(), [](const Vote& a, const Vote& b) { return a.name != b.name ? a.name < b.name : a.site != b.site ? a.site < b.site : a.side < b.side; });
        constexpr int kLinks = 16;  // sites back that a site is linked to
        std::vector<std::array<int, 2 * kLinks>> link(site_.size());
        for (size_t i = 0, j; i < vote_.size(); i = j) {
            for (j = i; j < vote_.size() && vote_[j].name == vote_[i].name;) ++j;
            for (size_t a = i; a < j; ++a)
                for (size_t b = a + 1; b < j && b < a + kLinks + 2; ++b)
                    if (const int d = vote_[b].site - vote_[a].site; d >= 1 && d <= kLinks) ++link[static_cast<size_t>(vote_[b].site)][static_cast<size_t>(2 * (d - 1) + (vote_[a].side != vote_[b].side))];
        }
        block_.assign(site_.size(), -1);
        phase_.assign(site_.size(), 0);
        for (size_t i = 0; i < site_.size(); ++i) {
            std::map<int, std::array<int, 2>> with;  // of every block before it: molecules that put it on the first copy and on the second
            for (int d = 1; d <= kLinks && static_cast<int>(i) >= d; ++d) {
                const size_t j = i - static_cast<size_t>(d);
                if (block_[j] < 0) continue;
                auto& w = with[block_[j]];
                for (size_t x = 0; x < 2; ++x) w[x ^ phase_[j]] += link[i][static_cast<size_t>(2 * (d - 1)) + x];
            }
            int best = -1, by = 0, most = 0;
            for (const auto& [b, w] : with) {
                const int d = std::abs(w[0] - w[1]), all = w[0] + w[1];
                most = std::max(most, all);
                if (d >= 2 && 5 * d >= 3 * all && d > by) {
                    by = d;
                    best = b;
                }
            }
            if (best >= 0) {
                block_[i] = best;
                phase_[i] = with[best][1] > with[best][0];
            } else if (most < 6) {
                block_[i] = blocks_++;  // too few molecules reach back
            }
        }
    }
    std::pair<const Vote*, const Vote*> votes_of(uint64_t name) const {
        const auto e = std::equal_range(vote_.begin(), vote_.end(), Vote{name, 0, 0, 0}, [](const Vote& a, const Vote& b) { return a.name < b.name; });
        return {vote_.data() + (e.first - vote_.begin()), vote_.data() + (e.second - vote_.begin())};
    }
    // The copy of the chromosome that a molecule comes from at [a, b): the five nearest inherited sites of the block vote.
    // The nearest, since a tumour's chromosome may change over within a molecule
    std::pair<int, int> label(uint64_t name, int block, int a, int b) const {
        const auto [begin, end] = votes_of(name);
        const auto at = [&](const Vote* v) { return site_[static_cast<size_t>(v->site)]; };
        const auto side = [&](const Vote* v) { return v->side ^ phase_[static_cast<size_t>(v->site)] ? 1 : -1; };
        const Vote* right = begin;
        while (right != end && at(right) < a) ++right;
        const Vote* left = right;
        int sum = 0, n = 0;
        while (n < 5) {
            while (left != begin && (block_[static_cast<size_t>((left - 1)->site)] != block || at(left - 1) >= a - 1)) --left;
            while (right != end && (block_[static_cast<size_t>(right->site)] != block || at(right) < b + 1)) ++right;
            if (left == begin && right == end) break;
            const bool back = right == end || (left != begin && a - at(left - 1) <= at(right) - b);
            sum += side(back ? --left : right++);
            ++n;
        }
        if (!sum || 3 * std::abs(sum) < n) return {0, 0};
        return {sum > 0 ? 1 : 2, std::min(3, std::abs(sum)) - 1};
    }

    // Everywhere a gap could stand and mean the same: n reference bases gone from p on, or s come in before p
    std::pair<int, int> slide(bool gone, int p, int n, const uint8_t* s) const {
        int a = p, b = p;
        if (gone) {
            b = p + n;
            while (a > 0 && a > p - kMargin && code(a - 1) == code(a - 1 + n)) --a;
            while (b < width_ && b < p + n + kMargin && code(b) == code(b - n)) ++b;
        } else {
            for (int k = n - 1; a > 0 && a > p - kMargin && code(a - 1) == base_of(s[k]); k = (k + n - 1) % n) --a;
            for (int k = 0; b < width_ && b < p + kMargin && code(b) == base_of(s[k]); k = (k + 1) % n) ++b;
        }
        return {a, b};
    }
    // a long deletion of unique sequence is no change of a repeat, and molecules that carry it tell nothing about what is
    // inside: it is a place of its own
    static bool is_large(bool gone, int n, int from, int to) { return gone && n > 50 && to - from < 2 * n; }

    void find_gaps() {
        for (int l = 0; l < 2; ++l) {
            const Library& L = lib_[l];
            for (const Read& r : L.read)
                walk(L, r, [&](int op, int p, int q, int n) {
                    if ((op != BAM_CDEL && op != BAM_CINS) || n > 50) return;
                    const bool gone = op == BAM_CDEL;
                    if (p <= 0 || p + (gone ? n : 0) >= width_) return;
                    const auto [a, b] = slide(gone, p, n, r.shown + q);
                    (is_large(gone, n, a, b) ? long_ : seen_).push_back({a, b, gone ? -n : n, l});
                });
        }
        for (auto* of : {&seen_, &long_}) std::sort(of->begin(), of->end(), [](const Seen& a, const Seen& b) { return std::tie(a.from, a.to, a.size, a.library) < std::tie(b.from, b.to, b.size, b.library); });
    }

    // How often molecules show a gap of a size where nothing is changed: outside of repeats, in runs of one base and in other
    // repeats of two or more units, by their length
    struct Around {
        int sort = 0, length = 0;
    };
    struct Rates {
        double gaps[2][3][64][12] = {}, chances[2][3][64] = {};
        static int size(int d) {
            const int n = std::abs(d);
            return 6 * (d < 0) + (n < 5 ? n - 1 : n < 7 ? 4 : 5);
        }
        double at(int l, const Around& a, int d, double own, double depth) const {  // without what the place itself shows
            double x = .1 - own, m = 30 - depth;
            for (int y = a.sort ? std::max(3, a.length - 1) : 0; y <= (a.sort ? std::min(63, a.length + 1) : 0); ++y) {
                x += gaps[l][a.sort][y][size(d)];
                m += chances[l][a.sort][y];
            }
            return std::min(.5, x / std::max(30., m));
        }
    };
    bool repeats_every(int unit, int a, int b) const {
        for (int g = a; g + unit < b; ++g)
            if (code(g) != code(g + unit)) return false;
        return true;
    }
    Around around(int a, int b) const {
        const int n = b - a, length = std::min(63, n);
        if (n >= 3 && repeats_every(1, a, b)) return {1, length};
        for (int unit = 2; unit <= kLongestUnit && 2 * unit <= n; ++unit)
            if (repeats_every(unit, a, b)) return {2, length};
        return {};
    }
    template <class F>
    void each_repeat(int unit, int from, int to, F&& f) const {  // maximal stretches in which every base is that one unit before, from: where they begin
        each_lit(from, to, [&](int first, int last) {
            for (int i = first; i + unit < width_ && i < last;) {
                if (code(i) < 0 || code(i) != code(i + unit)) {
                    ++i;
                    continue;
                }
                int j = i;
                while (j + unit < width_ && code(j) >= 0 && code(j) == code(j + unit)) ++j;
                f(i, j + unit);
                i = j + 1;
            }
        });
    }
    int sort_of(int state, int a, int b) const {  // by the repeat with most copies
        int kind = kPlain, copies = 1;
        for (const Repeat& r : repeats_of(std::string_view(ref_.text).substr(static_cast<size_t>(a), static_cast<size_t>(b - a))))
            if (r.copies > copies) {
                copies = r.copies;
                kind = r.kind;
            }
        return Sampler::sort_of(state, kind, copies);
    }

    // The places that are looked at
    void choose(Sampler* sampler) {
        struct Group {
            int from, to;
            size_t first, last;  // gaps
            bool stands_out = false, unlike = false;  // more molecules show one gap than errors explain; far more so in one library
        };
        std::vector<Group> group;
        for (size_t i = 0; i < seen_.size(); ++i) {
            const Seen& x = seen_[i];
            if (!group.empty() && x.from <= group.back().to && (x.from < group.back().to || x.to == x.from || group.back().to == group.back().from)) {
                group.back().to = std::max(group.back().to, static_cast<int>(x.to));
                group.back().last = i + 1;
            } else {
                group.push_back({x.from, x.to, i, i + 1});
            }
        }
        Rates rates;
        each_lit(first_, last_, [&](int a, int b) {
            for (int l = 0; l < 2; ++l)
                for (int g = a; g < b; ++g) rates.chances[l][0][0] += lib_[l].depth(g);
        });
        for (int unit = 1; unit <= kLongestUnit; ++unit)
            each_repeat(unit, first_, last_, [&](int a, int b) {
                const Around x = around(a, b);
                if (!x.sort || b - a < 2 * unit) return;
                for (int smaller = 1; smaller < unit; ++smaller)
                    if (unit % smaller == 0 && repeats_every(smaller, a, b)) return;
                for (int l = 0; l < 2; ++l) rates.chances[l][x.sort][x.length] += lib_[l].depth(a);
            });
        const auto is_error = [&](int k, int l, int from) { return 5 * k < std::max(8, lib_[l].depth(from)); };  // or may be one
        // gaps of one group by size, those of one library or of both: f(size, how many)
        const auto by_size = [&](const Group& x, int l, auto&& f) {
            static thread_local std::vector<int> size;
            size.clear();
            for (size_t i = x.first; i < x.last; ++i)
                if (l == 2 || seen_[i].library == l) size.push_back(seen_[i].size);
            std::sort(size.begin(), size.end());
            for (size_t i = 0, j; i < size.size(); i = j) {
                for (j = i; j < size.size() && size[j] == size[i];) ++j;
                f(size[i], static_cast<int>(j - i));
            }
        };
        for (const Group& x : group) {
            if (x.from < first_ || x.from >= last_) continue;
            const Around place = around(x.from, x.to);
            for (int l = 0; l < 2; ++l)
                by_size(x, l, [&](int d, int k) {
                    if (is_error(k, l, x.from)) rates.gaps[l][place.sort][place.length][Rates::size(d)] += k;
                });
        }
        // a gap that several molecules share, of one library or of both: errors explain it a hundred times worse than an
        // allele of its share. Both are held against the depth of the tumour: which library a molecule comes from must not
        // matter, or alleles of both would be seen only where chance makes them look new
        for (Group& x : group) {
            const Around place = around(x.from, x.to);
            double own[2][12] = {};
            for (int l = 0; l < 2; ++l)
                by_size(x, l, [&](int d, int k) {
                    if (x.from >= first_ && x.from < last_ && is_error(k, l, x.from)) own[l][Rates::size(d)] += k;
                });
            for (int l = 0; l < 3 && !x.stands_out; ++l)
                by_size(x, l, [&](int d, int k) {
                    if (k < 2) return;
                    const int n = std::max(k, lib_[l == 1].depth(std::min(x.from, width_ - 1)));
                    const double r = rates.at(l == 1, place, d, own[l == 1][Rates::size(d)], place.sort ? lib_[l == 1].depth(std::min(x.from, width_ - 1)) : 0), f = static_cast<double>(k) / n;
                    x.stands_out |= f > r && k * std::log(f / r) + (k < n ? (n - k) * std::log((1 - f) / (1 - r)) : 0) >= std::log(100.);
                });
        }
        // the two libraries differ in how common a gap is: chance does so once in a few hundred places. What is new is here, so
        // the sample of the windows from which the laws are learned has to hold all of them
        for (Group& x : group) {
            if (!x.stands_out) continue;
            static thread_local std::map<int, std::array<double, 2>> shows;
            shows.clear();
            for (int l = 0; l < 2; ++l) by_size(x, l, [&](int d, int k) { shows[d][static_cast<size_t>(l)] = k; });
            const double n[2] = {static_cast<double>(lib_[0].depth(std::min(x.from, width_ - 1))), static_cast<double>(lib_[1].depth(std::min(x.from, width_ - 1)))};
            for (const auto& [d, k] : shows) {
                const double all = (k[0] + k[1]) / std::max(1., n[0] + n[1]);
                double gain = 0;
                for (size_t l = 0; l < 2; ++l) {
                    const double m = std::max(n[l], k[l]);
                    if (k[l] > 0) gain += k[l] * std::log(k[l] / m / all);
                    if (k[l] < m) gain += (m - k[l]) * std::log((1 - k[l] / m) / std::max(1e-9, 1 - all));
                }
                x.unlike |= gain >= std::log(100.);
            }
        }
        // whole repeats that a window touches belong to it
        std::vector<int32_t> left(static_cast<size_t>(width_)), right(static_cast<size_t>(width_));
        each_lit(0, width_, [&](int a, int b) {
            for (int g = a; g < b; ++g) {
                left[static_cast<size_t>(g)] = g;
                right[static_cast<size_t>(g)] = g + 1;
            }
        });
        for (int unit = 1; unit <= kLongestUnit; ++unit)
            each_repeat(unit, 0, width_, [&](int a, int b) {
                if (b - a < kLeastCopies * unit || b - a > kLongestPlace) return;
                for (int g = a; g < b; ++g) {
                    left[static_cast<size_t>(g)] = std::min(left[static_cast<size_t>(g)], a);
                    right[static_cast<size_t>(g)] = std::max(right[static_cast<size_t>(g)], b);
                }
            });
        const auto repeats = [&](int g) { return g >= 0 && g < width_ && right[static_cast<size_t>(g)] - left[static_cast<size_t>(g)] > 1; };
        std::vector<int> changed;  // bases that are variants, or that a tenth of a library's molecules show, three at the least
        each_lit(1, width_ - 1, [&](int from, int to) {
            for (int g = from; g < to; ++g) {
                if (code(g) < 0) continue;
                bool yes = false;
                for (const Library& L : lib_)
                    for (int b = 0; b < 4 && !yes; ++b) {
                        const int n = L.shown[static_cast<size_t>(g)][static_cast<size_t>(b)];
                        yes = b != code(g) && n >= 3 && 10 * n >= L.depth(g);
                    }
                if (yes) changed.push_back(g);
            }
        });
        {
            std::vector<int> all;
            each_known([&](int g) {
                if (g > 0 && g + 1 < width_) all.push_back(g);
            });
            std::vector<int> both;
            std::merge(changed.begin(), changed.end(), all.begin(), all.end(), std::back_inserter(both));
            changed = std::move(both);
        }
        std::vector<std::pair<int, int>> window;
        std::vector<std::pair<int, int>> out;
        for (const Group& x : group)
            if (x.stands_out && x.to - x.from <= kLongestPlace) out.push_back({x.from, x.to});
        for (size_t i = 0; i < out.size();) {
            auto [a, b] = out[i++];
            const auto grow = [&] {
                for (bool more = true; more && b - a < kLongestPlace;) {
                    more = false;
                    int a2 = a, b2 = b;
                    for (int g : {a - 1, a})
                        if (repeats(g)) a2 = std::min(a2, static_cast<int>(left[static_cast<size_t>(g)]));
                    for (int g : {b - 1, b})
                        if (repeats(g)) b2 = std::max(b2, static_cast<int>(right[static_cast<size_t>(g)]));
                    more = a2 < a || b2 > b;
                    a = a2;
                    b = b2;
                    for (; i < out.size() && out[i].first <= b + kBeside; ++i, more = true) {
                        a = std::min(a, out[i].first);
                        b = std::max(b, out[i].second);
                    }
                    for (; !window.empty() && window.back().second + kBeside >= a; window.pop_back(), more = true) {
                        a = std::min(a, window.back().first);
                        b = std::max(b, window.back().second);
                    }
                }
            };
            grow();
            const int a0 = a, b0 = b;  // changed bases beside a window belong to it, but do not reach out for further ones
            for (auto it = std::lower_bound(changed.begin(), changed.end(), a0 - kBeside); it != changed.end() && *it < b0 + kBeside; ++it) {
                if (*it - 1 < a && *it > 1) a = *it - 1;
                if (*it + 1 >= b && *it + 2 < width_) b = *it + 2;
            }
            if (a < a0 || b > b0) grow();
            window.push_back({a, b});
        }
        std::map<std::pair<int, int>, int64_t> count;
        const auto consider = [&](int state, int a, int b, int gone = 0) {
            if (a < 1 || b + 1 >= width_ || !is_ours(a, b)) return;
            const bool out_stands = state >= 2;
            const int z = Sampler::zeros(span_.chrom, a + ref_.start);
            if (!out_stands && (!sampler || z < sampler->least())) return;
            const int sort = sampler ? sort_of(state, a, b) : 0;
            if (sampler) ++count[{sort, z}];
            if (out_stands || sampler->takes(sort, z)) place_.push_back({a, b, state, sort, z, gone});
        };
        for (const auto& [a, b] : window) {
            const auto next = std::partition_point(group.begin(), group.end(), [from = a](const Group& x) { return x.to < from; });
            bool unlike = false;
            for (auto x = next; x != group.end() && x->from <= b; ++x) unlike |= x->unlike;
            consider(unlike ? 3 : 2, a, b);
        }
        for (size_t i = 0, j; i < long_.size(); i = j) {  // no error makes a long deletion: two molecules that share one stand out
            int k[2] = {0, 0};
            for (j = i; j < long_.size() && long_[j].from == long_[i].from && long_[j].to == long_[i].to && long_[j].size == long_[i].size; ++j) ++k[long_[j].library];
            const double n[2] = {static_cast<double>(std::max(k[0], lib_[0].depth(long_[i].from))), static_cast<double>(std::max(k[1], lib_[1].depth(long_[i].from)))};
            if (k[0] + k[1] >= 2 && long_[i].to - long_[i].from <= kLongestPlace) consider(k[0] * n[1] > 4 * k[1] * n[0] || k[1] * n[0] > 4 * k[0] * n[1] ? 3 : 2, long_[i].from, long_[i].to, -long_[i].size);
        }
        if (sampler) {
            // the places at which nothing stands out, unless they are part of a window
            size_t w = 0;
            const auto is_part = [&](int a, int b) {
                while (w < window.size() && window[w].second < a) ++w;
                return w < window.size() && window[w].first <= b;
            };
            for (const Group& x : group)
                if (!x.stands_out && x.to - x.from <= kLongestPlace && !is_part(x.from, x.to)) consider(1, x.from, x.to);
            const auto has_gap = [&](int a, int b) {
                auto it = std::upper_bound(group.begin(), group.end(), b, [](int v, const Group& x) { return v < x.from; });
                for (int k = 0; k < 4 && it != group.begin(); ++k)
                    if ((--it)->to >= a) return true;
                return false;
            };
            for (int unit = 1; unit <= kLongestUnit; ++unit) {
                w = 0;
                each_repeat(unit, 0, last_, [&](int a, int b) {
                    if (b - a < kLeastCopies * unit || b - a > kLongestPlace) return;
                    for (int v = 1; v < unit; ++v) {
                        if (unit % v) continue;
                        bool shorter = true;
                        for (int g = a; g + v < b && shorter; ++g) shorter = code(g) == code(g + v);
                        if (shorter) return;
                    }
                    if (!is_part(a, b) && !has_gap(a, b)) consider(0, a, b);
                });
            }
            w = 0;
            each_lit(first_, last_, [&](int a, int b) {
                for (int g = a; g < b; ++g)
                    if (code(g) >= 0 && !repeats(g) && Sampler::zeros(span_.chrom, g + ref_.start) >= sampler->least() && !is_part(g, g + 1) && !has_gap(g, g + 1)) consider(0, g, g + 1);
            });
            sampler->add(count);
            std::erase_if(place_, [&](const Place& p) { return p.state < 2 && !sampler->takes(p.sort, p.zeros); });
        }
        std::sort(place_.begin(), place_.end(), [](const Place& a, const Place& b) { return std::tie(a.from, a.to) < std::tie(b.from, b.to); });
    }

    // The string that every molecule shows at every place it spans. A long deletion is told by those without it at one of its
    // ends, as those that have it tell where they jump: a read forward where it begins, one in reverse where it ends
    void show(Told& told) {
        std::vector<Shown> all;
        struct Piece {
            int p, q, n;
        };
        std::vector<Piece> piece;
        std::vector<std::pair<int, int>> jump, gap;  // long deletions of a read, and its other gaps
        std::vector<int32_t> far;                    // places of long deletions
        for (size_t i = 0; i < place_.size(); ++i)
            if (place_[i].gone) far.push_back(static_cast<int32_t>(i));
        const auto over = [](const std::vector<std::pair<int, int>>& of, int a, int b) { return std::find_if(of.begin(), of.end(), [&](const auto& x) { return x.first < b && x.second > a; }); };
        for (int l = 0; l < 2; ++l) {
            const Library& L = lib_[l];
            for (size_t i = 0; i < L.read.size(); ++i) {
                const Read& r = L.read[i];
                auto it = std::lower_bound(place_.begin(), place_.end(), r.from + kAnchor, [](const Place& x, int v) { return x.from < v; });
                const bool beside = std::any_of(far.begin(), far.end(), [&](int32_t x) { return place_[static_cast<size_t>(x)].from < r.to && place_[static_cast<size_t>(x)].to > r.from; });
                if (!beside && (it == place_.end() || it->from + kAnchor > r.to)) continue;
                piece.clear();
                jump.clear();
                gap.clear();
                walk(L, r, [&](int op, int p, int q, int n) {
                    if (aligned(op)) {
                        piece.push_back({p, q, n});
                    } else if (op == BAM_CDEL && n > 50 && p > 0 && p + n < width_) {
                        const auto [a, b] = slide(true, p, n, nullptr);
                        (is_large(true, n, a, b) ? jump : gap).push_back({p, p + n});
                    } else if (op == BAM_CDEL || op == BAM_CINS) {
                        gap.push_back({p - 1, p + (op == BAM_CDEL ? n : 0) + 1});
                    }
                });
                if (piece.empty()) continue;
                size_t k = 0;
                const auto tell = [&](size_t place, int a, int b) {  // the bases between a and b
                    while (k + 1 < piece.size() && piece[k + 1].p < a) ++k;  // the last piece that begins before the place
                    if (piece[k].p >= a) return;
                    const int begin = piece[k].q + std::min(piece[k].n, a - piece[k].p);
                    size_t e = k;
                    while (e < piece.size() && piece[e].p + piece[e].n <= b) ++e;  // the first that goes on behind it
                    if (e == piece.size()) return;
                    const int end = piece[e].q + std::max(0, b - piece[e].p);
                    if (end >= begin) all.push_back({static_cast<int32_t>(place), static_cast<uint8_t>(l), r.name, static_cast<int32_t>(i), begin, end});
                };
                for (; it != place_.end() && it->from + kAnchor <= r.to; ++it)
                    if (!it->gone && it->to + kAnchor <= r.to && over(jump, it->from, it->to) == jump.end()) tell(static_cast<size_t>(it - place_.begin()), it->from, it->to);
                for (const int32_t x : far) {
                    const Place& p = place_[static_cast<size_t>(x)];
                    const int slack = p.to - p.from - p.gone, at = r.reverse() ? p.to - slack : p.from;
                    const auto has = over(jump, p.from, p.to);
                    k = 0;
                    if (has != jump.end()) {
                        if (has->second - has->first == p.gone && r.from + kFar <= p.from && p.to + kFar <= r.to) tell(static_cast<size_t>(x), p.from, p.to);
                    } else if (r.from + kFar <= at && at + slack + kFar <= r.to && over(gap, at, at + slack + 1) == gap.end()) {
                        all.push_back({x, static_cast<uint8_t>(l), r.name, static_cast<int32_t>(i), -1, p.to - p.from - 1});
                    }
                }
            }
        }
        // of two mates the first of the pair comes first, whatever their order in the file or on the genome
        const auto second = [&](const Shown& x) { return lib_[x.library].read[static_cast<size_t>(x.read)].flag & BAM_FREAD2; };
        std::sort(all.begin(), all.end(), [&](const Shown& a, const Shown& b) { return std::make_tuple(a.place, a.library, a.name, second(a), a.read) < std::make_tuple(b.place, b.library, b.name, second(b), b.read); });
        for (size_t i = 0, j; i < all.size(); i = j) {
            // two reads of one molecule count once, and not at all if they disagree about the length
            std::vector<Shown> one;
            for (j = i; j < all.size() && all[j].place == all[i].place;) {
                Shown x = all[j++];
                bool agree = true;
                for (; j < all.size() && all[j].place == x.place && all[j].library == x.library && all[j].name == x.name; ++j) {
                    agree &= all[j].end - all[j].begin == x.end - x.begin;
                    x.mate = all[j].read;
                    x.mate_begin = all[j].begin;
                }
                if (agree) one.push_back(x);
            }
            const Place& p = place_[static_cast<size_t>(all[i].place)];
            Window w;
            if (tell_window(p, one, w)) told.window.push_back(std::move(w));
        }
    }

    bool tell_window(const Place& p, const std::vector<Shown>& one, Window& w) const {
        w.chrom = span_.chrom;
        w.from = p.from + ref_.start;
        w.to = p.to + ref_.start;
        w.before = ref_.text[static_cast<size_t>(p.from) - 1];
        w.stands_out = p.state >= 2;
        w.sort = p.sort;
        w.zeros = p.zeros;
        const std::string ref = ref_.text.substr(static_cast<size_t>(p.from), static_cast<size_t>(p.to - p.from));
        if (ref.find('N') != std::string::npos) return false;
        int block = -1;
        {  // the one that most of the molecules know
            std::map<int, int> known;
            for (const Shown& x : one) {
                const auto [a, b] = votes_of(x.name);
                int last = -1;
                for (const Vote* v = a; v != b; ++v) {
                    const int k = block_[static_cast<size_t>(v->site)], at = site_[static_cast<size_t>(v->site)];
                    if (k >= 0 && k != last && at >= p.from - 20000 && at < p.to + 20000) ++known[last = k];
                }
            }
            int most = 0;
            for (const auto& [b, n] : known)
                if (n > most) {
                    most = n;
                    block = b;
                }
        }
        if (block >= 0) w.block = (static_cast<int64_t>(span_.chrom) << 48) + ((span_.from / kTile) << 20) + block;
        std::map<std::string, std::vector<size_t>> who;
        std::vector<const Shown*> of;  // what each molecule is made from
        int n[2] = {0, 0};
        std::string s;
        for (const Shown& x : one) {
            const Library& L = lib_[x.library];
            const Read& r = L.read[static_cast<size_t>(x.read)];
            const Read* mate = x.mate >= 0 ? &L.read[static_cast<size_t>(x.mate)] : nullptr;
            const int length = x.end - x.begin;
            if (length > 3000) continue;
            s.assign(static_cast<size_t>(length), 'N');
            Molecule m;
            m.library = x.library;
            m.reverse = r.reverse();
            m.second = (r.flag & BAM_FREAD2) != 0;
            const int slack = p.to - p.from - p.gone, near = x.begin >= 0 ? p.from : r.reverse() ? p.to - slack : p.from;
            m.look = look_of(L, r, near, x.begin >= 0 ? p.to : near + slack);
            m.quality = static_cast<uint32_t>(w.quality.size());
            bool known = true;
            if (x.begin < 0) {
                s = ref;
                w.quality.insert(w.quality.end(), ref.size() + 2, 30 / 3);
            }
            for (int i = -1; i <= length && x.begin >= 0; ++i) {
                const auto at = [&](const Read& y, int q) -> std::pair<int, int> {
                    if (q < 0 || q >= y.length) return {4, 0};
                    return {base_of(y.shown[q]), quality_of(y.shown[q])};
                };
                auto [b, q] = at(r, x.begin + i);
                if (mate) {  // where they agree both would have to be wrong in the same way
                    const auto [b2, q2] = at(*mate, x.mate_begin + i);
                    if (b2 < 4) {
                        if (b2 == b) {
                            q = std::min(101, q + q2 + 5);
                        } else if (q2 > q) {
                            b = b2;
                            q = q2 - q;
                        } else {
                            q -= q2;
                        }
                    }
                }
                if (i >= 0 && i < length) {
                    known &= b < 4;
                    s[static_cast<size_t>(i)] = "ACGTN"[b];
                }
                w.quality.push_back(static_cast<uint8_t>(q / 3));
            }
            if (!known) {
                w.quality.resize(m.quality);
                continue;
            }
            if (block >= 0) {
                const auto [copy, votes] = label(x.name, block, p.from, p.to);
                m.copy = static_cast<uint8_t>(copy);
                m.votes = static_cast<uint8_t>(votes);
            }
            who[s].push_back(w.molecule.size());
            w.molecule.push_back(m);
            of.push_back(&x);
            ++n[x.library];
        }
        std::vector<const std::string*> common = {&ref};
        for (const auto& [t, v] : who)
            if (v.size() > 1 && t != ref) common.push_back(&t);
        for (const auto& [t, v] : who)
            for (size_t i : v) {
                const Shown& x = *of[i];
                const auto fits = [&](int read, int begin, const std::string& other) { return read >= 0 && fits_better(lib_[x.library], lib_[x.library].read[static_cast<size_t>(read)], begin, begin + x.end - x.begin, p, t, other); };
                if (x.begin < 0 || std::all_of(common.begin(), common.end(), [&](const std::string* o) { return *o == t || fits(x.read, x.begin, *o) || fits(x.mate, x.mate_begin, *o); })) continue;
                w.molecule[i].n = 0;
                --n[x.library];
            }
        if (n[0] < 4 || n[1] < 3) return false;
        w.text.push_back(ref);
        std::vector<std::pair<int, const std::string*>> order;
        for (const auto& [t, v] : who)
            if (t != ref) order.push_back({-static_cast<int>(v.size()), &t});
        std::stable_sort(order.begin(), order.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        for (const auto& [k, t] : order) {
            for (size_t i : who[*t]) w.molecule[i].text = static_cast<uint16_t>(w.text.size());
            w.text.push_back(*t);
        }
        std::erase_if(w.molecule, [](const Molecule& m) { return !m.n; });
        put_together(w);
        return w.text.size() < 65535;
    }

    // Aligners rather change some bases at the end of a read than open a gap there. So a read that ends soon behind the place
    // tells something only if all of its bases up to there fit what it shows better than what others show
    bool fits_better(const Library& L, const Read& r, int begin, int end, const Place& p, const std::string& own, const std::string& other) const {
        const int near = 2 * std::abs(static_cast<int>(own.size()) - static_cast<int>(other.size())) + kFar;
        for (const bool behind : {false, true}) {
            if ((behind ? r.to - p.to : p.from - r.from) >= near) continue;
            const int n = std::min(behind ? r.length - begin : end, end - begin + near);
            const std::string beside = beside_of(L, r, p, behind, n);
            int gain = 0;
            for (int i = 0; i < n; ++i) {
                const auto expected = [&](const std::string& s) {
                    const size_t k = static_cast<size_t>(i), m = s.size();
                    return k >= m ? beside[k - m] : s[behind ? k : m - 1 - k];
                };
                const uint8_t y = r.shown[behind ? begin + i : end - 1 - i];
                const char b = "ACGT."[base_of(y)];
                gain += quality_of(y) * ((b == expected(own)) - (b == expected(other)));
            }
            if (gain <= 0) return false;
        }
        return true;
    }
    // n bases that follow the place on the molecule, or go before it, from there on: those of the reference with the gaps of the
    // read, and behind its end those of the reference
    std::string beside_of(const Library& L, const Read& r, const Place& p, bool behind, int n) const {
        std::string s;
        const auto add = [&](int from, int to) {
            for (int g = std::max(from, behind ? p.to : 0); g < std::min(to, behind ? width_ : p.from); ++g) s += ref_.text[static_cast<size_t>(g)];
        };
        if (!behind) add(r.from - n, r.from);
        walk(L, r, [&](int op, int g, int q, int m) {
            if (aligned(op)) add(g, g + m);
            if (op == BAM_CINS && (behind ? g > p.to : g < p.from))
                for (int i = 0; i < m; ++i) s += "ACGT."[base_of(r.shown[q + i])];
        });
        if (behind) add(r.to, r.to + n);
        if (!behind) std::reverse(s.begin(), s.end());
        s.resize(static_cast<size_t>(n), '.');
        return s;
    }

    // Molecules in an order that does not depend on their names, those that are alike in everything as one. Where nothing
    // stands out and the window is one repeat or one base, of those that show the reference only the lowest quality tells,
    // and that beside the repeat
    static void put_together(Window& w) {
        const std::string& ref = w.text[0];
        const std::vector<Repeat> repeats = repeats_of(ref);
        const bool one_repeat = repeats.size() == 1 && repeats[0].from == 0 && repeats[0].to == static_cast<int>(ref.size());
        if (!w.stands_out && (ref.size() == 1 || one_repeat))
            for (Molecule& m : w.molecule) {
                if (m.text) continue;
                const auto q = w.quality.begin() + m.quality;
                const uint8_t beside = one_repeat ? std::min(q[0], q[1]) : uint8_t{255}, lowest = *std::min_element(q, q + static_cast<ptrdiff_t>(ref.size()) + 2);
                std::fill(q, q + static_cast<ptrdiff_t>(ref.size()) + 2, lowest);
                if (one_repeat) q[0] = q[1] = beside;
                m.second = 0;
            }
        const auto key = [](const Molecule& m) { return std::make_tuple(m.library, m.text, m.copy, m.votes, m.reverse, m.second, m.look); };
        const auto qualities = [&](const Molecule& m) { return std::string_view(reinterpret_cast<const char*>(&w.quality[m.quality]), w.text[m.text].size() + 2); };
        std::sort(w.molecule.begin(), w.molecule.end(), [&](const Molecule& a, const Molecule& b) { return key(a) != key(b) ? key(a) < key(b) : qualities(a) < qualities(b); });
        std::vector<Molecule> molecule;
        std::vector<uint8_t> quality;
        for (const Molecule& m : w.molecule) {
            const std::string_view q = qualities(m);
            if (!molecule.empty() && key(m) == key(molecule.back()) && std::equal(q.begin(), q.end(), quality.end() - static_cast<ptrdiff_t>(q.size()), [](char a, uint8_t b) { return static_cast<uint8_t>(a) == b; })) {
                molecule.back().n = static_cast<uint16_t>(molecule.back().n + m.n);
                continue;
            }
            molecule.push_back(m);
            molecule.back().quality = static_cast<uint32_t>(quality.size());
            quality.insert(quality.end(), q.begin(), q.end());
        }
        w.molecule.assign(molecule.begin(), molecule.end());
        w.quality.assign(quality.begin(), quality.end());
        w.molecule.shrink_to_fit();
        w.quality.shrink_to_fit();
    }

    void count_copies(Told& told) const {
        std::map<std::pair<int64_t, int>, std::array<int, 12>> bins;
        for (int l = 0; l < 2; ++l)
            for (const Read& r : lib_[l].read) {
                const int mid = r.middle;
                if (mid < first_ || mid >= last_) continue;
                const auto [a, b] = votes_of(r.name);
                std::map<int, int> n;
                for (const Vote* v = a; v != b; ++v)
                    if (block_[static_cast<size_t>(v->site)] >= 0) ++n[block_[static_cast<size_t>(v->site)]];
                int block = -1, most = 0;
                for (const auto& [k, m] : n)
                    if (m > most) {
                        most = m;
                        block = k;
                    }
                if (block < 0) continue;
                const auto [copy, votes] = label(r.name, block, mid, mid);
                if (copy) ++bins[{(mid + ref_.start) / 2000, block}][static_cast<size_t>(6 * l + (copy - 1) * 3 + votes)];
            }
        for (const auto& [key, n] : bins) told.bin.push_back({span_.chrom, key.first * 2000, (static_cast<int64_t>(span_.chrom) << 48) + ((span_.from / kTile) << 20) + key.second, n});
    }

    // Labels against what molecules show at the inherited sites. A site at which they agree no more than by chance has been
    // taken for inherited by mistake, or belongs to no phase block, and tells nothing about labels
    void check_labels(Told& told) const {
        std::vector<Labels> at(site_.size());
        for (const Vote& v : vote_) {
            const size_t s = static_cast<size_t>(v.site);
            const int g = site_[s];
            if (!v.sure || block_[s] < 0 || g < first_ || g >= last_) continue;
            const auto [copy, votes] = label(v.name, block_[s], g, g + 1);
            if (copy) ++(copy == ((v.side ^ phase_[s]) ? 1 : 2) ? at[s].right : at[s].wrong)[votes];
        }
        for (const Labels& x : at) {
            const auto right = static_cast<double>(x.right[0] + x.right[1] + x.right[2]), wrong = static_cast<double>(x.wrong[0] + x.wrong[1] + x.wrong[2]);
            if (right * std::log(.98) + wrong * std::log(.02) < (right + wrong) * std::log(.5)) continue;
            for (int v = 0; v < 3; ++v) {
                told.labels.right[v] += x.right[v];
                told.labels.wrong[v] += x.wrong[v];
            }
        }
    }
};

// The intervals in tiles that end at multiples of their length; small ones that lie near each other share one
inline std::vector<Span> tiles_of(const std::vector<std::vector<Interval>>& asked) {
    std::vector<Span> out;
    for (size_t c = 0; c < asked.size(); ++c)
        for (const Interval& r : asked[c])
            for (int64_t s = r.start, e; s < r.end; s = e) {
                e = std::min(r.end, (s / kTile + 1) * kTile);
                if (!out.empty() && out.back().chrom == static_cast<int>(c) && out.back().from / kTile == s / kTile)
                    out.back().to = e;
                else
                    out.push_back({static_cast<int>(c), s, e});
            }
    return out;
}

class Reader {
  public:
    // asked: for every chromosome the intervals that are to be looked at, in order and apart from each other
    Reader(std::string tumour, std::string normal, std::string fasta, std::vector<std::vector<Interval>> asked, const Known& known, int threads)
        : tumour_(std::move(tumour)), normal_(std::move(normal)), fasta_(std::move(fasta)), asked_(std::move(asked)), known_(known), threads_(std::max(1, threads)), tile_(tiles_of(asked_)), opened_{Alignments(tumour_, fasta_), Alignments(normal_, fasta_)} {}

    std::vector<Bin> bins;
    Labels labels;
    bool complete = true;  // whether the sample holds every window that stands out

    // The windows that the model learns from, each with its weight, and as long as they are not too many all others that
    // stand out, with weight 0
    std::vector<Window> sample() {
        Sampler sampler;
        std::vector<Window> out;
        std::mutex guard;
        size_t limit = 2 * kKept;
        const auto taken = [&](const Window& w) { return sampler.takes(w.sort, w.zeros); };
        const auto tidy = [&] {
            size_t standing = 0;
            for (const Window& w : out) standing += w.stands_out;
            complete = complete && standing <= kKept;
            out.erase(std::remove_if(out.begin(), out.end(), [&](const Window& w) { return !taken(w) && !(complete && w.stands_out); }), out.end());
        };
        each_tile([&](Worker& w, const Span& s) {
            Told t;
            Tile(s, asked_[static_cast<size_t>(s.chrom)], known_, w, memory_).tell(&sampler, t);
            const std::scoped_lock lock(guard);
            for (Window& x : t.window)
                if (taken(x) || (complete && x.stands_out)) out.push_back(std::move(x));
            bins.insert(bins.end(), t.bin.begin(), t.bin.end());
            for (int v = 0; v < 3; ++v) {
                labels.right[v] += t.labels.right[v];
                labels.wrong[v] += t.labels.wrong[v];
            }
            if (out.size() > limit) {
                tidy();
                limit = std::max(2 * kKept, 2 * out.size());
            }
        });
        tidy();
        for (Window& w : out)
            if (taken(w)) w.weight = std::ldexp(1.0, sampler.need(w.sort));
        std::sort(out.begin(), out.end(), [](const Window& a, const Window& b) { return std::tie(a.chrom, a.from, a.to, a.stands_out) < std::tie(b.chrom, b.from, b.to, b.stands_out); });
        std::sort(bins.begin(), bins.end(), [](const Bin& a, const Bin& b) { return std::tie(a.chrom, a.at, a.block) < std::tie(b.chrom, b.at, b.block); });
        return out;
    }

    // every window that stands out, tile by tile
    template <class F>
    void read_again(F&& use) {
        each_tile([&](Worker& w, const Span& s) {
            Told t;
            Tile(s, asked_[static_cast<size_t>(s.chrom)], known_, w, memory_).tell(nullptr, t);
            use(t.window);
        });
    }

  private:
    static constexpr size_t kKept = 60000;
    std::string tumour_, normal_, fasta_;
    std::vector<std::vector<Interval>> asked_;
    const Known& known_;
    int threads_;
    std::vector<Span> tile_;
    Alignments opened_[2];
    Blocks memory_;

    template <class F>
    void each_tile(F&& body) {
        std::string failure;
        NOISE_OMP(omp parallel num_threads(threads_)) {
            std::unique_ptr<Worker> w;
            bool ok = true;
            const auto guarded = [&](auto&& f) {
                try {
                    f();
                } catch (const std::exception& e) {
                    ok = false;
                    NOISE_OMP(omp critical(gap_failure))
                    if (failure.empty()) failure = e.what();
                }
            };
            guarded([&] { w = std::make_unique<Worker>(tumour_, normal_, fasta_, opened_); });
            NOISE_OMP(omp for schedule(dynamic, 1))
            for (int64_t i = 0; i < static_cast<int64_t>(tile_.size()); ++i)
                if (ok) guarded([&] { body(*w, tile_[static_cast<size_t>(i)]); });
        }
        if (!failure.empty()) throw std::runtime_error(failure);
    }
};

}  // namespace solvus::gap
