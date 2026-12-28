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
constexpr int kLongestGap = 900;                   // bases of a gap in unique sequence: what is longer does not fit a tile with its margins
constexpr int kBeside = 10;                        // gaps and changed bases so near to a window belong to it
constexpr int kLeastMapping = 5;                   // mapping quality of the reads that are looked at
constexpr int kLooks = 8 * 4 * 5;  // differences from the reference nearby, bases to the end of the alignment, sureness of the mapping
constexpr int kElsewhere = 7;
constexpr int kQualityLevels = 34;  // three phred units each; two mates that agree add theirs up

struct Molecule {
    uint16_t text = 0;         // which of the window's strings it shows
    uint8_t library = 0;       // tumour or normal
    uint8_t copy = 0;          // of the chromosome: one or two as the phase block numbers them, 0: not known
    uint8_t reverse = 0, votes = 0, look = 0;  // strand; how clearly its bases name the copy, 0 to 2; one of kLooks
    uint8_t second = 0;        // the second mate of its pair
    uint8_t inside = 0;        // whether it starts among bases that stand there twice with a long gap: it may be from either copy
    int n = 1;                 // how many independent molecules are alike, in the same units as site depth
    uint32_t quality = 0;  // where its qualities begin in the window's array: one for each base and one more on either side
};
struct Window {
    int chrom = 0;
    int64_t from = 0, to = 0;
    char before = 'N';                 // the base in front of it
    bool stands_out = false;
    int sort = 0, zeros = 0;           // see Sampler
    uint8_t elsewhere = 0;             // how much is mapped here that may belong elsewhere, one of kElsewhere levels
    bool long_gap = false;             // whether it is about a long gap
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

struct Alike {  // molecules at a base of which the same is known: library, copy (0: none), how sure that is, quality in steps
                // of five, and whether they show the changed base
    uint16_t library : 1, copy : 2, sure : 2, quality : 3, changed : 1, n : 7;
};
constexpr int kQualities = 8;

struct Told {  // of one tile
    std::vector<Window> window;
    std::vector<Bin> bin;
    Labels labels;
    std::vector<std::pair<size_t, std::vector<Alike>>> base;     // of doubtful bases, by their number
    std::array<std::array<int64_t, 2>, kQualities> at_sites{};  // bases read at inherited sites, by quality: one of the two there, or a third
    std::array<std::array<int64_t, kWays + 1>, 2> gone{};  // long deletions, those that end like introns second, by the ways to write them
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
    Tile(const Span& span, const std::vector<Interval>& asked, const Known& known, const Known& doubtful, Worker& w, Blocks& memory) : span_(span), chrom_(asked[0].chrom), asked_(asked), known_(known), doubtful_(doubtful), memory_(memory) {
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
            count_at_bases(told);
            told.at_sites = at_sites_;
            count_introns(told);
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
        std::vector<int32_t> unplaced;               // at every position: reads that the aligner could as well have put elsewhere
        std::vector<Blocks::Block> block, large;     // where the bases are; of reads longer than a block
        size_t used = Blocks::kSize;                 // of the last block
        std::vector<uint32_t> cigar;
        std::vector<int32_t> odd;                    // where reads differ from the reference, read by read
        std::vector<std::array<int, 5>> shown;  // at every position: molecules with each base, and with none
        int depth(int g) const {
            const auto& k = shown[static_cast<size_t>(g)];
            return k[0] + k[1] + k[2] + k[3] + k[4];
        }
    };
    struct Vote {  // of a molecule at an inherited site
        uint64_t name;
        int32_t site;
        uint8_t side, sure, normal;  // which of the two bases; whether it was read without doubt; library
        float left = 0, right = 0;  // log odds that the molecule is from the first copy here, by the sites up to this one and by those from it on
    };
    struct Seen {
        int32_t from, to, size;  // places where the gap could stand, bases added or lost
        int library;
    };
    // A long gap that molecules share: they leave the reference at one place and go on at another, with other bases in between
    struct Joint {
        int from, to, gone;  // where the gap could stand and mean the same, the bases that are gone included, and how many these are
        std::string in;      // the bases that came in, for the left-most place
        int n[2] = {0, 0};   // reads of either library that show it
        int first = from, last = to;  // the same as from and to, where bases that stand there twice may differ here and there
        int size() const { return static_cast<int>(in.size()) - gone; }
        int longest() const { return std::max(static_cast<int>(in.size()), gone); }
        int leaves() const { return to - gone; }      // how far a read agrees with the reference that comes from the left
        int arrives() const { return from + gone; }  // and one that comes from the right
        int slop() const { return 2 + longest() / 25; }  // sequencers and aligners do not tell the length of a long gap more exactly
    };
    struct Place {
        int from, to, state, sort, zeros, joint = -1;  // joint: the long gap that the place is about
    };
    struct Shown {  // a read, or two of one molecule, over a place
        int32_t place;
        uint8_t library;
        uint64_t name;
        int32_t read, begin, end, mate = -1, mate_begin = 0;  // begin: at a long gap below zero, see tells
    };

    Span span_;
    std::string chrom_;
    const std::vector<Interval>& asked_;
    const Known &known_, &doubtful_;
    Blocks& memory_;
    decltype(Told::at_sites) at_sites_{};
    Reference ref_;
    int width_ = 0, first_ = 0, last_ = 0;
    std::vector<std::pair<int, int>> lit_;  // the parts of the tile that reads or intervals reach, and some more on either side
    Library lib_[2];
    std::vector<int32_t> site_;        // inherited sites: where the normal shows two bases
    std::vector<int8_t> site_base_;    // the one that is not the reference's
    std::vector<int> block_;           // of every site: phase block, -1: none
    std::vector<uint8_t> phase_;       // whether the reference's base is on the first copy
    std::vector<std::array<float, 2>> says_;  // by the base shown: log odds that the molecule is from the first copy
    static constexpr int kRounds = 5;
    double change_ = 1e-7;  // chance that a molecule's copy changes over, for every base
    int blocks_ = 0;
    std::vector<Vote> vote_;
    std::vector<Seen> seen_;
    std::vector<Joint> joint_;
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
    static size_t step_of(int quality) { return static_cast<size_t>(std::min(quality / 5, kQualities - 1)); }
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
        const bool strange = (f & BAM_FMUNMAP) || (b->core.mtid >= 0 && (b->core.mtid != b->core.tid || !(f & BAM_FREVERSE) == !(f & BAM_FMREVERSE) || std::llabs(static_cast<long long>(b->core.isize)) > 2000));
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
        L.unplaced.assign(static_cast<size_t>(width_) + 1, 0);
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
            if (b->core.qual < kLeastMapping) {
                ++L.unplaced[static_cast<size_t>(std::clamp<int64_t>(b->core.pos - ref_.start, 0, width_))];
                --L.unplaced[static_cast<size_t>(std::clamp<int64_t>(bam_endpos(b) - ref_.start, 0, width_))];
                continue;
            }
            if (b->core.l_qseq <= 0 || *bam_get_qual(b) == 0xff) continue;  // without qualities a read does not say how sure it is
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
            q.name = ((h ^ h >> 29) << 1) | static_cast<uint64_t>(l);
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
        std::partial_sum(L.unplaced.begin(), L.unplaced.end(), L.unplaced.begin());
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

    // a gap in unique sequence, or a copy beside its original, is no change of a repeat: molecules need not reach from one side of
    // it to the other to tell it, for they show where they leave or come back
    static bool is_long(int n, int from, int to) { return n > 50 && to - from < 2 * n; }

    // from `at` on so many bases are gone and others came in: written with as few as possible, and as far to the left
    Joint joint_of(int at, int gone, std::string in) const {
        const auto letter = [&](int g) { return ref_.text[static_cast<size_t>(g)]; };
        size_t skip = 0;
        while (gone > 0 && skip < in.size() && in[skip] == letter(at)) ++at, --gone, ++skip;
        in.erase(0, skip);
        while (gone > 0 && !in.empty() && in.back() == letter(at + gone - 1)) --gone, in.pop_back();
        if (gone && !in.empty()) return {at, at + gone, gone, std::move(in)};
        std::vector<uint8_t> base(in.size());
        for (size_t k = 0; k < in.size(); ++k) base[k] = static_cast<uint8_t>(code_of(in[k]));
        const int n = gone + static_cast<int>(in.size());
        if (!n) return {at, at, 0, ""};
        const auto [from, to] = slide(gone > 0, at, n, base.data());
        std::string first;
        for (int g = from; g < at && first.size() < in.size(); ++g) first += letter(g);
        for (size_t k = 0; first.size() < in.size(); ++k) first += in[k];
        return {from, to, gone, std::move(first)};
    }
    static int code_of(char c) { return c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : 4; }

    void add_joint(const Joint& x, int library, int reads) {
        if (x.from <= 0 || x.to >= width_) return;
        auto y = std::find_if(joint_.begin(), joint_.end(), [&](const Joint& j) { return j.from == x.from && j.to == x.to && j.gone == x.gone && j.in == x.in; });
        if (y == joint_.end()) {
            y = joint_.insert(y, x);
            y->n[0] = y->n[1] = 0;
        }
        y->n[library] += reads;
    }

    struct Cut {  // a read that the aligner cut off
        int at, behind, library;
        size_t read;
        const uint8_t* near;  // the first base that was cut off
        int all;              // how many were
        bool told = false;    // whether a gap explains them
    };
    struct Base {  // of several reads that are cut off at one place and alike
        int base;
        float odds[2];  // against chance, if another base stands where it should come from, and if the same does
    };
    struct End {  // what follows where they are cut off
        int at, behind;
        std::vector<Base> says;
        std::vector<Cut*> of;
    };

    // A read that ends soon behind a gap is cut off there by the aligner. What was cut off fits the reference again: some bases
    // further on, if these are deleted; some bases back, if these stand there twice; right there, but only behind some bases of
    // its own, if these are inserted; or any of these behind other bases. Reads that are cut off at one place and show the same
    // bases there are read as one: all that they show has to fit, for bases from elsewhere may agree with the reference for a
    // while. Where two or more do, and one gap makes that a thousand times likelier than chance, however many were tried, and
    // than any other or none, they have that gap. What comes in may be longer than a read: then what follows from the left and
    // what goes before on the right are joined where they overlap. A read that is alone where it was cut off has a gap that
    // others have shown if that explains what follows there
    void lay_out_again() {
        std::vector<Cut> cut;
        for (int l = 0; l < 2; ++l)
            for (size_t i = 0; i < lib_[l].read.size(); ++i)
                for (int behind = 0; behind < 2; ++behind) {
                    const Read& r = lib_[l].read[i];
                    if (const int all = cut_off(lib_[l], r, behind); all >= kFar) cut.push_back({behind ? r.to : r.from, behind, l, i, r.shown + (behind ? r.length - all : all - 1), all});
                }
        std::sort(cut.begin(), cut.end(), [](const Cut& a, const Cut& b) { return std::tie(a.at, a.behind) < std::tie(b.at, b.behind); });
        std::vector<End> open;
        std::vector<Joint> found;  // gaps that are no long ones
        for (size_t i = 0, j; i < cut.size(); i = j) {
            for (j = i; j < cut.size() && cut[j].at == cut[i].at && cut[j].behind == cut[i].behind;) ++j;
            if (j - i < 2) continue;
            for (End& e : ends_of(cut.begin() + static_cast<ptrdiff_t>(i), cut.begin() + static_cast<ptrdiff_t>(j)))
                if (!explain(e, found)) open.push_back(std::move(e));
        }
        for (Cut& c : cut)
            for (const Joint& x : found) {
                if (c.told) break;
                if (c.at < (c.behind ? x.from : x.from + x.gone) || c.at > (c.behind ? x.to - x.gone : x.to)) continue;
                if (const Fits f = fits(c, x); f.with >= std::log(1000.) + std::max(0., f.without)) lay_out(c, x.gone, static_cast<int>(x.in.size()), c.all);
            }
        for (const End& a : open)
            if (a.behind)
                for (const End& b : open)
                    if (!b.behind && std::abs(a.at - b.at) <= 50) join(a, b);
    }
    static int cut_off(const Library& L, const Read& r, bool behind) {
        const uint32_t c = L.cigar[r.cigar + (behind ? r.n_cigar - 1 : 0)];
        return r.n_cigar > 1 && bam_cigar_op(c) == BAM_CSOFT_CLIP && !beyond_its_molecule(r, behind) ? static_cast<int>(bam_cigar_oplen(c)) : 0;
    }
    // What a read shows behind the far end of its own pair is not from the molecule: it is the adapter
    static bool beyond_its_molecule(const Read& r, bool behind) {
        return behind ? !r.reverse() && r.insert > 0 && r.to >= r.from + r.insert - 3 : r.reverse() && r.insert < 0 && r.from <= r.to + r.insert + 3;
    }

    // Reads that are cut off at one place, those together that show the same bases there
    template <class I>
    static std::vector<End> ends_of(I first, I last) {
        const int way = first->behind ? 1 : -1;
        std::sort(first, last, [&](const Cut& a, const Cut& b) {  // longer ones first, then by what they show
            if (a.all != b.all) return a.all > b.all;
            for (int d = 0; d < a.all; ++d)
                if (a.near[way * d] != b.near[way * d]) return a.near[way * d] < b.near[way * d];
            return a.library < b.library;
        });
        struct Alike {
            std::vector<std::array<int, 4>> weight;  // of each base, nearest first
            std::vector<Cut*> of;
        };
        std::vector<Alike> alike;
        for (I c = first; c != last; ++c) {
            const int n = std::min(c->all, 2 * kLongestGap);
            auto a = std::find_if(alike.begin(), alike.end(), [&](const Alike& x) {
                int64_t yes = 0, all = 0;
                for (int d = 0; d < n; ++d) {
                    const int b = base_of(c->near[way * d]), q = quality_of(c->near[way * d]) + 1;
                    if (b > 3) continue;
                    const auto& w = x.weight[static_cast<size_t>(d)];
                    yes += w[static_cast<size_t>(b)] == *std::max_element(w.begin(), w.end()) ? q : 0;
                    all += q;
                }
                return 10 * yes >= 9 * all;
            });
            if (a == alike.end()) {
                if (alike.size() == 32) continue;
                alike.push_back({std::vector<std::array<int, 4>>(static_cast<size_t>(n)), {}});
                a = alike.end() - 1;
            }
            for (int d = 0; d < n; ++d)
                if (const int b = base_of(c->near[way * d]); b < 4) a->weight[static_cast<size_t>(d)][static_cast<size_t>(b)] += quality_of(c->near[way * d]) + 1;
            a->of.push_back(&*c);
        }
        std::vector<End> out;
        for (Alike& a : alike) {
            if (a.of.size() < 2) continue;
            End e{first->at, first->behind, {}, std::move(a.of)};
            for (const auto& w : a.weight) {
                const auto most = std::max_element(w.begin(), w.end());
                const double wrong = std::clamp(std::pow(10., -.1 * (2 * *most - std::accumulate(w.begin(), w.end(), 0))), 1e-3, .7);
                e.says.push_back({static_cast<int>(most - w.begin()), {static_cast<float>(std::log(4 * wrong / 3)), static_cast<float>(std::log(4 * (1 - wrong)))}});
            }
            out.push_back(std::move(e));
        }
        return out;
    }

    // Whether one gap explains all that follows at an end. Along every diagonal of what follows against the reference: from
    // which base on they agree, and how much better than by chance
    bool explain(const End& e, std::vector<Joint>& found) {
        const float kThousand = static_cast<float>(std::log(1000.));
        const int n = static_cast<int>(e.says.size()), p = e.at, kMost = std::max(kLongestGap, n - kFar);
        struct Fit {
            float gain = -1e9f;
            int diagonal = 0, own = 0, end = 0;  // the bases from `own` to `end` agree
        } best, second;
        const float shifted = static_cast<float>(std::log(3. * 2 * kLongestGap)), after = static_cast<float>(std::log(static_cast<double>(n)));  // how many gaps were tried
        for (int diagonal = -kMost; diagonal <= kLongestGap; ++diagonal) {
            Fit here;
            const auto take = [&](float sum, int own, int end) {
                const int moved = own + diagonal;  // bases that are gone, or that stand there twice
                if (std::abs(moved) > kLongestGap || end - own < kFar) return;
                const float price = !diagonal && !own ? 0 : !moved ? std::log(3.f) + after : own ? shifted + after : shifted;
                sum -= price + (end < n ? kThousand : 0);  // something else follows: that is rare, too
                if (sum > here.gain) here = {sum, diagonal, own, end};
            };
            const int g0 = e.behind ? p + diagonal : p - 1 - diagonal, way = e.behind ? 1 : -1;
            float free = 0, whole = 0, back = 0, best_free = 0, best_whole = 0, best_back = 0;
            int from = 0, best_from = 0, end_free = 0, end_whole = 0, end_back = 0;
            const int enters = std::max(0, e.behind ? -g0 : g0 - width_ + 1), stops = std::min(n, e.behind ? width_ - g0 : g0 + 1);  // the bases that lie within the tile
            for (int d = enters; d < stops; ++d) {
                const int c = code(g0 + way * d);
                const Base& x = e.says[static_cast<size_t>(d)];
                const float gain = c >= 0 ? x.odds[x.base == c] : 0;
                if (free <= 0) {
                    free = 0;
                    from = d;
                }
                free += gain;
                whole += gain;
                if (free > best_free) best_free = free, best_from = from, end_free = d + 1;
                if (whole > best_whole) best_whole = whole, end_whole = d + 1;
                if (d >= -diagonal && diagonal < 0) {
                    back += gain;
                    if (back > best_back) best_back = back, end_back = d + 1;
                }
            }
            if (stops > enters) {
                take(best_free, best_from, end_free);
                take(free, from, stops);
            }
            if (!enters && stops > 0) {
                take(best_whole, 0, end_whole);
                take(whole, 0, stops);
            }
            if (diagonal < 0 && enters <= -diagonal && stops > -diagonal) {
                take(best_back, -diagonal, end_back);
                take(back, -diagonal, stops);
            }
            if (here.gain > best.gain) std::swap(here, best);
            if (here.gain > second.gain) second = here;
        }
        if (!best.diagonal || best.gain < kThousand + std::max(0.f, second.gain)) return false;
        const int moved = best.own + best.diagonal, gone = std::max(0, moved), twice = std::max(0, -moved);
        std::string own, in;
        for (int d = 0; d < best.own; ++d) own += "ACGT"[e.says[static_cast<size_t>(d)].base];
        if (e.behind) {
            in = own + ref_.text.substr(static_cast<size_t>(p - twice), static_cast<size_t>(twice));
        } else {
            std::reverse(own.begin(), own.end());
            in = ref_.text.substr(static_cast<size_t>(p), static_cast<size_t>(twice)) + own;
        }
        const Joint x = joint_of(e.behind ? p : p - gone, gone, in);
        if (is_long(x.longest(), x.from, x.to)) {
            for (Cut* c : e.of) {
                add_joint(x, c->library, 1);
                c->told = true;
            }
            return true;
        }
        found.push_back(x);
        for (Cut* c : e.of) lay_out(*c, gone, static_cast<int>(in.size()), best.end);
        return true;
    }

    // what was cut off, laid out behind so many bases that are gone and behind its own first ones, which came in; the rest of
    // it, from `end` on, stays cut off
    void lay_out(Cut& c, int gone, int added, int end) {
        const int fits = std::min(c.all, end) - added, rest = c.all - added - fits;
        if (fits < kFar || fits > gone + added + kFar) return;  // with so many bases behind it the aligner would have found the gap itself, if there were one
        c.told = true;
        Library& L = lib_[c.library];
        Read& r = L.read[c.read];
        std::vector<uint32_t> ops(L.cigar.begin() + r.cigar, L.cigar.begin() + r.cigar + r.n_cigar);
        if (c.behind) std::reverse(ops.begin(), ops.end());
        ops.erase(ops.begin());
        if (added) ops.insert(ops.begin(), bam_cigar_gen(static_cast<uint32_t>(added), BAM_CINS));
        if (gone) ops.insert(ops.begin(), bam_cigar_gen(static_cast<uint32_t>(gone), BAM_CDEL));
        ops.insert(ops.begin(), bam_cigar_gen(static_cast<uint32_t>(fits), BAM_CMATCH));
        if (rest) ops.insert(ops.begin(), bam_cigar_gen(static_cast<uint32_t>(rest), BAM_CSOFT_CLIP));
        if (c.behind) std::reverse(ops.begin(), ops.end());
        r.cigar = static_cast<uint32_t>(L.cigar.size());
        r.n_cigar = static_cast<uint32_t>(ops.size());
        L.cigar.insert(L.cigar.end(), ops.begin(), ops.end());
        (c.behind ? r.to : r.from) += (c.behind ? 1 : -1) * (gone + fits);
    }

    // How much better than chance what was cut off fits a molecule with the gap, and one without it
    struct Fits {
        double with = 0, without = 0;
    };
    Fits fits(const Cut& c, const Joint& x) const {
        Fits f;
        const int added = static_cast<int>(x.in.size());
        // the base that a molecule with the gap has so far behind the place where this one is cut off, and that of the reference
        const auto with = [&](int d) {
            const int g = c.behind ? c.at + d : c.at - 1 - d + added - x.gone;  // counted from the side before the gap
            return g < 0 ? -1 : g < x.from ? code(g) : g < x.from + added ? code_of(x.in[static_cast<size_t>(g - x.from)]) : g - added + x.gone < width_ ? code(g - added + x.gone) : -1;
        };
        const auto without = [&](int d) {
            const int g = c.behind ? c.at + d : c.at - 1 - d;
            return g >= 0 && g < width_ ? code(g) : -1;
        };
        for (int d = 0; d < std::min(c.all, 2 * kLongestGap); ++d) {
            const uint8_t y = c.near[c.behind ? d : -d];
            const int b = base_of(y), a = with(d), o = without(d);
            if (b > 3) continue;
            const double e = std::clamp(std::pow(10., -.1 * quality_of(y)), 1e-3, .7), right = std::log(4 * (1 - e)), wrong = std::log(4 * e / 3);
            if (a >= 0 && a < 4) f.with += a == b ? right : wrong;
            if (o >= 0) f.without += o == b ? right : wrong;
        }
        return f;
    }

    // Two ends at one place that nothing explains: bases came in that no read holds as a whole, if what follows from the left
    // overlaps what goes before on the right
    void join(const End& a, const End& b) {
        const int n = static_cast<int>(a.says.size()), m = static_cast<int>(b.says.size());
        float best = 0, second = 0;
        int overlap = 0;
        for (int o = kFar; o <= std::min(n, m); ++o) {
            float sum = 0;
            for (int k = 0; k < o; ++k) {
                const Base &x = a.says[static_cast<size_t>(n - o + k)], &y = b.says[static_cast<size_t>(m - 1 - k)];
                sum += x.base == y.base ? std::min(x.odds[1], y.odds[1]) : std::max(x.odds[0], y.odds[0]);
            }
            if (sum > best) {
                second = best;
                best = sum;
                overlap = o;
            } else {
                second = std::max(second, sum);
            }
        }
        if (!overlap || best - std::log(static_cast<float>(std::min(n, m))) < std::log(1000.f) + second) return;
        std::string in = a.at > b.at ? ref_.text.substr(static_cast<size_t>(b.at), static_cast<size_t>(a.at - b.at)) : "";
        for (const Base& x : a.says) in += "ACGT"[x.base];
        for (int k = m - 1 - overlap; k >= 0; --k) in += "ACGT"[b.says[static_cast<size_t>(k)].base];
        const Joint x = joint_of(std::min(a.at, b.at), std::max(0, b.at - a.at), in);
        if (static_cast<int>(x.in.size()) > kLongestGap || !is_long(x.longest(), x.from, x.to)) return;
        for (const End* e : {&a, &b})
            for (const Cut* c : e->of) add_joint(x, c->library, 1);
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
                    if (beyond_its_molecule(r, !before)) return;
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
                if (code(g) >= 0) L.shown[static_cast<size_t>(g)][static_cast<size_t>(code(g))] += all;
            }
        });
    }

    // A change that a tenth of a library's molecules show, three at the least, is an allele, and an inherited one if the
    // normal shows it at all. It says nothing against the molecules that carry it; nor does a known variant
    void forget_what_is_inherited() {
        std::vector<std::array<int, 2>> gaps(static_cast<size_t>(width_) + 1, {0, 0});
        for (size_t l = 0; l < 2; ++l)
            for (const Read& r : lib_[l].read)
                walk(lib_[l], r, [&](int op, int p, int, int) {
                    if ((op == BAM_CINS || op == BAM_CDEL) && p >= 0 && p <= width_) ++gaps[static_cast<size_t>(p)][l];
                });
        std::vector<char> allele(static_cast<size_t>(width_) + 1, 0);
        each_lit(0, width_, [&](int from, int to) {
            for (int g = from; g < to; ++g) {
                const auto at = static_cast<size_t>(g);
                const int depth[2] = {lib_[0].depth(g), lib_[1].depth(g)};
                const auto inherited = [&](int t, int n) { return n && ((t >= 3 && 10LL * t >= depth[0]) || (n >= 3 && 10LL * n >= depth[1])); };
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
        return look_of(L, r, a, b, r.from - r.cut_before, r.to + r.cut_after, std::min(a - r.from, r.to - 1 - b));
    }
    static uint8_t look_of(const Library& L, const Read& r, int a, int b, int first, int last, int end) {
        const auto from = L.odd.begin() + r.odd, to = from + r.n_odd;
        const auto between = [&](int x, int y) { return y > x ? static_cast<int>(std::lower_bound(from, to, y) - std::lower_bound(from, to, x)) : 0; };
        const int x = std::max(first, a - 512), y = std::min(last, b + 512);
        const double n = 1024.0 * (between(x, a) + between(b + 1, y)) / std::max(64, std::max(0, a - x) + std::max(0, y - b));
        int level = 0;  // none, up to 1, 2, 4, ...
        while (level < 7 && n > (level ? std::ldexp(.5, level) * 1.5 : 0.0)) ++level;
        return static_cast<uint8_t>(level + 8 * ((end < 4 ? 3 : end < 8 ? 2 : end < 16 ? 1 : 0) + 4 * (r.mapping >= 50 ? 0 : r.mapping >= 30 ? 1 : r.mapping >= 15 ? 2 : r.mapping ? 3 : 4)));
    }
    // At a long gap a molecule that shows it goes on or is cut off there because of it: neither the gap nor what was cut off are
    // differences, and the alignment does not end there by chance
    static uint8_t look_at(const Library& L, const Read& r, const Joint& j, bool shows) {
        const bool leaves = shows && std::abs(r.to - j.leaves()) <= kFar, arrives = shows && std::abs(r.from - j.arrives()) <= kFar;
        return look_of(L, r, j.from - 1, std::max(j.from, j.to), arrives ? r.from : r.from - r.cut_before, leaves ? r.to : r.to + r.cut_after, kFar + kAnchor + 1);
    }

    // Where the normal shows two bases, and which of them belong together: molecules that show several such sites link them
    void phase() {
        const Library& N = lib_[1];
        std::vector<int> gaps(static_cast<size_t>(width_), 0);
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
                if (n >= 6 && m >= 3 && same >= 3 && 4LL * m >= n && 4LL * m <= 3LL * n && 10LL * (same + m) >= 9LL * n && 5LL * k[4] <= n && 5LL * gaps[static_cast<size_t>(g)] <= n) {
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
                        const uint8_t sure = x >= kSure, side = b != code(*it);
                        const bool third = side && b != site_base_[static_cast<size_t>(s)];
                        if (b < 4) ++at_sites_[step_of(quality_of(x))][third];
                        if (x < kSeen || third) continue;
                        vote_.push_back({r.name, s, side, sure, static_cast<uint8_t>(l), 0, 0});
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
        weigh_sites();
    }

    // What a base at a site says about the copy that its molecule is from. All sites of the molecule together give the odds, and
    // with them is counted how often either copy shows either base here: a place where sequencers err is no inherited site and
    // says nothing. Along a molecule the copy may change over, since a tumour's chromosome has, or the block is wrong: how
    // often, is counted, too
    void weigh_sites() {
        const auto expected = [&](size_t s, size_t copy, size_t side) { return ((side ^ static_cast<size_t>(phase_[s])) == 1) == (copy == 0) ? .95 : .05; };
        says_.resize(site_.size());
        for (size_t s = 0; s < site_.size(); ++s)
            for (size_t x = 0; x < 2; ++x) says_[s][x] = static_cast<float>(std::log(expected(s, 0, x) / expected(s, 1, x)));
        std::vector<std::array<std::array<double, 2>, 2>> shown;  // by copy and base
        std::vector<std::array<double, 2>> tumour(site_.size(), {1, 1});  // its molecules of either copy: it may have lost one
        for (int round = 0;; ++round) {
            for (Vote& v : vote_) v.left = v.right = says_[static_cast<size_t>(v.site)][v.side];
            shown.assign(site_.size(), {});
            const auto had = tumour;
            tumour.assign(site_.size(), {1, 1});
            double changes = 1, length = 1e7;
            for (size_t i = 0, j; i < vote_.size(); i = j) {
                for (j = i; j < vote_.size() && vote_[j].name == vote_[i].name;) ++j;
                const auto same = [&](size_t a, int step) {  // the next site of the block on this side, or none
                    size_t b = a + static_cast<size_t>(step);
                    while (b >= i && b < j && block_[static_cast<size_t>(vote_[b].site)] != block_[static_cast<size_t>(vote_[a].site)]) b += static_cast<size_t>(step);
                    return b >= i && b < j ? b : j;
                };
                for (size_t k = i; k < j; ++k)
                    if (const size_t b = same(k, -1); b != j) vote_[k].left += carried(vote_[b].left, between(vote_[b], vote_[k]));
                for (size_t k = j; k-- > i;)
                    if (const size_t b = same(k, 1); b != j) vote_[k].right += carried(vote_[b].right, between(vote_[k], vote_[b]));
                if (round == kRounds) continue;
                for (size_t k = i; k < j; ++k) {
                    const auto s = static_cast<size_t>(vote_[k].site);
                    if (block_[s] < 0) continue;
                    const double beforehand = vote_[k].normal ? 0 : std::log(had[s][0] / had[s][1]);
                    const double first = 1 / (1 + std::exp(static_cast<double>(says_[s][vote_[k].side] - vote_[k].left - vote_[k].right) - beforehand));
                    shown[s][0][vote_[k].side] += first;
                    shown[s][1][vote_[k].side] += 1 - first;
                    if (!vote_[k].normal) {
                        tumour[s][0] += first;
                        tumour[s][1] += 1 - first;
                    }
                    if (const size_t b = same(k, 1); b != j) {
                        const double r = .5 * (1 - std::exp(-2 * change_ * between(vote_[k], vote_[b]))), t = std::tanh(.5 * static_cast<double>(vote_[k].left)) * std::tanh(.5 * static_cast<double>(vote_[b].right));
                        changes += r * (1 - t) / ((1 - r) * (1 + t) + r * (1 - t));
                        length += between(vote_[k], vote_[b]);
                    }
                }
            }
            if (round == kRounds) break;
            change_ = changes / length;
            for (size_t s = 0; s < site_.size(); ++s)
                for (size_t x = 0; x < 2; ++x) {
                    const auto p = [&](size_t copy) { return (shown[s][copy][x] + expected(s, copy, x)) / (shown[s][copy][0] + shown[s][copy][1] + 1); };
                    says_[s][x] = static_cast<float>(std::log(p(0) / p(1)));
                }
        }
    }
    double between(const Vote& a, const Vote& b) const { return site_[static_cast<size_t>(b.site)] - site_[static_cast<size_t>(a.site)]; }
    float carried(float odds, double distance) const { return static_cast<float>(2 * std::atanh(std::exp(-2 * change_ * distance) * std::tanh(.5 * static_cast<double>(odds)))); }
    std::pair<const Vote*, const Vote*> votes_of(uint64_t name) const {
        const auto e = std::equal_range(vote_.begin(), vote_.end(), Vote{name, 0, 0, 0, 0, 0, 0}, [](const Vote& a, const Vote& b) { return a.name < b.name; });
        return {vote_.data() + (e.first - vote_.begin()), vote_.data() + (e.second - vote_.begin())};
    }
    // The copy of the chromosome that a molecule comes from at [a, b), by the inherited sites on either side; how sure
    std::pair<int, int> label(uint64_t name, int block, int a, int b) const {
        const auto [begin, end] = votes_of(name);
        const auto at = [&](const Vote* v) { return site_[static_cast<size_t>(v->site)]; };
        const Vote* right = begin;
        while (right != end && at(right) < a - 1) ++right;
        const Vote* left = right;
        while (left != begin && block_[static_cast<size_t>((left - 1)->site)] != block) --left;
        while (right != end && (at(right) < b + 1 || block_[static_cast<size_t>(right->site)] != block)) ++right;
        double sum = 0;
        if (left != begin) sum += static_cast<double>(carried((left - 1)->left, a - at(left - 1)));
        if (right != end) sum += static_cast<double>(carried(right->right, at(right) - b));
        const double sure = std::abs(sum);
        if (sure < 1) return {0, 0};
        return {sum > 0 ? 1 : 2, sure < 3 ? 0 : sure < 6 ? 1 : 2};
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
    void find_gaps() {
        for (int l = 0; l < 2; ++l) {
            const Library& L = lib_[l];
            for (const Read& r : L.read)
                walk(L, r, [&](int op, int p, int q, int n) {
                    if (op != BAM_CDEL && op != BAM_CINS) return;
                    const bool gone = op == BAM_CDEL;
                    if (p <= 0 || p + (gone ? n : 0) >= width_) return;
                    const auto [a, b] = slide(gone, p, n, r.shown + q);
                    if (!is_long(n, a, b))
                        seen_.push_back({a, b, gone ? -n : n, l});
                    else if (n <= kLongestGap)
                        add_joint(joint_of(p, gone ? n : 0, gone ? "" : letters(r, q, n)), l, 1);
                });
        }
        std::sort(seen_.begin(), seen_.end(), [](const Seen& a, const Seen& b) { return std::tie(a.from, a.to, a.size, a.library) < std::tie(b.from, b.to, b.size, b.library); });
        // long gaps of about one size at about one place are one, the way that most reads tell it
        std::sort(joint_.begin(), joint_.end(), [](const Joint& a, const Joint& b) { return std::make_tuple(-a.n[0] - a.n[1], a.longest(), a.from, a.gone, std::string_view(a.in)) < std::make_tuple(-b.n[0] - b.n[1], b.longest(), b.from, b.gone, std::string_view(b.in)); });
        std::vector<Joint> apart;
        for (const Joint& x : joint_) {
            const auto one = std::find_if(apart.begin(), apart.end(), [&](const Joint& y) {
                return std::abs(x.gone - y.gone) <= y.slop() && std::abs(x.size() - y.size()) <= y.slop() && x.from <= y.to + y.slop() && y.from <= x.to + y.slop();
            });
            if (one == apart.end()) {
                apart.push_back(x);
                continue;
            }
            for (int l = 0; l < 2; ++l) one->n[l] += x.n[l];
        }
        joint_ = std::move(apart);
        for (Joint& x : joint_) widen(x);
        std::sort(joint_.begin(), joint_.end(), [](const Joint& a, const Joint& b) { return std::tie(a.from, a.to, a.gone, a.in) < std::tie(b.from, b.to, b.gone, b.in); });
    }

    // A copy may differ here and there from its original beside it: how far the two go on alike, on either side of where the gap
    // could stand
    void widen(Joint& x) const {
        x.first = x.from;
        x.last = x.to;
        const int added = static_cast<int>(x.in.size()), n = x.longest(), end = width_ + added;
        if (x.gone && added) return;
        const auto longer = [&](int g) { return g < x.from ? code(g) : g < x.from + added ? code_of(x.in[static_cast<size_t>(g - x.from)]) : code(g - added); };
        const auto follow = [&](int g, int way) {
            int reach = 0;
            for (int k = 1, sum = 0, most = 0; k <= kMargin && sum > most - 12 && g >= 0 && g + n < end; ++k, g += way) {
                sum += longer(g) >= 0 && longer(g) == longer(g + n) ? 1 : -3;
                if (sum > most) {
                    most = sum;
                    reach = k;
                }
            }
            return reach;
        };
        x.first -= follow(x.from - 1, -1);
        x.last += follow(x.to - x.gone, 1);
    }

    static std::string letters(const Read& r, int q, int n) {
        std::string s;
        for (int k = 0; k < n; ++k) s += "ACGTN"[base_of(r.shown[q + k])];
        return s;
    }
    void count_introns(Told& told) const {
        const auto count = [&](int from, int to, int size) {
            const int ways = to - from + size + 1;
            if (-size >= kLeastIntron && ways <= kWays && from >= first_ && from < last_) ++told.gone[ends_like_intron(ref_.text, from, to, -size)][static_cast<size_t>(ways)];
        };
        for (size_t i = 0; i < seen_.size(); ++i)
            if (!i || std::tie(seen_[i - 1].from, seen_[i - 1].size) != std::tie(seen_[i].from, seen_[i].size)) count(seen_[i].from, seen_[i].to, seen_[i].size);
        for (const Joint& x : joint_)
            if (x.in.empty()) count(x.from, x.to, -x.gone);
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
        const auto is_error = [&](int k, int l, int from) { return 5LL * k < std::max(8, lib_[l].depth(from)); };  // or may be one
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
                        yes = b != code(g) && n >= 3 && 10LL * n >= L.depth(g);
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
        const auto consider = [&](int state, int a, int b, int joint = -1) {
            if (a < 1 || b + 1 >= width_ || !is_ours(a, b)) return;
            const bool out_stands = state >= 2;
            const int z = Sampler::zeros(span_.chrom, a + ref_.start);
            if (!out_stands && (!sampler || z < sampler->least())) return;
            const int sort = sampler ? sort_of(state, a, b) : 0;
            if (sampler) ++count[{sort, z}];
            if (out_stands || sampler->takes(sort, z)) place_.push_back({a, b, state, sort, z, joint});
        };
        for (const auto& [a, b] : window) {
            const auto next = std::partition_point(group.begin(), group.end(), [from = a](const Group& x) { return x.to < from; });
            bool unlike = false;
            for (auto x = next; x != group.end() && x->from <= b; ++x) unlike |= x->unlike;
            consider(unlike ? 3 : 2, a, b);
        }
        for (size_t i = 0; i < joint_.size(); ++i) {  // no error makes a long gap: two molecules that share one stand out
            const Joint& x = joint_[i];
            if (x.n[0] + x.n[1] < 2 || x.to + kFar >= width_) continue;
            const double n[2] = {static_cast<double>(std::max(x.n[0], lib_[0].depth(x.from))), static_cast<double>(std::max(x.n[1], lib_[1].depth(x.from)))};
            consider(x.n[0] * n[1] > 4 * x.n[1] * n[0] || x.n[1] * n[0] > 4 * x.n[0] * n[1] ? 3 : 2, x.from, x.gone ? x.to : x.from, static_cast<int>(i));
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
        std::sort(place_.begin(), place_.end(), [](const Place& a, const Place& b) { return std::tie(a.from, a.to, a.joint) < std::tie(b.from, b.to, b.joint); });
    }

    // Whether a read shows a long gap (2), goes on without it (1), or does not tell (0). One that has bases on either side of
    // where the gap could stand tells by how many it has in between. Of the others those that go forward tell where the gap
    // begins and those in reverse where it ends, unless they are cut off there: then what was cut off tells. Where bases stand
    // twice because of the gap, a read that starts among them is from either copy with one chance in two. From the first it
    // goes on into the second and shows the gap (4), from the second it goes on as without the gap (3)
    int tells(const Library& L, const Read& r, const std::vector<std::pair<int, int>>& change, const Joint& x) const {
        const auto spans = [&](int from, int to) { return r.from + kFar <= from && to + kFar <= r.to; };
        const auto more = [&](int from, int to) {
            int sum = 0;
            for (const auto& [at, n] : change)
                if (at >= from - kFar && at <= to + kFar) sum += n;
            return sum;
        };
        if (spans(x.from, x.to) && std::abs(more(x.from, x.to) - x.size()) <= x.slop()) return 2;
        if (spans(x.first, x.last)) {
            const int sum = more(x.first, x.last);
            return std::abs(sum - x.size()) <= x.slop() ? 2 : std::abs(sum) <= x.slop() ? 1 : 0;
        }
        const int leaves = x.leaves(), arrives = x.arrives(), once = x.last - x.first - x.gone;  // bases that stand there twice with the one or without the other
        const bool from_outside = r.reverse() ? x.last + kFar <= r.to : r.from + kFar <= x.first;
        for (const bool behind : {false, true}) {
            const int all = cut_off(L, r, behind), at = behind ? r.to : r.from;
            if (all < kFar || std::abs(at - (behind ? leaves : arrives)) > kFar) continue;
            const Fits f = fits({at, behind, 0, 0, r.shown + (behind ? r.length - all : all - 1), all}, x);
            if (f.with >= std::log(1000.) + std::max(0., f.without)) return from_outside || x.gone || once < kFar ? 2 : 4;
        }
        const int at = r.reverse() ? arrives : leaves;
        if (r.from + kFar > at || at + kFar > r.to || std::any_of(change.begin(), change.end(), [&](const auto& c) { return c.first + std::max(0, -c.second) > at - kFar && c.first < at + kFar; })) return 0;
        return from_outside || once < kFar ? 1 : once >= 2 * x.longest() ? 0 : x.gone ? 1 : 3;
    }

    // The string that every molecule shows at every place it spans, and at long gaps whether it shows them
    void show(Told& told) {
        std::vector<Shown> all;
        struct Piece {
            int p, q, n;
        };
        std::vector<Piece> piece;
        std::vector<std::pair<int, int>> change, jump;  // every gap of a read and how many bases it adds; between which bases the long ones lie
        std::vector<int32_t> far;                       // places of long gaps
        for (size_t i = 0; i < place_.size(); ++i)
            if (place_[i].joint >= 0) far.push_back(static_cast<int32_t>(i));
        for (int l = 0; l < 2; ++l) {
            const Library& L = lib_[l];
            for (size_t i = 0; i < L.read.size(); ++i) {
                const Read& r = L.read[i];
                auto it = std::lower_bound(place_.begin(), place_.end(), r.from + kAnchor, [](const Place& x, int v) { return x.from < v; });
                const auto beside = [&](int32_t x) {
                    const Joint& j = joint_[static_cast<size_t>(place_[static_cast<size_t>(x)].joint)];
                    return j.from - kFar < r.to && j.to + kFar > r.from;
                };
                if ((it == place_.end() || it->from + kAnchor > r.to) && std::none_of(far.begin(), far.end(), beside)) continue;
                piece.clear();
                change.clear();
                jump.clear();
                walk(L, r, [&](int op, int p, int q, int n) {
                    if (aligned(op)) {
                        piece.push_back({p, q, n});
                    } else if (op == BAM_CDEL || op == BAM_CINS) {
                        const bool gone = op == BAM_CDEL;
                        change.push_back({p, gone ? -n : n});
                        if (n <= 50 || p <= 0 || p + (gone ? n : 0) >= width_) return;
                        const auto [a, b] = slide(gone, p, n, r.shown + q);
                        if (is_long(n, a, b)) jump.push_back({p - !gone, p + (gone ? n : 1)});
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
                    if (it->joint < 0 && it->to + kAnchor <= r.to && std::none_of(jump.begin(), jump.end(), [&](const auto& x) { return x.first < it->to && x.second > it->from; })) tell(static_cast<size_t>(it - place_.begin()), it->from, it->to);
                for (const int32_t x : far) {
                    if (!beside(x)) continue;
                    const Place& p = place_[static_cast<size_t>(x)];
                    const Joint& j = joint_[static_cast<size_t>(p.joint)];
                    if (const int yes = tells(L, r, change, j)) all.push_back({x, static_cast<uint8_t>(l), r.name, static_cast<int32_t>(i), -yes, p.to - p.from + (yes % 2 ? 0 : j.size()) - yes});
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
                    if (x.begin < 0) {  // at a long gap; see tells
                        const Shown& y = all[j];
                        const auto shows = [](const Shown& s) { return s.begin % 2 == 0; };
                        const auto sure = [](const Shown& s) { return s.begin >= -2; };
                        agree &= shows(x) == shows(y) || !sure(shows(x) ? y : x);
                        if (std::make_pair(shows(y), sure(y)) > std::make_pair(shows(x), sure(x))) x = y;
                        continue;
                    }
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

    // The phase block that most of these molecules know near [from, to), or -1
    template <class It>
    int known_block(It begin, It end, int from, int to) const {
        std::map<int, int> known;
        for (It x = begin; x != end; ++x) {
            const auto [a, b] = votes_of(x->name);
            int last = -1;
            for (const Vote* v = a; v != b; ++v) {
                const int k = block_[static_cast<size_t>(v->site)], at = site_[static_cast<size_t>(v->site)];
                if (k >= 0 && k != last && at >= from - 20000 && at < to + 20000) ++known[last = k];
            }
        }
        int most = 0, block = -1;
        for (const auto& [b, n] : known)
            if (n > most) {
                most = n;
                block = b;
            }
        return block;
    }

    // Molecules at the bases that may be new: from which copy, and whether they show the base. Of two mates the surer one
    void count_at_bases(Told& told) const {
        const auto first = std::lower_bound(doubtful_.begin(), doubtful_.end(), known_key(span_.chrom, ref_.start + first_, 0)), last = std::lower_bound(first, doubtful_.end(), known_key(span_.chrom, ref_.start + last_, 0));
        if (first == last) return;
        std::vector<int> at;
        for (auto it = first; it != last; ++it) at.push_back(static_cast<int>(static_cast<int64_t>((*it & ((uint64_t{1} << 40) - 1)) >> 2) - ref_.start));
        struct One {
            uint64_t name;
            uint32_t of;
            uint8_t library, base, quality;
        };
        std::vector<One> one;
        for (int l = 0; l < 2; ++l)
            for (const Read& r : lib_[l].read) {
                auto it = std::lower_bound(at.begin(), at.end(), r.from);
                if (it == at.end() || *it >= r.to) continue;
                walk(lib_[l], r, [&](int op, int p, int q, int n) {
                    if (!aligned(op)) return;
                    while (it != at.end() && *it < p) ++it;
                    for (; it != at.end() && *it < p + n; ++it) {
                        const uint8_t x = r.shown[q + *it - p];
                        one.push_back({r.name, static_cast<uint32_t>(it - at.begin()), static_cast<uint8_t>(l), static_cast<uint8_t>(base_of(x)), static_cast<uint8_t>(quality_of(x))});
                    }
                });
            }
        std::sort(one.begin(), one.end(), [](const One& a, const One& b) { return std::tie(a.of, a.library, a.name, b.quality, a.base) < std::tie(b.of, b.library, b.name, a.quality, b.base); });
        for (size_t i = 0, j; i < one.size(); i = j) {
            for (j = i; j < one.size() && one[j].of == one[i].of;) ++j;
            const int g = at[one[i].of], changed = static_cast<int>(*(first + one[i].of) & 3);
            const int block = known_block(one.begin() + static_cast<ptrdiff_t>(i), one.begin() + static_cast<ptrdiff_t>(j), g, g + 1);
            if (block < 0) continue;
            std::map<std::array<int, 5>, int> alike;
            for (size_t k = i; k < j; ++k) {
                const One& x = one[k];
                if ((k > i && one[k - 1].library == x.library && one[k - 1].name == x.name) || (x.base != code(g) && x.base != changed)) continue;
                const auto [copy, votes] = label(x.name, block, g, g + 1);
                ++alike[{x.library, copy, votes, static_cast<int>(step_of(x.quality)), x.base == changed}];
            }
            std::vector<Alike> n;
            for (auto [x, left] : alike)
                for (; left > 0; left -= 127) n.push_back({static_cast<uint16_t>(x[0]), static_cast<uint16_t>(x[1]), static_cast<uint16_t>(x[2]), static_cast<uint16_t>(x[3]), static_cast<uint16_t>(x[4]), static_cast<uint16_t>(std::min(left, 127))});
            told.base.push_back({static_cast<size_t>(first - doubtful_.begin()) + one[i].of, std::move(n)});
        }
    }

    // How many reads belong to no one place for each that does: none, up to a thirty-second, an eighth, a half, two, eight, more
    int elsewhere(int g) const {
        const int none = lib_[0].unplaced[static_cast<size_t>(g)] + lib_[1].unplaced[static_cast<size_t>(g)], one = lib_[0].depth(g) + lib_[1].depth(g);
        int level = none > 0;
        for (double most = one / 32.; level && level < kElsewhere - 1 && none > most; most *= 4) ++level;
        return level;
    }
    bool tell_window(const Place& p, const std::vector<Shown>& one, Window& w) const {
        w.chrom = span_.chrom;
        w.from = p.from + ref_.start;
        w.to = p.to + ref_.start;
        w.before = ref_.text[static_cast<size_t>(p.from) - 1];
        w.stands_out = p.state >= 2;
        w.sort = p.sort;
        w.zeros = p.zeros;
        w.elsewhere = static_cast<uint8_t>(std::max(elsewhere(p.from), elsewhere(std::max(p.from, p.to - 1))));
        w.long_gap = p.joint >= 0;
        const std::string ref = ref_.text.substr(static_cast<size_t>(p.from), static_cast<size_t>(p.to - p.from));
        if (ref.find('N') != std::string::npos) return false;
        const int block = known_block(one.begin(), one.end(), p.from, p.to);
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
            if (x.begin >= 0) {
                m.look = look_of(L, r, p.from, p.to);
            } else {
                m.look = look_at(L, r, joint_[static_cast<size_t>(p.joint)], x.begin % 2 == 0);
                m.inside = x.begin < -2;
            }
            m.quality = static_cast<uint32_t>(w.quality.size());
            bool known = true;
            if (x.begin < 0) {
                const Joint& j = joint_[static_cast<size_t>(p.joint)];
                s = x.begin % 2 ? ref : j.in + ref.substr(static_cast<size_t>(j.gone));
                w.quality.insert(w.quality.end(), s.size() + 2, 30 / 3);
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
        const auto key = [](const Molecule& m) { return std::make_tuple(m.library, m.text, m.copy, m.votes, m.reverse, m.second, m.look, m.inside); };
        const auto qualities = [&](const Molecule& m) { return std::string_view(reinterpret_cast<const char*>(&w.quality[m.quality]), w.text[m.text].size() + 2); };
        std::sort(w.molecule.begin(), w.molecule.end(), [&](const Molecule& a, const Molecule& b) { return key(a) != key(b) ? key(a) < key(b) : qualities(a) < qualities(b); });
        std::vector<Molecule> molecule;
        std::vector<uint8_t> quality;
        for (const Molecule& m : w.molecule) {
            const std::string_view q = qualities(m);
            if (!molecule.empty() && key(m) == key(molecule.back()) && std::equal(q.begin(), q.end(), quality.end() - static_cast<ptrdiff_t>(q.size()), [](char a, uint8_t b) { return static_cast<uint8_t>(a) == b; })) {
                molecule.back().n += m.n;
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
    // doubtful: bases at which molecules are to be counted by copy, in order
    Reader(std::string tumour, std::string normal, std::string fasta, std::vector<std::vector<Interval>> asked, const Known& known, const Known& doubtful, int threads)
        : tumour_(std::move(tumour)), normal_(std::move(normal)), fasta_(std::move(fasta)), asked_(std::move(asked)), known_(known), doubtful_(doubtful), threads_(std::max(1, threads)), tile_(tiles_of(asked_)), opened_{Alignments(tumour_, fasta_), Alignments(normal_, fasta_)} {
        base.resize(doubtful.size());
    }

    std::vector<Bin> bins;
    Labels labels;
    std::vector<std::vector<Alike>> base;  // at every doubtful base
    std::array<double, kQualities> wrong_base() const {  // chance to read one given base that is not there, by quality; at first as the sequencer says
        std::array<double, kQualities> p;
        for (size_t q = 0; q < kQualities; ++q) p[q] = (.5 * static_cast<double>(at_sites_[q][1]) + 100 * std::pow(10., -.1 * (5 * static_cast<double>(q) + 2.5)) / 3) / (static_cast<double>(at_sites_[q][0] + at_sites_[q][1]) + 100);
        return p;
    }
    bool complete = true;  // whether the sample holds every window that stands out
    double spliced() const {  // long deletions that end like introns, beyond those that do by chance
        double n = 0;
        for (int ways = 1; ways <= kWays; ++ways) n += static_cast<double>(gone_[1][static_cast<size_t>(ways)]) - static_cast<double>(gone_[0][static_cast<size_t>(ways)]) * ends_by_chance(ways) / (1 - ends_by_chance(ways));
        return std::max(0., n);
    }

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
            Tile(s, asked_[static_cast<size_t>(s.chrom)], known_, doubtful_, w, memory_).tell(&sampler, t);
            const std::scoped_lock lock(guard);
            for (Window& x : t.window)
                if (taken(x) || (complete && x.stands_out)) out.push_back(std::move(x));
            bins.insert(bins.end(), t.bin.begin(), t.bin.end());
            for (int v = 0; v < 3; ++v) {
                labels.right[v] += t.labels.right[v];
                labels.wrong[v] += t.labels.wrong[v];
            }
            for (auto& [i, n] : t.base) base[i] = std::move(n);
            for (size_t q = 0; q < kQualities; ++q)
                for (size_t x = 0; x < 2; ++x) at_sites_[q][x] += t.at_sites[q][x];
            for (size_t e = 0; e < 2; ++e)
                for (size_t n = 0; n <= kWays; ++n) gone_[e][n] += t.gone[e][n];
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
            Tile(s, asked_[static_cast<size_t>(s.chrom)], known_, doubtful_, w, memory_).tell(nullptr, t);
            use(t.window);
        });
    }

  private:
    static constexpr size_t kKept = 60000;
    std::string tumour_, normal_, fasta_;
    std::vector<std::vector<Interval>> asked_;
    const Known &known_, &doubtful_;
    decltype(Told::at_sites) at_sites_{};
    int threads_;
    std::vector<Span> tile_;
    Alignments opened_[2];
    Blocks memory_;
    decltype(Told::gone) gone_{};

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
