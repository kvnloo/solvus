#pragma once

#include <htslib/bgzf.h>
#include <htslib/faidx.h>
#include <htslib/sam.h>

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <memory>
#include <stdexcept>

namespace solvus {

// SAM v1 SEQ: '=' means the base at the aligned reference position. Decode
// it before taking a slice, comparing molecules, or saving a read for replay.
// Coordinates within SEQ, like those within CIGAR, already follow the reference.
class BamSequence {
    const sam_hdr_t* header_ = nullptr;
    const faidx_t* fasta_ = nullptr;
    int tid_ = -1;
    hts_pos_t start_ = 0, length_ = 0;
    std::unique_ptr<char, decltype(&std::free)> reference_{nullptr, std::free};

    // Zero is the '=' code. Subtract one in each nibble; before any borrow
    // the first zero sets its high bit. Only a nonzero original high bit can
    // otherwise survive the subtraction, so mask those out. No over-read.
    static bool has_equal(const uint8_t* s, int32_t n) {
        for (; n >= 16; n -= 16, s += 8) {
            uint64_t w;
            std::memcpy(&w, s, sizeof w);
            if ((w - 0x1111111111111111ULL) & ~w & 0x8888888888888888ULL) return true;
        }
        for (; n >= 2; n -= 2, ++s) if (!(*s & 0xf0) || !(*s & 15)) return true;
        return n && !(*s & 0xf0);
    }

    // One BGZF block of reference, allocated only on files which actually use '='. Query
    // the full physical alignment, including any parts outside a model tile.
    const char* bases(int tid, hts_pos_t p, hts_pos_t& n) {
        if (tid != tid_ || p < start_ || p - start_ >= length_) {
            const char* name = header_ ? sam_hdr_tid2name(header_, tid) : nullptr;
            if (!name || !fasta_ || p < 0) throw std::runtime_error("No reference for '=' in BAM sequence");
            // Fetch one preceding base too: faidx may clamp an invalid start to the final base.
            const hts_pos_t lo = p == 0 ? 0 : p - 1;
            const auto room = std::numeric_limits<hts_pos_t>::max() - p;
            const auto end = p + std::min<hts_pos_t>(room, BGZF_MAX_BLOCK_SIZE - 1);
            reference_.reset(faidx_fetch_seq64(fasta_, name, lo, end, &length_));
            if (!reference_ || length_ <= p - lo) throw std::runtime_error("Cannot resolve '=' in BAM sequence");
            tid_ = tid;
            start_ = lo;
        }
        const auto i = p - start_;
        n = std::min(n, length_ - i);
        return reference_.get() + i;
    }

    void expand(bam1_t* b, uint8_t* s) {
        auto p = b->core.pos;
        hts_pos_t q = 0;
        const auto* cigar = bam_get_cigar(b);
        for (uint32_t i = 0; i < b->core.n_cigar; ++i) {
            const auto op = bam_cigar_op(cigar[i]);
            const hts_pos_t n = bam_cigar_oplen(cigar[i]);
            const bool query = bam_cigar_type(op) & 1, target = bam_cigar_type(op) & 2;
            if ((query && n > b->core.l_qseq - q) || (target && p > std::numeric_limits<hts_pos_t>::max() - n))
                throw std::runtime_error("Invalid CIGAR span with '=' in BAM sequence");
            if (query) {
                for (hts_pos_t j = 0; j < n;) {
                    if (bam_seqi(s, q + j)) { ++j; continue; }
                    if (op != BAM_CMATCH && op != BAM_CEQUAL)
                        throw std::runtime_error("'=' in BAM sequence without a matching reference position");
                    auto count = n - j;
                    const auto* ref = bases(b->core.tid, p + j, count);
                    for (hts_pos_t k = 0; k < count; ++k, ++j) {
                        const auto a = q + j;
                        if (!bam_seqi(s, a)) {
                            const auto v = seq_nt16_table[static_cast<unsigned char>(ref[k])];
                            s[a >> 1] |= static_cast<uint8_t>(v << ((~a & 1) * 4));
                        }
                    }
                }
                q += n;
            }
            if (target) p += n;
        }
        if (q != b->core.l_qseq) throw std::runtime_error("Unaligned '=' in BAM sequence");
    }

public:
    BamSequence() = default;
    BamSequence(const sam_hdr_t* h, const faidx_t* f) : header_(h), fasta_(f) {}
    void decode(bam1_t* b) {
        const auto n = b->core.l_qseq;
        if (n <= 0 || (b->core.flag & BAM_FUNMAP)) return;
        auto* s = bam_get_seq(b);
        // SAM v1 4.2.3 leaves these four bits undefined, not part of SEQ.
        if (n & 1) s[n >> 1] &= 0xf0;
        if (has_equal(s, n)) expand(b, s);
    }
};

}  // namespace solvus
