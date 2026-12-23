#include "blastcpp/seed.hpp"
#include <algorithm>

namespace blastcpp {

std::vector<SeedHit> find_seed_hits(
    std::span<const uint8_t> query,
    const Database& db,
    const WordIndex& index
) {
    std::vector<SeedHit> hits;
    if (query.size() < index.k() || db.empty() || index.empty()) {
        return hits;
    }

    // Pass 1: exact count of total hits to avoid reallocations
    size_t total_hits = 0;
    for_each_kmer(query, index.k(), [&](size_t /*q_pos*/, uint64_t packed_kmer) {
        total_hits += index.lookup(packed_kmer).size();
    });

    if (total_hits == 0) {
        return hits;
    }

    hits.reserve(total_hits);

    // Pass 2: populate hits with monotonic cursor acceleration
    for_each_kmer(query, index.k(), [&](size_t q_pos, uint64_t packed_kmer) {
        std::span<const uint32_t> global_positions = index.lookup(packed_kmer);
        size_t hint_idx = 0;
        for (uint32_t g_pos : global_positions) {
            SeqLocation loc = db.global_to_local_hint(g_pos, hint_idx);
            const int32_t diagonal = static_cast<int32_t>(loc.local_pos) - static_cast<int32_t>(q_pos);
            hits.push_back(SeedHit{
                loc.seq_idx,
                diagonal,
                static_cast<uint32_t>(q_pos),
                loc.local_pos
            });
        }
    });

    std::sort(hits.begin(), hits.end());
    return hits;
}

uint64_t count_seed_hits(
    std::span<const uint8_t> query,
    const WordIndex& index
) {
    uint64_t total = 0;
    if (query.size() < index.k() || index.empty()) {
        return total;
    }
    for_each_kmer(query, index.k(), [&](size_t /*q_pos*/, uint64_t packed_kmer) {
        total += index.lookup(packed_kmer).size();
    });
    return total;
}

namespace {

// Global position one past the last base of subject `s`.
uint32_t subject_end_global(const Database& db, size_t s) {
    return (s + 1 < db.num_sequences()) ? db.seq_start(s + 1)
                                        : static_cast<uint32_t>(db.total_length());
}

} // anonymous namespace

std::vector<uint64_t> count_seed_hits_per_subject(
    std::span<const uint8_t> query,
    const Database& db,
    const WordIndex& index
) {
    std::vector<uint64_t> counts(db.num_sequences(), 0);
    if (query.size() < index.k() || db.empty() || index.empty()) {
        return counts;
    }
    for_each_kmer(query, index.k(), [&](size_t /*q_pos*/, uint64_t packed_kmer) {
        const std::span<const uint32_t> positions = index.lookup(packed_kmer);
        // Positions in a bucket are ascending, so each subject owns one
        // contiguous run; jump over it with a binary search.
        auto it = positions.begin();
        while (it != positions.end()) {
            const size_t s = db.global_to_local(*it).seq_idx;
            const auto run_end = std::lower_bound(it, positions.end(), subject_end_global(db, s));
            counts[s] += static_cast<uint64_t>(run_end - it);
            it = run_end;
        }
    });
    return counts;
}

std::vector<SeedHit> find_seed_hits_in_subjects(
    std::span<const uint8_t> query,
    const Database& db,
    const WordIndex& index,
    uint32_t subj_begin,
    uint32_t subj_end
) {
    std::vector<SeedHit> hits;
    subj_end = std::min<uint32_t>(subj_end, static_cast<uint32_t>(db.num_sequences()));
    if (subj_begin >= subj_end || query.size() < index.k() || db.empty() || index.empty()) {
        return hits;
    }
    const uint32_t g_lo = db.seq_start(subj_begin);
    const uint32_t g_hi = subject_end_global(db, subj_end - 1);

    auto range_of = [&](std::span<const uint32_t> positions) {
        const auto lo = std::lower_bound(positions.begin(), positions.end(), g_lo);
        const auto hi = std::lower_bound(lo, positions.end(), g_hi);
        return std::pair{lo, hi};
    };

    size_t total_hits = 0;
    for_each_kmer(query, index.k(), [&](size_t /*q_pos*/, uint64_t packed_kmer) {
        const auto [lo, hi] = range_of(index.lookup(packed_kmer));
        total_hits += static_cast<size_t>(hi - lo);
    });
    if (total_hits == 0) {
        return hits;
    }
    hits.reserve(total_hits);

    for_each_kmer(query, index.k(), [&](size_t q_pos, uint64_t packed_kmer) {
        const auto [lo, hi] = range_of(index.lookup(packed_kmer));
        size_t hint_idx = subj_begin;
        for (auto it = lo; it != hi; ++it) {
            SeqLocation loc = db.global_to_local_hint(*it, hint_idx);
            const int32_t diagonal = static_cast<int32_t>(loc.local_pos) - static_cast<int32_t>(q_pos);
            hits.push_back(SeedHit{loc.seq_idx, diagonal, static_cast<uint32_t>(q_pos), loc.local_pos});
        }
    });

    std::sort(hits.begin(), hits.end());
    return hits;
}

std::vector<SeedMatch> find_seeds(
    std::span<const uint8_t> query,
    const Database& db,
    const WordIndex& index,
    Strand strand
) {
    std::vector<SeedHit> hits = find_seed_hits(query, db, index);
    std::vector<SeedMatch> matches;
    matches.reserve(hits.size());

    const uint32_t k = index.k();
    for (const auto& h : hits) {
        matches.push_back(SeedMatch{
            h.q_pos,
            h.subj_idx,
            h.s_pos,
            k,
            strand
        });
    }

    return matches;
}

} // namespace blastcpp
