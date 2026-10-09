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
