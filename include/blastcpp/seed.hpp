#pragma once

#include "blastcpp/types.hpp"
#include "blastcpp/index.hpp"
#include <cstdint>
#include <vector>
#include <span>

namespace blastcpp {

/**
 * @brief Strategy rule for triggering alignment extensions from identified seed matches.
 */
enum class HitRule : uint8_t {
    SingleHit = 0, ///< Extend every seed match immediately (standard blastn default)
    TwoHit = 1     ///< Require two non-overlapping hits on the same diagonal within window A
};

/**
 * @brief Represents a single seed hit between query and database on a specific diagonal.
 *
 * Diagonal is defined as `s_pos - q_pos` (can be positive, zero, or negative).
 */
struct SeedHit {
    uint32_t subj_idx{0};    ///< Subject sequence index in the database
    int32_t diagonal{0};     ///< Diagonal offset: s_pos - q_pos
    uint32_t q_pos{0};       ///< 0-based start position in query
    uint32_t s_pos{0};       ///< 0-based local start position in subject sequence

    bool operator==(const SeedHit& other) const noexcept = default;

    /// Fast sorting order: first by subject, then by diagonal, then by query position
    bool operator<(const SeedHit& other) const noexcept {
        const uint64_t k1 = (static_cast<uint64_t>(subj_idx) << 32) | static_cast<uint32_t>(diagonal ^ 0x80000000);
        const uint64_t k2 = (static_cast<uint64_t>(other.subj_idx) << 32) | static_cast<uint32_t>(other.diagonal ^ 0x80000000);
        if (k1 != k2) return k1 < k2;
        return q_pos < other.q_pos;
    }
};

/**
 * @brief Represents a seed match candidate ready for ungapped/gapped alignment extension.
 */
struct SeedMatch {
    uint32_t query_pos{0};   ///< 0-based start position in query
    uint32_t subj_idx{0};    ///< Subject sequence index in database
    uint32_t subj_pos{0};    ///< 0-based start position in subject
    uint32_t length{0};      ///< Length of seed match (k)
    Strand strand{Strand::Plus}; ///< Strand of query relative to subject

    bool operator==(const SeedMatch& other) const noexcept = default;
};

/**
 * @brief Configuration parameters for seed generation and hit grouping.
 */
struct SeedingOptions {
    HitRule hit_rule{HitRule::SingleHit}; ///< Single-hit or two-hit extension rule
    uint32_t window_a{40};                ///< Maximum distance between two hits on the same diagonal for two-hit rule
};

/**
 * @brief Finds all exact k-mer seed matches between a query sequence and indexed database.
 *
 * Scans the query with a rolling k-mer window, performs O(1) direct CSR lookups in WordIndex,
 * maps global positions to (subject, local position), calculates diagonals (s_local - q_pos),
 * and sorts all hits efficiently in a flat contiguous vector with zero per-hit allocations.
 *
 * @param query Encoded nucleotide query sequence.
 * @param db Sequence database.
 * @param index Pre-built CSR WordIndex.
 * @return Flat vector of SeedHits sorted by (subj_idx, diagonal, q_pos).
 */
[[nodiscard]] std::vector<SeedHit> find_seed_hits(
    std::span<const uint8_t> query,
    const Database& db,
    const WordIndex& index
);

/**
 * @brief Backward-compatible helper returning SeedMatch structures.
 */
/**
 * @brief Total number of seed hits find_seed_hits() would return, computed
 * from the index bucket sizes without materialising any hit.
 */
[[nodiscard]] uint64_t count_seed_hits(
    std::span<const uint8_t> query,
    const WordIndex& index
);

/**
 * @brief Number of seed hits falling in each database sequence.
 *
 * Runs in O(query k-mers x distinct subjects per bucket x log) time and
 * O(num_sequences) memory, without materialising any hit.
 */
[[nodiscard]] std::vector<uint64_t> count_seed_hits_per_subject(
    std::span<const uint8_t> query,
    const Database& db,
    const WordIndex& index
);

/**
 * @brief Like find_seed_hits(), restricted to subjects [subj_begin, subj_end).
 *
 * Because hits are sorted by subject first, concatenating the results for
 * consecutive subject ranges yields exactly the output of find_seed_hits().
 */
[[nodiscard]] std::vector<SeedHit> find_seed_hits_in_subjects(
    std::span<const uint8_t> query,
    const Database& db,
    const WordIndex& index,
    uint32_t subj_begin,
    uint32_t subj_end
);

[[nodiscard]] std::vector<SeedMatch> find_seeds(
    std::span<const uint8_t> query,
    const Database& db,
    const WordIndex& index,
    Strand strand = Strand::Plus
);

} // namespace blastcpp
