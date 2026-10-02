#pragma once

#include "blastcpp/types.hpp"
#include "blastcpp/index.hpp"
#include <cstdint>
#include <vector>
#include <span>

namespace blastcpp {

/**
 * @brief Represents an exact seed match between query and subject sequences.
 */
struct SeedMatch {
    uint32_t query_pos{0};   ///< 0-based start position in query
    uint32_t subj_idx{0};    ///< Subject sequence index in database
    uint32_t subj_pos{0};    ///< 0-based start position in subject
    uint32_t length{0};      ///< Length of seed match (k)
    Strand strand{Strand::Plus}; ///< Strand of query relative to subject
};

/**
 * @brief Finds all exact k-mer seed matches between a query sequence and indexed database.
 *
 * @param query_codes Encoded query sequence.
 * @param index Pre-built k-mer database index.
 * @param strand Strand of query to search.
 * @return Vector of identified seed matches.
 */
[[nodiscard]] std::vector<SeedMatch> find_seeds(
    std::span<const uint8_t> query_codes,
    const KmerIndex& index,
    Strand strand = Strand::Plus
);

} // namespace blastcpp
