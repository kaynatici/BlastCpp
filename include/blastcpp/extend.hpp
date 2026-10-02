#pragma once

#include "blastcpp/types.hpp"
#include "blastcpp/index.hpp"
#include "blastcpp/seed.hpp"
#include <cstdint>
#include <vector>
#include <span>
#include <optional>

namespace blastcpp {

/**
 * @brief Configuration parameters for ungapped alignment extension and search.
 */
struct ExtensionOptions {
    ScoringScheme scoring{2, -3, 5, 2};  ///< Match reward, mismatch penalty, and gap costs
    int32_t x_dropoff{20};               ///< Ungapped X-dropoff threshold (default 20)
    int64_t min_score{0};                ///< Score cutoff; HSPs with score < min_score are discarded
    SeedingOptions seeding{};            ///< Seeding strategy (SingleHit / TwoHit)
};

/**
 * @brief Extends a single seed match in both directions (right then left) without gaps
 * using the X-dropoff dynamic stopping criteria.
 *
 * Stops extending when the cumulative score falls more than x_dropoff below the best
 * score achieved so far. Wildcard bases (N) are treated as mismatch-penalty positions
 * that never match.
 *
 * @param query Encoded query sequence.
 * @param subject Encoded subject sequence.
 * @param q_pos 0-based seed start position in query.
 * @param s_pos 0-based seed start position in subject.
 * @param k Word size of the seed match.
 * @param scoring Scoring parameters (match reward, mismatch penalty).
 * @param x_dropoff Maximum allowable score dropoff from the running maximum.
 * @param strand Strand indicator (Plus or Minus).
 * @return Extended HSP if a valid segment is identified, std::nullopt otherwise.
 */
[[nodiscard]] std::optional<Hsp> extend_seed_ungapped(
    std::span<const uint8_t> query,
    std::span<const uint8_t> subject,
    uint32_t q_pos,
    uint32_t s_pos,
    uint32_t k,
    const ScoringScheme& scoring,
    int32_t x_dropoff = 20,
    Strand strand = Strand::Plus
);

/**
 * @brief Performs seeding and ungapped X-dropoff extension for a query against a database.
 *
 * Efficiently processes grouped seed hits along each diagonal, applies the configured
 * hit rule (SingleHit or TwoHit), suppresses redundant seeds covered by earlier HSPs
 * on the same diagonal, and filters out HSPs below the score cutoff.
 *
 * @param query Encoded query sequence.
 * @param db Target sequence database.
 * @param index Pre-built CSR WordIndex.
 * @param options Extension and scoring parameters.
 * @param strand Strand of query searched.
 * @return Vector of identified High-Scoring Segment Pairs (HSPs).
 */
[[nodiscard]] std::vector<Hsp> search_ungapped(
    std::span<const uint8_t> query,
    const Database& db,
    const WordIndex& index,
    const ExtensionOptions& options = {},
    Strand strand = Strand::Plus
);

/**
 * @brief Performs seeding and ungapped extension across both Plus and Minus strands.
 *
 * For the Minus strand, searches the reverse complement of the query and maps HSP coordinates
 * back to standard 0-based plus-strand query coordinates.
 *
 * @param query Encoded query sequence.
 * @param db Target sequence database.
 * @param index Pre-built CSR WordIndex.
 * @param options Extension and scoring parameters.
 * @return Vector of HSPs from both strands.
 */
[[nodiscard]] std::vector<Hsp> search_ungapped_both_strands(
    std::span<const uint8_t> query,
    const Database& db,
    const WordIndex& index,
    const ExtensionOptions& options = {}
);

/**
 * @brief Backward-compatible helper for single seed extension from SeedMatch.
 */
[[nodiscard]] inline std::optional<Hsp> extend_ungapped(
    std::span<const uint8_t> query,
    std::span<const uint8_t> subject,
    const SeedMatch& seed,
    const ScoringParams& params
) {
    return extend_seed_ungapped(
        query,
        subject,
        seed.query_pos,
        seed.subj_pos,
        seed.length,
        params,
        20,
        seed.strand
    );
}

} // namespace blastcpp
