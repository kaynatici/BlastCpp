#pragma once

#include "blastcpp/types.hpp"
#include "blastcpp/seed.hpp"
#include <span>
#include <optional>

namespace blastcpp {

/**
 * @brief Scoring parameters for ungapped alignment extension.
 */
struct ScoringParams {
    int64_t match_score{1};      ///< Reward for a match (e.g. +1 or +2)
    int64_t mismatch_penalty{-2};///< Penalty for a mismatch (e.g. -2 or -3)
    int64_t x_dropoff_ungapped{20}; ///< X-dropoff threshold for ungapped extension
    int64_t x_dropoff_gapped{30};   ///< X-dropoff threshold for gapped extension
    int64_t gap_open{-5};        ///< Gap existence cost
    int64_t gap_extend{-2};      ///< Gap extension cost
};

/**
 * @brief Extends a seed match in both directions without gaps using X-dropoff criteria.
 *
 * @param query Encoded query sequence.
 * @param subject Encoded subject sequence.
 * @param seed Seed match coordinates.
 * @param params Scoring parameters.
 * @return Extended HSP if score exceeds dropoff/threshold, std::nullopt otherwise.
 */
[[nodiscard]] std::optional<Hsp> extend_ungapped(
    std::span<const uint8_t> query,
    std::span<const uint8_t> subject,
    const SeedMatch& seed,
    const ScoringParams& params
);

} // namespace blastcpp
