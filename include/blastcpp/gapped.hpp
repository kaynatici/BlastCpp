#pragma once

#include "blastcpp/types.hpp"
#include "blastcpp/extend.hpp"
#include <span>
#include <optional>

namespace blastcpp {

/**
 * @brief Performs banded gapped dynamic programming alignment around an ungapped HSP seed.
 *
 * @param query Encoded query sequence.
 * @param subject Encoded subject sequence.
 * @param initial_hsp Ungapped HSP used as alignment anchor.
 * @param params Scoring parameters (match, mismatch, gap penalties, dropoff).
 * @return Gapped HSP containing alignment coordinates, score, and alignment strings.
 */
[[nodiscard]] std::optional<Hsp> extend_gapped(
    std::span<const uint8_t> query,
    std::span<const uint8_t> subject,
    const Hsp& initial_hsp,
    const ScoringParams& params
);

} // namespace blastcpp
