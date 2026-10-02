#pragma once

#include "blastcpp/types.hpp"
#include <cstdint>

namespace blastcpp {

/**
 * @brief Karlin-Altschul statistical parameters for scoring schemes.
 */
struct KarlinAltschulParams {
    double lambda{1.374}; ///< Scale parameter for raw score
    double k{0.711};      ///< Pre-factor parameter
    double h{1.307};      ///< Relative entropy per position
};

/**
 * @brief Computes normalized bit score from raw alignment score.
 *
 * S' = (lambda * S - ln(K)) / ln(2)
 *
 * @param raw_score Raw integer alignment score.
 * @param params Karlin-Altschul parameters.
 * @return Bit score.
 */
[[nodiscard]] double compute_bit_score(int64_t raw_score, const KarlinAltschulParams& params) noexcept;

/**
 * @brief Computes expectation value (E-value) for an alignment.
 *
 * E = K * m * n * exp(-lambda * S)
 *
 * @param raw_score Raw integer alignment score.
 * @param effective_query_len Effective query sequence length (m').
 * @param effective_db_len Effective database search space size (n').
 * @param params Karlin-Altschul parameters.
 * @return Expectation value.
 */
[[nodiscard]] double compute_evalue(
    int64_t raw_score,
    double effective_query_len,
    double effective_db_len,
    const KarlinAltschulParams& params
) noexcept;

} // namespace blastcpp
