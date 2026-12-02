#pragma once

#include "blastcpp/types.hpp"
#include <cstdint>
#include <cstddef>
#include <string>
#include <optional>

namespace blastcpp {

/**
 * @brief Karlin-Altschul statistical parameters (lambda, K, H).
 */
struct KarlinParams {
    double lambda{0.0};  ///< Scale parameter lambda
    double K{0.0};       ///< Search space multiplier K
    double H{0.0};       ///< Relative entropy per position H (for length adjustment)
    bool round_down{false}; ///< NCBI BLAST+ round_down flag (rounds odd raw scores down to even for E-values and up for cutoffs)

    bool operator==(const KarlinParams& other) const noexcept = default;
};

/**
 * @brief Alignment mode for Karlin-Altschul parameter lookup.
 */
enum class AlignmentType {
    Ungapped,
    Gapped
};

/**
 * @brief Result of iterative effective length and search space calculation.
 */
struct EffectiveLengths {
    double length_adjustment{0.0};  ///< Length adjustment parameter l
    double m_eff{0.0};              ///< Effective query length m' = max(1, m - l)
    double n_eff{0.0};              ///< Effective total database length n' = max(1, n - N*l)
    double total_search_space{0.0}; ///< Effective search space m' * n'
};

/**
 * @brief Looks up Karlin-Altschul statistical parameters for supported scoring schemes.
 *
 * Supported schemes:
 *  - Gapped +2/-3 (gap_open 5, gap_extend 2): lambda=0.625, K=0.41, H=0.78
 *  - Ungapped +2/-3: lambda=0.634, K=0.408, H=0.912 (as reported by BLAST+)
 *  - Ungapped +1/-3: lambda=1.374, K=0.711, H=1.307
 *
 * @param scoring Scoring scheme (match, mismatch, gap penalties).
 * @param mode Alignment type (Gapped or Ungapped).
 * @return KarlinParams for the requested scheme.
 * @throws std::invalid_argument if the scoring scheme is not in the lookup table.
 */
[[nodiscard]] KarlinParams get_karlin_params(
    const ScoringScheme& scoring,
    AlignmentType mode = AlignmentType::Gapped
);

/**
 * @brief Computes normalized bit score from raw alignment score: (lambda * S - ln K) / ln 2.
 *
 * @param raw_score Raw DP alignment score.
 * @param params Karlin-Altschul parameters.
 * @return Normalized bit score.
 */
[[nodiscard]] double compute_bit_score(
    int64_t raw_score,
    const KarlinParams& params
);

/**
 * @brief Computes effective lengths and search space using iterative length adjustment.
 *
 * Iteratively solves l = ln(K * m' * n') / H where m' = max(1, m - l) and n' = max(1, n - N*l).
 *
 * @param query_len Query sequence length m.
 * @param db_total_len Concatenated database sequence length n.
 * @param num_db_seqs Number of sequences in database N.
 * @param params Karlin-Altschul parameters.
 * @param max_iterations Maximum fixed-point iterations (default 20).
 * @param epsilon Convergence threshold (default 1e-6).
 * @return EffectiveLengths containing l, m_eff, n_eff, and total search space.
 */
[[nodiscard]] EffectiveLengths compute_effective_lengths(
    size_t query_len,
    size_t db_total_len,
    size_t num_db_seqs,
    const KarlinParams& params,
    size_t max_iterations = 20,
    double epsilon = 1e-6
);

/**
 * @brief Computes expectation value (E-value): E = K * m_eff * n_eff * exp(-lambda * raw_score).
 *
 * @param raw_score Raw DP score S.
 * @param m_eff Effective query length m'.
 * @param n_eff Effective database length n'.
 * @param params Karlin-Altschul parameters.
 * @return Expectation value E.
 */
[[nodiscard]] double compute_evalue(
    int64_t raw_score,
    double m_eff,
    double n_eff,
    const KarlinParams& params
);

/**
 * @brief Computes expectation value (E-value) from normalized bit score: E = m_eff * n_eff * 2^(-bit_score).
 *
 * @param bit_score Normalized bit score.
 * @param m_eff Effective query length m'.
 * @param n_eff Effective database length n'.
 * @return Expectation value E.
 */
[[nodiscard]] double compute_evalue_from_bit_score(
    double bit_score,
    double m_eff,
    double n_eff
);

/**
 * @brief Computes the minimal integer raw score required to achieve an E-value <= target_evalue.
 *
 * Formula: ceil((ln(K * m_eff * n_eff) - ln(target_evalue)) / lambda).
 *
 * @param target_evalue Target E-value threshold.
 * @param m_eff Effective query length.
 * @param n_eff Effective database length.
 * @param params Karlin-Altschul parameters.
 * @return Raw score cutoff.
 */
[[nodiscard]] int64_t compute_score_cutoff_for_evalue(
    double target_evalue,
    double m_eff,
    double n_eff,
    const KarlinParams& params
);

/**
 * @brief Helper to compute and assign bit_score and evalue directly onto an HSP.
 *
 * @param hsp Target HSP to update.
 * @param query_len Full query sequence length.
 * @param db_total_len Total database sequence length.
 * @param num_db_seqs Number of database sequences.
 * @param scoring Scoring scheme.
 * @param mode Alignment type (Gapped or Ungapped).
 */
void compute_hsp_statistics(
    Hsp& hsp,
    size_t query_len,
    size_t db_total_len,
    size_t num_db_seqs,
    const ScoringScheme& scoring,
    AlignmentType mode = AlignmentType::Gapped
);

} // namespace blastcpp
