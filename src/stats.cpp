#include "blastcpp/stats.hpp"
#include <cmath>
#include <sstream>
#include <algorithm>
#include <stdexcept>

namespace blastcpp {

// TODO(future): Monte Carlo simulation (island / random walk method) for estimating lambda and K on arbitrary custom scoring schemes.

KarlinParams get_karlin_params(
    const ScoringScheme& scoring,
    AlignmentType mode
) {
    // 1. Gapped +2 / -3, gap open 5, gap extend 2
    if (mode == AlignmentType::Gapped &&
        scoring.match == 2 && scoring.mismatch == -3 &&
        scoring.gap_open == 5 && scoring.gap_extend == 2) {
        // Source: NCBI BLAST+ algo/blast/core/blast_stat.c (blastn_values_2_3 table, line 681; s_GetNuclValuesArray lines 3306-3313 sets *round_down = TRUE)
        return KarlinParams{
            .lambda = 0.625,
            .K = 0.41,
            .H = 0.78,
            .round_down = true
        };
    }

    // 2. Ungapped +2 / -3
    if (mode == AlignmentType::Ungapped &&
        scoring.match == 2 && scoring.mismatch == -3) {
        // The ungapped parameters NCBI BLAST+ computes for +2/-3 with uniform
        // base frequencies, as printed by `blastn -reward 2 -penalty -3`
        // ("Lambda 0.634 K 0.408 H 0.912"). They convert the 27-bit gap
        // trigger to a raw score of 28, as in BLAST+. The earlier 0.55/0.21
        // gave 31 and dropped valid weak hits.
        // round_down: blast_stat.c s_GetNuclValuesArray sets it for reward=2, penalty=-3.
        return KarlinParams{
            .lambda = 0.634,
            .K = 0.408,
            .H = 0.912,
            .round_down = true
        };
    }

    // 3. Ungapped +1 / -3
    if (mode == AlignmentType::Ungapped &&
        scoring.match == 1 && scoring.mismatch == -3) {
        // Source: NCBI BLAST+ algo/blast/core/blast_stat.c (s_GetNuclValuesArray lines 3282-3288: round_down remains FALSE for reward=1, penalty=-3)
        return KarlinParams{
            .lambda = 1.374,
            .K = 0.711,
            .H = 1.307,
            .round_down = false
        };
    }

    std::ostringstream oss;
    oss << "Unsupported scoring scheme or alignment mode: match=" << scoring.match
        << ", mismatch=" << scoring.mismatch
        << ", gap_open=" << scoring.gap_open
        << ", gap_extend=" << scoring.gap_extend
        << " (" << (mode == AlignmentType::Gapped ? "Gapped" : "Ungapped") << ").\n"
        << "Supported schemes are:\n"
        << "  1) Gapped: match=+2, mismatch=-3, gap_open=5, gap_extend=2 (lambda=0.625, K=0.41, H=0.78)\n"
        << "  2) Ungapped: match=+2, mismatch=-3 (lambda=0.634, K=0.408, H=0.912)\n"
        << "  3) Ungapped: match=+1, mismatch=-3 (lambda=1.374, K=0.711, H=1.307)";
    throw std::invalid_argument(oss.str());
}

double compute_bit_score(
    int64_t raw_score,
    const KarlinParams& params
) {
    constexpr double ln2 = 0.693147180559945309417; // std::log(2.0)
    return (params.lambda * static_cast<double>(raw_score) - std::log(params.K)) / ln2;
}

EffectiveLengths compute_effective_lengths(
    size_t query_len,
    size_t db_total_len,
    size_t num_db_seqs,
    const KarlinParams& params,
    size_t max_iterations,
    double epsilon
) {
    const double m_orig = static_cast<double>(query_len);
    const double n_orig = static_cast<double>(db_total_len);
    const double num_seqs = static_cast<double>(num_db_seqs);

    if (query_len == 0 || db_total_len == 0) {
        return EffectiveLengths{0.0, 0.0, 0.0, 0.0};
    }

    double l = 0.0;

    for (size_t iter = 0; iter < max_iterations; ++iter) {
        const double m_prime = std::max(1.0, m_orig - l);
        const double n_prime = std::max(1.0, n_orig - num_seqs * l);

        const double search_space = params.K * m_prime * n_prime;
        if (search_space <= 1.0) {
            l = 0.0;
            break;
        }

        double l_next = std::log(search_space) / params.H;
        if (m_orig > 1.0) {
            l_next = std::min(l_next, m_orig - 1.0);
        }
        l_next = std::max(0.0, l_next);

        if (std::abs(l_next - l) < epsilon) {
            l = l_next;
            break;
        }
        l = l_next;
    }

    const double m_eff = std::max(1.0, m_orig - l);
    const double n_eff = std::max(1.0, n_orig - num_seqs * l);

    return EffectiveLengths{
        .length_adjustment = l,
        .m_eff = m_eff,
        .n_eff = n_eff,
        .total_search_space = m_eff * n_eff
    };
}

// Note: NCBI BLAST+ sets round_down = TRUE for nucleotide scoring schemes where the Karlin-Altschul
// tables mandate evaluation on the even score lattice (or where odd scores are rounded down).
// Source: NCBI BLAST+ algo/blast/core/blast_stat.h (line 221, BlastScoreBlk::round_down)
//   and algo/blast/core/blast_hits.c (lines 1864-1869 in Blast_HSPListGetEvalues):
//     if (hsp_list && hsp_list->hspcnt != 0 && gapped_calculation && sbp->round_down) { score &= ~1; }
// Bit scores are computed from the unrounded raw score (never rounded down).

double compute_evalue(
    int64_t raw_score,
    double m_eff,
    double n_eff,
    const KarlinParams& params
) {
    if (m_eff <= 0.0 || n_eff <= 0.0) {
        return 0.0;
    }
    int64_t effective_score = raw_score;
    if (params.round_down && (effective_score % 2 != 0)) {
        effective_score -= 1;
    }
    return params.K * m_eff * n_eff * std::exp(-params.lambda * static_cast<double>(effective_score));
}

double compute_evalue_from_bit_score(
    double bit_score,
    double m_eff,
    double n_eff
) {
    if (m_eff <= 0.0 || n_eff <= 0.0) {
        return 0.0;
    }
    return m_eff * n_eff * std::pow(2.0, -bit_score);
}

int64_t compute_score_cutoff_for_evalue(
    double target_evalue,
    double m_eff,
    double n_eff,
    const KarlinParams& params
) {
    if (target_evalue <= 0.0 || m_eff <= 0.0 || n_eff <= 0.0 || params.lambda <= 0.0) {
        return 0;
    }

    const double search_space = params.K * m_eff * n_eff;
    if (search_space <= 0.0) {
        return 0;
    }

    const double raw = (std::log(search_space) - std::log(target_evalue)) / params.lambda;
    int64_t cutoff = std::max<int64_t>(0, static_cast<int64_t>(std::ceil(raw)));
    if (params.round_down && (cutoff % 2 != 0)) {
        cutoff += 1;
    }
    return cutoff;
}

void compute_hsp_statistics(
    Hsp& hsp,
    size_t query_len,
    size_t db_total_len,
    size_t num_db_seqs,
    const ScoringScheme& scoring,
    AlignmentType mode
) {
    const auto params = get_karlin_params(scoring, mode);
    const auto eff = compute_effective_lengths(query_len, db_total_len, num_db_seqs, params);

    hsp.bit_score = compute_bit_score(hsp.score, params);
    hsp.evalue = compute_evalue(hsp.score, eff.m_eff, eff.n_eff, params);
}

} // namespace blastcpp
