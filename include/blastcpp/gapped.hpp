#pragma once

#include "blastcpp/types.hpp"
#include "blastcpp/index.hpp"
#include "blastcpp/extend.hpp"
#include <cstdint>
#include <cstddef>
#include <vector>
#include <span>
#include <string>
#include <string_view>
#include <optional>

namespace blastcpp {

/**
 * @brief Configuration parameters for banded gapped alignment extension.
 */
struct GappedOptions {
    ScoringScheme scoring{2, -3, 5, 2};  ///< Match (+2), mismatch (-3), gap_open (5), gap_extend (2)
    int32_t band_width{32};              ///< Half-width W of band around seed diagonal (total band 2W+1)
    int32_t flank{100};                  ///< Initial flank bases to extend beyond seed HSP bounds on both sides
    int64_t min_score{0};                ///< Score cutoff; HSPs with gapped score < min_score are discarded
    double max_overlap_fraction{0.5};    ///< Overlap fraction threshold for redundant HSP removal
    int32_t max_flank{1000};             ///< Maximum flank allowed during dynamic expansion (100 -> 250 -> 500 -> 1000)
    int32_t max_expansions{3};           ///< Maximum dynamic expansion attempts per seed
    /// Upper bound on band cells per alignment window (one traceback byte each).
    /// Wider windows are narrowed around the seed; a seed longer than the budget
    /// allows is reported as its gapless alignment. 0 = unlimited.
    size_t max_dp_cells{64'000'000};
    /// Let the band follow the alignment: each row's band centre moves by at
    /// most one diagonal toward the best cell of the previous row. Long
    /// alignments whose indels shift the diagonal by more than band_width then
    /// stay inside the band. Off: fixed band around the seed diagonal.
    bool adaptive_band{false};
};

/**
 * @brief Computes alignment score from aligned strings and scoring parameters according to NCBI affine gap rules.
 *
 * Cost for a gap of length n is: gap_open + n * gap_extend.
 *
 * @param q_align Aligned query string with '-' for gaps.
 * @param s_align Aligned subject string with '-' for gaps.
 * @param scoring Scoring scheme.
 * @return Computed raw alignment score.
 */
[[nodiscard]] int64_t score_alignment(
    std::string_view q_align,
    std::string_view s_align,
    const ScoringScheme& scoring
);

/**
 * @brief Constructs a midline representation ('|' for match, ' ' for mismatch/gap/N).
 *
 * @param q_align Aligned query string.
 * @param s_align Aligned subject string.
 * @return Midline string matching the length of aligned strings.
 */
[[nodiscard]] std::string build_midline(
    std::string_view q_align,
    std::string_view s_align
);

/**
 * @brief Constructs a CIGAR string (e.g. "10M1I5M2D8M") from aligned strings.
 *
 * Operations:
 *  - 'M': Match or mismatch (both sequences have a base)
 *  - 'I': Insertion in query / deletion in subject (query has base, subject has '-')
 *  - 'D': Deletion in query / insertion in subject (query has '-', subject has base)
 *
 * @param q_align Aligned query string.
 * @param s_align Aligned subject string.
 * @return Compact CIGAR string.
 */
[[nodiscard]] std::string build_cigar(
    std::string_view q_align,
    std::string_view s_align
);

/**
 * @brief Performs banded affine-gap Smith-Waterman local alignment around a seed HSP diagonal.
 *
 * DP matrices (H, E, F) and traceback are restricted to a diagonal band of half-width W
 * inside a subwindow expanded by `flank` bases on each side of the seed HSP.
 * Memory complexity is O(window_len * (2*W + 1)).
 *
 * Gap cost follows NCBI convention: gap of length n costs (gap_open + n * gap_extend).
 * Ambiguous bases (N) never match and are penalized as mismatches.
 *
 * @param query Full encoded query sequence (or window).
 * @param subject Full encoded subject sequence (or window).
 * @param seed_hsp Initial ungapped or seed HSP providing diagonal and coordinate anchors.
 * @param options Gapped alignment options (scoring, band width, flank, cutoff).
 * @return Extended gapped HSP with full traceback, or std::nullopt if score < min_score.
 */
[[nodiscard]] std::optional<Hsp> align_gapped_banded(
    std::span<const uint8_t> query,
    std::span<const uint8_t> subject,
    const Hsp& seed_hsp,
    const GappedOptions& options = {}
);

/**
 * @brief Performs banded affine-gap Smith-Waterman local alignment directly on two sequences.
 *
 * Uses the main diagonal (d = 0) as center, searching the entire lengths of query and subject
 * within a band of half-width W.
 *
 * @param query Encoded query sequence.
 * @param subject Encoded subject sequence.
 * @param options Gapped alignment options.
 * @param strand Strand indicator.
 * @return Gapped HSP with full traceback, or std::nullopt if score < min_score.
 */
[[nodiscard]] std::optional<Hsp> align_gapped_banded(
    std::span<const uint8_t> query,
    std::span<const uint8_t> subject,
    const GappedOptions& options = {},
    Strand strand = Strand::Plus
);

/**
 * @brief Filters and removes duplicate or heavily overlapping HSPs per subject and strand.
 *
 * Sorts HSPs by descending score. For each candidate HSP, if its fractional overlap with
 * an already-accepted higher-scoring HSP on both query and subject ranges exceeds
 * `max_overlap_fraction`, the candidate is discarded.
 *
 * @param hsps Vector of HSPs to filter in place.
 * @param max_overlap_fraction Overlap threshold (default 0.5).
 */
/**
 * @brief Converts a minus-strand HSP aligned on the reverse-complemented query
 * into the orientation used by NCBI BLAST+ (and expected by the output layer):
 * the query row reads along the plus-strand query and the subject row is the
 * reverse complement of the subject segment.
 *
 * Reverse-complements query_align and subj_align, reverses the midline and
 * rebuilds the CIGAR. Coordinates and counts are left unchanged. HSPs without
 * alignment strings are left untouched.
 */
void orient_minus_strand_alignment(Hsp& hsp);

void remove_overlapping_hsps(
    std::vector<Hsp>& hsps,
    double max_overlap_fraction = 0.5
);

/**
 * @brief Gapless alignment of an ungapped HSP's span, with score, identities,
 * alignment strings, midline and CIGAR filled in.
 *
 * Used for seeds too long for the DP budget and for ungapped HSPs below the
 * gap trigger, which are reported without gapped extension (as in BLAST+).
 */
[[nodiscard]] Hsp gapless_alignment(
    std::span<const uint8_t> query,
    std::span<const uint8_t> subject,
    const Hsp& seed,
    const ScoringScheme& scoring
);

/**
 * @brief Performs gapped extension on a set of ungapped HSPs against database sequences,
 * filtering and deduplicating overlapping results.
 *
 * @param query Encoded query sequence.
 * @param db Database containing subject sequences.
 * @param ungapped_hsps Initial ungapped HSPs.
 * @param options Gapped alignment options.
 * @return Deduplicated and sorted vector of gapped HSPs.
 */
[[nodiscard]] std::vector<Hsp> extend_hsps_gapped(
    std::span<const uint8_t> query,
    const Database& db,
    const std::vector<Hsp>& ungapped_hsps,
    const GappedOptions& options = {},
    std::stop_token stop = {}
);

/**
 * @brief End-to-end gapped BLAST-like search pipeline for a single strand.
 *
 * Executes: Seeding -> Ungapped X-drop extension -> Gapped banded extension -> Overlap removal.
 *
 * @param query Encoded query sequence.
 * @param db Database containing subject sequences.
 * @param index Word index for seeding.
 * @param ungapped_opts Ungapped search options.
 * @param gapped_opts Gapped search options.
 * @param strand Strand being searched.
 * @return Final vector of gapped HSPs.
 */
[[nodiscard]] std::vector<Hsp> search_gapped(
    std::span<const uint8_t> query,
    const Database& db,
    const WordIndex& index,
    const ExtensionOptions& ungapped_opts = {},
    const GappedOptions& gapped_opts = {},
    Strand strand = Strand::Plus
);

/**
 * @brief End-to-end gapped BLAST-like search pipeline across both Plus and Minus strands.
 *
 * @param query Encoded query sequence.
 * @param db Database containing subject sequences.
 * @param index Word index for seeding.
 * @param ungapped_opts Ungapped search options.
 * @param gapped_opts Gapped search options.
 * @return Final vector of gapped HSPs from both strands.
 */
[[nodiscard]] std::vector<Hsp> search_gapped_both_strands(
    std::span<const uint8_t> query,
    const Database& db,
    const WordIndex& index,
    const ExtensionOptions& ungapped_opts = {},
    const GappedOptions& gapped_opts = {}
);

} // namespace blastcpp
