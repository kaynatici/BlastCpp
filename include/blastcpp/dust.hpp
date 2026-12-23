#pragma once

#include "blastcpp/types.hpp"
#include "blastcpp/encoding.hpp"
#include <cstdint>
#include <cstddef>
#include <vector>
#include <span>
#include <string_view>
#include <array>

namespace blastcpp {

/**
 * @brief Computes the symmetric DUST complexity score for a window of nucleotide codes.
 *
 * Based on Morgulis et al. (2006) "A Fast and Symmetric DUST Implementation to Mask
 * Low-Complexity DNA Sequences". The score measures triplet (3-mer) repetition:
 * 
 *   S = sum_{triplet t} (c(t) * (c(t) - 1) / 2)
 *   Score = (10.0 * S) / (L - 1)
 *
 * where L is the sequence window length, and c(t) is the count of triplet t in the window.
 * Triplet occurrences containing ambiguous bases (N) are ignored.
 *
 * @param window Sequence window of encoded nucleotide codes (0=A, 1=C, 2=G, 3=T, 4=N).
 * @return DUST complexity score (higher score indicates lower sequence complexity).
 */
[[nodiscard]] double dust_score(std::span<const uint8_t> window) noexcept;

/**
 * @brief Computes the symmetric DUST complexity score for an ASCII nucleotide sequence string.
 *
 * @param window_seq Sequence string view (e.g. "ACACACAC...").
 * @return DUST complexity score.
 */
[[nodiscard]] double dust_score(std::string_view window_seq);

/**
 * @brief Masks low-complexity regions in a nucleotide sequence using a sliding DUST window.
 *
 * Windows of length `window_size` (default 64) with DUST score >= `threshold` (default 20.0)
 * are marked and replaced with `CODE_N` (ambiguous/wildcard base).
 *
 * @param seq Encoded nucleotide sequence to mask.
 * @param window_size Window size in bases (default 64).
 * @param threshold DUST score threshold (default 20.0).
 * @return Copy of the sequence with low-complexity regions masked to CODE_N.
 */
[[nodiscard]] std::vector<uint8_t> dust_mask(
    std::span<const uint8_t> seq,
    size_t window_size = 64,
    double threshold = 20.0
);

/**
 * @brief Masks low-complexity regions in-place in a mutable nucleotide sequence span.
 *
 * @param seq Mutable span of encoded nucleotide codes.
 * @param window_size Window size in bases (default 64).
 * @param threshold DUST score threshold (default 20.0).
 */
void dust_mask_in_place(
    std::span<uint8_t> seq,
    size_t window_size = 64,
    double threshold = 20.0
);

/**
 * @brief Masks low-complexity regions in-place in a SeqRecord object.
 *
 * @param record Sequence record to mask in-place.
 * @param window_size Window size in bases (default 64).
 * @param threshold DUST score threshold (default 20.0).
 */
inline void dust_mask_record(
    SeqRecord& record,
    size_t window_size = 64,
    double threshold = 20.0
) {
    dust_mask_in_place(std::span<uint8_t>(record.codes), window_size, threshold);
}

} // namespace blastcpp
