#pragma once

#include <cstdint>
#include <cstddef>
#include <string>
#include <vector>
#include <optional>
#include <span>
#include <string_view>

namespace blastcpp {

/**
 * @brief Representation of the sequence strand for nucleotide alignments.
 */
enum class Strand : uint8_t {
    Plus = 0,
    Minus = 1
};

/**
 * @brief Represents a single nucleotide sequence record loaded from a source such as FASTA.
 *
 * Sequence data is stored in memory as a vector of encoded codes (one byte per base):
 * A=0, C=1, G=2, T=3, and N=4 (ambiguous / wildcard).
 */
struct SeqRecord {
    std::string id;                  ///< Primary sequence identifier
    std::string description;         ///< Full header description / comment
    std::vector<uint8_t> codes;      ///< Encoded nucleotide codes (0=A, 1=C, 2=G, 3=T, 4=N)
};

/**
 * @brief Represents a High-Scoring Segment Pair (HSP) between query and subject sequences.
 *
 * Coordinates are 0-based, half-open intervals [start, end) on plus-strand coordinates
 * of query and subject sequences.
 */
struct Hsp {
    size_t query_start{0};           ///< Query start offset (0-based, inclusive)
    size_t query_end{0};             ///< Query end offset (0-based, exclusive)
    size_t subj_start{0};            ///< Subject start offset (0-based, inclusive)
    size_t subj_end{0};              ///< Subject end offset (0-based, exclusive)
    int64_t score{0};                ///< Raw alignment score
    Strand strand{Strand::Plus};     ///< Alignment strand (Plus or Minus)
    std::optional<std::string> query_align;  ///< Aligned query string with gaps if generated
    std::optional<std::string> subj_align;   ///< Aligned subject string with gaps if generated
    std::optional<std::string> cigar;        ///< CIGAR string representation (e.g. 100M)
    size_t identities{0};            ///< Number of identical base matches
    size_t mismatches{0};            ///< Number of mismatching bases
    size_t gaps{0};                  ///< Number of gap characters
    double bit_score{0.0};           ///< Normalized bit score
    double evalue{0.0};              ///< Expectation value (E-value)
};

} // namespace blastcpp
