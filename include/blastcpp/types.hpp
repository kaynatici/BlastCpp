#pragma once

#include <cstdint>
#include <cstddef>
#include <string>
#include <vector>
#include <optional>
#include <span>
#include <string_view>
#include <stdexcept>
#include <stop_token>

namespace blastcpp {

/**
 * @brief Thrown when a search observes a stop request on its std::stop_token.
 */
class SearchCancelled : public std::runtime_error {
public:
    SearchCancelled() : std::runtime_error("Search cancelled") {}
};

/**
 * @brief Throws SearchCancelled if a stop has been requested on @p stop.
 * A default-constructed token never requests a stop.
 */
inline void throw_if_cancelled(const std::stop_token& stop) {
    if (stop.stop_requested()) {
        throw SearchCancelled();
    }
}

/**
 * @brief Representation of the sequence strand for nucleotide alignments.
 */
enum class Strand : uint8_t {
    Plus = 0,
    Minus = 1
};

/**
 * @brief Alignment scoring parameters and gap penalties.
 * Default standard blastn nucleotide scoring: match = +2, mismatch = -3, gap_open = 5, gap_extend = 2.
 */
struct ScoringScheme {
    int32_t match{2};            ///< Reward for a matching nucleotide base (must be > 0)
    int32_t mismatch{-3};        ///< Penalty for a mismatching nucleotide base (must be < 0)
    int32_t gap_open{5};         ///< Cost to initiate a gap (must be >= 0)
    int32_t gap_extend{2};       ///< Cost per base to extend an existing gap (must be > 0)

    constexpr ScoringScheme() = default;
    constexpr ScoringScheme(int32_t m, int32_t mm, int32_t go = 5, int32_t ge = 2)
        : match(m), mismatch(mm), gap_open(go), gap_extend(ge) {
        validate();
    }

    constexpr void validate() const {
        if (match <= 0) {
            throw std::invalid_argument("Match score must be strictly positive (match > 0)");
        }
        if (mismatch >= 0) {
            throw std::invalid_argument("Mismatch penalty must be strictly negative (mismatch < 0)");
        }
        if (gap_open < 0) {
            throw std::invalid_argument("Gap open penalty cannot be negative");
        }
        if (gap_extend <= 0) {
            throw std::invalid_argument("Gap extend penalty must be strictly positive");
        }
    }

    bool operator==(const ScoringScheme& other) const noexcept = default;
};

/// Alias for ScoringScheme
using ScoringParams = ScoringScheme;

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
    size_t subj_idx{0};              ///< Subject sequence index in database
    size_t query_start{0};           ///< Query start offset (0-based, inclusive)
    size_t query_end{0};             ///< Query end offset (0-based, exclusive)
    size_t subj_start{0};            ///< Subject start offset (0-based, inclusive)
    size_t subj_end{0};              ///< Subject end offset (0-based, exclusive)
    int64_t score{0};                ///< Raw alignment score
    Strand strand{Strand::Plus};     ///< Alignment strand (Plus or Minus)
    std::optional<std::string> query_align;  ///< Aligned query string with gaps if generated
    std::optional<std::string> midline;      ///< Match/mismatch midline ('|' and ' ')
    std::optional<std::string> subj_align;   ///< Aligned subject string with gaps if generated
    std::optional<std::string> cigar;        ///< CIGAR string representation (e.g. 100M)
    size_t identities{0};            ///< Number of identical base matches
    size_t mismatches{0};            ///< Number of mismatching bases
    size_t gap_opens{0};             ///< Number of gap opening events
    size_t gaps{0};                  ///< Number of gap characters
    double bit_score{0.0};           ///< Normalized bit score
    double evalue{0.0};              ///< Expectation value (E-value)
};

/**
 * @brief Job execution lifecycle status.
 */
enum class JobStatus : uint8_t {
    Queued = 0,
    Running = 1,
    Done = 2,
    Error = 3
};

[[nodiscard]] inline std::string to_string(JobStatus status) {
    switch (status) {
        case JobStatus::Queued:  return "queued";
        case JobStatus::Running: return "running";
        case JobStatus::Done:    return "done";
        case JobStatus::Error:   return "error";
    }
    return "queued";
}

} // namespace blastcpp

