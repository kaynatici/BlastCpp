#pragma once

#include "blastcpp/types.hpp"
#include "blastcpp/index.hpp"
#include "blastcpp/seed.hpp"
#include "blastcpp/extend.hpp"
#include "blastcpp/gapped.hpp"
#include "blastcpp/stats.hpp"
#include "blastcpp/dust.hpp"
#include <functional>
#include <cstdint>
#include <cstddef>
#include <string>
#include <vector>
#include <optional>
#include <stdexcept>


namespace blastcpp {

/**
 * @brief Search strand option.
 */
enum class StrandOption {
    Both,
    Plus,
    Minus
};

/**
 * @brief Parses strand option string ("both", "plus", "minus", "1", "2").
 */
[[nodiscard]] StrandOption parse_strand_option(std::string_view strand_str);

/**
 * @brief Converts StrandOption enum to string ("both", "plus", "minus").
 */
[[nodiscard]] std::string to_string(StrandOption strand_opt);

/**
 * @brief Comprehensive configuration parameters for nucleotide search.
 */
struct SearchParams {
    uint32_t word_size{11};                         ///< Seed k-mer word size (default 11, or 28 for fast megablast)
    ScoringScheme scoring{2, -3, 5, 2};             ///< Match reward, mismatch penalty, gap penalties
    double evalue_threshold{10.0};                  ///< Maximum Expectation value threshold (default 10)
    size_t max_target_seqs{100};                    ///< Maximum subject hits to retain per query (default 100)
    int32_t x_drop_ungapped{20};                    ///< Ungapped X-dropoff threshold (default 20)
    int32_t band_width{32};                         ///< Gapped alignment band half-width W (default 32)
    int32_t flank{100};                             ///< Window flanking bases around seed HSP (default 100)
    int32_t max_flank{1000};                        ///< Maximum flank allowed during dynamic expansion (default 1000)
    int32_t max_expansions{3};                      ///< Maximum dynamic expansion attempts per seed (default 3)
    HitRule hit_rule{HitRule::SingleHit};           ///< Seeding extension strategy (SingleHit / TwoHit)
    uint32_t window_a{40};                          ///< Window A for two-hit seeding rule (default 40)
    StrandOption strand{StrandOption::Both};        ///< Strands to search (Both, Plus, Minus)
    bool dust{true};                                ///< Enable DUST low-complexity masking for seeding (default true)
    size_t max_query_length{10'000'000};            ///< Maximum allowed query sequence length
    double max_overlap_fraction{0.5};               ///< HSP deduplication overlap threshold
    size_t max_dp_cells{64'000'000};                ///< Band cells per gapped alignment window (1 byte each, 0 = unlimited)
    uint64_t max_seed_hits{16'000'000};             ///< Seed hits held in memory at once (16 bytes each, 0 = unlimited)
    double gap_trigger_bits{27.0};                  ///< Min. ungapped bit score to start gapped extension (NCBI blastn default 27, 0 = off)
    size_t num_threads{0};                          ///< Worker thread count (0 = default hardware_concurrency)
    size_t max_threads{32};                         ///< Upper cap on worker threads
    std::optional<uint64_t> db_total_length_override;    ///< Global database length override for multi-volume stats
    std::optional<size_t> db_num_sequences_override;     ///< Global database sequence count override for multi-volume stats

    /**
     * @brief Validates all configuration parameters and throws descriptive error on invalid inputs.
     */
    void validate() const {
        if (word_size < 7 || (word_size > 13 && word_size != 28)) {
            throw std::invalid_argument("Word size must be between 7 and 13 (or 28 for fast megablast mode), got: " + std::to_string(word_size));
        }
        scoring.validate();
        (void)get_karlin_params(scoring, AlignmentType::Gapped);
        if (evalue_threshold <= 0.0) {
            throw std::invalid_argument("E-value threshold must be strictly positive (got: " + std::to_string(evalue_threshold) + ")");
        }
        if (max_target_seqs == 0) {
            throw std::invalid_argument("max_target_seqs must be at least 1");
        }
        if (x_drop_ungapped <= 0) {
            throw std::invalid_argument("Ungapped X-dropoff must be strictly positive (got: " + std::to_string(x_drop_ungapped) + ")");
        }
        if (band_width <= 0) {
            throw std::invalid_argument("Band width must be strictly positive (got: " + std::to_string(band_width) + ")");
        }
        if (flank < 0) {
            throw std::invalid_argument("Flank cannot be negative");
        }
        if (max_flank < flank) {
            throw std::invalid_argument("max_flank cannot be less than flank");
        }
        if (max_expansions < 0) {
            throw std::invalid_argument("max_expansions cannot be negative");
        }
        if (max_query_length == 0) {
            throw std::invalid_argument("max_query_length must be at least 1");
        }
        if (!(gap_trigger_bits >= 0.0) || gap_trigger_bits > 1000.0) {
            throw std::invalid_argument("gap_trigger_bits must be in [0, 1000] (got: " + std::to_string(gap_trigger_bits) + ")");
        }
        if (max_overlap_fraction <= 0.0 || max_overlap_fraction > 1.0) {
            throw std::invalid_argument("max_overlap_fraction must be in (0, 1] (got: " + std::to_string(max_overlap_fraction) + ")");
        }
    }
};

/**
 * @brief Aggregated alignment results for a single database subject sequence.
 */
struct SubjectHit {
    size_t subj_idx{0};              ///< 0-based subject sequence index in database
    std::string subj_id;             ///< Subject primary identifier
    std::string subj_description;    ///< Full subject description header
    size_t subj_length{0};           ///< Subject sequence length in bases
    std::vector<Hsp> hsps;           ///< List of non-overlapping HSPs for this subject
    int64_t max_score{0};            ///< Highest raw alignment score among HSPs
    int64_t total_score{0};          ///< Sum of raw alignment scores of all HSPs
    double best_bit_score{0.0};      ///< Highest normalized bit score
    double lowest_evalue{0.0};       ///< Lowest (best) Expectation value among HSPs
    double percent_identity{0.0};    ///< Percent identity of the best HSP
    double query_coverage{0.0};      ///< Percent of query sequence covered by HSPs (0.0 - 100.0)
};

/**
 * @brief Complete search results for a single query sequence.
 */
struct QueryResult {
    std::string query_id;            ///< Query sequence identifier
    std::string query_description;   ///< Query description header
    size_t query_length{0};          ///< Length of the query in bases
    std::vector<SubjectHit> hits;    ///< Retained subject hits sorted by E-value / bit score
};

/**
 * @brief Callback for search progress updates.
 * @param fraction Progress fraction between 0.0 and 1.0.
 * @param stage Current search stage name ("seeding", "ungapped", "gapped", "stats", "complete").
 */
using ProgressCallback = std::function<void(double fraction, std::string_view stage)>;

/**
 * @brief Executes the end-to-end nucleotide local alignment search pipeline for a query.
 *
 * Pipeline:
 *  1. Query encoding & optional DUST complexity masking for seeding.
 *  2. Multi-strand search (Plus, Minus, or Both).
 *  3. Seeding (CSR WordIndex) & diagonal grouping.
 *  4. Ungapped X-drop extension & score cutoff filtering.
 *  5. Banded affine-gap Smith-Waterman gapped extension.
 *  6. Redundant HSP overlap removal.
 *  7. Karlin-Altschul statistics (bit scores and E-values).
 *  8. Minus-strand coordinate conversion (query start < end, subject start > end).
 *  9. Grouping by subject, calculating summary metrics, sorting by lowest E-value,
 *     and truncating to max_target_seqs.
 *
 * @param db Database containing subject sequences.
 * @param index Pre-built CSR WordIndex for seeding.
 * @param query_record Query sequence record.
 * @param params Search configuration parameters.
 * @param progress_cb Optional progress callback function.
 * @param stop Optional stop token; when a stop is requested the search throws SearchCancelled.
 * @return Populated QueryResult.
 */
/**
 * @brief Percentage (0-100) of the query covered by the union of the HSPs'
 * query intervals.
 */
[[nodiscard]] double query_coverage_percent(size_t query_len, const std::vector<Hsp>& hsps);

[[nodiscard]] QueryResult search(
    const Database& db,
    const WordIndex& index,
    const SeqRecord& query_record,
    const SearchParams& params = {},
    ProgressCallback progress_cb = nullptr,
    std::stop_token stop = {}
);

/**
 * @brief Executes search across multiple query records.
 *
 * @param db Target database.
 * @param index Pre-built CSR WordIndex.
 * @param query_records Vector of query records.
 * @param params Search configuration parameters.
 * @param progress_cb Optional progress callback function.
 * @param stop Optional stop token; when a stop is requested the search throws SearchCancelled.
 * @return Vector of QueryResults (one per query).
 */
[[nodiscard]] std::vector<QueryResult> search_all(
    const Database& db,
    const WordIndex& index,
    const std::vector<SeqRecord>& query_records,
    const SearchParams& params = {},
    ProgressCallback progress_cb = nullptr,
    std::stop_token stop = {}
);

[[nodiscard]] QueryResult search(
    const DatabaseIndex& db_index,
    const SeqRecord& query_record,
    const SearchParams& params = {},
    ProgressCallback progress_cb = nullptr,
    std::stop_token stop = {}
);

[[nodiscard]] std::vector<QueryResult> search_all(
    const DatabaseIndex& db_index,
    const std::vector<SeqRecord>& query_records,
    const SearchParams& params = {},
    ProgressCallback progress_cb = nullptr,
    std::stop_token stop = {}
);

} // namespace blastcpp

