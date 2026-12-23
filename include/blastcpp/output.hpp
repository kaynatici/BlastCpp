#pragma once

#include "blastcpp/search.hpp"
#include <string>
#include <string_view>
#include <ostream>
#include <vector>

namespace blastcpp {

struct SearchResult;

/**
 * @brief Output formatting options.
 */
enum class OutputFormat {
    Pairwise,  ///< outfmt 0: Standard pairwise text alignment report
    Tsv,       ///< outfmt 6: Tab-separated tabular columns
    Json       ///< json: Structured JSON output for web frontend
};

/**
 * @brief Parses output format string ("6", "0", "json", "tsv", "pairwise").
 */
[[nodiscard]] OutputFormat parse_output_format(std::string_view fmt_str);

/**
 * @brief Formats an Expectation value (E-value) following standard BLAST conventions.
 *
 * Examples: 0.0, 2e-45, 1.5e-04, 0.05, 12.5.
 */
[[nodiscard]] std::string format_evalue(double evalue);

/**
 * @brief Formats a normalized bit score to 1 decimal place (e.g. "91.5").
 */
[[nodiscard]] std::string format_bitscore(double bit_score);

/**
 * @brief Formats percent identity to 2 decimal places (e.g. "100.00").
 */
[[nodiscard]] std::string format_pident(double pident);

/**
 * @brief Writes outfmt 6 TSV columns for a QueryResult.
 *
 * Columns: qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore
 */
void write_outfmt6(std::ostream& os, const QueryResult& result);

/**
 * @brief Writes outfmt 0 pairwise human-readable alignment report.
 */
void write_outfmt0(std::ostream& os, const QueryResult& result, const Database& db);

/**
 * @brief Writes outfmt 0 pairwise report using database sequence count and length numbers.
 */
void write_outfmt0(std::ostream& os, const QueryResult& result, size_t num_sequences, size_t total_length);

/**
 * @brief Writes JSON representation for web frontend.
 */
void write_json(std::ostream& os, const QueryResult& result);

/**
 * @brief Writes multiple query results in the specified format.
 */
void write_results(
    std::ostream& os,
    const std::vector<QueryResult>& results,
    const Database& db,
    OutputFormat format
);

void write_results(
    std::ostream& os,
    const std::vector<QueryResult>& results,
    const DatabaseIndex& db_index,
    OutputFormat format
);

/**
 * @brief Formats results as outfmt 6 TSV string.
 */
[[nodiscard]] std::string format_outfmt6(const std::vector<QueryResult>& results);

/**
 * @brief Formats results as outfmt 0 pairwise text alignment string.
 */
[[nodiscard]] std::string format_outfmt0(const std::vector<QueryResult>& results, const Database& db);
[[nodiscard]] std::string format_outfmt0(const SearchResult& result);

/**
 * @brief Formats results and metadata as JSON string.
 */
[[nodiscard]] std::string format_json(
    const std::vector<QueryResult>& results,
    const Database& db,
    const SearchParams& params = {}
);
[[nodiscard]] std::string format_json(const SearchResult& result);

} // namespace blastcpp
