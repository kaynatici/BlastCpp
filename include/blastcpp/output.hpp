#pragma once

#include "blastcpp/search.hpp"
#include <ostream>

namespace blastcpp {

/**
 * @brief Output format types supported by the blastcpp CLI and library.
 */
enum class OutputFormat {
    Pairwise,  ///< Standard BLAST pairwise text alignment format (BLAST outfmt 0 style)
    Tabular,   ///< Tab-delimited format (BLAST outfmt 6 style)
    Json       ///< Structured JSON output for web UI / APIs
};

/**
 * @brief Formats query results as a tab-separated report (similar to BLAST outfmt 6).
 *
 * @param results Query search results.
 * @param out Output stream.
 */
void print_tabular(const QueryResult& results, std::ostream& out);

/**
 * @brief Formats query results as pairwise alignments (similar to BLAST outfmt 0).
 *
 * @param results Query search results.
 * @param out Output stream.
 */
void print_pairwise(const QueryResult& results, std::ostream& out);

} // namespace blastcpp
