#pragma once

#include "blastcpp/types.hpp"
#include "blastcpp/index.hpp"
#include "blastcpp/extend.hpp"
#include "blastcpp/stats.hpp"
#include <vector>
#include <span>

namespace blastcpp {

/**
 * @brief Search options and thresholds for a BLAST run.
 */
struct SearchOptions {
    ScoringParams scoring;
    KarlinAltschulParams stats;
    double evalue_threshold{10.0};
    size_t max_target_seqs{500};
    size_t max_hsps_per_target{5};
    bool search_both_strands{true};
};

/**
 * @brief Search hit representing all HSPs found for a specific database sequence.
 */
struct Hit {
    size_t subj_idx{0};
    std::string subj_id;
    std::string subj_desc;
    std::vector<Hsp> hsps;
};

/**
 * @brief Complete result set for a single query search.
 */
struct QueryResult {
    std::string query_id;
    std::string query_desc;
    size_t query_len{0};
    std::vector<Hit> hits;
};

/**
 * @brief Executes a BLAST search for a query sequence against a pre-indexed database.
 *
 * @param query Query sequence record.
 * @param db Database sequences.
 * @param index Pre-built k-mer index of the database.
 * @param options Search options and filters.
 * @return QueryResult containing matching hits and HSPs.
 */
[[nodiscard]] QueryResult search_query(
    const SeqRecord& query,
    std::span<const SeqRecord> db,
    const KmerIndex& index,
    const SearchOptions& options
);

} // namespace blastcpp
