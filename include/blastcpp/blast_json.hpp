#pragma once

#include "blastcpp/types.hpp"

#include <nlohmann/json.hpp>

#include <string_view>

namespace blastcpp {

/**
 * @brief Converts one "hsps" entry of BLAST JSON output (blastn -outfmt 15,
 * NCBI URL API JSON2) into an Hsp.
 *
 * Coordinates become 0-based half-open plus-strand intervals; a hit on the
 * minus strand (hit_strand "Minus" or hit_from > hit_to) gets
 * Strand::Minus. Alignment rows are kept when present, and gap openings and
 * the CIGAR string are derived from them.
 */
[[nodiscard]] Hsp parse_blast_json_hsp(const nlohmann::json& hsp_json);

/// Number of gap openings (runs of '-') across both alignment rows.
[[nodiscard]] size_t count_gap_opens(std::string_view qseq, std::string_view hseq);

} // namespace blastcpp
