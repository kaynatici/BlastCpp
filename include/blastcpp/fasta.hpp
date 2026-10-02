#pragma once

#include "blastcpp/types.hpp"
#include <string>
#include <vector>
#include <filesystem>
#include <istream>

namespace blastcpp {

/**
 * @brief Reads all nucleotide sequence records from a FASTA formatted input stream.
 *
 * Header lines starting with '>' are parsed for sequence IDs and descriptions.
 * Sequence lines are concatenated and encoded into codes.
 *
 * @param input Input stream containing FASTA data.
 * @return Vector of parsed SeqRecord objects.
 */
[[nodiscard]] std::vector<SeqRecord> read_fasta(std::istream& input);

/**
 * @brief Reads all nucleotide sequence records from a FASTA file on disk.
 *
 * @param path Path to the FASTA file.
 * @return Vector of parsed SeqRecord objects.
 */
[[nodiscard]] std::vector<SeqRecord> read_fasta_file(const std::filesystem::path& path);

} // namespace blastcpp
