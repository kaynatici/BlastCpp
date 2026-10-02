#pragma once

#include "blastcpp/types.hpp"
#include <string>
#include <string_view>
#include <vector>
#include <filesystem>
#include <istream>
#include <ostream>
#include <stdexcept>

namespace blastcpp {

/**
 * @brief Exception thrown when encountering formatting or semantic errors during FASTA I/O.
 */
class FastaError : public std::runtime_error {
public:
    explicit FastaError(const std::string& message) : std::runtime_error(message) {}
    explicit FastaError(const char* message) : std::runtime_error(message) {}
};

/**
 * @brief Reads all nucleotide sequence records from a FASTA formatted input stream.
 *
 * Handles:
 * - Multi-record FASTA files
 * - Blank lines (ignored)
 * - Windows CRLF and Unix LF line endings
 * - Case-insensitivity (lowercase automatically normalized to uppercase)
 * - '*' and '-' characters stripped out
 * - IUPAC ambiguity codes and any non-ACGT letters mapped to N (code 4)
 * - Separation of sequence ID (first token after '>') and description (remainder of header line)
 *
 * Throws FastaError on:
 * - Empty input or no records
 * - No '>' header found or data before header
 * - Header missing sequence identifier
 * - Record with an empty sequence
 * - Invalid characters that are not letters or stripped gap/stop symbols
 *
 * @param input Input stream containing FASTA formatted data.
 * @return Vector of parsed SeqRecord objects.
 * @throws FastaError on malformed or empty input.
 */
[[nodiscard]] std::vector<SeqRecord> read_fasta(std::istream& input);

/**
 * @brief Reads all nucleotide sequence records from a FASTA formatted string view.
 *
 * @param fasta_content In-memory FASTA string.
 * @return Vector of parsed SeqRecord objects.
 * @throws FastaError on malformed or empty input.
 */
[[nodiscard]] std::vector<SeqRecord> read_fasta(std::string_view fasta_content);

/**
 * @brief Reads all nucleotide sequence records from a FASTA file on disk.
 *
 * @param path Path to the FASTA file.
 * @return Vector of parsed SeqRecord objects.
 * @throws FastaError on file open error or malformed FASTA.
 */
[[nodiscard]] std::vector<SeqRecord> read_fasta_file(const std::filesystem::path& path);

/**
 * @brief Writes sequence records in FASTA format to an output stream.
 *
 * Sequence data is decoded back into uppercase ASCII characters ('A', 'C', 'G', 'T', 'N')
 * and wrapped to the specified column width.
 *
 * @param records Sequence records to serialize.
 * @param out Destination output stream.
 * @param line_width Number of sequence characters per line (default 60, 0 for unwrapped).
 */
void write_fasta(const std::vector<SeqRecord>& records, std::ostream& out, size_t line_width = 60);

/**
 * @brief Writes sequence records in FASTA format to a file on disk.
 *
 * @param records Sequence records to serialize.
 * @param path Destination file path.
 * @param line_width Number of sequence characters per line (default 60, 0 for unwrapped).
 * @throws FastaError if the target file cannot be created or opened for writing.
 */
void write_fasta_file(const std::vector<SeqRecord>& records, const std::filesystem::path& path, size_t line_width = 60);

} // namespace blastcpp
