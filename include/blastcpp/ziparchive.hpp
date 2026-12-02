#pragma once

#include <cstddef>
#include <string>
#include <string_view>
#include <vector>

namespace blastcpp {

/// One file extracted from a ZIP archive.
struct ZipEntry {
    std::string name;  ///< Path of the entry inside the archive
    std::string data;  ///< Uncompressed contents
};

/// True if @p data starts with a ZIP local file header ("PK\x03\x04").
[[nodiscard]] bool is_zip_archive(std::string_view data) noexcept;

/**
 * @brief Extracts all files from an in-memory ZIP archive.
 *
 * Supports the stored (0) and deflate (8) methods, which cover archives
 * produced by NCBI's URL API. Entries are read through the central
 * directory, every offset and size is bounds-checked, CRC-32 checksums are
 * verified, and the total uncompressed size is limited to
 * @p max_total_uncompressed to guard against decompression bombs.
 * Directory entries are skipped. ZIP64 and encrypted archives are rejected.
 *
 * @throws std::runtime_error on malformed, unsupported or oversized archives.
 */
[[nodiscard]] std::vector<ZipEntry> read_zip_archive(
    std::string_view data,
    size_t max_total_uncompressed = 512ULL * 1024 * 1024
);

} // namespace blastcpp
