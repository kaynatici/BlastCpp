#pragma once

#include <filesystem>
#include <functional>
#include <ostream>
#include <string_view>

namespace blastcpp {

/**
 * @brief Writes a file through a temporary sibling that is renamed over
 * @p path once it has been written and flushed successfully.
 *
 * Readers that memory-mapped the previous file keep a valid mapping (its
 * inode is never truncated), concurrent readers never observe a partially
 * written file, and a failed write (e.g. disk full) leaves the previous file
 * untouched. The temporary file is removed on failure.
 *
 * @throws std::runtime_error if the file cannot be written or renamed, or
 *         whatever @p write throws.
 */
void write_file_atomically(const std::filesystem::path& path,
                           const std::function<void(std::ostream&)>& write);

/// Convenience overload writing @p content verbatim.
void write_file_atomically(const std::filesystem::path& path, std::string_view content);

} // namespace blastcpp
