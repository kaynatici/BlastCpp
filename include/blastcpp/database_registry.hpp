#pragma once

#include "blastcpp/index.hpp"

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <memory>
#include <mutex>
#include <string>
#include <unordered_map>
#include <vector>

namespace blastcpp {

/**
 * @brief Metadata for a registered database.
 */
struct DatabaseInfo {
    std::string name;
    size_t sequences{0};
    size_t total_length{0};
    uint32_t word_size{0};
    uint64_t disk_bytes{0};
    size_t num_volumes{1};
};

/**
 * @brief In-memory registry for pre-indexed BLAST databases.
 */
class DatabaseRegistry {
public:
    DatabaseRegistry() = default;

    /**
     * @brief Scans a directory for .bidx files and loads each into memory.
     */
    void load_directory(const std::filesystem::path& dir_path);

    /**
     * @brief Adds or replaces an in-memory database index with a given name.
     */
    void add(std::string name, std::shared_ptr<DatabaseIndex> db_idx, uint64_t disk_bytes = 0);

    /**
     * @brief Retrieves a database index by name (thread-safe).
     */
    [[nodiscard]] std::shared_ptr<const DatabaseIndex> get(const std::string& name) const;

    /**
     * @brief Lists summary information for all registered databases.
     */
    [[nodiscard]] std::vector<DatabaseInfo> list() const;

    /**
     * @brief Checks if a database with the given name exists.
     */
    [[nodiscard]] bool contains(const std::string& name) const;

    /**
     * @brief Returns the number of loaded databases.
     */
    [[nodiscard]] size_t size() const;

private:
    struct Entry {
        std::shared_ptr<DatabaseIndex> index;
        uint64_t disk_bytes{0};
    };
    mutable std::mutex mutex_;
    std::unordered_map<std::string, Entry> databases_;
};

} // namespace blastcpp
