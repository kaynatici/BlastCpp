#include "blastcpp/database_registry.hpp"

#include <iostream>
#include <unordered_set>

namespace blastcpp {

// ---------------- DatabaseRegistry ----------------

void DatabaseRegistry::load_directory(const std::filesystem::path& dir_path) {
    if (!std::filesystem::exists(dir_path) || !std::filesystem::is_directory(dir_path)) {
        return;
    }

    std::unordered_set<std::string> volume_files;

    // 1. Scan for .nal multi-volume alias files
    for (const auto& entry : std::filesystem::directory_iterator(dir_path)) {
        if (entry.is_regular_file() && entry.path().extension() == ".nal") {
            try {
                auto alias_opt = read_database_alias(entry.path());
                if (alias_opt) {
                    uint64_t total_disk = entry.file_size();
                    for (const auto& vp : alias_opt->volume_paths) {
                        volume_files.insert(vp.filename().string());
                        std::error_code ec;
                        if (std::filesystem::exists(vp, ec)) {
                            total_disk += std::filesystem::file_size(vp, ec);
                        }
                    }
                    auto db_idx = std::make_shared<DatabaseIndex>(DatabaseIndex::load(entry.path()));
                    std::string name = entry.path().stem().string();
                    add(name, std::move(db_idx), total_disk);
                }
            } catch (const std::exception& e) {
                std::cerr << "Warning: Failed to load database alias '" << entry.path() << "': " << e.what() << '\n';
            }
        }
    }

    // 2. Scan for standalone .bidx files
    for (const auto& entry : std::filesystem::directory_iterator(dir_path)) {
        if (entry.is_regular_file() && entry.path().extension() == ".bidx") {
            if (volume_files.find(entry.path().filename().string()) != volume_files.end()) {
                continue; // Part of multi-volume database, skip standalone registration
            }
            try {
                uint64_t total_disk = entry.file_size();
                auto db_idx = std::make_shared<DatabaseIndex>(DatabaseIndex::load(entry.path()));
                std::string name = entry.path().stem().string();
                add(name, std::move(db_idx), total_disk);
            } catch (const std::exception& e) {
                std::cerr << "Warning: Failed to load database index '" << entry.path() << "': " << e.what() << '\n';
            }
        }
    }
}

void DatabaseRegistry::add(std::string name, std::shared_ptr<DatabaseIndex> db_idx, uint64_t disk_bytes) {
    std::lock_guard<std::mutex> lock(mutex_);
    databases_[std::move(name)] = Entry{std::move(db_idx), disk_bytes};
}

std::shared_ptr<const DatabaseIndex> DatabaseRegistry::get(const std::string& name) const {
    std::lock_guard<std::mutex> lock(mutex_);
    auto it = databases_.find(name);
    if (it != databases_.end()) {
        return it->second.index;
    }
    return nullptr;
}

std::vector<DatabaseInfo> DatabaseRegistry::list() const {
    std::lock_guard<std::mutex> lock(mutex_);
    std::vector<DatabaseInfo> infos;
    infos.reserve(databases_.size());
    for (const auto& [name, ent] : databases_) {
        if (ent.index) {
            infos.push_back(DatabaseInfo{
                .name = name,
                .sequences = ent.index->num_sequences(),
                .total_length = ent.index->total_length(),
                .word_size = ent.index->is_multi_volume() ? (ent.index->volumes().empty() ? 11 : ent.index->volumes().front().index().k()) : ent.index->index().k(),
                .disk_bytes = ent.disk_bytes,
                .num_volumes = ent.index->num_volumes()
            });
        }
    }
    return infos;
}

bool DatabaseRegistry::contains(const std::string& name) const {
    std::lock_guard<std::mutex> lock(mutex_);
    return databases_.find(name) != databases_.end();
}

size_t DatabaseRegistry::size() const {
    std::lock_guard<std::mutex> lock(mutex_);
    return databases_.size();
}

} // namespace blastcpp
