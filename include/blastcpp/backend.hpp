#pragma once

#include "blastcpp/types.hpp"
#include "blastcpp/search.hpp"
#include "blastcpp/index.hpp"
#include <string>
#include <vector>
#include <memory>
#include <optional>
#include <filesystem>
#include <mutex>
#include <atomic>
#include <unordered_map>
#include <chrono>
#include <nlohmann/json.hpp>

namespace blastcpp {

/**
 * @brief Information about a database exposed by a backend.
 */
struct DbInfo {
    std::string name;
    std::string description;
    std::string backend;
    std::string size_info;
    size_t sequences{0};
    size_t total_length{0};
    uint32_t word_size{0};
};

/**
 * @brief Availability status and diagnostic reason for a backend.
 */
struct BackendAvailability {
    bool available{true};
    std::string reason;
};

/**
 * @brief Status and progress of an asynchronous search job.
 */
struct JobStatusInfo {
    JobStatus status{JobStatus::Queued};
    int progress{0}; // 0 - 100
    std::string stage{"queued"};
    std::string error_message;
};

/**
 * @brief Comprehensive search result aggregated across queries and database info.
 */
struct SearchResult {
    std::vector<QueryResult> results;
    std::string backend{"local_engine"};
    std::string db_name;
    size_t db_num_sequences{0};
    size_t db_total_length{0};
    SearchParams params;
    std::string raw_outfmt6;
};

using JobHandle = std::string;

/**
 * @brief Abstract interface for sequence alignment search backends.
 */
class SearchBackend {
public:
    virtual ~SearchBackend() = default;

    /**
     * @brief Unique identifier name of the backend (e.g., "local_engine", "blastplus", "ncbi_remote").
     */
    [[nodiscard]] virtual std::string name() const = 0;

    /**
     * @brief Human-readable display label in Turkish.
     */
    [[nodiscard]] virtual std::string display_name() const = 0;

    /**
     * @brief Checks whether the backend is available and functional.
     */
    [[nodiscard]] virtual BackendAvailability is_available() const = 0;

    /**
     * @brief Lists all databases available under this backend.
     */
    [[nodiscard]] virtual std::vector<DbInfo> list_databases() const = 0;

    /**
     * @brief Submits an asynchronous search job.
     */
    virtual JobHandle submit(
        std::string db_name,
        std::vector<SeqRecord> query_records,
        SearchParams params
    ) = 0;

    /**
     * @brief Polls the status and progress of a previously submitted job.
     */
    [[nodiscard]] virtual JobStatusInfo poll(const JobHandle& handle) = 0;

    /**
     * @brief Fetches the completed search results for a job.
     */
    [[nodiscard]] virtual SearchResult fetch(const JobHandle& handle) = 0;

    /**
     * @brief Requests cancellation of a job.
     */
    virtual void cancel(const JobHandle& handle) = 0;
};

/**
 * @brief Application configuration schema loaded from config.json.
 */
struct AppLimits {
    size_t max_query_length{100'000};
    size_t max_concurrent_jobs{4};
    int timeout_seconds{600};
    size_t max_blastn_processes{2};
};

struct AppConfig {
    std::string blastn_path{"blastn"};
    std::filesystem::path blastdb_dir{"data"};
    std::vector<std::string> enabled_backends{"local_engine", "blastplus"};
    AppLimits limits;

    static AppConfig load_from_file(const std::filesystem::path& config_path);
    static AppConfig from_json(const nlohmann::json& j);
};

/**
 * @brief Registry of available SearchBackend instances.
 */
class BackendRegistry {
public:
    BackendRegistry() = default;

    void register_backend(std::shared_ptr<SearchBackend> backend);

    [[nodiscard]] std::shared_ptr<SearchBackend> get(const std::string& name) const;
    [[nodiscard]] bool contains(const std::string& name) const;
    [[nodiscard]] std::vector<std::shared_ptr<SearchBackend>> list_all() const;
    [[nodiscard]] std::vector<std::shared_ptr<SearchBackend>> list_available() const;

private:
    mutable std::mutex mutex_;
    std::unordered_map<std::string, std::shared_ptr<SearchBackend>> backends_;
    std::vector<std::string> order_;
};

} // namespace blastcpp
