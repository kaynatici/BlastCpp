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
#include <stdexcept>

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
    std::string rid;
    int rtoe{0};
    bool rtoe_warning{false};
    std::string web_url;
    double search_time_ms{0.0};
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
    double search_time_ms{0.0};
};

using JobHandle = std::string;

/// Why a job could not be polled, fetched or found.
enum class JobErrorCode {
    NotFound,     ///< No job with this id (unknown, or already removed)
    NotFinished,  ///< Results requested before the job completed
    Failed,       ///< The job ended with an error or was cancelled
};

/**
 * @brief Error raised by SearchBackend::poll() and fetch(). The message is the
 * user-facing (Turkish) text; the code drives the HTTP status.
 */
class JobError : public std::runtime_error {
public:
    JobError(JobErrorCode code, const std::string& message)
        : std::runtime_error(message), code_(code) {}
    [[nodiscard]] JobErrorCode code() const noexcept { return code_; }

private:
    JobErrorCode code_;
};

/// Result of SearchBackend::cancel().
enum class CancelOutcome {
    Cancelled,        ///< The job was queued or running and is now cancelled
    AlreadyFinished,  ///< The job had already completed or failed; nothing changed
    NotFound,         ///< No job with this id
};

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
    /**
     * @brief Cancels a queued or running job.
     * @return What happened: Cancelled, AlreadyFinished (the job had already
     *         completed or failed and is unchanged) or NotFound.
     */
    virtual CancelOutcome cancel(const JobHandle& handle) = 0;
};

/**
 * @brief Application configuration schema loaded from config.json.
 */
struct AppLimits {
    size_t max_query_length{100'000};
    size_t max_concurrent_jobs{4};
    int timeout_seconds{600};
    size_t max_blastn_processes{2};
    size_t job_retention_seconds{3600};  ///< Keep finished jobs this long
    size_t max_stored_jobs{1000};        ///< Keep at most this many finished jobs per backend
};

struct NcbiConfigSection {
    std::string email;
    std::string tool{"blastcpp"};
    std::string api_key;
    std::string base_url{"https://blast.ncbi.nlm.nih.gov/Blast.cgi"};
    double min_request_interval_seconds{10.0};
    double min_poll_interval_seconds{60.0};
    size_t max_concurrent_jobs{2};
    int timeout_seconds{1800};
    uint32_t max_daily_requests{100};
    std::filesystem::path counter_file{"data/ncbi_requests_counter.json"};
    std::filesystem::path jobs_file{"data/ncbi_remote_jobs.json"};
    size_t min_query_length{20};
    size_t max_query_length{10000};
};

struct ServerConfigSection {
    std::vector<std::string> cors_allowed_origins;
    /// Reverse proxies whose X-Forwarded-For header is honoured when
    /// identifying clients for rate limiting. Empty: the header is ignored.
    std::vector<std::string> trusted_proxies;
    size_t rate_limit_per_minute{60};
};

struct LoggingConfigSection {
    std::filesystem::path path{"logs/blastcpp.log"};
    size_t max_size_mb{10};
    size_t max_backups{5};
    bool enabled{true};
};

struct AppConfig {
    std::string blastn_path{"blastn"};
    std::filesystem::path blastdb_dir{"data"};
    NcbiConfigSection ncbi;
    std::vector<std::string> enabled_backends{"local_engine", "blastplus", "ncbi_remote"};
    AppLimits limits;
    ServerConfigSection server;
    LoggingConfigSection logging;

    static AppConfig load_from_file(const std::filesystem::path& config_path);
    static AppConfig from_json(const nlohmann::json& j);
};

/**
 * @brief Registry of available SearchBackend instances.
 */
/**
 * @brief Formats a floating-point parameter for an external tool or API call.
 *
 * Uses the shortest representation that round-trips (e.g. "1e-10", "0.001",
 * "10"). std::to_string() prints six fixed decimals and turns small E-value
 * thresholds such as 1e-10 into "0.000000".
 */
[[nodiscard]] std::string format_numeric_arg(double value);

/// Human-readable file size ("512 B", "1.5 KB", "2.0 MB", "1.2 GB").
[[nodiscard]] std::string format_file_size(uintmax_t bytes);

/**
 * @brief Returns a new random job identifier (RFC 4122 version 4 UUID).
 *
 * Job identifiers act as capabilities: anyone holding one can read the job's
 * results. All 122 random bits are therefore drawn from std::random_device
 * (the operating system's random source) for every identifier, instead of a
 * mt19937_64 seeded once with 32 bits, whose outputs could be predicted after
 * observing a single identifier.
 */
[[nodiscard]] std::string generate_job_id();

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
