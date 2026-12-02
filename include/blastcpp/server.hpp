#pragma once

#include "blastcpp/types.hpp"
#include "blastcpp/index.hpp"
#include "blastcpp/search.hpp"
#include "blastcpp/output.hpp"
#include "blastcpp/backend.hpp"
#include "blastcpp/backend_local.hpp"
#include "blastcpp/backend_blastplus.hpp"
#include "blastcpp/backend_ncbi.hpp"
#include "blastcpp/logger.hpp"
#include <nlohmann/json.hpp>
#include <string>
#include <vector>
#include <memory>
#include <unordered_map>
#include <mutex>
#include <thread>
#include <queue>
#include <condition_variable>
#include <atomic>
#include <chrono>
#include <filesystem>
#include <functional>
#include <stop_token>

namespace httplib {
class Server;
}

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
/// Maximum accepted HTTP request body; larger requests are rejected with 413
/// before their body is read.
inline constexpr size_t kMaxRequestBodyBytes = 5 * 1024 * 1024;

/**
 * @brief Determines the client address used for rate limiting.
 *
 * X-Forwarded-For is only honoured when the direct peer is a trusted proxy.
 * The header is then read from the right, skipping trusted proxies, and the
 * first other address is the client. Addresses further left were supplied by
 * the client itself and could be forged, so they are never used.
 */
[[nodiscard]] std::string resolve_client_ip(
    const std::string& remote_addr,
    const std::string& forwarded_for,
    const std::vector<std::string>& trusted_proxies
);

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

/**
 * @brief Background search job descriptor.
 */
struct Job {
    std::string id;
    std::chrono::system_clock::time_point created_at;
    std::atomic<JobStatus> status{JobStatus::Queued};
    std::atomic<int> progress{0}; // 0 - 100
    std::string stage{"queued"};
    std::string error_message;
    double search_time_ms{0.0};

    std::string db_name;
    std::vector<SeqRecord> query_records;
    SearchParams params;
    std::shared_ptr<const DatabaseIndex> db_idx;
    std::vector<QueryResult> results;
    std::stop_source stop_source;   ///< Requested by cancel(); observed by the running search

    mutable std::mutex job_mutex;
};

/**
 * @brief Fixed-size worker thread pool for asynchronous job execution.
 */
class ThreadPool {
public:
    explicit ThreadPool(size_t num_threads = std::thread::hardware_concurrency());
    ~ThreadPool();

    ThreadPool(const ThreadPool&) = delete;
    ThreadPool& operator=(const ThreadPool&) = delete;

    /**
     * @brief Enqueues a callable task.
     */
    void enqueue(std::function<void()> task);

    /**
     * @brief Gracefully shuts down workers and finishes pending tasks.
     */
    void stop();

    [[nodiscard]] size_t num_threads() const { return workers_.size(); }

private:
    std::vector<std::thread> workers_;
    std::queue<std::function<void()>> tasks_;
    std::mutex queue_mutex_;
    std::condition_variable cv_;
    std::atomic<bool> stopping_{false};
};

/**
 * @brief Thread-safe in-memory job store and background dispatcher.
 */
class JobManager {
public:
    explicit JobManager(size_t num_threads = std::thread::hardware_concurrency());
    ~JobManager();

    /**
     * @brief Submits a new search job to the thread pool.
     * @return Generated unique job ID.
     */
    std::string submit_job(
        std::string db_name,
        std::vector<SeqRecord> query_records,
        SearchParams params,
        std::shared_ptr<const DatabaseIndex> db_idx
    );

    /**
     * @brief Looks up a job by ID. Automatically purges expired jobs.
     */
    [[nodiscard]] std::shared_ptr<Job> get_job(const std::string& id);

    /**
     * @brief Removes jobs that were created longer than max_age ago.
     */
    void cleanup_expired(std::chrono::seconds max_age = std::chrono::hours(1));

private:
    std::mutex mutex_;
    std::unordered_map<std::string, std::shared_ptr<Job>> jobs_;
    ThreadPool pool_;
};

/**
 * @brief HTTP server configuration parameters.
 */
struct ServerConfig {
    std::string host{"0.0.0.0"};
    int port{8080};
    std::filesystem::path data_dir{"data"};
    std::filesystem::path web_dir{"web"};
    std::filesystem::path config_file{"config.json"};
    std::string blastn_path{"blastn"};
    std::filesystem::path blastdb_dir{"data"};
    size_t num_threads{std::thread::hardware_concurrency() > 0 ? std::thread::hardware_concurrency() : 2};
    size_t max_query_length{100'000};
};

/**
 * @brief REST HTTP server providing database discovery, multi-backend BLAST job dispatching, and static web UI hosting.
 */
class BlastServer {
public:
    explicit BlastServer(ServerConfig config);
    ~BlastServer();

    BlastServer(const BlastServer&) = delete;
    BlastServer& operator=(const BlastServer&) = delete;

    /**
     * @brief Starts the HTTP server.
     * @param async If true, runs the event loop in a background thread.
     * @return True if bound and started successfully.
     */
    bool start(bool async = false);

    /**
     * @brief Stops the running server.
     */
    void stop();

    [[nodiscard]] bool is_running() const { return running_.load(); }
    [[nodiscard]] int bound_port() const { return bound_port_; }
    [[nodiscard]] DatabaseRegistry& registry() { return *db_registry_; }
    [[nodiscard]] const DatabaseRegistry& registry() const { return *db_registry_; }
    [[nodiscard]] BackendRegistry& backend_registry() { return backend_registry_; }
    [[nodiscard]] const BackendRegistry& backend_registry() const { return backend_registry_; }

    void set_rate_limiter_clock(RateLimiter::ClockFn fn);
    void set_rate_limits(size_t max_req, std::chrono::seconds window);
    RateLimiter& rate_limiter() { return *rate_limiter_; }

private:
    void setup_routes();

    ServerConfig config_;
    AppConfig app_config_;
    std::shared_ptr<DatabaseRegistry> db_registry_;
    std::shared_ptr<LocalEngineBackend> local_backend_;
    std::shared_ptr<BlastPlusBackend> blastplus_backend_;
    std::shared_ptr<NcbiRemoteBackend> ncbi_backend_;
    BackendRegistry backend_registry_;

    mutable std::mutex jobs_map_mutex_;
    std::unordered_map<std::string, std::string> job_to_backend_;

    std::unique_ptr<httplib::Server> svr_;
    std::thread server_thread_;
    std::atomic<bool> running_{false};
    int bound_port_{-1};
    std::unique_ptr<RateLimiter> rate_limiter_;
};

} // namespace blastcpp
