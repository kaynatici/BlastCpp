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
#include "blastcpp/database_registry.hpp"
#include "blastcpp/job_manager.hpp"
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
class ContentReader;
struct Request;
struct Response;
}

namespace blastcpp {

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

    // REST endpoint handlers (server_routes.cpp)
    void handle_list_backends(const httplib::Request& req, httplib::Response& res);
    void handle_list_databases(const httplib::Request& req, httplib::Response& res);
    void handle_submit(const httplib::Request& req, httplib::Response& res,
                       const httplib::ContentReader& content_reader);
    void handle_job_status(const httplib::Request& req, httplib::Response& res);
    void handle_cancel(const httplib::Request& req, httplib::Response& res);
    void handle_result(const httplib::Request& req, httplib::Response& res);

    /// Backend that owns job_id, or nullptr.
    [[nodiscard]] std::shared_ptr<SearchBackend> find_backend_for_job(const std::string& job_id);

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
