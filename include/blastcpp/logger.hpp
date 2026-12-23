#pragma once

#include <string>
#include <mutex>
#include <fstream>
#include <filesystem>
#include <chrono>
#include <memory>
#include <deque>
#include <functional>
#include <unordered_map>
#include <nlohmann/json.hpp>

namespace blastcpp {

struct LoggerConfig {
    std::filesystem::path log_path{"logs/blastcpp.log"};
    size_t max_bytes{10 * 1024 * 1024}; // 10 MB default
    size_t max_files{5};
    bool enabled{true};
};

struct LogEntry {
    std::string timestamp; // ISO 8601 UTC
    std::string level{"INFO"};
    std::string backend;
    std::string job_id;
    std::string db;
    size_t query_length{0};
    double duration_ms{0.0};
    std::string status;
    std::string error_code;
    std::string message;
};

/**
 * @brief Thread-safe JSON-lines structured logger with size-based log rotation.
 * 
 * Safety Guarantee: NEVER logs full query sequences or secret credentials (email, api keys).
 */
class JsonLogger {
public:
    explicit JsonLogger(LoggerConfig config = {});
    ~JsonLogger();

    JsonLogger(const JsonLogger&) = delete;
    JsonLogger& operator=(const JsonLogger&) = delete;

    void log(const LogEntry& entry);
    void log(std::string level, std::string backend, std::string job_id,
             std::string db, size_t query_len, double duration_ms,
             std::string status, std::string error_code = "", std::string message = "");

    void reconfigure(LoggerConfig config);
    /// Returns a copy: a reference would outlive the lock that protects it.
    [[nodiscard]] LoggerConfig config() const;
    void flush();

    static JsonLogger& instance();

private:
    void rotate_locked();
    void open_stream_locked();

    mutable std::mutex mutex_;
    LoggerConfig config_;
    std::ofstream stream_;
    size_t current_file_size_{0};
};

/**
 * @brief Thread-safe per-client-IP sliding window rate limiter.
 */
class RateLimiter {
public:
    using ClockFn = std::function<std::chrono::system_clock::time_point()>;

    explicit RateLimiter(
        size_t max_requests = 30,
        std::chrono::seconds window = std::chrono::seconds(60),
        ClockFn clock_fn = []() { return std::chrono::system_clock::now(); }
    );

    struct CheckResult {
        bool allowed{true};
        int retry_after_seconds{0};
    };

    CheckResult check_and_record(const std::string& ip);
    void set_clock(ClockFn clock_fn);
    void set_limits(size_t max_requests, std::chrono::seconds window);
    void reset();

    /// Number of clients currently holding request history (for monitoring/tests).
    [[nodiscard]] size_t tracked_clients();

private:
    void sweep_expired_locked(std::chrono::system_clock::time_point now);

    std::mutex mutex_;
    size_t max_requests_;
    std::chrono::seconds window_;
    ClockFn clock_fn_;
    std::chrono::system_clock::time_point last_sweep_{};
    std::unordered_map<std::string, std::deque<std::chrono::system_clock::time_point>> requests_;
};

} // namespace blastcpp
