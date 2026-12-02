#include "blastcpp/logger.hpp"
#include <iomanip>
#include <sstream>
#include <ctime>

namespace blastcpp {

namespace {

std::string get_iso8601_utc_now() {
    auto now = std::chrono::system_clock::now();
    auto tt = std::chrono::system_clock::to_time_t(now);
    std::tm gm{};
#ifdef _WIN32
    gmtime_s(&gm, &tt);
#else
    gmtime_r(&tt, &gm);
#endif
    char buf[32];
    std::strftime(buf, sizeof(buf), "%Y-%m-%dT%H:%M:%SZ", &gm);
    return std::string(buf);
}

} // namespace

// ---------------- JsonLogger ----------------

JsonLogger::JsonLogger(LoggerConfig config) : config_(std::move(config)) {
    if (config_.enabled) {
        std::lock_guard<std::mutex> lock(mutex_);
        open_stream_locked();
    }
}

JsonLogger::~JsonLogger() {
    std::lock_guard<std::mutex> lock(mutex_);
    if (stream_.is_open()) {
        stream_.flush();
        stream_.close();
    }
}

void JsonLogger::open_stream_locked() {
    if (!config_.enabled) return;
    try {
        if (config_.log_path.has_parent_path()) {
            std::filesystem::create_directories(config_.log_path.parent_path());
        }
        if (std::filesystem::exists(config_.log_path)) {
            current_file_size_ = std::filesystem::file_size(config_.log_path);
        } else {
            current_file_size_ = 0;
        }
        stream_.open(config_.log_path, std::ios::out | std::ios::app);
    } catch (...) {}
}

void JsonLogger::rotate_locked() {
    if (stream_.is_open()) {
        stream_.flush();
        stream_.close();
    }

    try {
        if (config_.max_files > 1) {
            for (size_t i = config_.max_files - 1; i >= 1; --i) {
                auto old_file = config_.log_path.string() + "." + std::to_string(i);
                auto new_file = config_.log_path.string() + "." + std::to_string(i + 1);

                if (std::filesystem::exists(new_file)) {
                    std::filesystem::remove(new_file);
                }
                if (std::filesystem::exists(old_file)) {
                    std::filesystem::rename(old_file, new_file);
                }
            }

            auto first_rot = config_.log_path.string() + ".1";
            if (std::filesystem::exists(first_rot)) {
                std::filesystem::remove(first_rot);
            }
            if (std::filesystem::exists(config_.log_path)) {
                std::filesystem::rename(config_.log_path, first_rot);
            }
        } else {
            // max_files == 1 -> truncate
            if (std::filesystem::exists(config_.log_path)) {
                std::filesystem::remove(config_.log_path);
            }
        }
    } catch (...) {}

    current_file_size_ = 0;
    stream_.open(config_.log_path, std::ios::out | std::ios::trunc);
}

void JsonLogger::log(const LogEntry& entry) {

    nlohmann::json j;
    j["timestamp"] = entry.timestamp.empty() ? get_iso8601_utc_now() : entry.timestamp;
    j["level"] = entry.level;
    j["backend"] = entry.backend;
    j["job_id"] = entry.job_id;
    j["db"] = entry.db;
    j["query_length"] = entry.query_length;
    j["duration_ms"] = entry.duration_ms;
    j["status"] = entry.status;
    if (!entry.error_code.empty()) {
        j["error_code"] = entry.error_code;
    }
    if (!entry.message.empty()) {
        j["message"] = entry.message;
    }

    std::string line = j.dump() + "\n";

    std::lock_guard<std::mutex> lock(mutex_);
    // Checked under the lock: reconfigure() may change config_ concurrently.
    if (!config_.enabled) return;
    if (!stream_.is_open()) {
        open_stream_locked();
    }

    if (config_.max_bytes > 0 && (current_file_size_ + line.size() > config_.max_bytes)) {
        rotate_locked();
    }

    if (stream_.is_open()) {
        stream_ << line;
        stream_.flush();
        current_file_size_ += line.size();
    }
}

void JsonLogger::log(std::string level, std::string backend, std::string job_id,
                     std::string db, size_t query_len, double duration_ms,
                     std::string status, std::string error_code, std::string message) {
    LogEntry entry;
    entry.level = std::move(level);
    entry.backend = std::move(backend);
    entry.job_id = std::move(job_id);
    entry.db = std::move(db);
    entry.query_length = query_len;
    entry.duration_ms = duration_ms;
    entry.status = std::move(status);
    entry.error_code = std::move(error_code);
    entry.message = std::move(message);
    log(entry);
}

void JsonLogger::reconfigure(LoggerConfig config) {
    std::lock_guard<std::mutex> lock(mutex_);
    if (stream_.is_open()) {
        stream_.flush();
        stream_.close();
    }
    config_ = std::move(config);
    if (config_.enabled) {
        open_stream_locked();
    }
}

LoggerConfig JsonLogger::config() const {
    std::lock_guard<std::mutex> lock(mutex_);
    return config_;
}

void JsonLogger::flush() {
    std::lock_guard<std::mutex> lock(mutex_);
    if (stream_.is_open()) {
        stream_.flush();
    }
}

JsonLogger& JsonLogger::instance() {
    static JsonLogger s_instance;
    return s_instance;
}

// ---------------- RateLimiter ----------------

RateLimiter::RateLimiter(size_t max_requests, std::chrono::seconds window, ClockFn clock_fn)
    : max_requests_(max_requests), window_(window), clock_fn_(std::move(clock_fn)) {}

RateLimiter::CheckResult RateLimiter::check_and_record(const std::string& ip) {
    std::lock_guard<std::mutex> lock(mutex_);
    auto now = clock_fn_();
    // Drop clients whose whole history has expired, at most once per window,
    // so the map stays bounded by the clients seen in the last window.
    if (now - last_sweep_ > window_) {
        sweep_expired_locked(now);
        last_sweep_ = now;
    }
    auto& history = requests_[ip];

    while (!history.empty() && (now - history.front() > window_)) {
        history.pop_front();
    }

    if (history.size() >= max_requests_) {
        auto oldest = history.front();
        auto elapsed = std::chrono::duration_cast<std::chrono::seconds>(now - oldest);
        int retry_after = static_cast<int>(window_.count() - elapsed.count());
        if (retry_after <= 0) retry_after = 1;
        return {false, retry_after};
    }

    history.push_back(now);
    return {true, 0};
}

void RateLimiter::sweep_expired_locked(std::chrono::system_clock::time_point now) {
    for (auto it = requests_.begin(); it != requests_.end();) {
        if (it->second.empty() || now - it->second.back() > window_) {
            it = requests_.erase(it);
        } else {
            ++it;
        }
    }
}

size_t RateLimiter::tracked_clients() {
    std::lock_guard<std::mutex> lock(mutex_);
    return requests_.size();
}

void RateLimiter::set_clock(ClockFn clock_fn) {
    std::lock_guard<std::mutex> lock(mutex_);
    clock_fn_ = std::move(clock_fn);
}

void RateLimiter::set_limits(size_t max_requests, std::chrono::seconds window) {
    std::lock_guard<std::mutex> lock(mutex_);
    max_requests_ = max_requests;
    window_ = window;
}

void RateLimiter::reset() {
    std::lock_guard<std::mutex> lock(mutex_);
    requests_.clear();
}

} // namespace blastcpp
