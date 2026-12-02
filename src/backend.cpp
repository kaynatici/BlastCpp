#include "blastcpp/backend.hpp"

#include <charconv>
#include <iomanip>
#include <mutex>
#include <random>
#include <sstream>
#include <stdexcept>

namespace blastcpp {

// ---------------- Formatting helpers ----------------

std::string format_file_size(uintmax_t bytes) {
    if (bytes < 1024) {
        return std::to_string(bytes) + " B";
    }
    if (bytes < 1024 * 1024) {
        std::ostringstream ss;
        ss << std::fixed << std::setprecision(1) << (static_cast<double>(bytes) / 1024.0) << " KB";
        return ss.str();
    }
    if (bytes < 1024 * 1024 * 1024) {
        std::ostringstream ss;
        ss << std::fixed << std::setprecision(1) << (static_cast<double>(bytes) / (1024.0 * 1024.0)) << " MB";
        return ss.str();
    }
    std::ostringstream ss;
    ss << std::fixed << std::setprecision(1) << (static_cast<double>(bytes) / (1024.0 * 1024.0 * 1024.0)) << " GB";
    return ss.str();
}

// ---------------- Job identifiers ----------------

std::string generate_job_id() {
    static std::mutex rd_mutex;
    static std::random_device rd;
    uint64_t part1 = 0;
    uint64_t part2 = 0;
    {
        std::lock_guard<std::mutex> lock(rd_mutex);
        part1 = (static_cast<uint64_t>(rd()) << 32) | rd();
        part2 = (static_cast<uint64_t>(rd()) << 32) | rd();
    }

    part1 = (part1 & 0xFFFFFFFFFFFF0FFFULL) | 0x0000000000004000ULL; // version 4
    part2 = (part2 & 0x3FFFFFFFFFFFFFFFULL) | 0x8000000000000000ULL; // RFC 4122 variant

    std::ostringstream oss;
    oss << std::hex << std::setfill('0')
        << std::setw(8) << static_cast<uint32_t>(part1 >> 32) << "-"
        << std::setw(4) << static_cast<uint16_t>((part1 >> 16) & 0xFFFF) << "-"
        << std::setw(4) << static_cast<uint16_t>(part1 & 0xFFFF) << "-"
        << std::setw(4) << static_cast<uint16_t>(part2 >> 48) << "-"
        << std::setw(12) << (part2 & 0xFFFFFFFFFFFFULL);
    return oss.str();
}

// ---------------- Argument formatting ----------------

std::string format_numeric_arg(double value) {
    char buf[64];
    const auto res = std::to_chars(buf, buf + sizeof(buf), value);
    if (res.ec != std::errc{}) {
        throw std::invalid_argument("Sayısal parametre biçimlendirilemedi");
    }
    return std::string(buf, res.ptr);
}

// ---------------- BackendRegistry ----------------

void BackendRegistry::register_backend(std::shared_ptr<SearchBackend> backend) {
    if (!backend) return;
    std::lock_guard<std::mutex> lock(mutex_);
    const std::string n = backend->name();
    if (backends_.find(n) == backends_.end()) {
        order_.push_back(n);
    }
    backends_[n] = std::move(backend);
}

std::shared_ptr<SearchBackend> BackendRegistry::get(const std::string& name) const {
    std::lock_guard<std::mutex> lock(mutex_);
    auto it = backends_.find(name);
    if (it != backends_.end()) {
        return it->second;
    }
    return nullptr;
}

bool BackendRegistry::contains(const std::string& name) const {
    std::lock_guard<std::mutex> lock(mutex_);
    return backends_.find(name) != backends_.end();
}

std::vector<std::shared_ptr<SearchBackend>> BackendRegistry::list_all() const {
    std::lock_guard<std::mutex> lock(mutex_);
    std::vector<std::shared_ptr<SearchBackend>> result;
    result.reserve(order_.size());
    for (const auto& name : order_) {
        auto it = backends_.find(name);
        if (it != backends_.end()) {
            result.push_back(it->second);
        }
    }
    return result;
}

std::vector<std::shared_ptr<SearchBackend>> BackendRegistry::list_available() const {
    std::lock_guard<std::mutex> lock(mutex_);
    std::vector<std::shared_ptr<SearchBackend>> result;
    for (const auto& name : order_) {
        auto it = backends_.find(name);
        if (it != backends_.end() && it->second->is_available().available) {
            result.push_back(it->second);
        }
    }
    return result;
}

} // namespace blastcpp
