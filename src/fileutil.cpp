#include "blastcpp/fileutil.hpp"

#include <atomic>
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <string>

#ifndef _WIN32
#include <unistd.h>
#else
#include <process.h>
#endif

namespace blastcpp {

namespace {

long current_pid() {
#ifndef _WIN32
    return static_cast<long>(::getpid());
#else
    return static_cast<long>(::_getpid());
#endif
}

} // anonymous namespace

void write_file_atomically(const std::filesystem::path& path,
                           const std::function<void(std::ostream&)>& write) {
    static std::atomic<uint64_t> counter{0};
    std::filesystem::path tmp = path;
    tmp += ".tmp." + std::to_string(current_pid()) + "." + std::to_string(counter.fetch_add(1));

    try {
        std::ofstream os(tmp, std::ios::binary | std::ios::trunc);
        if (!os) {
            throw std::runtime_error("Failed to open file for writing: " + path.string());
        }
        write(os);
        os.flush();
        if (!os) {
            throw std::runtime_error("Failed to write file: " + path.string());
        }
        os.close();
        if (!os) {
            throw std::runtime_error("Failed to write file: " + path.string());
        }
        std::filesystem::rename(tmp, path);
    } catch (...) {
        std::error_code ec;
        std::filesystem::remove(tmp, ec);
        throw;
    }
}

void write_file_atomically(const std::filesystem::path& path, std::string_view content) {
    write_file_atomically(path, [content](std::ostream& os) {
        os.write(content.data(), static_cast<std::streamsize>(content.size()));
    });
}

} // namespace blastcpp
