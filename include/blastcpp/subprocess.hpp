#pragma once

#include <atomic>
#include <string>
#include <utility>
#include <vector>

namespace blastcpp {

/// Outcome of run_subprocess().
struct SubprocessResult {
    int exit_code{-1};
    std::string stdout_str{};
    std::string stderr_str{};
    bool timed_out{false};
    bool cancelled{false};

    SubprocessResult() = default;
    SubprocessResult(int ec, std::string out, std::string err, bool to = false)
        : exit_code(ec), stdout_str(std::move(out)), stderr_str(std::move(err)), timed_out(to) {}
};

/**
 * @brief Runs args[0] (looked up in PATH) with the given arguments, without a
 * shell, and collects its stdout and stderr.
 *
 * On POSIX the child is started with posix_spawnp in its own process group,
 * with close-on-exec output pipes and (glibc >= 2.34) every descriptor above
 * stderr closed. The whole process group is killed when @p timeout_seconds
 * elapses or as soon as @p cancel_flag becomes true.
 */
[[nodiscard]] SubprocessResult run_subprocess(
    const std::vector<std::string>& args,
    int timeout_seconds = 600,
    const std::atomic<bool>* cancel_flag = nullptr
);

} // namespace blastcpp
