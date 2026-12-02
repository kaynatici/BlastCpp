#include "blastcpp/subprocess.hpp"

#include <chrono>
#include <cerrno>
#include <cstring>
#include <string>
#include <vector>

#ifndef _WIN32
#include <unistd.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <poll.h>
#include <signal.h>
#include <fcntl.h>
#include <spawn.h>

extern char** environ;
#else
#include <windows.h>
#endif

namespace blastcpp {

// Runs args[0] with the given arguments and collects stdout/stderr. The child
// runs in its own process group, which is killed on timeout or as soon as
// *cancel_flag becomes true.
SubprocessResult run_subprocess(
    const std::vector<std::string>& args,
    int timeout_seconds,
    const std::atomic<bool>* cancel_flag
) {
    if (args.empty()) {
        return SubprocessResult{-1, "", "Boş komut parametresi", false};
    }

#ifndef _WIN32
    // Everything the child needs is prepared here: posix_spawnp() does not
    // run any of our code between fork and exec, so no allocation or lock can
    // happen in the child of this multithreaded process.
    std::vector<char*> c_args;
    c_args.reserve(args.size() + 1);
    for (const auto& a : args) {
        c_args.push_back(const_cast<char*>(a.c_str()));
    }
    c_args.push_back(nullptr);

    // O_CLOEXEC keeps these pipes from leaking into blastn processes started
    // concurrently by other jobs; the child only receives the dup2'ed copies.
    int stdout_pipe[2] = {-1, -1};
    int stderr_pipe[2] = {-1, -1};
    if (pipe2(stdout_pipe, O_CLOEXEC) != 0) {
        return SubprocessResult{-1, "", "Pipe oluşturulamadı", false};
    }
    if (pipe2(stderr_pipe, O_CLOEXEC) != 0) {
        close(stdout_pipe[0]);
        close(stdout_pipe[1]);
        return SubprocessResult{-1, "", "Pipe oluşturulamadı", false};
    }

    posix_spawn_file_actions_t actions;
    posix_spawn_file_actions_init(&actions);
    posix_spawn_file_actions_adddup2(&actions, stdout_pipe[1], STDOUT_FILENO);
    posix_spawn_file_actions_adddup2(&actions, stderr_pipe[1], STDERR_FILENO);
#if defined(__GLIBC__) && (__GLIBC__ > 2 || (__GLIBC__ == 2 && __GLIBC_MINOR__ >= 34))
    // Also close descriptors opened elsewhere without O_CLOEXEC (e.g. the
    // server's listening socket) so blastn cannot hold them open.
    posix_spawn_file_actions_addclosefrom_np(&actions, STDERR_FILENO + 1);
#endif

    // A new process group, set before exec, so a timeout or cancel can kill
    // blastn together with anything it starts.
    posix_spawnattr_t attr;
    posix_spawnattr_init(&attr);
    posix_spawnattr_setflags(&attr, POSIX_SPAWN_SETPGROUP);
    posix_spawnattr_setpgroup(&attr, 0);

    pid_t pid = -1;
    const int spawn_rc = posix_spawnp(&pid, c_args[0], &actions, &attr, c_args.data(), environ);
    posix_spawn_file_actions_destroy(&actions);
    posix_spawnattr_destroy(&attr);

    close(stdout_pipe[1]);
    close(stderr_pipe[1]);

    if (spawn_rc != 0) {
        close(stdout_pipe[0]);
        close(stderr_pipe[0]);
        return SubprocessResult{-1, "", std::string("Süreç başlatılamadı: ") + std::strerror(spawn_rc), false};
    }

    // Set non-blocking on read pipes
    fcntl(stdout_pipe[0], F_SETFL, O_NONBLOCK);
    fcntl(stderr_pipe[0], F_SETFL, O_NONBLOCK);

    std::string out_buf;
    std::string err_buf;
    bool timed_out = false;
    bool cancelled = false;

    auto start_time = std::chrono::steady_clock::now();
    const auto max_duration = std::chrono::seconds(timeout_seconds > 0 ? timeout_seconds : 600);

    struct pollfd fds[2];
    fds[0].fd = stdout_pipe[0];
    fds[0].events = POLLIN;
    fds[1].fd = stderr_pipe[0];
    fds[1].events = POLLIN;

    bool stdout_open = true;
    bool stderr_open = true;

    char buffer[4096];

    while (stdout_open || stderr_open) {
        auto now = std::chrono::steady_clock::now();
        if (now - start_time > max_duration) {
            timed_out = true;
            kill(-pid, SIGKILL);
            break;
        }
        if (cancel_flag != nullptr && cancel_flag->load()) {
            cancelled = true;
            kill(-pid, SIGKILL);
            break;
        }

        int poll_ret = poll(fds, 2, 100);
        if (poll_ret < 0 && errno != EINTR) {
            break;
        }

        if (stdout_open && (fds[0].revents & (POLLIN | POLLHUP | POLLERR))) {
            while (true) {
                ssize_t bytes_read = read(stdout_pipe[0], buffer, sizeof(buffer));
                if (bytes_read > 0) {
                    out_buf.append(buffer, static_cast<size_t>(bytes_read));
                } else {
                    if (bytes_read == 0 || (bytes_read < 0 && (errno == EAGAIN || errno == EWOULDBLOCK))) {
                        if (fds[0].revents & (POLLHUP | POLLERR)) {
                            stdout_open = false;
                        }
                    } else {
                        stdout_open = false;
                    }
                    break;
                }
            }
        }

        if (stderr_open && (fds[1].revents & (POLLIN | POLLHUP | POLLERR))) {
            while (true) {
                ssize_t bytes_read = read(stderr_pipe[0], buffer, sizeof(buffer));
                if (bytes_read > 0) {
                    err_buf.append(buffer, static_cast<size_t>(bytes_read));
                } else {
                    if (bytes_read == 0 || (bytes_read < 0 && (errno == EAGAIN || errno == EWOULDBLOCK))) {
                        if (fds[1].revents & (POLLHUP | POLLERR)) {
                            stderr_open = false;
                        }
                    } else {
                        stderr_open = false;
                    }
                    break;
                }
            }
        }

        // Check if process finished
        int status = 0;
        pid_t w = waitpid(pid, &status, WNOHANG);
        if (w == pid) {
            // Drain remaining
            while (true) {
                ssize_t r = read(stdout_pipe[0], buffer, sizeof(buffer));
                if (r > 0) out_buf.append(buffer, static_cast<size_t>(r));
                else break;
            }
            while (true) {
                ssize_t r = read(stderr_pipe[0], buffer, sizeof(buffer));
                if (r > 0) err_buf.append(buffer, static_cast<size_t>(r));
                else break;
            }
            close(stdout_pipe[0]);
            close(stderr_pipe[0]);

            int exit_code = WIFEXITED(status) ? WEXITSTATUS(status) : -1;
            return SubprocessResult(exit_code, std::move(out_buf), std::move(err_buf), false);
        }
    }

    close(stdout_pipe[0]);
    close(stderr_pipe[0]);

    int status = 0;
    waitpid(pid, &status, 0);

    SubprocessResult result(
        (timed_out || cancelled) ? -1 : (WIFEXITED(status) ? WEXITSTATUS(status) : -1),
        std::move(out_buf),
        std::move(err_buf),
        timed_out
    );
    result.cancelled = cancelled;
    return result;
#else
    // Windows implementation
    std::string cmdline;
    for (size_t i = 0; i < args.size(); ++i) {
        if (i > 0) cmdline += " ";
        const auto& arg = args[i];
        if (arg.find(' ') != std::string::npos || arg.find('\t') != std::string::npos || arg.empty()) {
            cmdline += "\"" + arg + "\"";
        } else {
            cmdline += arg;
        }
    }

    SECURITY_ATTRIBUTES sa;
    sa.nLength = sizeof(SECURITY_ATTRIBUTES);
    sa.bInheritHandle = TRUE;
    sa.lpSecurityDescriptor = nullptr;

    HANDLE stdout_rd = nullptr, stdout_wr = nullptr;
    HANDLE stderr_rd = nullptr, stderr_wr = nullptr;

    CreatePipe(&stdout_rd, &stdout_wr, &sa, 0);
    SetHandleInformation(stdout_rd, HANDLE_FLAG_INHERIT, 0);

    CreatePipe(&stderr_rd, &stderr_wr, &sa, 0);
    SetHandleInformation(stderr_rd, HANDLE_FLAG_INHERIT, 0);

    STARTUPINFOA si;
    ZeroMemory(&si, sizeof(si));
    si.cb = sizeof(si);
    si.hStdOutput = stdout_wr;
    si.hStdError = stderr_wr;
    si.dwFlags |= STARTF_USESTDHANDLES;

    PROCESS_INFORMATION pi;
    ZeroMemory(&pi, sizeof(pi));

    std::vector<char> cmd_vec(cmdline.begin(), cmdline.end());
    cmd_vec.push_back('\0');

    BOOL ok = CreateProcessA(
        nullptr, cmd_vec.data(),
        nullptr, nullptr, TRUE,
        CREATE_NO_WINDOW, nullptr, nullptr,
        &si, &pi
    );

    CloseHandle(stdout_wr);
    CloseHandle(stderr_wr);

    if (!ok) {
        CloseHandle(stdout_rd);
        CloseHandle(stderr_rd);
        return SubprocessResult{-1, "", "CreateProcess failed", false};
    }

    DWORD wait_res = WaitForSingleObject(pi.hProcess, timeout_seconds > 0 ? timeout_seconds * 1000 : 600000);
    bool timed_out = (wait_res == WAIT_TIMEOUT);
    if (timed_out) {
        TerminateProcess(pi.hProcess, 1);
    }

    DWORD exit_code = 0;
    GetExitCodeProcess(pi.hProcess, &exit_code);

    CloseHandle(pi.hProcess);
    CloseHandle(pi.hThread);

    std::string out_buf, err_buf;
    char buffer[4096];
    DWORD bytes_read = 0;
    while (ReadFile(stdout_rd, buffer, sizeof(buffer), &bytes_read, nullptr) && bytes_read > 0) {
        out_buf.append(buffer, bytes_read);
    }
    while (ReadFile(stderr_rd, buffer, sizeof(buffer), &bytes_read, nullptr) && bytes_read > 0) {
        err_buf.append(buffer, bytes_read);
    }

    CloseHandle(stdout_rd);
    CloseHandle(stderr_rd);

    return SubprocessResult(
        timed_out ? -1 : static_cast<int>(exit_code),
        std::move(out_buf),
        std::move(err_buf),
        timed_out
    );
#endif
}

} // namespace blastcpp
