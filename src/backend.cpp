#include "blastcpp/backend.hpp"
#include "blastcpp/backend_local.hpp"
#include "blastcpp/backend_blastplus.hpp"
#include "blastcpp/server.hpp"
#include "blastcpp/fasta.hpp"
#include "blastcpp/encoding.hpp"
#include <fstream>
#include <sstream>
#include <iostream>
#include <algorithm>
#include <regex>
#include <random>
#include <chrono>
#include <cstdlib>
#include <cerrno>
#include <cstring>
#include <unordered_set>
#include <charconv>

#ifndef _WIN32
#include <unistd.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <sys/stat.h>
#include <poll.h>
#include <signal.h>
#include <fcntl.h>
#include <spawn.h>

extern char** environ;
#else
#include <windows.h>
#endif

namespace blastcpp {

namespace {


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

// Runs args[0] with the given arguments and collects stdout/stderr. The child
// runs in its own process group, which is killed on timeout or as soon as
// *cancel_flag becomes true.
SubprocessResult run_subprocess(
    const std::vector<std::string>& args,
    int timeout_seconds = 600,
    const std::atomic<bool>* cancel_flag = nullptr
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

struct TempFileGuard {
    std::filesystem::path path;
    TempFileGuard(std::filesystem::path p) : path(std::move(p)) {}
    ~TempFileGuard() {
        if (!path.empty()) {
            std::error_code ec;
            std::filesystem::remove(path, ec);
        }
    }
};

std::string compute_cigar(std::string_view qseq, std::string_view hseq) {
    if (qseq.empty() || qseq.size() != hseq.size()) return "";
    std::string cigar;
    char current_op = 0;
    size_t count = 0;
    for (size_t i = 0; i < qseq.size(); ++i) {
        char op = 'M';
        if (qseq[i] == '-') op = 'D';
        else if (hseq[i] == '-') op = 'I';
        if (op == current_op) {
            ++count;
        } else {
            if (count > 0) {
                cigar += std::to_string(count) + current_op;
            }
            current_op = op;
            count = 1;
        }
    }
    if (count > 0) {
        cigar += std::to_string(count) + current_op;
    }
    return cigar;
}

size_t count_gap_opens(std::string_view qseq, std::string_view hseq) {
    size_t opens = 0;
    bool in_q_gap = false;
    bool in_h_gap = false;
    for (size_t i = 0; i < qseq.size(); ++i) {
        if (qseq[i] == '-') {
            if (!in_q_gap) { ++opens; in_q_gap = true; }
        } else {
            in_q_gap = false;
        }
        if (hseq[i] == '-') {
            if (!in_h_gap) { ++opens; in_h_gap = true; }
        } else {
            in_h_gap = false;
        }
    }
    return opens;
}

double compute_query_coverage(const std::vector<Hsp>& hsps, size_t query_len) {
    if (query_len == 0 || hsps.empty()) return 0.0;
    std::vector<std::pair<size_t, size_t>> intervals;
    intervals.reserve(hsps.size());
    for (const auto& hsp : hsps) {
        intervals.emplace_back(hsp.query_start, hsp.query_end);
    }
    std::sort(intervals.begin(), intervals.end());
    size_t total_covered = 0;
    size_t cur_start = intervals[0].first;
    size_t cur_end = intervals[0].second;
    for (size_t i = 1; i < intervals.size(); ++i) {
        if (intervals[i].first <= cur_end) {
            cur_end = std::max(cur_end, intervals[i].second);
        } else {
            total_covered += (cur_end - cur_start);
            cur_start = intervals[i].first;
            cur_end = intervals[i].second;
        }
    }
    total_covered += (cur_end - cur_start);
    return (static_cast<double>(total_covered) * 100.0) / static_cast<double>(query_len);
}

} // anonymous namespace

// ---------------- AppConfig ----------------

AppConfig AppConfig::from_json(const nlohmann::json& j) {
    AppConfig cfg;
    for (auto it = j.begin(); it != j.end(); ++it) {
        const std::string& key = it.key();
        if (key == "blastn_path") {
            cfg.blastn_path = it.value().get<std::string>();
        } else if (key == "blastdb_dir") {
            cfg.blastdb_dir = it.value().get<std::string>();
        } else if (key == "enabled_backends") {
            cfg.enabled_backends = it.value().get<std::vector<std::string>>();
        } else if (key == "limits") {
            const auto& lim = it.value();
            for (auto lit = lim.begin(); lit != lim.end(); ++lit) {
                const std::string& lkey = lit.key();
                if (lkey == "max_query_length") {
                    cfg.limits.max_query_length = lit.value().get<size_t>();
                } else if (lkey == "max_concurrent_jobs") {
                    cfg.limits.max_concurrent_jobs = lit.value().get<size_t>();
                } else if (lkey == "timeout_seconds") {
                    cfg.limits.timeout_seconds = lit.value().get<int>();
                } else if (lkey == "max_blastn_processes") {
                    cfg.limits.max_blastn_processes = lit.value().get<size_t>();
                } else {
                    throw std::runtime_error("Bilinmeyen yapılandırma anahtarı (limits): " + lkey);
                }
            }
        } else if (key == "ncbi") {
            const auto& ncbi_obj = it.value();
            for (auto nit = ncbi_obj.begin(); nit != ncbi_obj.end(); ++nit) {
                const std::string& nkey = nit.key();
                if (nkey == "email") {
                    cfg.ncbi.email = nit.value().get<std::string>();
                } else if (nkey == "tool") {
                    cfg.ncbi.tool = nit.value().get<std::string>();
                } else if (nkey == "api_key") {
                    cfg.ncbi.api_key = nit.value().get<std::string>();
                } else if (nkey == "base_url") {
                    cfg.ncbi.base_url = nit.value().get<std::string>();
                } else if (nkey == "min_request_interval_seconds") {
                    cfg.ncbi.min_request_interval_seconds = nit.value().get<double>();
                } else if (nkey == "min_poll_interval_seconds") {
                    cfg.ncbi.min_poll_interval_seconds = nit.value().get<double>();
                } else if (nkey == "max_concurrent_jobs") {
                    cfg.ncbi.max_concurrent_jobs = nit.value().get<size_t>();
                } else if (nkey == "timeout_seconds") {
                    cfg.ncbi.timeout_seconds = nit.value().get<int>();
                } else if (nkey == "max_daily_requests") {
                    cfg.ncbi.max_daily_requests = nit.value().get<uint32_t>();
                } else if (nkey == "counter_file") {
                    cfg.ncbi.counter_file = nit.value().get<std::string>();
                } else if (nkey == "jobs_file") {
                    cfg.ncbi.jobs_file = nit.value().get<std::string>();
                } else if (nkey == "min_query_length") {
                    cfg.ncbi.min_query_length = nit.value().get<size_t>();
                } else if (nkey == "max_query_length") {
                    cfg.ncbi.max_query_length = nit.value().get<size_t>();
                } else {
                    throw std::runtime_error("Bilinmeyen yapılandırma anahtarı (ncbi): " + nkey);
                }
            }
        } else if (key == "server") {
            const auto& s_obj = it.value();
            for (auto sit = s_obj.begin(); sit != s_obj.end(); ++sit) {
                const std::string& skey = sit.key();
                if (skey == "cors_allowed_origins") {
                    cfg.server.cors_allowed_origins = sit.value().get<std::vector<std::string>>();
                } else if (skey == "trusted_proxies") {
                    cfg.server.trusted_proxies = sit.value().get<std::vector<std::string>>();
                } else if (skey == "rate_limit_per_minute") {
                    cfg.server.rate_limit_per_minute = sit.value().get<size_t>();
                } else {
                    throw std::runtime_error("Bilinmeyen yapılandırma anahtarı (server): " + skey);
                }
            }
        } else if (key == "logging") {
            const auto& l_obj = it.value();
            for (auto lit = l_obj.begin(); lit != l_obj.end(); ++lit) {
                const std::string& lkey = lit.key();
                if (lkey == "path") {
                    cfg.logging.path = lit.value().get<std::string>();
                } else if (lkey == "max_size_mb") {
                    cfg.logging.max_size_mb = lit.value().get<size_t>();
                } else if (lkey == "max_backups") {
                    cfg.logging.max_backups = lit.value().get<size_t>();
                } else if (lkey == "enabled") {
                    cfg.logging.enabled = lit.value().get<bool>();
                } else {
                    throw std::runtime_error("Bilinmeyen yapılandırma anahtarı (logging): " + lkey);
                }
            }
        } else {
            throw std::runtime_error("Bilinmeyen yapılandırma anahtarı: " + key);
        }
    }

    if (cfg.limits.timeout_seconds <= 0) {
        throw std::runtime_error("timeout_seconds pozitif bir değer olmalıdır");
    }
    if (cfg.limits.max_query_length == 0) {
        throw std::runtime_error("max_query_length sıfırdan büyük olmalıdır");
    }
    if (cfg.limits.max_concurrent_jobs == 0) {
        throw std::runtime_error("max_concurrent_jobs en az 1 olmalıdır");
    }
    if (cfg.limits.max_blastn_processes == 0) {
        throw std::runtime_error("max_blastn_processes en az 1 olmalıdır");
    }
    if (cfg.limits.max_blastn_processes > kMaxBlastnProcesses) {
        throw std::runtime_error("max_blastn_processes en fazla " + std::to_string(kMaxBlastnProcesses) + " olabilir");
    }

    return cfg;
}

AppConfig AppConfig::load_from_file(const std::filesystem::path& config_path) {
    if (!std::filesystem::exists(config_path)) {
        return AppConfig{};
    }

    std::ifstream ifs(config_path);
    if (!ifs.is_open()) {
        throw std::runtime_error("Yapılandırma dosyası açılamadı: " + config_path.string());
    }

    nlohmann::json j;
    try {
        ifs >> j;
    } catch (const std::exception& e) {
        throw std::runtime_error("Yapılandırma dosyası JSON ayrıştırma hatası: " + std::string(e.what()));
    }

    return from_json(j);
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

// ---------------- LocalEngineBackend ----------------

LocalEngineBackend::LocalEngineBackend(
    std::shared_ptr<DatabaseRegistry> registry,
    size_t num_threads
) : registry_(std::move(registry)),
    job_manager_(std::make_unique<JobManager>(num_threads)) {
    if (!registry_) {
        registry_ = std::make_shared<DatabaseRegistry>();
    }
}

LocalEngineBackend::~LocalEngineBackend() = default;

std::vector<DbInfo> LocalEngineBackend::list_databases() const {
    auto dbs = registry_->list();
    std::vector<DbInfo> res;
    res.reserve(dbs.size());
    for (const auto& db : dbs) {
        std::string size_str = std::to_string(db.total_length) + " bp (" + std::to_string(db.sequences) + " dizi";
        if (db.disk_bytes > 0) {
            size_str += ", " + format_file_size(db.disk_bytes) + " disk";
            if (db.num_volumes > 1) {
                size_str += ", " + std::to_string(db.num_volumes) + " hacim";
            }
        }
        size_str += ")";

        res.push_back(DbInfo{
            .name = db.name,
            .description = db.name + " (" + std::to_string(db.sequences) + " dizi)",
            .backend = "local_engine",
            .size_info = std::move(size_str),
            .sequences = db.sequences,
            .total_length = db.total_length,
            .word_size = db.word_size
        });
    }
    return res;
}

JobHandle LocalEngineBackend::submit(
    std::string db_name,
    std::vector<SeqRecord> query_records,
    SearchParams params
) {
    params.validate();
    auto db_idx = registry_->get(db_name);
    if (!db_idx) {
        throw std::invalid_argument("Belirtilen veritabanı bulunamadı");
    }
    return job_manager_->submit_job(std::move(db_name), std::move(query_records), params, db_idx);
}

JobStatusInfo LocalEngineBackend::poll(const JobHandle& handle) {
    auto job = job_manager_->get_job(handle);
    if (!job) {
        throw std::runtime_error("İş bulunamadı");
    }

    JobStatusInfo info;
    info.status = job->status.load();
    info.progress = job->progress.load();
    {
        std::lock_guard<std::mutex> lk(job->job_mutex);
        info.stage = job->stage;
        info.error_message = job->error_message;
        info.search_time_ms = job->search_time_ms;
    }
    return info;
}

SearchResult LocalEngineBackend::fetch(const JobHandle& handle) {
    auto job = job_manager_->get_job(handle);
    if (!job) {
        throw std::runtime_error("İş bulunamadı");
    }

    auto st = job->status.load();
    if (st == JobStatus::Error) {
        std::string err;
        {
            std::lock_guard<std::mutex> lk(job->job_mutex);
            err = job->error_message;
        }
        throw std::runtime_error("İş hatayla sonuçlandı: " + err);
    }
    if (st != JobStatus::Done) {
        throw std::runtime_error("İş henüz tamamlanmadı");
    }

    SearchResult res;
    res.backend = "local_engine";
    std::lock_guard<std::mutex> lk(job->job_mutex);
    res.results = job->results;
    res.db_name = job->db_name;
    res.params = job->params;
    res.search_time_ms = job->search_time_ms;
    if (job->db_idx) {
        // DatabaseIndex reports the totals across all volumes; database() is
        // an empty placeholder for multi-volume databases.
        res.db_num_sequences = job->db_idx->num_sequences();
        res.db_total_length = job->db_idx->total_length();
    }
    return res;
}

void LocalEngineBackend::cancel(const JobHandle& handle) {
    auto job = job_manager_->get_job(handle);
    if (job) {
        std::lock_guard<std::mutex> lk(job->job_mutex);
        if (job->status.load() == JobStatus::Queued || job->status.load() == JobStatus::Running) {
            // Requested under job_mutex; the worker re-checks it under the
            // same mutex before publishing any state, and the running search
            // observes it and stops early.
            job->stop_source.request_stop();
            job->status.store(JobStatus::Error);
            job->stage = "İptal edildi";
            job->error_message = "İş kullanıcı tarafından iptal edildi";
        }
    }
}

// ---------------- BlastPlusBackend ----------------

BlastPlusBackend::BlastPlusBackend(BlastPlusConfig config)
    : config_(std::move(config)),
      // counting_semaphore<N> must not be constructed with more than N
      // permits; clamp so a large configured value cannot cause UB.
      semaphore_(std::make_unique<std::counting_semaphore<kMaxBlastnProcesses>>(static_cast<ptrdiff_t>(
          std::clamp<size_t>(config_.max_concurrent_processes > 0 ? config_.max_concurrent_processes : 2, 1, kMaxBlastnProcesses)))),
      pool_(std::make_unique<ThreadPool>(
          std::clamp<size_t>(config_.max_concurrent_processes > 0 ? config_.max_concurrent_processes : 2, 1, kMaxBlastnProcesses))) {
    check_availability();
}

BlastPlusBackend::~BlastPlusBackend() {
    pool_.reset();
}

void BlastPlusBackend::check_availability() {
    auto res = run_subprocess({config_.blastn_path, "-version"}, 5);
    if (res.exit_code == 0 && !res.stdout_str.empty()) {
        availability_.available = true;
        availability_.reason = "";
        std::istringstream iss(res.stdout_str);
        std::string line;
        if (std::getline(iss, line)) {
            blastn_version_ = line;
        }
    } else {
        availability_.available = false;
        availability_.reason = "blastn yürütülebilir dosyası bulunamadı veya çalıştırılamadı: " + config_.blastn_path;
        if (!res.stderr_str.empty()) {
            availability_.reason += " (" + res.stderr_str + ")";
        }
    }
}

BackendAvailability BlastPlusBackend::is_available() const {
    return availability_;
}

bool BlastPlusBackend::validate_db_name(const std::string& db_name) const {
    if (db_name.empty()) return false;
    static const std::regex valid_name_re("^[A-Za-z0-9_.-]+$");
    if (!std::regex_match(db_name, valid_name_re)) {
        return false;
    }
    if (db_name.find("..") != std::string::npos) {
        return false;
    }

    if (!std::filesystem::exists(config_.blastdb_dir)) {
        return false;
    }

    const auto p = config_.blastdb_dir / db_name;
    if (std::filesystem::exists(p)) return true;
    if (std::filesystem::exists(p.string() + ".nin")) return true;
    if (std::filesystem::exists(p.string() + ".nal")) return true;
    if (std::filesystem::exists(p.string() + ".nhr")) return true;
    if (std::filesystem::exists(p.string() + ".ndb")) return true;
    if (std::filesystem::exists(p.string() + ".nsq")) return true;

    return false;
}

void BlastPlusBackend::validate_parameters(const SearchParams& params, const std::string& task) {
    if (task != "blastn" && task != "megablast" && task != "dc-megablast") {
        throw std::invalid_argument("Geçersiz BLAST+ görevi: " + task + " (blastn, megablast, dc-megablast olmalıdır)");
    }
    if (params.word_size < 4 || params.word_size > 64) {
        throw std::invalid_argument("Geçersiz kelime boyutu (4 ile 64 arası olmalıdır, got: " + std::to_string(params.word_size) + ")");
    }
    if (params.evalue_threshold <= 0.0) {
        throw std::invalid_argument("E-değeri pozitif olmalıdır (got: " + std::to_string(params.evalue_threshold) + ")");
    }
    if (params.max_target_seqs == 0) {
        throw std::invalid_argument("max_target_seqs en az 1 olmalıdır");
    }
    if (params.scoring.match <= 0) {
        throw std::invalid_argument("Eşleşme ödülü pozitif olmalıdır");
    }
    if (params.scoring.mismatch >= 0) {
        throw std::invalid_argument("Uyuşmazlık cezası negatif olmalıdır");
    }
    if (params.scoring.gap_open < 0) {
        throw std::invalid_argument("Boşluk açma cezası negatif olamaz");
    }
    if (params.scoring.gap_extend <= 0) {
        throw std::invalid_argument("Boşluk uzatma cezası pozitif olmalıdır");
    }
}

std::vector<DbInfo> BlastPlusBackend::list_databases() const {
    std::vector<DbInfo> result;
    if (!std::filesystem::exists(config_.blastdb_dir) || !std::filesystem::is_directory(config_.blastdb_dir)) {
        return result;
    }

    struct DbAggregate {
        uintmax_t total_bytes{0};
        std::unordered_set<std::string> volume_stems;
    };

    std::unordered_map<std::string, DbAggregate> dbs;
    for (const auto& entry : std::filesystem::directory_iterator(config_.blastdb_dir)) {
        if (!entry.is_regular_file()) continue;
        const auto ext = entry.path().extension().string();
        if (ext == ".nin" || ext == ".nal" || ext == ".nhr" || ext == ".ndb" || ext == ".nsq" ||
            ext == ".not" || ext == ".ntf" || ext == ".nto" || ext == ".nos" || ext == ".nog" ||
            ext == ".nnd" || ext == ".nni") {
            std::string stem = entry.path().stem().string();
            std::string base_stem = stem;
            // In case of multi-volume databases like db.00.nin or db.01.nsq
            auto last_dot = stem.rfind('.');
            if (last_dot != std::string::npos) {
                std::string vol_suffix = stem.substr(last_dot + 1);
                bool is_numeric = !vol_suffix.empty() && std::all_of(vol_suffix.begin(), vol_suffix.end(), ::isdigit);
                if (is_numeric) {
                    base_stem = stem.substr(0, last_dot);
                }
            }
            dbs[base_stem].total_bytes += entry.file_size();
            dbs[base_stem].volume_stems.insert(stem);
        }
    }

    for (const auto& [name, agg] : dbs) {
        size_t vol_count = agg.volume_stems.size();
        std::string label = format_file_size(agg.total_bytes);
        if (vol_count > 1) {
            label += " (toplam disk boyutu, " + std::to_string(vol_count) + " dosya/hacim)";
        } else {
            label += " (toplam disk boyutu)";
        }

        result.push_back(DbInfo{
            .name = name,
            .description = name + " (NCBI BLAST+ Veritabanı)",
            .backend = "blastplus",
            .size_info = std::move(label)
        });
    }

    std::sort(result.begin(), result.end(), [](const DbInfo& a, const DbInfo& b) {
        return a.name < b.name;
    });

    return result;
}

JobHandle BlastPlusBackend::submit(
    std::string db_name,
    std::vector<SeqRecord> query_records,
    SearchParams params
) {
    if (!availability_.available) {
        throw std::runtime_error("BLAST+ arama motoru kullanılamıyor: " + availability_.reason);
    }

    if (!validate_db_name(db_name)) {
        throw std::invalid_argument("Belirtilen BLAST+ veritabanı bulunamadı veya adı geçersiz");
    }

    if (query_records.empty()) {
        throw std::invalid_argument("Sorgu dizisi boş olamaz");
    }

    validate_parameters(params, "blastn");

    auto job = std::make_shared<BlastPlusJob>();
    job->id = generate_job_id();
    job->created_at = std::chrono::system_clock::now();
    job->status.store(JobStatus::Queued);
    job->progress.store(0);
    job->stage = "queued";
    job->db_name = std::move(db_name);
    job->query_records = std::move(query_records);
    job->params = params;

    const std::string job_id = job->id;

    {
        std::lock_guard<std::mutex> lock(jobs_mutex_);
        jobs_[job_id] = job;
    }

    pool_->enqueue([this, job]() {
        process_job(job);
    });

    return job_id;
}

void BlastPlusBackend::process_job(std::shared_ptr<BlastPlusJob> job) {
    semaphore_->acquire();
    struct SemaphoreGuard {
        std::counting_semaphore<kMaxBlastnProcesses>& sem;
        ~SemaphoreGuard() { sem.release(); }
    } sem_guard{*semaphore_};

    {
        std::lock_guard<std::mutex> lk(job->job_mutex);
        if (job->cancelled.load()) {
            return; // cancelled while waiting for a free blastn slot
        }
        job->status.store(JobStatus::Running);
        job->progress.store(10);
        job->stage = "preparing_query";
    }

    // Write queries to temporary FASTA file
    const std::filesystem::path temp_dir = std::filesystem::temp_directory_path();
    const std::filesystem::path temp_query_path = temp_dir / ("blastcpp_query_" + job->id + ".fasta");
    TempFileGuard file_guard(temp_query_path);

    try {
#ifndef _WIN32
        // Create the file exclusively with owner-only permissions from the
        // start (it was previously created with default permissions and only
        // restricted after writing), and never follow a planted symlink.
        std::ostringstream fasta;
        write_fasta(job->query_records, fasta);
        const std::string content = fasta.str();
        const int fd = ::open(temp_query_path.c_str(), O_WRONLY | O_CREAT | O_EXCL | O_NOFOLLOW | O_CLOEXEC, S_IRUSR | S_IWUSR);
        if (fd < 0) {
            throw std::runtime_error(std::strerror(errno));
        }
        size_t written = 0;
        while (written < content.size()) {
            const ssize_t n = ::write(fd, content.data() + written, content.size() - written);
            if (n < 0) {
                if (errno == EINTR) continue;
                const int err = errno;
                ::close(fd);
                throw std::runtime_error(std::strerror(err));
            }
            written += static_cast<size_t>(n);
        }
        if (::close(fd) != 0) {
            throw std::runtime_error(std::strerror(errno));
        }
#else
        write_fasta_file(job->query_records, temp_query_path);
#endif
    } catch (const std::exception& e) {
        std::lock_guard<std::mutex> lk(job->job_mutex);
        if (job->cancelled.load()) {
            return; // cancel() already recorded the cancelled state
        }
        job->status.store(JobStatus::Error);
        job->stage = "error";
        job->error_message = "Geçici sorgu dosyası oluşturulamadı: " + std::string(e.what());
        return;
    }

    job->progress.store(30);
    {
        std::lock_guard<std::mutex> lk(job->job_mutex);
        if (job->cancelled.load()) {
            return; // cancel() already recorded the cancelled state
        }
        job->stage = "running_blastn";
    }

    const std::string db_arg = (config_.blastdb_dir / job->db_name).string();
    std::string strand_arg = "both";
    if (job->params.strand == StrandOption::Plus) strand_arg = "plus";
    else if (job->params.strand == StrandOption::Minus) strand_arg = "minus";

    std::vector<std::string> args = {
        config_.blastn_path,
        "-db", db_arg,
        "-query", temp_query_path.string(),
        "-outfmt", "15",
        "-evalue", format_numeric_arg(job->params.evalue_threshold),
        "-max_target_seqs", std::to_string(job->params.max_target_seqs),
        "-strand", strand_arg,
        "-dust", job->params.dust ? "yes" : "no",
        "-word_size", std::to_string(job->params.word_size),
        "-reward", std::to_string(job->params.scoring.match),
        "-penalty", std::to_string(job->params.scoring.mismatch),
        "-gapopen", std::to_string(job->params.scoring.gap_open),
        "-gapextend", std::to_string(job->params.scoring.gap_extend),
        "-num_threads", std::to_string(config_.num_threads > 0 ? config_.num_threads : 2)
    };

    const auto start_proc_time = std::chrono::steady_clock::now();
    auto res = run_subprocess(args, config_.timeout_seconds, &job->cancelled);
    const auto end_proc_time = std::chrono::steady_clock::now();
    const double search_time_ms = std::chrono::duration<double, std::milli>(end_proc_time - start_proc_time).count();

    if (res.timed_out) {
        std::lock_guard<std::mutex> lk(job->job_mutex);
        if (job->cancelled.load()) {
            return; // cancel() already recorded the cancelled state
        }
        job->status.store(JobStatus::Error);
        job->stage = "error";
        job->error_message = "BLAST+ işlemi zaman aşımına uğradı (maksimum süre: " + std::to_string(config_.timeout_seconds) + " saniye)";
        return;
    }

    if (res.exit_code != 0) {
        std::string err_msg = "BLAST+ işlemi hata ile sonlandı (kod: " + std::to_string(res.exit_code) + ")";
        if (!res.stderr_str.empty()) {
            if (res.stderr_str.find("Database") != std::string::npos && res.stderr_str.find("not found") != std::string::npos) {
                err_msg = "BLAST+ veritabanı bulunamadı: " + job->db_name;
            } else if (res.stderr_str.find("FASTA-Reader") != std::string::npos) {
                err_msg = "Geçersiz FASTA sorgu dizisi formatı";
            }
        }
        std::lock_guard<std::mutex> lk(job->job_mutex);
        if (job->cancelled.load()) {
            return; // cancel() already recorded the cancelled state
        }
        job->status.store(JobStatus::Error);
        job->stage = "Hata";
        job->error_message = err_msg;
        return;
    }

    job->progress.store(80);
    {
        std::lock_guard<std::mutex> lk(job->job_mutex);
        if (job->cancelled.load()) {
            return; // cancel() already recorded the cancelled state
        }
        job->stage = "parsing_results";
    }

    try {
        auto parsed_result = parse_outfmt15_json(res.stdout_str, job->db_name, job->params);
        parsed_result.search_time_ms = search_time_ms;
        std::lock_guard<std::mutex> lk(job->job_mutex);
        if (job->cancelled.load()) {
            return; // cancel() already recorded the cancelled state
        }
        job->result = std::move(parsed_result);
        job->search_time_ms = search_time_ms;
        job->progress.store(100);
        job->stage = "complete";
        job->status.store(JobStatus::Done);
    } catch (const std::exception& e) {
        std::lock_guard<std::mutex> lk(job->job_mutex);
        if (job->cancelled.load()) {
            return; // cancel() already recorded the cancelled state
        }
        job->status.store(JobStatus::Error);
        job->stage = "error";
        job->error_message = "BLAST+ JSON sonuç ayrıştırma hatası: " + std::string(e.what());
    }
}

SearchResult BlastPlusBackend::parse_outfmt15_json(
    const std::string& json_str,
    const std::string& db_name,
    const SearchParams& params
) {
    nlohmann::json root = nlohmann::json::parse(json_str);
    SearchResult sr;
    sr.backend = "blastplus";
    sr.db_name = db_name;
    sr.params = params;

    if (!root.contains("BlastOutput2")) {
        return sr;
    }

    const auto& reports = root["BlastOutput2"];
    if (!reports.is_array()) {
        return sr;
    }

    for (const auto& rep_wrapper : reports) {
        if (!rep_wrapper.contains("report")) continue;
        const auto& rep = rep_wrapper["report"];
        if (!rep.contains("results") || !rep["results"].contains("search")) continue;

        const auto& search = rep["results"]["search"];

        if (search.contains("stat")) {
            const auto& stat = search["stat"];
            if (stat.contains("db_num")) {
                sr.db_num_sequences = stat["db_num"].get<size_t>();
            }
            if (stat.contains("db_len")) {
                sr.db_total_length = stat["db_len"].get<size_t>();
            }
        }

        QueryResult qr;
        std::string raw_title = search.value("query_title", "");
        if (!raw_title.empty()) {
            size_t sp = raw_title.find_first_of(" \t");
            if (sp != std::string::npos) {
                qr.query_id = raw_title.substr(0, sp);
                qr.query_description = raw_title.substr(sp + 1);
            } else {
                qr.query_id = raw_title;
            }
        } else {
            qr.query_id = search.value("query_id", "query");
        }
        qr.query_length = search.value("query_len", static_cast<size_t>(0));

        if (search.contains("hits") && search["hits"].is_array()) {
            for (const auto& hit_json : search["hits"]) {
                SubjectHit hit;
                hit.subj_idx = hit_json.value("num", 0);
                hit.subj_length = hit_json.value("len", static_cast<size_t>(0));

                if (hit_json.contains("description") && hit_json["description"].is_array() && !hit_json["description"].empty()) {
                    const auto& desc0 = hit_json["description"][0];
                    std::string d_id = desc0.value("id", "");
                    std::string d_title = desc0.value("title", "");
                    if (!d_title.empty()) {
                        size_t sp = d_title.find_first_of(" \t");
                        if (sp != std::string::npos) {
                            hit.subj_id = d_title.substr(0, sp);
                            hit.subj_description = d_title.substr(sp + 1);
                        } else {
                            hit.subj_id = d_title;
                        }
                    } else {
                        hit.subj_id = d_id;
                    }
                } else {
                    hit.subj_id = "subject_" + std::to_string(hit.subj_idx);
                }

                if (hit_json.contains("hsps") && hit_json["hsps"].is_array()) {
                    for (const auto& hsp_json : hit_json["hsps"]) {
                        Hsp hsp;
                        hsp.score = hsp_json.value("score", static_cast<int64_t>(0));
                        hsp.bit_score = hsp_json.value("bit_score", 0.0);
                        hsp.evalue = hsp_json.value("evalue", 0.0);
                        hsp.identities = hsp_json.value("identity", static_cast<size_t>(0));
                        hsp.gaps = hsp_json.value("gaps", static_cast<size_t>(0));

                        const size_t align_len = hsp_json.value("align_len", static_cast<size_t>(0));
                        hsp.mismatches = (align_len >= hsp.identities + hsp.gaps) ? (align_len - hsp.identities - hsp.gaps) : 0;

                        size_t q_from = hsp_json.value("query_from", static_cast<size_t>(1));
                        size_t q_to = hsp_json.value("query_to", static_cast<size_t>(1));
                        hsp.query_start = (q_from > 0) ? (q_from - 1) : 0;
                        hsp.query_end = q_to;

                        size_t h_from = hsp_json.value("hit_from", static_cast<size_t>(1));
                        size_t h_to = hsp_json.value("hit_to", static_cast<size_t>(1));
                        std::string h_strand = hsp_json.value("hit_strand", "Plus");

                        if (h_strand == "Minus" || h_strand == "minus" || h_from > h_to) {
                            hsp.strand = Strand::Minus;
                            hsp.subj_start = (std::min(h_from, h_to) > 0) ? (std::min(h_from, h_to) - 1) : 0;
                            hsp.subj_end = std::max(h_from, h_to);
                        } else {
                            hsp.strand = Strand::Plus;
                            hsp.subj_start = (std::min(h_from, h_to) > 0) ? (std::min(h_from, h_to) - 1) : 0;
                            hsp.subj_end = std::max(h_from, h_to);
                        }

                        if (hsp_json.contains("qseq")) hsp.query_align = hsp_json["qseq"].get<std::string>();
                        if (hsp_json.contains("hseq")) hsp.subj_align = hsp_json["hseq"].get<std::string>();
                        if (hsp_json.contains("midline")) hsp.midline = hsp_json["midline"].get<std::string>();

                        if (hsp.query_align && hsp.subj_align) {
                            hsp.gap_opens = count_gap_opens(*hsp.query_align, *hsp.subj_align);
                            hsp.cigar = compute_cigar(*hsp.query_align, *hsp.subj_align);
                        }

                        hit.hsps.push_back(std::move(hsp));
                    }
                }

                if (!hit.hsps.empty()) {
                    hit.max_score = hit.hsps.front().score;
                    hit.total_score = 0;
                    hit.best_bit_score = hit.hsps.front().bit_score;
                    hit.lowest_evalue = hit.hsps.front().evalue;

                    const auto& best_hsp = hit.hsps.front();
                    const size_t best_len = best_hsp.query_align ? best_hsp.query_align->size() : (best_hsp.query_end - best_hsp.query_start);
                    hit.percent_identity = (best_len > 0) ? (static_cast<double>(best_hsp.identities) * 100.0 / static_cast<double>(best_len)) : 0.0;

                    for (const auto& hsp : hit.hsps) {
                        hit.total_score += hsp.score;
                        if (hsp.score > hit.max_score) hit.max_score = hsp.score;
                        if (hsp.bit_score > hit.best_bit_score) hit.best_bit_score = hsp.bit_score;
                        if (hsp.evalue < hit.lowest_evalue) hit.lowest_evalue = hsp.evalue;
                    }

                    hit.query_coverage = compute_query_coverage(hit.hsps, qr.query_length);
                    qr.hits.push_back(std::move(hit));
                }
            }
        }

        sr.results.push_back(std::move(qr));
    }

    return sr;
}

JobStatusInfo BlastPlusBackend::poll(const JobHandle& handle) {
    std::lock_guard<std::mutex> lock(jobs_mutex_);
    auto it = jobs_.find(handle);
    if (it == jobs_.end()) {
        throw std::runtime_error("İş bulunamadı");
    }
    const auto& job = it->second;
    JobStatusInfo info;
    info.status = job->status.load();
    info.progress = job->progress.load();
    {
        std::lock_guard<std::mutex> lk(job->job_mutex);
        info.stage = job->stage;
        info.error_message = job->error_message;
        info.search_time_ms = job->search_time_ms;
    }
    return info;
}

SearchResult BlastPlusBackend::fetch(const JobHandle& handle) {
    std::shared_ptr<BlastPlusJob> job;
    {
        std::lock_guard<std::mutex> lock(jobs_mutex_);
        auto it = jobs_.find(handle);
        if (it == jobs_.end()) {
            throw std::runtime_error("İş bulunamadı");
        }
        job = it->second;
    }

    auto st = job->status.load();
    if (st == JobStatus::Error) {
        std::string err;
        {
            std::lock_guard<std::mutex> lk(job->job_mutex);
            err = job->error_message;
        }
        throw std::runtime_error("İş hatayla sonuçlandı: " + err);
    }
    if (st != JobStatus::Done) {
        throw std::runtime_error("İş henüz tamamlanmadı");
    }

    std::lock_guard<std::mutex> lk(job->job_mutex);
    return job->result;
}

void BlastPlusBackend::cancel(const JobHandle& handle) {
    std::lock_guard<std::mutex> lock(jobs_mutex_);
    auto it = jobs_.find(handle);
    if (it != jobs_.end()) {
        // Set under job_mutex: process_job re-checks it under the same mutex
        // before every state change, and run_subprocess kills blastn once it
        // observes the flag.
        std::lock_guard<std::mutex> lk(it->second->job_mutex);
        it->second->cancelled.store(true);
        if (it->second->status.load() == JobStatus::Queued || it->second->status.load() == JobStatus::Running) {
            it->second->status.store(JobStatus::Error);
            it->second->stage = "İptal edildi";
            it->second->error_message = "İş kullanıcı tarafından iptal edildi";
        }
    }
}

} // namespace blastcpp
