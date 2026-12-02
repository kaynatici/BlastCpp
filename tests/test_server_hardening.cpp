// Regression tests for server hardening:
//  - S1: rate limiting cannot be bypassed with a forged X-Forwarded-For
//        header, and the limiter forgets clients whose window has expired;
//  - S2: request bodies are never buffered beyond the size limit, including
//        chunked requests that carry no Content-Length;
//  - C5: blastn is started without leaking descriptors and in its own
//        process group.

#include <catch2/catch_test_macros.hpp>
#include "blastcpp/backend_blastplus.hpp"
#include "blastcpp/fasta.hpp"
#include "blastcpp/logger.hpp"
#include "blastcpp/server.hpp"

#include <httplib.h>
#include <nlohmann/json.hpp>

#include <chrono>
#include <filesystem>
#include <fstream>
#include <random>
#include <string>
#include <thread>

#ifndef _WIN32
#include <arpa/inet.h>
#include <csignal>
#include <netinet/in.h>
#include <sys/socket.h>
#include <sys/stat.h>
#include <sys/time.h>
#include <unistd.h>
#endif

using namespace blastcpp;
using namespace std::chrono_literals;
using json = nlohmann::json;

namespace {

struct TempDir {
    std::filesystem::path path;
    TempDir() {
        path = std::filesystem::temp_directory_path() /
               ("blastcpp_harden_" + std::to_string(std::random_device{}()));
        std::filesystem::create_directories(path);
    }
    ~TempDir() {
        std::error_code ec;
        std::filesystem::remove_all(path, ec);
    }
};

template <typename Pred>
bool wait_until(Pred pred, std::chrono::milliseconds timeout = 5000ms) {
    const auto deadline = std::chrono::steady_clock::now() + timeout;
    while (std::chrono::steady_clock::now() < deadline) {
        if (pred()) return true;
        std::this_thread::sleep_for(10ms);
    }
    return pred();
}

ServerConfig server_config(const std::filesystem::path& config_file) {
    ServerConfig cfg;
    cfg.host = "127.0.0.1";
    cfg.port = 0;
    cfg.data_dir = "";
    cfg.web_dir = "";
    cfg.config_file = config_file;
    cfg.num_threads = 1;
    return cfg;
}

// Posts an empty JSON object: 400 when the request passes the rate limiter,
// 429 when it is limited.
int post_with_forwarded_for(httplib::Client& cli, const std::string& xff) {
    const httplib::Headers headers = {{"X-Forwarded-For", xff}};
    auto res = cli.Post("/api/blast", headers, "{}", "application/json");
    return res ? res->status : -1;
}

} // namespace

// ---------------------------------------------------------------------------
// S1: client identification and limiter memory
// ---------------------------------------------------------------------------

TEST_CASE("resolve_client_ip: X-Forwarded-For is only honoured from trusted proxies", "[server][ratelimit][security]") {
    const std::vector<std::string> none;
    const std::vector<std::string> proxies = {"10.0.0.1", "10.0.0.2"};

    // No trusted proxies configured: the header is ignored.
    CHECK(resolve_client_ip("203.0.113.5", "1.1.1.1", none) == "203.0.113.5");
    // Header sent directly by a client that is not a trusted proxy.
    CHECK(resolve_client_ip("203.0.113.5", "1.1.1.1", proxies) == "203.0.113.5");
    // Through a trusted proxy: the address the proxy appended is the client.
    CHECK(resolve_client_ip("10.0.0.1", "198.51.100.7", proxies) == "198.51.100.7");
    // A client forging its own header in front of the proxy's entry.
    CHECK(resolve_client_ip("10.0.0.1", "6.6.6.6, 198.51.100.7", proxies) == "198.51.100.7");
    // Chained trusted proxies are skipped from the right.
    CHECK(resolve_client_ip("10.0.0.1", "198.51.100.7, 10.0.0.2", proxies) == "198.51.100.7");
    // Whitespace and empty entries are tolerated.
    CHECK(resolve_client_ip("10.0.0.1", " 198.51.100.7 ,, ", proxies) == "198.51.100.7");
    // Nothing usable in the header: fall back to the peer address.
    CHECK(resolve_client_ip("10.0.0.1", "", proxies) == "10.0.0.1");
    CHECK(resolve_client_ip("10.0.0.1", "10.0.0.2", proxies) == "10.0.0.1");
}

TEST_CASE("BlastServer: a forged X-Forwarded-For header does not bypass the rate limit", "[server][ratelimit][security]") {
    TempDir tmp;
    BlastServer server(server_config(tmp.path / "missing_config.json"));
    server.set_rate_limits(2, std::chrono::seconds(60));
    REQUIRE(server.start(true));
    httplib::Client cli("127.0.0.1", server.bound_port());
    cli.set_read_timeout(5, 0);

    // Previously each new header value counted as a new client.
    CHECK(post_with_forwarded_for(cli, "1.1.1.1") == 400);
    CHECK(post_with_forwarded_for(cli, "2.2.2.2") == 400);
    CHECK(post_with_forwarded_for(cli, "3.3.3.3") == 429);
    server.stop();
}

TEST_CASE("BlastServer: X-Forwarded-For identifies clients behind a configured proxy", "[server][ratelimit][security]") {
    TempDir tmp;
    const auto cfg_file = tmp.path / "config.json";
    std::ofstream(cfg_file) << json{{"server", {{"trusted_proxies", {"127.0.0.1"}}}}}.dump();

    BlastServer server(server_config(cfg_file));
    server.set_rate_limits(2, std::chrono::seconds(60));
    REQUIRE(server.start(true));
    httplib::Client cli("127.0.0.1", server.bound_port());
    cli.set_read_timeout(5, 0);

    CHECK(post_with_forwarded_for(cli, "198.51.100.1") == 400);
    CHECK(post_with_forwarded_for(cli, "198.51.100.1") == 400);
    CHECK(post_with_forwarded_for(cli, "198.51.100.1") == 429);
    // A different client behind the same proxy has its own budget, and a
    // forged left-most entry does not change who is counted.
    CHECK(post_with_forwarded_for(cli, "198.51.100.2") == 400);
    CHECK(post_with_forwarded_for(cli, "6.6.6.6, 198.51.100.1") == 429);
    server.stop();
}

TEST_CASE("RateLimiter: clients whose window expired are forgotten", "[ratelimit]") {
    auto now = std::chrono::system_clock::time_point(std::chrono::seconds(1'000'000));
    RateLimiter limiter(5, std::chrono::seconds(60), [&now] { return now; });

    for (int i = 0; i < 1000; ++i) {
        CHECK(limiter.check_and_record("10.0." + std::to_string(i / 256) + "." + std::to_string(i % 256)).allowed);
    }
    CHECK(limiter.tracked_clients() == 1000);

    // Previously every address ever seen stayed in memory.
    now += std::chrono::seconds(61);
    CHECK(limiter.check_and_record("192.0.2.1").allowed);
    CHECK(limiter.tracked_clients() == 1);
}

// ---------------------------------------------------------------------------
// S2: request size limit enforced before the body is read
// ---------------------------------------------------------------------------

#ifndef _WIN32
TEST_CASE("BlastServer: a chunked request body is cut off at the size limit", "[server][limits][security]") {
    TempDir tmp;
    BlastServer server(server_config(tmp.path / "missing_config.json"));
    REQUIRE(server.start(true));

    const int fd = socket(AF_INET, SOCK_STREAM, 0);
    REQUIRE(fd >= 0);
    sockaddr_in addr{};
    addr.sin_family = AF_INET;
    addr.sin_port = htons(static_cast<uint16_t>(server.bound_port()));
    addr.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
    REQUIRE(connect(fd, reinterpret_cast<sockaddr*>(&addr), sizeof(addr)) == 0);

    // Chunked transfer has no Content-Length, so httplib's payload limit does
    // not apply. Previously the whole stream was buffered in memory and the
    // server only answered once the client finished sending.
    const std::string head =
        "POST /api/blast HTTP/1.1\r\nHost: 127.0.0.1\r\nContent-Type: application/json\r\n"
        "Transfer-Encoding: chunked\r\n\r\n";
    REQUIRE(send(fd, head.data(), head.size(), MSG_NOSIGNAL) == static_cast<ssize_t>(head.size()));

    constexpr size_t kChunk = 64 * 1024;
    constexpr size_t kMaxSend = 50 * 1024 * 1024;
    char hex[16];
    std::snprintf(hex, sizeof(hex), "%zx\r\n", kChunk);
    const std::string chunk = std::string(hex) + std::string(kChunk, 'A') + "\r\n";

    std::string response;
    char buf[4096];
    size_t sent = 0;
    while (sent < kMaxSend && response.empty()) {
        if (send(fd, chunk.data(), chunk.size(), MSG_NOSIGNAL) < 0) {
            break; // server stopped reading and closed the connection
        }
        sent += kChunk;
        const ssize_t n = recv(fd, buf, sizeof(buf), MSG_DONTWAIT);
        if (n > 0) response.append(buf, static_cast<size_t>(n));
    }
    timeval tv{3, 0};
    setsockopt(fd, SOL_SOCKET, SO_RCVTIMEO, &tv, sizeof(tv));
    for (ssize_t n; response.find('}') == std::string::npos && (n = recv(fd, buf, sizeof(buf), 0)) > 0;) {
        response.append(buf, static_cast<size_t>(n));
    }
    close(fd);
    server.stop();

    INFO("bytes sent before the server answered: " << sent);
    CHECK(sent < kMaxSend);
    REQUIRE_FALSE(response.empty());
    CHECK(response.rfind("HTTP/1.1 413", 0) == 0);
    CHECK(response.find("büyük") != std::string::npos);
}
#endif

// ---------------------------------------------------------------------------
// C5: how blastn is started
// ---------------------------------------------------------------------------

#if !defined(_WIN32) && defined(__GLIBC__) && (__GLIBC__ > 2 || (__GLIBC__ == 2 && __GLIBC_MINOR__ >= 34))
TEST_CASE("BlastPlusBackend: blastn inherits no descriptors beyond stdio", "[backend][blastplus][security]") {
    TempDir tmp;

    // A descriptor opened elsewhere in the process without O_CLOEXEC, like a
    // listening socket or another job's pipe.
    int leaked[2];
    REQUIRE(pipe(leaked) == 0);

    const auto report = tmp.path / "fds.txt";
    const auto script = tmp.path / "fake_blastn.sh";
    {
        std::ofstream ofs(script);
        ofs << "#!/bin/sh\n"
            << "if [ \"$1\" = \"-version\" ]; then echo \"blastn: 2.12.0+\"; exit 0; fi\n"
            << "if [ -e /proc/$$/fd/" << leaked[0] << " ] || [ -e /proc/$$/fd/" << leaked[1] << " ]; then\n"
            << "  echo leak > \"" << report.string() << "\"\n"
            << "else\n"
            << "  echo clean > \"" << report.string() << "\"\n"
            << "fi\n"
            << "echo '{\"BlastOutput2\":[]}'\n";
    }
    chmod(script.c_str(), 0755);
    std::ofstream(tmp.path / "mock_db.nin");

    BlastPlusConfig cfg;
    cfg.blastn_path = script.string();
    cfg.blastdb_dir = tmp.path;
    {
        BlastPlusBackend backend(cfg);
        REQUIRE(backend.is_available().available);
        const auto id = backend.submit("mock_db", read_fasta(">q\nACGTACGTACGTACGTACGT"), SearchParams{});
        REQUIRE(wait_until([&] { return backend.poll(id).status == JobStatus::Done; }));
    }
    close(leaked[0]);
    close(leaked[1]);

    std::ifstream in(report);
    std::string verdict;
    in >> verdict;
    CHECK(verdict == "clean");
}
#endif

#ifndef _WIN32
TEST_CASE("BlastPlusBackend: cancel kills blastn together with its children", "[backend][blastplus][cancel]") {
    TempDir tmp;
    const auto pids = tmp.path / "pids.txt";
    const auto script = tmp.path / "fake_blastn.sh";
    {
        std::ofstream ofs(script);
        ofs << "#!/bin/sh\n"
            << "if [ \"$1\" = \"-version\" ]; then echo \"blastn: 2.12.0+\"; exit 0; fi\n"
            << "sleep 30 &\n"
            << "echo \"$$ $!\" > \"" << pids.string() << "\"\n"
            << "wait\n";
    }
    chmod(script.c_str(), 0755);
    std::ofstream(tmp.path / "mock_db.nin");

    BlastPlusConfig cfg;
    cfg.blastn_path = script.string();
    cfg.blastdb_dir = tmp.path;
    BlastPlusBackend backend(cfg);
    REQUIRE(backend.is_available().available);
    const auto id = backend.submit("mock_db", read_fasta(">q\nACGTACGTACGTACGTACGT"), SearchParams{});

    pid_t shell_pid = 0;
    pid_t child_pid = 0;
    REQUIRE(wait_until([&] {
        std::ifstream in(pids);
        return static_cast<bool>(in >> shell_pid >> child_pid) && child_pid > 0;
    }));

    backend.cancel(id);
    CHECK(wait_until([&] { return kill(shell_pid, 0) != 0; }));
    // The grandchild shares blastn's process group and dies with it.
    CHECK(wait_until([&] { return kill(child_pid, 0) != 0; }));
}
#endif
