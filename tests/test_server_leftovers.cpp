// Regression tests for the remaining server and backend fixes:
//  - NCBI: transient HTTP errors are retried, the concurrent-job limit holds
//    under concurrent submissions, queries survive a restart, state files
//    are written atomically;
//  - job identifiers are fresh random UUIDs;
//  - blastn concurrency configuration is bounded;
//  - JsonLogger can be reconfigured while logging (checked by TSan);
//  - the temporary query file is private to the server user;
//  - FASTA queries are checked for non-nucleotide characters.

#include <catch2/catch_test_macros.hpp>
#include "blastcpp/backend_blastplus.hpp"
#include "blastcpp/backend_ncbi.hpp"
#include "blastcpp/encoding.hpp"
#include "blastcpp/fasta.hpp"
#include "blastcpp/logger.hpp"
#include "blastcpp/server.hpp"

#include <httplib.h>
#include <nlohmann/json.hpp>

#include <atomic>
#include <barrier>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <mutex>
#include <random>
#include <regex>
#include <set>
#include <string>
#include <thread>
#include <vector>

#ifndef _WIN32
#include <sys/stat.h>
#endif

using namespace blastcpp;
using namespace std::chrono_literals;
using json = nlohmann::json;

namespace {

struct TempDir {
    std::filesystem::path path;
    TempDir() {
        path = std::filesystem::temp_directory_path() /
               ("blastcpp_srv_" + std::to_string(std::random_device{}()));
        std::filesystem::create_directories(path);
    }
    ~TempDir() {
        std::error_code ec;
        std::filesystem::remove_all(path, ec);
    }
};

template <typename Pred>
bool wait_until(Pred pred, std::chrono::milliseconds timeout = 10000ms) {
    const auto deadline = std::chrono::steady_clock::now() + timeout;
    while (std::chrono::steady_clock::now() < deadline) {
        if (pred()) return true;
        std::this_thread::sleep_for(10ms);
    }
    return pred();
}

struct MockServer {
    httplib::Server svr;
    std::thread thread;
    int port{0};
    void start() {
        port = svr.bind_to_any_port("127.0.0.1");
        thread = std::thread([this] { svr.listen_after_bind(); });
        svr.wait_until_ready();
    }
    ~MockServer() {
        svr.stop();
        if (thread.joinable()) thread.join();
    }
};

NcbiRemoteConfig ncbi_config(const TempDir& tmp, int port) {
    NcbiRemoteConfig cfg;
    cfg.email = "tester@example.com";
    cfg.base_url = "http://127.0.0.1:" + std::to_string(port) + "/Blast.cgi";
    cfg.min_request_interval_seconds = 0.001;
    cfg.min_poll_interval_seconds = 0.001;
    cfg.counter_file = tmp.path / "counter.json";
    cfg.jobs_file = tmp.path / "jobs.json";
    return cfg;
}

const char* kPut = "<!-- QBlastInfoBegin\n    RID = TEST_RID\n    RTOE = 1\nQBlastInfoEnd -->\n";
const char* kReady = "<!-- QBlastInfoBegin\n    Status=READY\n    ThereAreHits=yes\nQBlastInfoEnd -->\n";
const char* kWaiting = "<!-- QBlastInfoBegin\n    Status=WAITING\nQBlastInfoEnd -->\n";
const std::string kQuery = ">q\nACGTGTCGATCGATCGATCGATCGATCGATCGAATCGATCG";

std::string json2_result(const std::string& query_title) {
    json search = {{"hits", json::array()}};
    if (!query_title.empty()) search["query_title"] = query_title;
    return json{{"BlastOutput2", {{{"report", {{"results", {{"search", search}}}}}}}}}.dump();
}

} // namespace

// ---------------------------------------------------------------------------
// NCBI transient errors
// ---------------------------------------------------------------------------

TEST_CASE("NcbiRemoteBackend: transient HTTP errors are retried", "[backend][ncbi][retry]") {
    TempDir tmp;
    MockServer mock;
    std::atomic<int> status_calls{0};
    std::atomic<int> result_calls{0};
    mock.svr.Post("/Blast.cgi", [&](const httplib::Request& req, httplib::Response& res) {
        if (req.get_param_value("CMD") == "Put") {
            res.set_content(kPut, "text/plain");
        } else if (req.get_param_value("FORMAT_OBJECT") == "SearchInfo") {
            // 502, 500, then an error page without a Status= line, then READY.
            switch (status_calls++) {
                case 0: res.status = 502; res.set_content("Bad Gateway", "text/plain"); break;
                case 1: res.status = 500; res.set_content("Internal Error", "text/plain"); break;
                case 2: res.set_content("<html>temporarily unavailable</html>", "text/html"); break;
                default: res.set_content(kReady, "text/plain"); break;
            }
        } else {
            if (result_calls++ == 0) {
                res.status = 504;
                res.set_content("Gateway Timeout", "text/plain");
            } else {
                res.set_content(json2_result("q"), "application/json");
            }
        }
    });
    mock.start();

    NcbiRemoteBackend backend(ncbi_config(tmp, mock.port));
    REQUIRE(backend.is_available().available);
    const auto id = backend.submit("nt", read_fasta(kQuery), SearchParams{});

    // Previously the first 502 was reported as "RID expired" and the job failed.
    REQUIRE(wait_until([&] {
        const auto st = backend.poll(id).status;
        return st == JobStatus::Done || st == JobStatus::Error;
    }));
    const auto info = backend.poll(id);
    INFO(info.error_message);
    CHECK(info.status == JobStatus::Done);
    CHECK(result_calls.load() == 2);
}

TEST_CASE("NcbiRemoteBackend: persistent errors still fail the job", "[backend][ncbi][retry]") {
    TempDir tmp;
    MockServer mock;
    std::atomic<int> status_code{500};
    mock.svr.Post("/Blast.cgi", [&](const httplib::Request& req, httplib::Response& res) {
        if (req.get_param_value("CMD") == "Put") {
            res.set_content(kPut, "text/plain");
        } else {
            res.status = status_code.load();
            res.set_content("error", "text/plain");
        }
    });
    mock.start();

    SECTION("server errors exhaust the retry budget") {
        NcbiRemoteBackend backend(ncbi_config(tmp, mock.port));
        const auto id = backend.submit("nt", read_fasta(kQuery), SearchParams{});
        REQUIRE(wait_until([&] { return backend.poll(id).status == JobStatus::Error; }, 20000ms));
        CHECK(backend.poll(id).error_message.find("HTTP 500") != std::string::npos);
    }
    SECTION("client errors fail immediately") {
        status_code = 404;
        NcbiRemoteBackend backend(ncbi_config(tmp, mock.port));
        const auto id = backend.submit("nt", read_fasta(kQuery), SearchParams{});
        REQUIRE(wait_until([&] { return backend.poll(id).status == JobStatus::Error; }));
        CHECK(backend.poll(id).error_message.find("HTTP 404") != std::string::npos);
    }
}

// ---------------------------------------------------------------------------
// NCBI concurrent-job limit
// ---------------------------------------------------------------------------

TEST_CASE("NcbiRemoteBackend: concurrent submissions respect the job limit", "[backend][ncbi][concurrency]") {
    TempDir tmp;
    MockServer mock;
    mock.svr.Post("/Blast.cgi", [&](const httplib::Request& req, httplib::Response& res) {
        res.set_content(req.get_param_value("CMD") == "Put" ? kPut : kWaiting, "text/plain");
    });
    mock.start();

    auto cfg = ncbi_config(tmp, mock.port);
    cfg.max_concurrent_jobs = 1;
    NcbiRemoteBackend backend(cfg);
    const auto queries = read_fasta(kQuery);

    constexpr int kThreads = 16;
    std::atomic<int> accepted{0};
    std::barrier start_line(kThreads);
    std::vector<std::thread> threads;
    for (int t = 0; t < kThreads; ++t) {
        threads.emplace_back([&] {
            start_line.arrive_and_wait();
            try {
                static_cast<void>(backend.submit("nt", queries, SearchParams{}));
                ++accepted;
            } catch (const std::runtime_error&) {
            }
        });
    }
    for (auto& t : threads) t.join();

    // Previously the limit was checked and the job inserted under separate
    // locks, so several simultaneous submissions could all be accepted.
    CHECK(accepted.load() == 1);
}

// ---------------------------------------------------------------------------
// NCBI restart and state files
// ---------------------------------------------------------------------------

TEST_CASE("NcbiRemoteBackend: queries are restored after a restart", "[backend][ncbi][persistence]") {
    TempDir tmp;
    MockServer mock;
    mock.svr.Post("/Blast.cgi", [&](const httplib::Request& req, httplib::Response& res) {
        if (req.get_param_value("FORMAT_OBJECT") == "SearchInfo") {
            res.set_content(kReady, "text/plain");
        } else {
            res.set_content(json2_result(""), "application/json"); // no query_title / query_len
        }
    });
    mock.start();

    const auto cfg = ncbi_config(tmp, mock.port);
    const auto now = std::chrono::duration_cast<std::chrono::seconds>(
        std::chrono::system_clock::now().time_since_epoch()).count();
    std::ofstream(cfg.jobs_file) << json::array({{
        {"handle", "11111111-2222-4333-8444-555555555555"},
        {"rid", "TEST_RID"},
        {"db_name", "nt"},
        {"query_fasta", ">restored_query some description\nACGTACGTACGTACGTACGTACGTACGT\n"},
        {"status", "running"},
        {"submitted_at", now},
    }}).dump();

    NcbiRemoteBackend backend(cfg);
    const std::string id = "11111111-2222-4333-8444-555555555555";
    REQUIRE(wait_until([&] { return backend.poll(id).status == JobStatus::Done; }));

    const SearchResult result = backend.fetch(id);
    REQUIRE(result.results.size() == 1);
    // Previously the restored job had no query records: "query_1", length 0.
    CHECK(result.results.front().query_id == "restored_query");
    CHECK(result.results.front().query_length == 28);
}

TEST_CASE("NcbiRemoteBackend: state files are complete and leave no temporaries", "[backend][ncbi][persistence]") {
    TempDir tmp;
    MockServer mock;
    mock.svr.Post("/Blast.cgi", [&](const httplib::Request& req, httplib::Response& res) {
        res.set_content(req.get_param_value("CMD") == "Put" ? kPut : kWaiting, "text/plain");
    });
    mock.start();

    const auto cfg = ncbi_config(tmp, mock.port);
    {
        NcbiRemoteBackend backend(cfg);
        const auto id = backend.submit("nt", read_fasta(kQuery), SearchParams{});
        REQUIRE(wait_until([&] { return !backend.poll(id).rid.empty(); }));
    }
    std::ifstream jobs(cfg.jobs_file);
    const json saved = json::parse(jobs);
    CHECK(saved.is_array());
    CHECK(saved.size() == 1);
    std::ifstream counter(cfg.counter_file);
    CHECK(json::parse(counter).contains("requests_count"));

    for (const auto& entry : std::filesystem::directory_iterator(tmp.path)) {
        CHECK(entry.path().string().find(".tmp.") == std::string::npos);
    }
}

// ---------------------------------------------------------------------------
// Job identifiers
// ---------------------------------------------------------------------------

TEST_CASE("generate_job_id: well-formed, unique UUIDv4 identifiers", "[backend][security]") {
    const std::regex uuid_v4("^[0-9a-f]{8}-[0-9a-f]{4}-4[0-9a-f]{3}-[89ab][0-9a-f]{3}-[0-9a-f]{12}$");
    std::set<std::string> seen;
    std::mutex seen_mutex;
    std::vector<std::thread> threads;
    for (int t = 0; t < 4; ++t) {
        threads.emplace_back([&] {
            for (int i = 0; i < 2500; ++i) {
                const std::string id = generate_job_id();
                std::lock_guard<std::mutex> lock(seen_mutex);
                CHECK(std::regex_match(id, uuid_v4));
                seen.insert(id);
            }
        });
    }
    for (auto& t : threads) t.join();
    CHECK(seen.size() == 10000);
}

// ---------------------------------------------------------------------------
// blastn concurrency bound
// ---------------------------------------------------------------------------

TEST_CASE("BLAST+ concurrency: values above the semaphore capacity are rejected or clamped", "[backend][blastplus][config]") {
    // counting_semaphore<16> constructed with more than 16 permits is UB.
    CHECK_THROWS_AS(AppConfig::from_json(json{{"limits", {{"max_blastn_processes", 17}}}}), std::runtime_error);
    CHECK_NOTHROW(AppConfig::from_json(json{{"limits", {{"max_blastn_processes", 16}}}}));

    BlastPlusConfig cfg;
    cfg.blastn_path = "/nonexistent/blastn";
    cfg.max_concurrent_processes = 1000;
    CHECK_NOTHROW(BlastPlusBackend(cfg));
}

// ---------------------------------------------------------------------------
// JsonLogger
// ---------------------------------------------------------------------------

TEST_CASE("JsonLogger: logging while reconfiguring is race-free", "[logger][threads]") {
    // config_.enabled used to be read without the lock; ThreadSanitizer
    // reports the race in the previous version.
    TempDir tmp;
    LoggerConfig cfg;
    cfg.log_path = tmp.path / "log.jsonl";
    JsonLogger logger(cfg);

    std::atomic<bool> stop{false};
    std::thread writer([&] {
        while (!stop.load()) {
            logger.log("INFO", "local_engine", "job", "db", 10, 1.0, "ok");
        }
    });
    for (int i = 0; i < 200; ++i) {
        LoggerConfig next = cfg;
        next.enabled = (i % 2 == 0);
        logger.reconfigure(next);
        CHECK(logger.config().log_path == cfg.log_path);
    }
    stop = true;
    writer.join();
}

// ---------------------------------------------------------------------------
// Temporary query file and FASTA validation
// ---------------------------------------------------------------------------

#ifndef _WIN32
TEST_CASE("BlastPlusBackend: the temporary query file is owner-only", "[backend][blastplus][security]") {
    TempDir tmp;
    const auto report = tmp.path / "mode.txt";
    const auto script = tmp.path / "fake_blastn.sh";
    {
        std::ofstream ofs(script);
        ofs << "#!/bin/sh\n"
            << "if [ \"$1\" = \"-version\" ]; then echo \"blastn: 2.12.0+\"; exit 0; fi\n"
            << "while [ $# -gt 0 ]; do if [ \"$1\" = \"-query\" ]; then q=\"$2\"; fi; shift; done\n"
            << "stat -c %a \"$q\" > \"" << report.string() << "\"\n"
            << "echo '{\"BlastOutput2\":[]}'\n";
    }
    chmod(script.c_str(), 0755);
    std::ofstream(tmp.path / "mock_db.nin");

    BlastPlusConfig cfg;
    cfg.blastn_path = script.string();
    cfg.blastdb_dir = tmp.path;
    BlastPlusBackend backend(cfg);
    const auto id = backend.submit("mock_db", read_fasta(">q\nACGTACGTACGTACGTACGT"), SearchParams{});
    REQUIRE(wait_until([&] { return backend.poll(id).status == JobStatus::Done; }));

    std::ifstream in(report);
    std::string mode;
    in >> mode;
    CHECK(mode == "600");
}
#endif

TEST_CASE("BlastServer: FASTA queries with non-nucleotide characters are rejected", "[server][validation]") {
    TempDir tmp;
    ServerConfig cfg;
    cfg.host = "127.0.0.1";
    cfg.port = 0;
    cfg.data_dir = "";
    cfg.web_dir = "";
    cfg.config_file = tmp.path / "missing_config.json";
    cfg.num_threads = 1;
    BlastServer server(cfg);
    server.registry().add("db", std::make_shared<DatabaseIndex>(DatabaseIndex::build_from_records(
        {SeqRecord{"s", "", encode("ACGTACGTACGTACGTACGTACGTACGTACGTACGT")}}, 11)));
    REQUIRE(server.start(true));
    httplib::Client cli("127.0.0.1", server.bound_port());
    cli.set_read_timeout(5, 0);

    auto post = [&](const std::string& query) {
        auto res = cli.Post("/api/blast", json{{"query", query}, {"db", "db"}}.dump(), "application/json");
        return res ? res->status : -1;
    };
    // Previously a protein FASTA record was accepted and searched as Ns.
    CHECK(post(">protein\nMKVLEFIPQWHS") == 400);
    CHECK(post("MKVLEFIPQWHS") == 400);
    // Nucleotides, IUPAC codes, gaps and stop symbols are still accepted.
    CHECK(post(">dna\nACGTRYKMNNACGT-ACGT*\nacgtacgt") == 200);
    server.stop();
}
