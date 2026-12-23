// Tests for job retention, typed job errors and truthful cancel results.

#include <catch2/catch_test_macros.hpp>
#include "blastcpp/backend_blastplus.hpp"
#include "blastcpp/backend_local.hpp"
#include "blastcpp/backend_ncbi.hpp"
#include "blastcpp/database_registry.hpp"
#include "blastcpp/encoding.hpp"
#include "blastcpp/fasta.hpp"
#include "blastcpp/job_store.hpp"
#include "blastcpp/server.hpp"

#include <httplib.h>
#include <nlohmann/json.hpp>

#include <chrono>
#include <filesystem>
#include <fstream>
#include <memory>
#include <optional>
#include <random>
#include <string>
#include <thread>
#include <unordered_map>

#ifndef _WIN32
#include <sys/stat.h>
#endif

using namespace blastcpp;
using namespace std::chrono_literals;
using json = nlohmann::json;

namespace {

struct FakeJob {
    bool finished{false};
    std::optional<std::chrono::steady_clock::time_point> finished_seen_at;
};

struct TempDir {
    std::filesystem::path path;
    TempDir() {
        path = std::filesystem::temp_directory_path() / ("blastcpp_jobs_" + std::to_string(std::random_device{}()));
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
        std::this_thread::sleep_for(5ms);
    }
    return pred();
}

std::shared_ptr<DatabaseRegistry> small_registry() {
    auto registry = std::make_shared<DatabaseRegistry>();
    registry->add("db", std::make_shared<DatabaseIndex>(DatabaseIndex::build_from_records(
        {SeqRecord{"s", "", encode("ACGTACGTTGCAACGTAGCTAGCTAGGATCGATCGTAGCTAGCATCGGATCGATTTAGCGCGATAT")}}, 11)));
    return registry;
}

std::vector<SeqRecord> small_query() {
    return {SeqRecord{"q", "", encode("TGCAACGTAGCTAGCTAGGATCGATCG")}};
}

#ifndef _WIN32
std::filesystem::path fake_blastn(const TempDir& tmp, const std::string& search_body) {
    const auto script = tmp.path / "fake_blastn.sh";
    std::ofstream ofs(script);
    ofs << "#!/bin/sh\n"
        << "if [ \"$1\" = \"-version\" ]; then echo \"blastn: 2.12.0+\"; exit 0; fi\n"
        << search_body;
    ofs.close();
    chmod(script.c_str(), 0755);
    std::ofstream(tmp.path / "mock_db.nin");
    return script;
}
#endif

} // namespace

// ---------------------------------------------------------------------------
// Retention policy
// ---------------------------------------------------------------------------

TEST_CASE("prune_finished_jobs: finished jobs expire, active jobs never do", "[jobs][retention]") {
    std::unordered_map<std::string, std::shared_ptr<FakeJob>> jobs;
    jobs["running"] = std::make_shared<FakeJob>();
    jobs["done"] = std::make_shared<FakeJob>(FakeJob{true, std::nullopt});
    const auto finished = [](const FakeJob& j) { return j.finished; };
    const JobRetention policy{std::chrono::seconds(60), 100};
    const auto t0 = std::chrono::steady_clock::time_point{} + std::chrono::hours(1);

    prune_finished_jobs(jobs, t0, policy, finished);
    CHECK(jobs.size() == 2);
    CHECK(jobs["done"]->finished_seen_at == t0);  // stamped when first seen finished

    prune_finished_jobs(jobs, t0 + std::chrono::seconds(60), policy, finished);
    CHECK(jobs.count("done") == 1);

    // Previously jobs were removed one hour after creation even while running.
    prune_finished_jobs(jobs, t0 + std::chrono::hours(48), policy, finished);
    CHECK(jobs.count("done") == 0);
    CHECK(jobs.count("running") == 1);
}

TEST_CASE("prune_finished_jobs: the finished-job cap removes the oldest first", "[jobs][retention]") {
    std::unordered_map<std::string, std::shared_ptr<FakeJob>> jobs;
    const auto t0 = std::chrono::steady_clock::time_point{} + std::chrono::hours(1);
    for (int i = 0; i < 5; ++i) {
        jobs["f" + std::to_string(i)] = std::make_shared<FakeJob>(FakeJob{true, t0 + std::chrono::seconds(i)});
    }
    jobs["running"] = std::make_shared<FakeJob>();
    prune_finished_jobs(jobs, t0 + std::chrono::seconds(10), JobRetention{std::chrono::hours(1), 2},
                        [](const FakeJob& j) { return j.finished; });
    CHECK(jobs.size() == 3);
    CHECK(jobs.count("f3") == 1);
    CHECK(jobs.count("f4") == 1);
    CHECK(jobs.count("running") == 1);
}

TEST_CASE("LocalEngineBackend: finished jobs beyond the cap are removed", "[jobs][retention][local]") {
    LocalEngineBackend backend(small_registry(), 1, JobRetention{std::chrono::hours(1), 1});
    const auto first = backend.submit("db", small_query(), SearchParams{});
    REQUIRE(wait_until([&] { return backend.poll(first).status == JobStatus::Done; }));
    const auto second = backend.submit("db", small_query(), SearchParams{});
    REQUIRE(wait_until([&] { return backend.poll(second).status == JobStatus::Done; }));

    CHECK_NOTHROW(backend.fetch(second));
    try {
        static_cast<void>(backend.poll(first));
        FAIL("the older finished job should have been removed");
    } catch (const JobError& e) {
        CHECK(e.code() == JobErrorCode::NotFound);
    }
}

#ifndef _WIN32
TEST_CASE("BlastPlusBackend: finished jobs beyond the cap are removed", "[jobs][retention][blastplus]") {
    TempDir tmp;
    BlastPlusConfig cfg;
    cfg.blastn_path = fake_blastn(tmp, "echo '{\"BlastOutput2\":[]}'\n").string();
    cfg.blastdb_dir = tmp.path;
    cfg.retention = JobRetention{std::chrono::hours(1), 1};
    BlastPlusBackend backend(cfg);

    const auto queries = read_fasta(">q\nACGTACGTACGTACGTACGT");
    const auto first = backend.submit("mock_db", queries, SearchParams{});
    REQUIRE(wait_until([&] { return backend.poll(first).status == JobStatus::Done; }));
    const auto second = backend.submit("mock_db", queries, SearchParams{});
    REQUIRE(wait_until([&] { return backend.poll(second).status == JobStatus::Done; }));

    // Previously every BLAST+ job was kept for the lifetime of the server.
    CHECK_THROWS_AS(backend.poll(first), JobError);
    CHECK_NOTHROW(backend.fetch(second));
}
#endif

TEST_CASE("NcbiRemoteBackend: finished jobs beyond the cap are removed", "[jobs][retention][ncbi]") {
    TempDir tmp;
    httplib::Server mock;
    mock.Post("/Blast.cgi", [](const httplib::Request& req, httplib::Response& res) {
        if (req.get_param_value("CMD") == "Put") {
            res.set_content("<!-- QBlastInfoBegin\n    RID = R\n    RTOE = 1\nQBlastInfoEnd -->\n", "text/plain");
        } else if (req.get_param_value("FORMAT_OBJECT") == "SearchInfo") {
            res.set_content("<!-- QBlastInfoBegin\n    Status=READY\nQBlastInfoEnd -->\n", "text/plain");
        } else {
            res.set_content("{\"BlastOutput2\":[]}", "application/json");
        }
    });
    const int port = mock.bind_to_any_port("127.0.0.1");
    std::thread server_thread([&] { mock.listen_after_bind(); });
    mock.wait_until_ready();
    {
        NcbiRemoteConfig cfg;
        cfg.email = "tester@example.com";
        cfg.base_url = "http://127.0.0.1:" + std::to_string(port) + "/Blast.cgi";
        cfg.min_request_interval_seconds = 0.001;
        cfg.min_poll_interval_seconds = 0.001;
        cfg.counter_file = tmp.path / "counter.json";
        cfg.jobs_file = tmp.path / "jobs.json";
        cfg.retention = JobRetention{std::chrono::hours(1), 1};
        NcbiRemoteBackend backend(cfg);

        const auto queries = read_fasta(">q\nACGTGTCGATCGATCGATCGATCGATCGATCGAATCGATCG");
        const auto first = backend.submit("nt", queries, SearchParams{});
        REQUIRE(wait_until([&] { return backend.poll(first).status == JobStatus::Done; }));
        const auto second = backend.submit("nt", queries, SearchParams{});
        REQUIRE(wait_until([&] { return backend.poll(second).status == JobStatus::Done; }));

        CHECK_THROWS_AS(backend.poll(first), JobError);
        CHECK_NOTHROW(backend.fetch(second));
    }
    mock.stop();
    server_thread.join();
}

// ---------------------------------------------------------------------------
// Typed errors and cancel outcomes
// ---------------------------------------------------------------------------

TEST_CASE("LocalEngineBackend: typed errors and cancel outcomes", "[jobs][local]") {
    LocalEngineBackend backend(small_registry(), 1);

    try {
        static_cast<void>(backend.fetch("00000000-0000-4000-8000-000000000000"));
        FAIL("expected JobError");
    } catch (const JobError& e) {
        CHECK(e.code() == JobErrorCode::NotFound);
    }
    CHECK(backend.cancel("00000000-0000-4000-8000-000000000000") == CancelOutcome::NotFound);

    const auto id = backend.submit("db", small_query(), SearchParams{});
    REQUIRE(wait_until([&] { return backend.poll(id).status == JobStatus::Done; }));
    // Previously cancel() returned nothing and the API reported "cancelled".
    CHECK(backend.cancel(id) == CancelOutcome::AlreadyFinished);
    CHECK(backend.poll(id).status == JobStatus::Done);
}

TEST_CASE("BlastServer: cancelling a finished job answers 409", "[jobs][server]") {
    TempDir tmp;
    ServerConfig cfg;
    cfg.host = "127.0.0.1";
    cfg.port = 0;
    cfg.data_dir = "";
    cfg.web_dir = "";
    cfg.config_file = tmp.path / "missing.json";
    cfg.num_threads = 1;
    BlastServer server(cfg);
    server.registry().add("db", std::make_shared<DatabaseIndex>(DatabaseIndex::build_from_records(
        {SeqRecord{"s", "", encode("ACGTACGTTGCAACGTAGCTAGCTAGGATCGATCGTAGCTAGCATCGGATCGATTTAGCGCGATAT")}}, 11)));
    REQUIRE(server.start(true));
    httplib::Client cli("127.0.0.1", server.bound_port());
    cli.set_read_timeout(5, 0);

    auto post = cli.Post("/api/blast", json{{"query", "TGCAACGTAGCTAGCTAGGATCGATCG"}, {"db", "db"}}.dump(), "application/json");
    REQUIRE(post != nullptr);
    const std::string id = json::parse(post->body)["job_id"];
    REQUIRE(wait_until([&] {
        auto r = cli.Get("/api/jobs/" + id);
        return r && json::parse(r->body)["status"] == "done";
    }));

    auto cancel = cli.Post("/api/jobs/" + id + "/cancel", "", "application/json");
    REQUIRE(cancel != nullptr);
    CHECK(cancel->status == 409);
    CHECK(json::parse(cancel->body)["status"] == "done");
    auto result = cli.Get("/api/jobs/" + id + "/result?format=json");
    REQUIRE(result != nullptr);
    CHECK(result->status == 200);  // the result is still available
    server.stop();
}

#ifndef _WIN32
TEST_CASE("BlastServer: a failed job's result is not reported as 404", "[jobs][server]") {
    TempDir tmp;
    // blastn fails with a "database not found" error, so the job's error text
    // contains "bulunamadı". The result endpoint used to pick the HTTP status
    // from words in the message and answered 404 as if the job did not exist.
    const auto blastn = fake_blastn(tmp, "echo 'BLAST Database error: No alias or index file found' >&2\n"
                                         "echo 'Database not found' >&2\nexit 2\n");
    ServerConfig cfg;
    cfg.host = "127.0.0.1";
    cfg.port = 0;
    cfg.data_dir = "";
    cfg.web_dir = "";
    cfg.config_file = tmp.path / "missing.json";
    cfg.blastn_path = blastn.string();
    cfg.blastdb_dir = tmp.path;
    cfg.num_threads = 1;
    BlastServer server(cfg);
    REQUIRE(server.start(true));
    httplib::Client cli("127.0.0.1", server.bound_port());
    cli.set_read_timeout(5, 0);

    auto post = cli.Post("/api/blast",
        json{{"query", "ACGTACGTACGTACGTACGT"}, {"db", "mock_db"}, {"backend", "blastplus"}}.dump(), "application/json");
    REQUIRE(post != nullptr);
    REQUIRE(post->status == 200);
    const std::string id = json::parse(post->body)["job_id"];
    REQUIRE(wait_until([&] {
        auto r = cli.Get("/api/jobs/" + id);
        return r && json::parse(r->body)["status"] == "error";
    }));

    auto result = cli.Get("/api/jobs/" + id + "/result?format=json");
    REQUIRE(result != nullptr);
    const std::string error = json::parse(result->body)["error"];
    INFO(error);
    CHECK(error.find("bulunamadı") != std::string::npos);
    CHECK(result->status == 500);
    server.stop();
}
#endif
