// Regression tests for exception propagation out of worker threads and for
// job cancellation across the local, BLAST+ and NCBI backends.

#include <catch2/catch_test_macros.hpp>
#include "blastcpp/backend_blastplus.hpp"
#include "blastcpp/backend_local.hpp"
#include "blastcpp/backend_ncbi.hpp"
#include "blastcpp/encoding.hpp"
#include "blastcpp/fasta.hpp"
#include "blastcpp/search.hpp"
#include "blastcpp/server.hpp"

#include <httplib.h>

#include <atomic>
#include <chrono>
#include <condition_variable>
#include <filesystem>
#include <fstream>
#include <future>
#include <mutex>
#include <random>
#include <string>
#include <thread>
#include <vector>

#ifndef _WIN32
#include <csignal>
#include <sys/stat.h>
#include <sys/types.h>
#endif

using namespace blastcpp;
using namespace std::chrono_literals;

namespace {

std::string random_dna(size_t len, uint32_t seed) {
    std::mt19937 rng(seed);
    const char bases[] = "ACGT";
    std::string s(len, 'A');
    for (auto& c : s) c = bases[rng() % 4];
    return s;
}

struct TempDir {
    std::filesystem::path path;
    TempDir() {
        path = std::filesystem::temp_directory_path() /
               ("blastcpp_cancel_" + std::to_string(std::random_device{}()));
        std::filesystem::create_directories(path);
    }
    ~TempDir() {
        std::error_code ec;
        std::filesystem::remove_all(path, ec);
    }
};

// Polls pred every 10 ms until it returns true or the timeout expires.
template <typename Pred>
bool wait_until(Pred pred, std::chrono::milliseconds timeout = 5000ms) {
    const auto deadline = std::chrono::steady_clock::now() + timeout;
    while (std::chrono::steady_clock::now() < deadline) {
        if (pred()) return true;
        std::this_thread::sleep_for(10ms);
    }
    return pred();
}

std::shared_ptr<DatabaseIndex> make_db(size_t num_seqs, size_t seq_len, uint32_t seed) {
    std::vector<SeqRecord> recs;
    for (size_t i = 0; i < num_seqs; ++i) {
        recs.push_back({"s" + std::to_string(i), "", encode(random_dna(seq_len, seed + static_cast<uint32_t>(i)))});
    }
    return std::make_shared<DatabaseIndex>(DatabaseIndex::build_from_records(std::move(recs), 11));
}

// Queries cut from the database so every one produces gapped work.
std::vector<SeqRecord> queries_from(const DatabaseIndex& db, size_t count, size_t len) {
    std::vector<SeqRecord> qs;
    for (size_t i = 0; i < count; ++i) {
        const auto seq = db.database().sequence(i % db.database().num_sequences());
        qs.push_back({"q" + std::to_string(i), "", std::vector<uint8_t>(seq.begin(), seq.begin() + static_cast<std::ptrdiff_t>(len))});
    }
    return qs;
}

} // namespace

// ---------------------------------------------------------------------------
// C4: exceptions thrown inside std::jthread workers
// ---------------------------------------------------------------------------

TEST_CASE("search_all: an exception in a worker thread reaches the caller", "[search][threads]") {
    const auto db = make_db(4, 2000, 10);
    auto queries = queries_from(*db, 6, 200);
    queries.push_back({"too_long", "", encode(random_dna(500, 99))});

    SearchParams params;
    params.num_threads = 3;
    params.max_query_length = 300;

    // Previously std::terminate aborted the whole process here.
    CHECK_THROWS_AS(search_all(*db, queries, params), std::invalid_argument);
}

TEST_CASE("search: an exception while searching volumes in parallel reaches the caller", "[search][threads]") {
    std::vector<DatabaseIndex> volumes;
    volumes.push_back(*make_db(2, 1500, 20));
    volumes.push_back(*make_db(2, 1500, 30));
    const DatabaseIndex multi(std::move(volumes), 6000, 4);
    REQUIRE(multi.is_multi_volume());

    SearchParams params;
    params.num_threads = 2;
    params.max_query_length = 100;
    const SeqRecord query{"q", "", encode(random_dna(400, 5))};

    CHECK_THROWS_AS(search(multi, query, params), std::invalid_argument);
}

TEST_CASE("search: a requested stop aborts the search with SearchCancelled", "[search][cancel]") {
    const auto db = make_db(4, 2000, 40);
    const auto queries = queries_from(*db, 4, 300);

    std::stop_source stop;
    stop.request_stop();

    CHECK_THROWS_AS(search(*db, queries[0], SearchParams{}, nullptr, stop.get_token()), SearchCancelled);

    SearchParams params;
    params.num_threads = 2;
    CHECK_THROWS_AS(search_all(*db, queries, params, nullptr, stop.get_token()), SearchCancelled);

    // Without a stop request the same search still succeeds.
    CHECK_FALSE(search(*db, queries[0]).hits.empty());
}

// ---------------------------------------------------------------------------
// B2: a cancelled job must stay cancelled
// ---------------------------------------------------------------------------

TEST_CASE("LocalEngineBackend: a cancelled job is never reported as done", "[backend][local][cancel]") {
    auto registry = std::make_shared<DatabaseRegistry>();
    const auto db = make_db(40, 5000, 50);
    registry->add("db", db);

    // One worker thread: the follow-up job only starts after the cancelled
    // job's task has fully finished, so its completion is a barrier.
    LocalEngineBackend backend(registry, 1);

    SearchParams params;
    params.num_threads = 1;
    const auto cancelled_id = backend.submit("db", queries_from(*db, 40, 2000), params);
    backend.cancel(cancelled_id);

    const auto barrier_id = backend.submit("db", queries_from(*db, 1, 100), params);
    REQUIRE(wait_until([&] { return backend.poll(barrier_id).status == JobStatus::Done; }, 60000ms));

    const auto info = backend.poll(cancelled_id);
    CHECK(info.status == JobStatus::Error);
    CHECK(info.stage == "İptal edildi");
    CHECK(info.error_message == "İş kullanıcı tarafından iptal edildi");
    CHECK_THROWS(backend.fetch(cancelled_id));

    // Cancelling a finished job does not change it.
    backend.cancel(barrier_id);
    CHECK(backend.poll(barrier_id).status == JobStatus::Done);
}

#ifndef _WIN32
TEST_CASE("BlastPlusBackend: cancel kills the running blastn process", "[backend][blastplus][cancel]") {
    TempDir tmp;
    const auto pid_file = tmp.path / "blastn.pid";
    const auto script = tmp.path / "fake_blastn.sh";
    {
        std::ofstream ofs(script);
        ofs << "#!/bin/sh\n"
            << "if [ \"$1\" = \"-version\" ]; then echo \"blastn: 2.12.0+\"; exit 0; fi\n"
            << "echo $$ > \"" << pid_file.string() << "\"\n"
            << "sleep 30\n"
            << "echo '{\"BlastOutput2\":[]}'\n";
    }
    chmod(script.c_str(), 0755);
    std::ofstream(tmp.path / "mock_db.nin");

    BlastPlusConfig cfg;
    cfg.blastn_path = script.string();
    cfg.blastdb_dir = tmp.path;
    BlastPlusBackend backend(cfg);
    REQUIRE(backend.is_available().available);

    const auto id = backend.submit("mock_db", read_fasta(">q\nACGTACGTACGTACGTACGT"), SearchParams{});

    pid_t pid = 0;
    REQUIRE(wait_until([&] {
        std::ifstream in(pid_file);
        return static_cast<bool>(in >> pid) && pid > 0;
    }));

    backend.cancel(id);

    // Previously the process kept running until it finished on its own.
    CHECK(wait_until([&] { return kill(pid, 0) != 0; }, 5000ms));

    std::this_thread::sleep_for(200ms);
    const auto info = backend.poll(id);
    CHECK(info.status == JobStatus::Error);
    CHECK(info.stage == "İptal edildi");
}
#endif

namespace {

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
    cfg.min_request_interval_seconds = 0.01;
    cfg.min_poll_interval_seconds = 0.01;
    cfg.counter_file = tmp.path / "counter.json";
    cfg.jobs_file = tmp.path / "jobs.json";
    return cfg;
}

const char* kPutResponse = "<!-- QBlastInfoBegin\n    RID = TEST_RID\n    RTOE = 1\nQBlastInfoEnd -->\n";

} // namespace

TEST_CASE("NcbiRemoteBackend: a response arriving after cancel does not revive the job", "[backend][ncbi][cancel]") {
    TempDir tmp;
    MockServer mock;

    std::mutex m;
    std::condition_variable cv;
    bool status_request_seen = false;
    bool release = false;
    std::atomic<bool> handler_done{false};

    mock.svr.Post("/Blast.cgi", [&](const httplib::Request& req, httplib::Response& res) {
        if (req.get_param_value("CMD") == "Put") {
            res.set_content(kPutResponse, "text/plain");
            return;
        }
        // Hold the status request until the test has cancelled the job.
        std::unique_lock<std::mutex> lk(m);
        status_request_seen = true;
        cv.notify_all();
        cv.wait_for(lk, 10s, [&] { return release; });
        res.set_content("<!-- QBlastInfoBegin\n    Status=WAITING\nQBlastInfoEnd -->\n", "text/plain");
        handler_done = true;
    });
    mock.start();

    NcbiRemoteBackend backend(ncbi_config(tmp, mock.port));
    REQUIRE(backend.is_available().available);
    const auto id = backend.submit("nt", read_fasta(">q\nACGTGTCGATCGATCGATCGATCGATCGATCGAATCGATCG"), SearchParams{});

    {
        std::unique_lock<std::mutex> lk(m);
        REQUIRE(cv.wait_for(lk, 10s, [&] { return status_request_seen; }));
    }

    backend.cancel(id);
    {
        std::lock_guard<std::mutex> lk(m);
        release = true;
    }
    cv.notify_all();

    REQUIRE(wait_until([&] { return handler_done.load(); }));
    std::this_thread::sleep_for(300ms);

    // Previously the WAITING response moved the job back to Running.
    const auto info = backend.poll(id);
    CHECK(info.status == JobStatus::Error);
    CHECK(info.stage == "İptal edildi");
}

TEST_CASE("NcbiRemoteBackend: cancelling a finished job keeps its result", "[backend][ncbi][cancel]") {
    TempDir tmp;
    MockServer mock;
    mock.svr.Post("/Blast.cgi", [&](const httplib::Request& req, httplib::Response& res) {
        if (req.get_param_value("CMD") == "Put") {
            res.set_content(kPutResponse, "text/plain");
        } else if (req.get_param_value("FORMAT_OBJECT") == "SearchInfo") {
            res.set_content("<!-- QBlastInfoBegin\n    Status=READY\n    ThereAreHits=no\nQBlastInfoEnd -->\n", "text/plain");
        } else {
            res.set_content("{\"BlastOutput2\":[]}", "application/json");
        }
    });
    mock.start();

    NcbiRemoteBackend backend(ncbi_config(tmp, mock.port));
    REQUIRE(backend.is_available().available);
    const auto id = backend.submit("nt", read_fasta(">q\nACGTGTCGATCGATCGATCGATCGATCGATCGAATCGATCG"), SearchParams{});
    REQUIRE(wait_until([&] { return backend.poll(id).status == JobStatus::Done; }, 10000ms));

    // Previously cancel() turned any job, including finished ones, into an error.
    backend.cancel(id);
    CHECK(backend.poll(id).status == JobStatus::Done);
    CHECK_NOTHROW(backend.fetch(id));
}

// ---------------------------------------------------------------------------
// ThreadPool shutdown: stop() used to set the stop flag without holding the
// queue mutex, so a worker between its predicate check and cv.wait() could
// miss the notification and the join in stop() hung forever. The race is
// timing-dependent; repeated construction/destruction exposes it reliably
// under ThreadSanitizer. A hang is reported as a failure, not a stuck test.
// ---------------------------------------------------------------------------

TEST_CASE("ThreadPool: repeated shutdown never hangs", "[server][threads]") {
    auto done = std::make_shared<std::promise<void>>();
    auto finished = done->get_future();
    std::thread runner([done] {
        for (int i = 0; i < 300; ++i) {
            ThreadPool pool(4);
            if (i % 2 == 0) {
                pool.enqueue([] {});
            }
        }
        done->set_value();
    });

    const bool ok = finished.wait_for(60s) == std::future_status::ready;
    if (ok) {
        runner.join();
    } else {
        runner.detach(); // a worker is stuck; do not hang the test binary
    }
    REQUIRE(ok);
}
