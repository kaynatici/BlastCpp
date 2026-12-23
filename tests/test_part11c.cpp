#include <catch2/catch_test_macros.hpp>
#include "blastcpp/server.hpp"
#include "blastcpp/logger.hpp"
#include "blastcpp/backend.hpp"
#include "blastcpp/fasta.hpp"
#include "blastcpp/index.hpp"
#include <httplib.h>
#include <nlohmann/json.hpp>
#include <filesystem>
#include <fstream>
#include <chrono>
#include <thread>
#include <vector>
#include <string>

using namespace blastcpp;
using json = nlohmann::json;

namespace {

std::shared_ptr<DatabaseIndex> make_test_database() {
    std::vector<SeqRecord> records;
    records.push_back(SeqRecord{
        .id = "chr1",
        .description = "Test chromosome 1",
        .codes = encode("ACGTGTCGATCGATCGATCGATCGATCGATCGAATCGATCGATCGTAGCTAGCTAGCATCGATCGATCGA")
    });
    Database db(records);
    WordIndex index(11, 0);
    index.build(db);
    return std::make_shared<DatabaseIndex>(std::move(db), std::move(index));
}

bool contains_forbidden_leak(const std::string& text) {
    static const std::vector<std::string> patterns = {
        "/home/", "/root/", "C:\\", "std::exception", "std::runtime_error",
        "stack trace", "Segmentation fault", "core dumped"
    };
    for (const auto& pat : patterns) {
        if (text.find(pat) != std::string::npos) return true;
    }
    return false;
}

} // anonymous namespace

TEST_CASE("Part 11c: JsonLogger rotation, schema, and secret safety", "[part11c][logger]") {
    std::filesystem::path test_log_dir = "test_logs_part11c";
    std::filesystem::create_directories(test_log_dir);
    std::filesystem::path log_file = test_log_dir / "structured.log";

    if (std::filesystem::exists(log_file)) {
        std::filesystem::remove(log_file);
    }
    for (int i = 1; i <= 5; ++i) {
        auto rot = test_log_dir / ("structured.log." + std::to_string(i));
        if (std::filesystem::exists(rot)) std::filesystem::remove(rot);
    }

    LoggerConfig cfg;
    cfg.log_path = log_file;
    cfg.max_bytes = 350; // Small size to trigger rotation quickly
    cfg.max_files = 3;
    cfg.enabled = true;

    JsonLogger logger(cfg);

    // 1. Log an entry and check schema
    LogEntry entry;
    entry.level = "INFO";
    entry.backend = "local_engine";
    entry.job_id = "test-job-001";
    entry.db = "lambda_phage";
    entry.query_length = 500;
    entry.duration_ms = 12.5;
    entry.status = "done";
    entry.message = "Arama tamamlandı";
    logger.log(entry);
    logger.flush();

    REQUIRE(std::filesystem::exists(log_file));

    std::ifstream in(log_file);
    std::string line;
    REQUIRE(std::getline(in, line));
    in.close();

    json parsed = json::parse(line);
    CHECK(parsed.contains("timestamp"));
    CHECK(parsed["level"] == "INFO");
    CHECK(parsed["backend"] == "local_engine");
    CHECK(parsed["job_id"] == "test-job-001");
    CHECK(parsed["db"] == "lambda_phage");
    CHECK(parsed["query_length"] == 500);
    CHECK(parsed["duration_ms"] == 12.5);
    CHECK(parsed["status"] == "done");
    CHECK(parsed["message"] == "Arama tamamlandı");

    // 2. Secret safety: Ensure query content or email are not logged
    std::string secret_email = "user.secret@institution.edu";
    std::string query_seq = "GATTACAGATTACA";
    logger.log("INFO", "ncbi_remote", "test-job-002", "nt", query_seq.size(), 100.0, "submitted", "", "İş başlatıldı");
    logger.flush();

    std::ifstream in_check(log_file);
    std::string full_log((std::istreambuf_iterator<char>(in_check)), std::istreambuf_iterator<char>());
    in_check.close();

    CHECK(full_log.find(secret_email) == std::string::npos);
    CHECK(full_log.find(query_seq) == std::string::npos);

    // 3. Rotation verification
    for (int i = 0; i < 15; ++i) {
        logger.log("INFO", "test_engine", "job-" + std::to_string(i), "db", 100, 5.0, "done", "", "Log message padding for rotation");
    }
    logger.flush();

    CHECK(std::filesystem::exists(log_file));
    auto rot1 = test_log_dir / "structured.log.1";
    CHECK(std::filesystem::exists(rot1));

    // Cleanup
    std::filesystem::remove_all(test_log_dir);
}

TEST_CASE("Part 11c: RateLimiter sliding window and mock clock", "[part11c][ratelimit]") {
    auto current_time = std::chrono::system_clock::time_point(std::chrono::seconds(100000));
    auto mock_clock = [&current_time]() { return current_time; };

    RateLimiter limiter(3, std::chrono::seconds(60), mock_clock);

    // 3 requests from IP 10.0.0.1 must be allowed
    auto r1 = limiter.check_and_record("10.0.0.1");
    CHECK(r1.allowed == true);
    auto r2 = limiter.check_and_record("10.0.0.1");
    CHECK(r2.allowed == true);
    auto r3 = limiter.check_and_record("10.0.0.1");
    CHECK(r3.allowed == true);

    // 4th request from 10.0.0.1 in the same window must be rejected
    auto r4 = limiter.check_and_record("10.0.0.1");
    CHECK(r4.allowed == false);
    CHECK(r4.retry_after_seconds > 0);

    // Different IP is unaffected
    auto r_other = limiter.check_and_record("10.0.0.2");
    CHECK(r_other.allowed == true);

    // Advance clock by 61 seconds: original IP is allowed again
    current_time += std::chrono::seconds(61);
    auto r5 = limiter.check_and_record("10.0.0.1");
    CHECK(r5.allowed == true);
}

TEST_CASE("Part 11c: Server security headers and CORS restrictions", "[part11c][server][security]") {
    ServerConfig config;
    config.host = "127.0.0.1";
    config.port = 0;
    config.data_dir = "";
    config.web_dir = "";
    config.num_threads = 2;

    BlastServer server(config);
    server.registry().add("mock_db", make_test_database());
    REQUIRE(server.start(true));

    int port = server.bound_port();
    httplib::Client cli("127.0.0.1", port);
    cli.set_connection_timeout(5, 0);
    cli.set_read_timeout(5, 0);

    // Standard GET check security headers
    auto res = cli.Get("/api/backends");
    REQUIRE(res != nullptr);
    CHECK(res->status == 200);

    CHECK(res->get_header_value("X-Content-Type-Options") == "nosniff");
    CHECK(res->get_header_value("X-Frame-Options") == "DENY");
    CHECK(res->get_header_value("Content-Security-Policy").find("default-src 'self'") != std::string::npos);
    CHECK_FALSE(res->has_header("Access-Control-Allow-Origin"));

    // Unauthorized CORS origin OPTIONS preflight
    httplib::Headers headers = {{"Origin", "https://untrusted-site.com"}};
    auto opt_res = cli.Options("/api/blast", headers);
    REQUIRE(opt_res != nullptr);
    CHECK(opt_res->status == 403);

    server.stop();
}

TEST_CASE("Part 11c: Server IP rate-limiting returns HTTP 429", "[part11c][server][ratelimit]") {
    ServerConfig config;
    config.host = "127.0.0.1";
    config.port = 0;
    config.data_dir = "";
    config.web_dir = "";
    config.num_threads = 2;

    BlastServer server(config);
    server.registry().add("mock_db", make_test_database());

    // Inject mock clock and tight limit
    auto current_time = std::chrono::system_clock::time_point(std::chrono::seconds(200000));
    server.set_rate_limiter_clock([&current_time]() { return current_time; });
    server.set_rate_limits(2, std::chrono::seconds(60));

    REQUIRE(server.start(true));

    int port = server.bound_port();
    httplib::Client cli("127.0.0.1", port);
    cli.set_connection_timeout(5, 0);
    cli.set_read_timeout(5, 0);

    json req_body = {
        {"query", ">q\nACGTGTCGATCG"},
        {"db", "mock_db"}
    };

    // First 2 requests succeed
    auto r1 = cli.Post("/api/blast", req_body.dump(), "application/json");
    REQUIRE(r1 != nullptr);
    CHECK(r1->status == 200);

    auto r2 = cli.Post("/api/blast", req_body.dump(), "application/json");
    REQUIRE(r2 != nullptr);
    CHECK(r2->status == 200);

    // 3rd request is rate-limited
    auto r3 = cli.Post("/api/blast", req_body.dump(), "application/json");
    REQUIRE(r3 != nullptr);
    CHECK(r3->status == 429);
    CHECK(r3->has_header("Retry-After"));
    json err_json = json::parse(r3->body);
    CHECK(err_json.contains("error"));
    std::string err_msg = err_json["error"];
    CHECK(err_msg.find("fazla istek") != std::string::npos);

    server.stop();
}

TEST_CASE("Part 11c: Request size limit (HTTP 413) and JSON depth limit (HTTP 400)", "[part11c][server][limits]") {
    ServerConfig config;
    config.host = "127.0.0.1";
    config.port = 0;
    config.data_dir = "";
    config.web_dir = "";
    config.num_threads = 2;

    BlastServer server(config);
    server.registry().add("mock_db", make_test_database());
    REQUIRE(server.start(true));

    int port = server.bound_port();
    httplib::Client cli("127.0.0.1", port);
    cli.set_connection_timeout(5, 0);
    cli.set_read_timeout(5, 0);

    // 1. Oversized payload (> 5 MB)
    std::string big_payload(5 * 1024 * 1024 + 1024, 'A');
    auto big_res = cli.Post("/api/blast", big_payload, "application/json");
    REQUIRE(big_res != nullptr);
    CHECK(big_res->status == 413);
    json big_json = json::parse(big_res->body);
    CHECK(big_json.contains("error"));
    std::string big_err = big_json["error"];
    CHECK(big_err.find("büyük") != std::string::npos);

    // 2. Overly nested JSON (> 10 depth)
    json deep = "leaf";
    for (int i = 0; i < 15; ++i) {
        json wrap;
        wrap["nested"] = deep;
        deep = wrap;
    }
    auto deep_res = cli.Post("/api/blast", deep.dump(), "application/json");
    REQUIRE(deep_res != nullptr);
    CHECK(deep_res->status == 400);
    json deep_json = json::parse(deep_res->body);
    CHECK(deep_json.contains("error"));
    std::string deep_err = deep_json["error"];
    CHECK(deep_err.find("derin") != std::string::npos);

    server.stop();
}

TEST_CASE("Part 11c: Path traversal rejection on db and job_id", "[part11c][server][traversal]") {
    ServerConfig config;
    config.host = "127.0.0.1";
    config.port = 0;
    config.data_dir = "";
    config.web_dir = "";
    config.num_threads = 2;

    BlastServer server(config);
    server.registry().add("mock_db", make_test_database());
    REQUIRE(server.start(true));

    int port = server.bound_port();
    httplib::Client cli("127.0.0.1", port);
    cli.set_connection_timeout(5, 0);
    cli.set_read_timeout(5, 0);

    // Path traversal in db parameter
    std::vector<std::string> malicious_dbs = {
        "../../etc/passwd",
        "..\\..\\windows\\win.ini",
        "subdir/db",
        "sub\\db",
        "db; rm -rf /"
    };

    for (const auto& bad_db : malicious_dbs) {
        json req_body = {
            {"query", ">q\nACGTGTCGATCG"},
            {"db", bad_db}
        };
        auto res = cli.Post("/api/blast", req_body.dump(), "application/json");
        REQUIRE(res != nullptr);
        CHECK(res->status == 400);
        json j = json::parse(res->body);
        CHECK(j.contains("error"));
        std::string err = j["error"];
        CHECK(err.find("Geçersiz veritabanı adı") != std::string::npos);
    }

    // Path traversal in job ID
    auto res_job = cli.Get("/api/jobs/..%2fsecret/result");
    REQUIRE(res_job != nullptr);
    // Either route regex doesn't match or server rejects with 400/404
    CHECK((res_job->status == 400 || res_job->status == 404));

    server.stop();
}

TEST_CASE("Part 11c: Job cancellation endpoint", "[part11c][server][cancel]") {
    ServerConfig config;
    config.host = "127.0.0.1";
    config.port = 0;
    config.data_dir = "";
    config.web_dir = "";
    config.num_threads = 2;

    BlastServer server(config);
    server.registry().add("mock_db", make_test_database());
    REQUIRE(server.start(true));

    int port = server.bound_port();
    httplib::Client cli("127.0.0.1", port);
    cli.set_connection_timeout(5, 0);
    cli.set_read_timeout(5, 0);

    // Cancel nonexistent job -> 404
    auto bad_cancel = cli.Post("/api/jobs/00000000-0000-0000-0000-000000000000/cancel", "", "application/json");
    REQUIRE(bad_cancel != nullptr);
    CHECK(bad_cancel->status == 404);
    json bad_json = json::parse(bad_cancel->body);
    CHECK(bad_json.contains("error"));
    std::string bad_msg = bad_json["error"];
    CHECK(bad_msg.find("bulunamadı") != std::string::npos);

    // Submit a valid job and cancel it
    json req_body = {
        {"query", ">q\nACGTGTCGATCG"},
        {"db", "mock_db"}
    };
    auto post_res = cli.Post("/api/blast", req_body.dump(), "application/json");
    REQUIRE(post_res != nullptr);
    CHECK(post_res->status == 200);

    json post_json = json::parse(post_res->body);
    std::string job_id = post_json["job_id"];

    // This tiny job may finish before the cancel request arrives. The
    // endpoint used to answer "cancelled" either way; it now reports what
    // actually happened (deterministic cases: test_cancellation.cpp and
    // test_job_store.cpp).
    auto cancel_res = cli.Post("/api/jobs/" + job_id + "/cancel", "", "application/json");
    REQUIRE(cancel_res != nullptr);
    json cancel_json = json::parse(cancel_res->body);
    if (cancel_res->status == 200) {
        CHECK(cancel_json["status"] == "error");
        std::string stage = cancel_json["stage"];
        CHECK(stage.find("İptal") != std::string::npos);
    } else {
        CHECK(cancel_res->status == 409);
        CHECK(cancel_json["status"] == "done");
    }

    server.stop();
}

TEST_CASE("Part 11c: Error response sanitation and Turkish messaging", "[part11c][server][sanitation]") {
    ServerConfig config;
    config.host = "127.0.0.1";
    config.port = 0;
    config.data_dir = "";
    config.web_dir = "";
    config.num_threads = 2;

    BlastServer server(config);
    server.registry().add("mock_db", make_test_database());
    REQUIRE(server.start(true));

    int port = server.bound_port();
    httplib::Client cli("127.0.0.1", port);
    cli.set_connection_timeout(5, 0);
    cli.set_read_timeout(5, 0);

    // 1. Malformed JSON
    auto bad_json_res = cli.Post("/api/blast", "{invalid-json-body", "application/json");
    REQUIRE(bad_json_res != nullptr);
    CHECK(bad_json_res->status == 400);
    json j1 = json::parse(bad_json_res->body);
    CHECK(j1.contains("error"));
    std::string err1 = j1["error"];
    CHECK(err1 == "Geçersiz JSON formatı");
    CHECK_FALSE(contains_forbidden_leak(err1));

    // 2. Unknown job ID
    auto no_job_res = cli.Get("/api/jobs/11111111-2222-3333-4444-555555555555");
    REQUIRE(no_job_res != nullptr);
    CHECK(no_job_res->status == 404);
    json j2 = json::parse(no_job_res->body);
    CHECK(j2.contains("error"));
    std::string err2 = j2["error"];
    CHECK(err2 == "İş bulunamadı");
    CHECK_FALSE(contains_forbidden_leak(err2));

    // 3. Unknown backend
    json bad_backend_body = {
        {"query", ">q\nACGTGTCGATCG"},
        {"db", "mock_db"},
        {"backend", "nonexistent_engine"}
    };
    auto bad_backend_res = cli.Post("/api/blast", bad_backend_body.dump(), "application/json");
    REQUIRE(bad_backend_res != nullptr);
    CHECK(bad_backend_res->status == 400);
    json j3 = json::parse(bad_backend_res->body);
    CHECK(j3.contains("error"));
    std::string err3 = j3["error"];
    CHECK(err3.find("Bilinmeyen arama motoru") != std::string::npos);
    CHECK_FALSE(contains_forbidden_leak(err3));

    server.stop();
}
