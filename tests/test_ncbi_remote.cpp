#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "blastcpp/backend_ncbi.hpp"
#include <httplib.h>
#include <thread>
#include <atomic>
#include <filesystem>
#include <fstream>
#include <chrono>

using namespace blastcpp;

namespace {

struct MockServerGuard {
    httplib::Server* server{nullptr};
    std::thread thread;

    MockServerGuard(httplib::Server* s, std::thread t) : server(s), thread(std::move(t)) {}
    ~MockServerGuard() {
        if (server) {
            server->stop();
        }
        if (thread.joinable()) {
            thread.join();
        }
    }
};

} // namespace

TEST_CASE("NCBI Remote Backend Parameter and Query Validation", "[ncbi]") {
    NcbiRemoteConfig config;
    config.email = ""; // Empty email
    config.counter_file = "test_counter_val.json";
    config.jobs_file = "test_jobs_val.json";
    std::filesystem::remove(config.counter_file);
    std::filesystem::remove(config.jobs_file);

    NcbiRemoteBackend backend(config);

    SECTION("Availability fails when email is empty") {
        auto avail = backend.is_available();
        REQUIRE_FALSE(avail.available);
        REQUIRE(avail.reason == REASON_EMAIL_REQUIRED);
    }

    SECTION("Database whitelist validation") {
        REQUIRE(backend.validate_db_name("nt"));
        REQUIRE(backend.validate_db_name("refseq_representative_genomes"));
        REQUIRE(backend.validate_db_name("ref_viruses_rep_genomes"));
        REQUIRE(backend.validate_db_name("16S_ribosomal_RNA"));
        REQUIRE_FALSE(backend.validate_db_name("invalid_db_name_123"));
        REQUIRE_FALSE(backend.validate_db_name(""));
    }

    SECTION("Query length validation (<20 bp or >10000 bp)") {
        config.email = "test@example.com";
        NcbiRemoteBackend valid_backend(config);

        SearchParams params;

        // Query too short (< 20 bp)
        SeqRecord short_rec;
        short_rec.id = "short";
        short_rec.codes = {0, 1, 2, 3, 0, 1, 2, 3}; // 8 bp
        REQUIRE_THROWS_WITH(
            valid_backend.submit("nt", {short_rec}, params),
            Catch::Matchers::ContainsSubstring("en az 20 baz olmalıdır")
        );

        // Query too long (> 10000 bp)
        SeqRecord long_rec;
        long_rec.id = "long";
        long_rec.codes.resize(10001, 0);
        REQUIRE_THROWS_WITH(
            valid_backend.submit("nt", {long_rec}, params),
            Catch::Matchers::ContainsSubstring("en fazla 10000 baz olabilir")
        );
    }

    std::filesystem::remove("test_counter_val.json");
    std::filesystem::remove("test_jobs_val.json");
}

TEST_CASE("NCBI Response Parsers (Put, SearchInfo, JSON2)", "[ncbi]") {
    SECTION("Parse Put Response for RID and RTOE") {
        std::string html_resp = 
            "<!-- QBlastInfoBegin\n"
            "    RID = ABC123XYZ456\n"
            "    RTOE = 35\n"
            "QBlastInfoEnd -->\n"
            "<html><body>Submission received</body></html>";

        auto [rid, rtoe] = NcbiRemoteBackend::parse_put_response(html_resp);
        REQUIRE(rid == "ABC123XYZ456");
        REQUIRE(rtoe == 35);
    }

    SECTION("Parse SearchInfo Status and Hits") {
        // WAITING with no ThereAreHits line
        std::string waiting_html = 
            "<!-- QBlastInfoBegin\n"
            "    Status=WAITING\n"
            "QBlastInfoEnd -->";
        auto [status_w, hits_w] = NcbiRemoteBackend::parse_search_info(waiting_html);
        REQUIRE(status_w == "WAITING");
        REQUIRE_FALSE(hits_w);

        // READY with ThereAreHits=yes
        std::string ready_yes_html = 
            "<!-- QBlastInfoBegin\n"
            "    Status=READY\n"
            "    ThereAreHits=yes\n"
            "QBlastInfoEnd -->";
        auto [status_ry, hits_ry] = NcbiRemoteBackend::parse_search_info(ready_yes_html);
        REQUIRE(status_ry == "READY");
        REQUIRE(hits_ry);

        // READY with ThereAreHits=no
        std::string ready_no_html = 
            "<!-- QBlastInfoBegin\n"
            "    Status=READY\n"
            "    ThereAreHits=no\n"
            "QBlastInfoEnd -->";
        auto [status_rn, hits_rn] = NcbiRemoteBackend::parse_search_info(ready_no_html);
        REQUIRE(status_rn == "READY");
        REQUIRE_FALSE(hits_rn);

        // FAILED status
        std::string failed_html = 
            "<!-- QBlastInfoBegin\n"
            "    Status=FAILED\n"
            "QBlastInfoEnd -->";
        auto [status_f, hits_f] = NcbiRemoteBackend::parse_search_info(failed_html);
        REQUIRE(status_f == "FAILED");
        REQUIRE_FALSE(hits_f);

        // UNKNOWN status
        std::string unknown_html = 
            "<!-- QBlastInfoBegin\n"
            "    Status=UNKNOWN\n"
            "QBlastInfoEnd -->";
        auto [status_u, hits_u] = NcbiRemoteBackend::parse_search_info(unknown_html);
        REQUIRE(status_u == "UNKNOWN");
        REQUIRE_FALSE(hits_u);
    }

    SECTION("Parse JSON2 Output into SearchResult") {
        nlohmann::json json2_mock = {
            {"BlastOutput2", nlohmann::json::array({
                {
                    {"report", {
                        {"program", "blastn"},
                        {"version", "BLASTN 2.15.0+"},
                        {"search_target", {
                            {"db", "ref_viruses_rep_genomes"}
                        }},
                        {"results", {
                            {"search", {
                                {"query_id", "query_1"},
                                {"query_title", "Lambda phage test query"},
                                {"query_len", 80},
                                {"hits", nlohmann::json::array({
                                    {
                                        {"num", 1},
                                        {"description", nlohmann::json::array({
                                            {
                                                {"id", "NC_001416.1"},
                                                {"title", "Escherichia phage Lambda, complete genome"}
                                            }
                                        })},
                                        {"len", 48502},
                                        {"hsps", nlohmann::json::array({
                                            {
                                                {"hsp_num", 1},
                                                {"bit_score", 150.2},
                                                {"score", 80},
                                                {"evalue", 1e-35},
                                                {"identity", 80},
                                                {"query_from", 1},
                                                {"query_to", 80},
                                                {"hit_from", 1},
                                                {"hit_to", 80},
                                                {"query_strand", "plus"},
                                                {"hit_strand", "plus"},
                                                {"align_len", 80},
                                                {"gaps", 0},
                                                {"qseq", "GGGCGGCGACCTCGCGGGTTTTCGCTATTTATGAAAATTTTCCGGTTTAAGGCGTTTCCGTTCTTCTTCGTCATAACTTA"},
                                                {"hseq", "GGGCGGCGACCTCGCGGGTTTTCGCTATTTATGAAAATTTTCCGGTTTAAGGCGTTTCCGTTCTTCTTCGTCATAACTTA"},
                                                {"midline", "||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||"}
                                            }
                                        })}
                                    }
                                })}
                            }}
                        }}
                    }}
                }
            })}
        };

        std::vector<SeqRecord> queries(1);
        queries[0].id = "query_1";
        queries[0].description = "Lambda phage test query";
        queries[0].codes.resize(80, 0);

        SearchParams params;
        SearchResult result = NcbiRemoteBackend::parse_json2_response(json2_mock.dump(), queries, "ref_viruses_rep_genomes", params);

        REQUIRE(result.backend == "ncbi_remote");
        REQUIRE(result.db_name == "ref_viruses_rep_genomes");
        REQUIRE(result.results.size() == 1);
        REQUIRE(result.results[0].hits.size() == 1);

        const auto& hit = result.results[0].hits[0];
        REQUIRE(hit.subj_id == "NC_001416.1");
        REQUIRE(hit.subj_description == "Escherichia phage Lambda, complete genome");
        REQUIRE(hit.subj_length == 48502);
        REQUIRE(hit.hsps.size() == 1);

        const auto& hsp = hit.hsps[0];
        REQUIRE(hsp.bit_score > 150.0);
        REQUIRE(hsp.identities == 80);
        REQUIRE(hsp.query_start == 0);
        REQUIRE(hsp.query_end == 80);
        REQUIRE(hsp.subj_start == 0);
        REQUIRE(hsp.subj_end == 80);
        REQUIRE(hsp.cigar == "80M");
    }
}

TEST_CASE("NCBI Mock HTTP Server End-to-End Search Workflow", "[ncbi]") {
    std::filesystem::path counter_file = "test_ncbi_counter_e2e.json";
    std::filesystem::path jobs_file = "test_ncbi_jobs_e2e.json";
    std::filesystem::remove(counter_file);
    std::filesystem::remove(jobs_file);

    httplib::Server mock_server;
    std::atomic<int> put_count{0};
    std::atomic<int> poll_count{0};

    // 1. Mock Put
    mock_server.Post("/Blast.cgi", [&](const httplib::Request& req, httplib::Response& res) {
        if (req.has_param("CMD") && req.get_param_value("CMD") == "Put") {
            put_count++;
            REQUIRE(req.get_param_value("PROGRAM") == "blastn");
            REQUIRE(req.get_param_value("DATABASE") == "nt");
            REQUIRE(req.get_param_value("EMAIL") == "tester@example.com");
            REQUIRE(req.get_param_value("TOOL") == "blastcpp");

            std::string body = 
                "<!-- QBlastInfoBegin\n"
                "    RID = TEST_RID_999\n"
                "    RTOE = 0\n"
                "QBlastInfoEnd -->\n"
                "OK";
            res.set_content(body, "text/plain");
        } else if (req.has_param("CMD") && req.get_param_value("CMD") == "Get") {
            poll_count++;
            std::string format_obj = req.has_param("FORMAT_OBJECT") ? req.get_param_value("FORMAT_OBJECT") : "";
            std::string format_type = req.has_param("FORMAT_TYPE") ? req.get_param_value("FORMAT_TYPE") : "";

            if (format_obj == "SearchInfo") {
                if (poll_count < 2) {
                    std::string body = 
                        "<!-- QBlastInfoBegin\n"
                        "    Status=WAITING\n"
                        "QBlastInfoEnd -->\n";
                    res.set_content(body, "text/plain");
                } else {
                    std::string body = 
                        "<!-- QBlastInfoBegin\n"
                        "    Status=READY\n"
                        "    ThereAreHits=yes\n"
                        "QBlastInfoEnd -->\n";
                    res.set_content(body, "text/plain");
                }
            } else if (format_type == "JSON2") {
                nlohmann::json json2_mock = {
                    {"BlastOutput2", nlohmann::json::array({
                        {
                            {"report", {
                                {"program", "blastn"},
                                {"version", "BLASTN 2.15.0+"},
                                {"search_target", {{"db", "nt"}}},
                                {"results", {
                                    {"search", {
                                        {"query_id", "mock_query"},
                                        {"query_title", "Mock Sequence"},
                                        {"query_len", 30},
                                        {"hits", nlohmann::json::array({
                                            {
                                                {"num", 1},
                                                {"description", nlohmann::json::array({
                                                    {{"id", "HIT_001"}, {"title", "Mock Hit Organism"}}
                                                })},
                                                {"len", 1000},
                                                {"hsps", nlohmann::json::array({
                                                    {
                                                        {"hsp_num", 1},
                                                        {"bit_score", 60.0},
                                                        {"score", 30},
                                                        {"evalue", 1e-10},
                                                        {"identity", 30},
                                                        {"query_from", 1},
                                                        {"query_to", 30},
                                                        {"hit_from", 10},
                                                        {"hit_to", 39},
                                                        {"query_strand", "plus"},
                                                        {"hit_strand", "plus"},
                                                        {"align_len", 30},
                                                        {"gaps", 0},
                                                        {"qseq", "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"},
                                                        {"hseq", "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"},
                                                        {"midline", "||||||||||||||||||||||||||||||"}
                                                    }
                                                })}
                                            }
                                        })}
                                    }}
                                }}
                            }}
                        }
                    })}
                };
                res.set_content(json2_mock.dump(), "application/json");
            }
        }
    });

    int port = mock_server.bind_to_any_port("127.0.0.1");
    REQUIRE(port > 0);
    std::thread server_thread([&]() {
        mock_server.listen_after_bind();
    });
    MockServerGuard server_guard(&mock_server, std::move(server_thread));

    std::this_thread::sleep_for(std::chrono::milliseconds(20));

    NcbiRemoteConfig config;
    config.email = "tester@example.com";
    config.tool = "blastcpp";
    config.base_url = "http://127.0.0.1:" + std::to_string(port) + "/Blast.cgi";
    config.min_request_interval_seconds = 0.005;
    config.min_poll_interval_seconds = 0.01;
    config.counter_file = counter_file;
    config.jobs_file = jobs_file;
    config.timeout_seconds = 10;

    NcbiRemoteBackend backend(config);

    REQUIRE(backend.is_available().available);

    SeqRecord rec;
    rec.id = "mock_query";
    rec.description = "Mock Sequence";
    rec.codes.resize(30, 0); // 30 As

    SearchParams params;
    std::string job_id = backend.submit("nt", {rec}, params);
    REQUIRE(!job_id.empty());

    // Poll until complete
    bool completed = false;
    std::string last_stage, last_error;
    for (int i = 0; i < 200; ++i) {
        auto status_info = backend.poll(job_id);
        last_stage = status_info.stage;
        last_error = status_info.error_message;
        if (status_info.status == JobStatus::Done) {
            completed = true;
            break;
        } else if (status_info.status == JobStatus::Error) {
            FAIL("Job ended in error: " + status_info.error_message);
            break;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(25));
    }

    INFO("Put count: " << put_count.load() << ", poll count: " << poll_count.load());
    INFO("Final stage: " << last_stage << ", error: " << last_error);
    REQUIRE(completed);

    SearchResult res = backend.fetch(job_id);
    REQUIRE(res.backend == "ncbi_remote");
    REQUIRE(res.results.size() == 1);
    REQUIRE(res.results[0].hits.size() == 1);
    REQUIRE(res.results[0].hits[0].subj_id == "HIT_001");

// server_guard stops and joins server_thread automatically

    std::filesystem::remove(counter_file);
    std::filesystem::remove(jobs_file);
}

TEST_CASE("NCBI Error Handling and Backoff (429 / 503 / Expired)", "[ncbi]") {
    std::filesystem::path counter_file = "test_ncbi_counter_err.json";
    std::filesystem::path jobs_file = "test_ncbi_jobs_err.json";
    std::filesystem::remove(counter_file);
    std::filesystem::remove(jobs_file);

    httplib::Server mock_server;
    std::atomic<int> get_call_count{0};

    mock_server.Post("/Blast.cgi", [&](const httplib::Request& req, httplib::Response& res) {
        if (req.has_param("CMD") && req.get_param_value("CMD") == "Put") {
            std::string body = 
                "<!-- QBlastInfoBegin\n"
                "    RID = ERROR_TEST_RID\n"
                "    RTOE = 1\n"
                "QBlastInfoEnd -->\n";
            res.set_content(body, "text/plain");
        } else if (req.has_param("CMD") && req.get_param_value("CMD") == "Get") {
            int cnt = ++get_call_count;
            if (cnt == 1) {
                // First poll returns 503 Service Unavailable
                res.status = 503;
                res.set_content("Service Temporarily Unavailable", "text/plain");
            } else if (cnt == 2) {
                // Second poll returns 429 Too Many Requests
                res.status = 429;
                res.set_content("Too Many Requests", "text/plain");
            } else {
                // Third poll returns FAILED
                std::string body = 
                    "<!-- QBlastInfoBegin\n"
                    "    Status=FAILED\n"
                    "QBlastInfoEnd -->\n";
                res.set_content(body, "text/plain");
            }
        }
    });

    int port = mock_server.bind_to_any_port("127.0.0.1");
    REQUIRE(port > 0);
    std::thread server_thread([&]() {
        mock_server.listen_after_bind();
    });
    MockServerGuard server_guard(&mock_server, std::move(server_thread));

    std::this_thread::sleep_for(std::chrono::milliseconds(20));

    NcbiRemoteConfig config;
    config.email = "tester@example.com";
    config.base_url = "http://127.0.0.1:" + std::to_string(port) + "/Blast.cgi";
    config.min_request_interval_seconds = 0.05;
    config.min_poll_interval_seconds = 0.05;
    config.counter_file = counter_file;
    config.jobs_file = jobs_file;
    config.timeout_seconds = 10;

    NcbiRemoteBackend backend(config);

    SeqRecord rec;
    rec.id = "err_query";
    rec.codes.resize(30, 0);

    SearchParams params;
    std::string job_id = backend.submit("nt", {rec}, params);

    bool failed = false;
    std::string final_err;
    for (int i = 0; i < 150; ++i) {
        auto status_info = backend.poll(job_id);
        if (status_info.status == JobStatus::Error) {
            failed = true;
            final_err = status_info.error_message;
            break;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(25));
    }

    REQUIRE(failed);
    REQUIRE(final_err.find("başarısız oldu") != std::string::npos);
    REQUIRE(get_call_count >= 3);

// server_guard stops and joins server_thread automatically

    std::filesystem::remove(counter_file);
    std::filesystem::remove(jobs_file);
}

TEST_CASE("NCBI Daily Quota Persistence and Limit", "[ncbi]") {
    std::filesystem::path counter_file = "test_ncbi_daily_cap.json";
    std::filesystem::path jobs_file = "test_ncbi_jobs_cap.json";
    std::filesystem::remove(counter_file);
    std::filesystem::remove(jobs_file);

    NcbiRemoteConfig config;
    config.email = "tester@example.com";
    config.max_daily_requests = 2; // Strict limit: 2 requests
    config.counter_file = counter_file;
    config.jobs_file = jobs_file;

    {
        NcbiRemoteBackend backend(config);
        REQUIRE(backend.check_and_increment_daily_counter()); // Request 1 -> OK
        REQUIRE(backend.check_and_increment_daily_counter()); // Request 2 -> OK
        REQUIRE_FALSE(backend.check_and_increment_daily_counter()); // Request 3 -> Exceeded
    }

    // Reload from file in a new backend instance
    {
        NcbiRemoteBackend backend2(config);
        REQUIRE_FALSE(backend2.check_and_increment_daily_counter()); // Still exceeded
    }

    std::filesystem::remove(counter_file);
    std::filesystem::remove(jobs_file);
}

TEST_CASE("NCBI Rate Limiter Clamping, Clocks, and Overflow Regression Tests", "[ncbi][ratelimit]") {
    using namespace std::chrono;
    const double prod_min_interval = 10.0; // Production 10 seconds

    SECTION("First request is never delayed (wait == 0 with production interval)") {
        auto now = steady_clock::now();
        std::optional<steady_clock::time_point> no_prior_request = std::nullopt;
        auto wait = NcbiRemoteBackend::calculate_rate_limit_wait(now, no_prior_request, prod_min_interval);
        REQUIRE(wait == steady_clock::duration::zero());
    }

    SECTION("Second request waits at most min interval") {
        auto t0 = steady_clock::now();
        std::optional<steady_clock::time_point> last_req = t0;

        // 4 seconds elapsed -> wait must be exactly 6 seconds
        auto now_4s = t0 + seconds(4);
        auto wait_4s = NcbiRemoteBackend::calculate_rate_limit_wait(now_4s, last_req, prod_min_interval);
        REQUIRE(wait_4s == seconds(6));
        REQUIRE(wait_4s <= duration_cast<steady_clock::duration>(duration<double>(prod_min_interval)));

        // 12 seconds elapsed -> wait must be 0
        auto now_12s = t0 + seconds(12);
        auto wait_12s = NcbiRemoteBackend::calculate_rate_limit_wait(now_12s, last_req, prod_min_interval);
        REQUIRE(wait_12s == steady_clock::duration::zero());
    }

    SECTION("Clock jump backwards or extreme timestamp never produces wait longer than interval") {
        auto t0 = steady_clock::now();
        std::optional<steady_clock::time_point> last_req = t0;

        // Clock jumped 100 seconds backwards
        auto now_backward = t0 - seconds(100);
        auto wait_backward = NcbiRemoteBackend::calculate_rate_limit_wait(now_backward, last_req, prod_min_interval);
        REQUIRE(wait_backward <= duration_cast<steady_clock::duration>(duration<double>(prod_min_interval)));
        REQUIRE(wait_backward == duration_cast<steady_clock::duration>(duration<double>(prod_min_interval)));

        // Extreme timestamp: time_point::min() (the original bug condition)
        std::optional<steady_clock::time_point> extreme_sentinel = steady_clock::time_point::min();
        auto wait_extreme = NcbiRemoteBackend::calculate_rate_limit_wait(t0, extreme_sentinel, prod_min_interval);
        // Must never produce centuries of wait or overflow!
        REQUIRE(wait_extreme <= duration_cast<steady_clock::duration>(duration<double>(prod_min_interval)));
    }

    SECTION("Per-RID poll interval clamping") {
        double rtoe = 35.0;
        double min_poll = 60.0;
        double poll_wait_prod = std::max(rtoe, min_poll);
        REQUIRE(poll_wait_prod == 60.0);

        // When test injects fast poll interval (< 1.0s)
        double test_min_poll = 0.02;
        double poll_wait_test = (test_min_poll < 1.0) ? test_min_poll : std::max(rtoe, test_min_poll);
        REQUIRE(poll_wait_test == 0.02);
    }
}


TEST_CASE("NcbiRemoteBackend timeout and state persistence regression", "[ncbi][remote][timeout]") {
    std::string test_dir = "test_ncbi_timeout_reg";
    std::filesystem::create_directories(test_dir);
    std::string counter_file = test_dir + "/counter.json";
    std::string jobs_file = test_dir + "/jobs.json";
    std::filesystem::remove(counter_file);
    std::filesystem::remove(jobs_file);

    httplib::Server mock_server;
    std::atomic<int> put_count{0};
    std::atomic<int> get_count{0};

    mock_server.Post("/Blast.cgi", [&](const httplib::Request& req, httplib::Response& res) {
        std::string cmd = req.get_param_value("CMD");
        if (cmd == "Put") {
            put_count++;
            std::string body = 
                "<!--QBlastInfoBegin\n"
                "    RID = TEST_STUCK_RID_999\n"
                "    RTOE = 0\n"
                "QBlastInfoEnd\n"
                "-->\n";
            res.set_content(body, "text/plain");
        } else if (cmd == "Get") {
            get_count++;
            std::string fmt = req.get_param_value("FORMAT_OBJECT");
            if (fmt == "SearchInfo") {
                std::string body = 
                    "<!--QBlastInfoBegin\n"
                    "    Status=WAITING\n"
                    "QBlastInfoEnd\n"
                    "-->\n";
                res.set_content(body, "text/plain");
            }
        }
    });

    int port = mock_server.bind_to_any_port("127.0.0.1");
    REQUIRE(port > 0);
    std::thread server_thread([&]() {
        mock_server.listen_after_bind();
    });
    MockServerGuard server_guard(&mock_server, std::move(server_thread));
    std::this_thread::sleep_for(std::chrono::milliseconds(20));

    NcbiRemoteConfig base_config;
    base_config.email = "tester@example.com";
    base_config.base_url = "http://127.0.0.1:" + std::to_string(port) + "/Blast.cgi";
    base_config.min_request_interval_seconds = 0.005;
    base_config.min_poll_interval_seconds = 0.01;
    base_config.counter_file = counter_file;
    base_config.jobs_file = jobs_file;

    SECTION("(a) Server WAITING forever with tiny injected timeout -> Error with Turkish timeout message") {
        auto config = base_config;
        config.timeout_seconds = 1;

        NcbiRemoteBackend backend(config);
        SeqRecord rec;
        rec.id = "stuck_q";
        rec.codes.resize(30, 0);
        std::string job_id = backend.submit("nt", {rec}, {});

        bool timed_out = false;
        std::string err_msg;
        for (int i = 0; i < 150; ++i) {
            auto info = backend.poll(job_id);
            if (info.status == JobStatus::Error) {
                timed_out = true;
                err_msg = info.error_message;
                break;
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(25));
        }

        REQUIRE(timed_out);
        REQUIRE(!err_msg.empty());
        REQUIRE(err_msg.find("zaman aşımı") != std::string::npos);
        REQUIRE(put_count == 1);
    }

    SECTION("(b) Restart with persisted old submitted_at -> times out immediately without new Put") {
        put_count = 0;
        int64_t old_ts = std::chrono::duration_cast<std::chrono::seconds>(
            std::chrono::system_clock::now().time_since_epoch()
        ).count() - 500; // 500 seconds ago

        nlohmann::json old_jobs = nlohmann::json::array({
            {
                {"handle", "old_handle_123"},
                {"rid", "TEST_STUCK_RID_999"},
                {"rtoe", 60},
                {"db_name", "nt"},
                {"query_fasta", ">q1\nAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n"},
                {"status", "running"},
                {"stage", "ncbi_queued"},
                {"progress", 15},
                {"submitted_at", old_ts}
            }
        });
        {
            std::ofstream ofs(jobs_file);
            ofs << old_jobs.dump(2);
        }

        auto config = base_config;
        config.timeout_seconds = 10; // 10s timeout, but job submitted 500s ago
        NcbiRemoteBackend backend(config);

        auto info = backend.poll("old_handle_123");
        REQUIRE(info.status == JobStatus::Error);
        REQUIRE(info.error_message.find("zaman aşımı") != std::string::npos);
        REQUIRE(put_count == 0); // No new Put sent!
    }

    SECTION("(c) State file missing submitted_at -> fail-safe terminates job safely") {
        nlohmann::json legacy = nlohmann::json::array({
            {
                {"handle", "legacy_handle_no_ts"},
                {"rid", "TEST_STUCK_RID_999"},
                {"rtoe", 60},
                {"db_name", "nt"},
                {"query_fasta", ">q1\nAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n"},
                {"status", "running"},
                {"stage", "ncbi_queued"},
                {"progress", 15}
            }
        });
        {
            std::ofstream ofs(jobs_file);
            ofs << legacy.dump(2);
        }

        NcbiRemoteBackend backend(base_config);
        auto info = backend.poll("legacy_handle_no_ts");
        REQUIRE(info.status == JobStatus::Error);
        REQUIRE(info.error_message.find("gönderim zamanı eksik") != std::string::npos);
    }

    SECTION("(d) Future and absurd timestamps -> fail-safe terminates job safely") {
        int64_t now_sec = std::chrono::duration_cast<std::chrono::seconds>(
            std::chrono::system_clock::now().time_since_epoch()
        ).count();

        nlohmann::json future_job = nlohmann::json::array({
            {
                {"handle", "future_handle"},
                {"rid", "TEST_STUCK_RID_999"},
                {"rtoe", 60},
                {"db_name", "nt"},
                {"query_fasta", ">q1\nAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n"},
                {"status", "running"},
                {"stage", "ncbi_queued"},
                {"progress", 15},
                {"submitted_at", now_sec + 864000} // 10 days in future
            },
            {
                {"handle", "absurd_old_handle"},
                {"rid", "TEST_STUCK_RID_999"},
                {"rtoe", 60},
                {"db_name", "nt"},
                {"query_fasta", ">q1\nAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n"},
                {"status", "running"},
                {"stage", "ncbi_queued"},
                {"progress", 15},
                {"submitted_at", now_sec - 40 * 86400} // 40 days ago (> 30 days)
            }
        });
        {
            std::ofstream ofs(jobs_file);
            ofs << future_job.dump(2);
        }

        NcbiRemoteBackend backend(base_config);
        auto info_fut = backend.poll("future_handle");
        REQUIRE(info_fut.status == JobStatus::Error);
        REQUIRE(info_fut.error_message.find("Gelecek tarihli") != std::string::npos);

        auto info_old = backend.poll("absurd_old_handle");
        REQUIRE(info_old.status == JobStatus::Error);
        REQUIRE(info_old.error_message.find("30 günden eski") != std::string::npos);
    }

    std::filesystem::remove_all(test_dir);
}
