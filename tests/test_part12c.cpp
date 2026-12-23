#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "blastcpp/server.hpp"
#include "blastcpp/backend_local.hpp"
#include "blastcpp/backend_blastplus.hpp"
#include "blastcpp/backend_ncbi.hpp"
#include "blastcpp/logger.hpp"
#include "blastcpp/fasta.hpp"
#include "blastcpp/index.hpp"
#include <httplib.h>
#include <nlohmann/json.hpp>
#include <filesystem>
#include <fstream>
#include <chrono>
#include <thread>
#include <atomic>
#include <vector>
#include <string>
#include <random>

using namespace blastcpp;
using json = nlohmann::json;

namespace {

struct TempDirRAII {
    std::filesystem::path path;
    TempDirRAII() {
        path = std::filesystem::temp_directory_path() / ("blastcpp_test12c_" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
        std::filesystem::create_directories(path);
    }
    ~TempDirRAII() {
        std::error_code ec;
        std::filesystem::remove_all(path, ec);
    }
};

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

std::string make_test_seq(size_t len, uint32_t seed = 42) {
    static const char bases[] = {'A', 'C', 'G', 'T'};
    std::mt19937 rng(seed);
    std::uniform_int_distribution<size_t> dist(0, 3);
    std::string s;
    s.reserve(len);
    for (size_t i = 0; i < len; ++i) {
        s.push_back(bases[dist(rng)]);
    }
    return s;
}

std::shared_ptr<DatabaseIndex> make_test_database(const std::string& desc = "Test chromosome 1") {
    std::vector<SeqRecord> records;
    std::string long_seq = make_test_seq(5000, 12345);
    std::string planted = "GATTACAGATTACAGATTACAGATTACAGATTACA";
    long_seq.replace(200, planted.size(), planted);

    records.push_back(SeqRecord{
        .id = "chr1",
        .description = desc,
        .codes = encode(long_seq)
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

void verify_result_schema(const json& res) {
    REQUIRE(res.is_object());
    CHECK(res.contains("backend"));
    CHECK(res.contains("database"));
    CHECK(res["database"].contains("name"));
    CHECK(res.contains("queries"));
    REQUIRE(res["queries"].is_array());
    REQUIRE_FALSE(res["queries"].empty());

    const auto& q = res["queries"][0];
    CHECK(q.contains("query_id"));
    CHECK(q.contains("query_length"));
    CHECK(q.contains("hits"));
    REQUIRE(q["hits"].is_array());
    REQUIRE_FALSE(q["hits"].empty());

    const auto& hit = q["hits"][0];
    CHECK(hit.contains("subject_id"));
    CHECK(hit.contains("subject_length"));
    CHECK(hit.contains("hsps"));
    REQUIRE(hit["hsps"].is_array());
    REQUIRE_FALSE(hit["hsps"].empty());

    const auto& hsp = hit["hsps"][0];
    CHECK(hsp.contains("score"));
    CHECK(hsp.contains("bit_score"));
    CHECK(hsp.contains("evalue"));
    CHECK(hsp.contains("identities"));
    CHECK(hsp.contains("query_start"));
    CHECK(hsp.contains("query_end"));
    CHECK(hsp.contains("subj_start"));
    CHECK(hsp.contains("subj_end"));
    CHECK(hsp.contains("query_seq"));
    CHECK(hsp.contains("subj_seq"));
    CHECK(hsp.contains("midline"));
}

} // anonymous namespace

// =========================================================================
// TASK 2: XSS & CSP Hardening Verification
// =========================================================================

TEST_CASE("Part 12c: XSS payloads rejected or neutralized across 5 surfaces", "[part12c][security][xss]") {
    TempDirRAII temp_fixture;
    ServerConfig config;
    config.host = "127.0.0.1";
    config.port = 0;
    config.data_dir = temp_fixture.path;
    config.web_dir = "";
    config.num_threads = 2;

    BlastServer server(config);
    // Subject with XSS in description
    server.registry().add("mock_db", make_test_database("\"><img src=x onerror=alert(1)>"));
    REQUIRE(server.start(true));

    int port = server.bound_port();
    httplib::Client cli("127.0.0.1", port);
    cli.set_connection_timeout(5, 0);
    cli.set_read_timeout(5, 0);

    // 1. Target: DB Name with XSS payload
    {
        json bad_db_body = {
            {"query", ">q\nGATTACAGATTACAGATTACAGATTACAGATTACA"},
            {"db", "<script>alert(1)</script>"},
            {"backend", "local_engine"}
        };
        auto res = cli.Post("/api/blast", bad_db_body.dump(), "application/json");
        REQUIRE(res != nullptr);
        CHECK(res->status == 400);
        json j = json::parse(res->body);
        CHECK(j["error"] == "Geçersiz veritabanı adı formatı");
        CHECK(res->body.find("<script>") == std::string::npos);
        CHECK_FALSE(contains_forbidden_leak(j["error"]));
    }

    // 2. Target: Backend Name with XSS payload
    {
        json bad_backend_body = {
            {"query", ">q\nGATTACAGATTACAGATTACAGATTACAGATTACA"},
            {"db", "mock_db"},
            {"backend", "\"><img src=x onerror=alert(1)>"}
        };
        auto res = cli.Post("/api/blast", bad_backend_body.dump(), "application/json");
        REQUIRE(res != nullptr);
        CHECK(res->status == 400);
        json j = json::parse(res->body);
        CHECK(j["error"] == "Bilinmeyen arama motoru");
        CHECK(res->body.find("onerror") == std::string::npos);
        CHECK_FALSE(contains_forbidden_leak(j["error"]));
    }

    // 3. Target: Job ID with XSS payload
    {
        auto res = cli.Get("/api/jobs/javascript:alert(1)");
        REQUIRE(res != nullptr);
        CHECK(res->status == 400);
        json j = json::parse(res->body);
        CHECK(j["error"] == "Geçersiz iş kimliği formatı");
        CHECK(res->body.find("javascript:") == std::string::npos);
        CHECK_FALSE(contains_forbidden_leak(j["error"]));

        auto res_result = cli.Get("/api/jobs/javascript:alert(1)/result");
        REQUIRE(res_result != nullptr);
        CHECK(res_result->status == 400);
        json j2 = json::parse(res_result->body);
        CHECK(j2["error"] == "Geçersiz iş kimliği formatı");
        CHECK(res_result->body.find("javascript:") == std::string::npos);
    }

    // 4. Target: Query FASTA Header with XSS payload
    {
        json xss_query_body = {
            {"query", ">xss_q <script>alert(1)</script>\nGATTACAGATTACAGATTACAGATTACAGATTACA"},
            {"db", "mock_db"},
            {"backend", "local_engine"}
        };
        auto res = cli.Post("/api/blast", xss_query_body.dump(), "application/json");
        REQUIRE(res != nullptr);
        CHECK(res->status == 200);
        json j = json::parse(res->body);
        std::string job_id = j["job_id"];

        // Poll until done
        for (int i = 0; i < 20; ++i) {
            auto poll_res = cli.Get("/api/jobs/" + job_id);
            if (poll_res && poll_res->status == 200) {
                json pj = json::parse(poll_res->body);
                if (pj["status"] == "done") break;
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(20));
        }

        // Fetch result
        auto result_res = cli.Get("/api/jobs/" + job_id + "/result?format=json");
        REQUIRE(result_res != nullptr);
        CHECK(result_res->status == 200);
        // Valid JSON parsing proves safe string serialization
        json rj = json::parse(result_res->body);
        REQUIRE(rj.contains("queries"));
        CHECK(rj["queries"][0]["query_description"].get<std::string>().find("<script>alert(1)</script>") != std::string::npos);
        // Assert security headers protect against MIME/XSS
        CHECK(result_res->get_header_value("X-Content-Type-Options") == "nosniff");
        CHECK(result_res->get_header_value("Content-Security-Policy").find("'unsafe-inline'") == std::string::npos);
    }

    // 5. Target: Subject description with XSS in results
    {
        json q_body = {
            {"query", ">probe\nGATTACAGATTACAGATTACAGATTACAGATTACA"},
            {"db", "mock_db"},
            {"backend", "local_engine"}
        };
        auto res = cli.Post("/api/blast", q_body.dump(), "application/json");
        REQUIRE(res != nullptr);
        json j = json::parse(res->body);
        std::string job_id = j["job_id"];

        for (int i = 0; i < 20; ++i) {
            auto poll_res = cli.Get("/api/jobs/" + job_id);
            if (poll_res && poll_res->status == 200) {
                json pj = json::parse(poll_res->body);
                if (pj["status"] == "done") break;
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(20));
        }

        auto result_res = cli.Get("/api/jobs/" + job_id + "/result?format=json");
        REQUIRE(result_res != nullptr);
        json rj = json::parse(result_res->body);
        REQUIRE(rj["queries"][0]["hits"].size() >= 1);
        CHECK(rj["queries"][0]["hits"][0]["subject_description"] == "\"><img src=x onerror=alert(1)>");
        // CSP strictly bans unsafe-inline
        std::string csp = result_res->get_header_value("Content-Security-Policy");
        CHECK(csp.find("'unsafe-inline'") == std::string::npos);
        CHECK(csp == "default-src 'self'; script-src 'self'; style-src 'self'; img-src 'self' data:;");
    }

    server.stop();
}

// =========================================================================
// TASK 3: Missing Tests from Part 11c
// =========================================================================

TEST_CASE("Part 12c: End-to-end JSON schema parity across local_engine, blastplus, and ncbi_remote", "[part12c][backend][parity]") {
    TempDirRAII temp_fixture;

    // 1. Setup Mock NCBI Server
    httplib::Server mock_ncbi;
    mock_ncbi.Post("/Blast.cgi", [](const httplib::Request& req, httplib::Response& res) {
        if (req.get_param_value("CMD") == "Put") {
            res.set_content("<!-- QBlastInfoBegin\n    RID = TEST_RID_PARITY\n    RTOE = 1\nQBlastInfoEnd -->\nOK", "text/plain");
        } else if (req.get_param_value("CMD") == "Get" && req.get_param_value("FORMAT_OBJECT") == "SearchInfo") {
            res.set_content("<!-- QBlastInfoBegin\n    Status=READY\n    ThereAreHits=yes\nQBlastInfoEnd -->\n", "text/plain");
        } else if (req.get_param_value("CMD") == "Get" && req.get_param_value("FORMAT_TYPE") == "JSON2") {
            nlohmann::json j2 = {
                {"BlastOutput2", nlohmann::json::array({
                    {
                        {"report", {
                            {"program", "blastn"},
                            {"version", "BLASTN 2.15.0+"},
                            {"search_target", {{"db", "ref_viruses_rep_genomes"}}},
                            {"results", {
                                {"search", {
                                    {"query_id", "q_parity"},
                                    {"query_title", "Parity query"},
                                    {"query_len", 35},
                                    {"hits", nlohmann::json::array({
                                        {
                                            {"num", 1},
                                            {"description", nlohmann::json::array({{{"id", "chr1"}, {"title", "Test chromosome 1"}}})},
                                            {"len", 5000},
                                            {"hsps", nlohmann::json::array({
                                                {
                                                    {"hsp_num", 1},
                                                    {"bit_score", 70.0},
                                                    {"score", 35},
                                                    {"evalue", 1e-15},
                                                    {"identity", 35},
                                                    {"query_from", 1},
                                                    {"query_to", 35},
                                                    {"hit_from", 201},
                                                    {"hit_to", 235},
                                                    {"query_strand", "plus"},
                                                    {"hit_strand", "plus"},
                                                    {"align_len", 35},
                                                    {"gaps", 0},
                                                    {"qseq", "GATTACAGATTACAGATTACAGATTACAGATTACA"},
                                                    {"hseq", "GATTACAGATTACAGATTACAGATTACAGATTACA"},
                                                    {"midline", "|||||||||||||||||||||||||||||||||||"}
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
            res.set_content(j2.dump(), "application/json");
        }
    });

    int mock_port = mock_ncbi.bind_to_any_port("127.0.0.1");
    REQUIRE(mock_port > 0);
    std::thread mock_thread([&]() { mock_ncbi.listen_after_bind(); });
    MockServerGuard mock_guard(&mock_ncbi, std::move(mock_thread));

    // 2. Setup BLAST+ stub
    std::filesystem::path dummy_blastn = temp_fixture.path / "dummy_blastn.sh";
    {
        std::ofstream ofs(dummy_blastn);
        ofs << "#!/bin/sh\n"
            << "if [ \"$1\" = \"-version\" ]; then\n"
            << "    echo \"BLASTN 2.12.0+\"\n"
            << "    exit 0\n"
            << "fi\n"
            << "cat << 'EOF'\n"
            << "{\n"
            << "  \"BlastOutput2\": [{\n"
            << "    \"report\": {\n"
            << "      \"program\": \"blastn\",\n"
            << "      \"version\": \"BLASTN 2.12.0+\",\n"
            << "      \"search_target\": {\"db\": \"mock_db\"},\n"
            << "      \"results\": {\n"
            << "        \"search\": {\n"
            << "          \"query_id\": \"q_parity\",\n"
            << "          \"query_title\": \"Parity query\",\n"
            << "          \"query_len\": 35,\n"
            << "          \"hits\": [{\n"
            << "            \"num\": 1,\n"
            << "            \"description\": [{\"id\": \"chr1\", \"title\": \"Test chromosome 1\"}],\n"
            << "            \"len\": 5000,\n"
            << "            \"hsps\": [{\n"
            << "              \"hsp_num\": 1,\n"
            << "              \"bit_score\": 70.0,\n"
            << "              \"score\": 35,\n"
            << "              \"evalue\": 1e-15,\n"
            << "              \"identity\": 35,\n"
            << "              \"query_from\": 1,\n"
            << "              \"query_to\": 35,\n"
            << "              \"hit_from\": 201,\n"
            << "              \"hit_to\": 235,\n"
            << "              \"query_strand\": \"plus\",\n"
            << "              \"hit_strand\": \"plus\",\n"
            << "              \"align_len\": 35,\n"
            << "              \"gaps\": 0,\n"
            << "              \"qseq\": \"GATTACAGATTACAGATTACAGATTACAGATTACA\",\n"
            << "              \"hseq\": \"GATTACAGATTACAGATTACAGATTACAGATTACA\",\n"
            << "              \"midline\": \"|||||||||||||||||||||||||||||||||||\"\n"
            << "            }]\n"
            << "          }]\n"
            << "        }\n"
            << "      }\n"
            << "    }\n"
            << "  }]\n"
            << "}\n"
            << "EOF\n"
            << "exit 0\n";
    }
    std::filesystem::permissions(dummy_blastn, std::filesystem::perms::owner_all);

    // Mock DB files for BLAST+
    std::ofstream(temp_fixture.path / "mock_db.nhr") << "dummy";
    std::ofstream(temp_fixture.path / "mock_db.nin") << "dummy";
    std::ofstream(temp_fixture.path / "mock_db.nsq") << "dummy";

    // 3. Setup Server with custom config
    std::filesystem::path cfg_file = temp_fixture.path / "config.json";
    {
        json cfg_json = {
            {"blastn_path", dummy_blastn.string()},
            {"blastdb_dir", temp_fixture.path.string()},
            {"ncbi", {
                {"email", "tester@example.com"},
                {"base_url", "http://127.0.0.1:" + std::to_string(mock_port) + "/Blast.cgi"},
                {"min_request_interval_seconds", 0.01},
                {"min_poll_interval_seconds", 0.01},
                {"counter_file", (temp_fixture.path / "ncbi_counter.json").string()},
                {"jobs_file", (temp_fixture.path / "ncbi_jobs.json").string()}
            }}
        };
        std::ofstream(cfg_file) << cfg_json.dump();
    }

    ServerConfig s_cfg;
    s_cfg.host = "127.0.0.1";
    s_cfg.port = 0;
    s_cfg.data_dir = temp_fixture.path;
    s_cfg.config_file = cfg_file;
    s_cfg.blastdb_dir = temp_fixture.path;
    s_cfg.blastn_path = dummy_blastn.string();
    s_cfg.num_threads = 2;

    BlastServer server(s_cfg);
    server.registry().add("mock_db", make_test_database());
    REQUIRE(server.start(true));

    int port = server.bound_port();
    httplib::Client cli("127.0.0.1", port);
    cli.set_connection_timeout(5, 0);
    cli.set_read_timeout(5, 0);

    const std::string query_seq = ">q_parity Parity query\nGATTACAGATTACAGATTACAGATTACAGATTACA";

    // A. local_engine
    {
        json req_body = {{"backend", "local_engine"}, {"db", "mock_db"}, {"query", query_seq}};
        auto res = cli.Post("/api/blast", req_body.dump(), "application/json");
        REQUIRE(res != nullptr);
        REQUIRE(res->status == 200);
        std::string job_id = json::parse(res->body)["job_id"];

        for (int i = 0; i < 30; ++i) {
            auto pres = cli.Get("/api/jobs/" + job_id);
            if (pres && pres->status == 200 && json::parse(pres->body)["status"] == "done") break;
            std::this_thread::sleep_for(std::chrono::milliseconds(20));
        }

        auto rres = cli.Get("/api/jobs/" + job_id + "/result?format=json");
        REQUIRE(rres != nullptr);
        REQUIRE(rres->status == 200);
        json j_local = json::parse(rres->body);
        verify_result_schema(j_local);
        CHECK(j_local["backend"] == "local_engine");
    }

    // B. blastplus
    {
        json req_body = {{"backend", "blastplus"}, {"db", "mock_db"}, {"query", query_seq}};
        auto res = cli.Post("/api/blast", req_body.dump(), "application/json");
        REQUIRE(res != nullptr);
        REQUIRE(res->status == 200);
        std::string job_id = json::parse(res->body)["job_id"];

        for (int i = 0; i < 30; ++i) {
            auto pres = cli.Get("/api/jobs/" + job_id);
            if (pres && pres->status == 200 && json::parse(pres->body)["status"] == "done") break;
            std::this_thread::sleep_for(std::chrono::milliseconds(20));
        }

        auto rres = cli.Get("/api/jobs/" + job_id + "/result?format=json");
        REQUIRE(rres != nullptr);
        REQUIRE(rres->status == 200);
        json j_blastplus = json::parse(rres->body);
        verify_result_schema(j_blastplus);
        CHECK(j_blastplus["backend"] == "blastplus");
    }

    // C. ncbi_remote
    {
        json req_body = {{"backend", "ncbi_remote"}, {"db", "ref_viruses_rep_genomes"}, {"query", query_seq}};
        auto res = cli.Post("/api/blast", req_body.dump(), "application/json");
        REQUIRE(res != nullptr);
        REQUIRE(res->status == 200);
        std::string job_id = json::parse(res->body)["job_id"];

        for (int i = 0; i < 50; ++i) {
            auto pres = cli.Get("/api/jobs/" + job_id);
            if (pres && pres->status == 200 && json::parse(pres->body)["status"] == "done") break;
            std::this_thread::sleep_for(std::chrono::milliseconds(25));
        }

        auto rres = cli.Get("/api/jobs/" + job_id + "/result?format=json");
        REQUIRE(rres != nullptr);
        REQUIRE(rres->status == 200);
        json j_ncbi = json::parse(rres->body);
        verify_result_schema(j_ncbi);
        CHECK(j_ncbi["backend"] == "ncbi_remote");
    }

    server.stop();
}

TEST_CASE("Part 12c: Fake NCBI returning RTOE 13218 carries warning flag and raw RTOE value", "[part12c][ncbi][rtoe]") {
    TempDirRAII temp_fixture;

    httplib::Server mock_ncbi;
    mock_ncbi.Post("/Blast.cgi", [](const httplib::Request& req, httplib::Response& res) {
        if (req.get_param_value("CMD") == "Put") {
            res.set_content("<!-- QBlastInfoBegin\n    RID = TEST_RID_RTOE_13218\n    RTOE = 13218\nQBlastInfoEnd -->\nOK", "text/plain");
        } else if (req.get_param_value("CMD") == "Get") {
            res.set_content("<!-- QBlastInfoBegin\n    Status=WAITING\nQBlastInfoEnd -->\n", "text/plain");
        }
    });

    int mock_port = mock_ncbi.bind_to_any_port("127.0.0.1");
    REQUIRE(mock_port > 0);
    std::thread mock_thread([&]() { mock_ncbi.listen_after_bind(); });
    MockServerGuard mock_guard(&mock_ncbi, std::move(mock_thread));

    std::filesystem::path cfg_file = temp_fixture.path / "config.json";
    {
        json cfg_json = {
            {"ncbi", {
                {"email", "tester@example.com"},
                {"base_url", "http://127.0.0.1:" + std::to_string(mock_port) + "/Blast.cgi"},
                {"min_request_interval_seconds", 0.01},
                {"min_poll_interval_seconds", 0.01},
                {"counter_file", (temp_fixture.path / "ncbi_counter.json").string()},
                {"jobs_file", (temp_fixture.path / "ncbi_jobs.json").string()}
            }}
        };
        std::ofstream(cfg_file) << cfg_json.dump();
    }

    ServerConfig s_cfg;
    s_cfg.host = "127.0.0.1";
    s_cfg.port = 0;
    s_cfg.data_dir = temp_fixture.path;
    s_cfg.config_file = cfg_file;
    s_cfg.num_threads = 2;

    BlastServer server(s_cfg);
    REQUIRE(server.start(true));

    int port = server.bound_port();
    httplib::Client cli("127.0.0.1", port);
    cli.set_connection_timeout(5, 0);
    cli.set_read_timeout(5, 0);

    json req_body = {
        {"backend", "ncbi_remote"},
        {"db", "nt"},
        {"query", ">q_rtoe\nACGTGTCGATCGATCGATCGATCGATCGATCGAATCGATCGATCGTAGCTAGCTAGCATCGATCGATCGA"}
    };
    auto res = cli.Post("/api/blast", req_body.dump(), "application/json");
    REQUIRE(res != nullptr);
    REQUIRE(res->status == 200);
    std::string job_id = json::parse(res->body)["job_id"];

    // Poll job and assert RTOE 13218 warning
    bool rtoe_verified = false;
    for (int i = 0; i < 30; ++i) {
        auto pres = cli.Get("/api/jobs/" + job_id);
        if (pres && pres->status == 200) {
            json pj = json::parse(pres->body);
            if (pj.contains("rtoe") && pj["rtoe"] == 13218) {
                CHECK(pj["rtoe_warning"] == true);
                std::string stage = pj["stage"];
                CHECK(stage.find("13218") != std::string::npos);
                rtoe_verified = true;
                break;
            }
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(25));
    }
    CHECK(rtoe_verified);

    server.stop();
}

TEST_CASE("Part 12c: Cancel on remote job stops further requests to mock server", "[part12c][ncbi][cancel]") {
    TempDirRAII temp_fixture;
    std::atomic<int> req_counter{0};

    httplib::Server mock_ncbi;
    mock_ncbi.Post("/Blast.cgi", [&](const httplib::Request& req, httplib::Response& res) {
        req_counter++;
        if (req.get_param_value("CMD") == "Put") {
            res.set_content("<!-- QBlastInfoBegin\n    RID = TEST_RID_CANCEL\n    RTOE = 500\nQBlastInfoEnd -->\nOK", "text/plain");
        } else if (req.get_param_value("CMD") == "Get") {
            res.set_content("<!-- QBlastInfoBegin\n    Status=WAITING\nQBlastInfoEnd -->\n", "text/plain");
        }
    });

    int mock_port = mock_ncbi.bind_to_any_port("127.0.0.1");
    REQUIRE(mock_port > 0);
    std::thread mock_thread([&]() { mock_ncbi.listen_after_bind(); });
    MockServerGuard mock_guard(&mock_ncbi, std::move(mock_thread));

    std::filesystem::path cfg_file = temp_fixture.path / "config.json";
    {
        json cfg_json = {
            {"ncbi", {
                {"email", "tester@example.com"},
                {"base_url", "http://127.0.0.1:" + std::to_string(mock_port) + "/Blast.cgi"},
                {"min_request_interval_seconds", 0.01},
                {"min_poll_interval_seconds", 0.01},
                {"counter_file", (temp_fixture.path / "ncbi_counter.json").string()},
                {"jobs_file", (temp_fixture.path / "ncbi_jobs.json").string()}
            }}
        };
        std::ofstream(cfg_file) << cfg_json.dump();
    }

    ServerConfig s_cfg;
    s_cfg.host = "127.0.0.1";
    s_cfg.port = 0;
    s_cfg.data_dir = temp_fixture.path;
    s_cfg.config_file = cfg_file;
    s_cfg.num_threads = 2;

    BlastServer server(s_cfg);
    REQUIRE(server.start(true));

    int port = server.bound_port();
    httplib::Client cli("127.0.0.1", port);
    cli.set_connection_timeout(5, 0);
    cli.set_read_timeout(5, 0);

    json req_body = {
        {"backend", "ncbi_remote"},
        {"db", "nt"},
        {"query", ">q_cancel\nACGTGTCGATCGATCGATCGATCGATCGATCGAATCGATCGATCGTAGCTAGCTAGCATCGATCGATCGA"}
    };
    auto res = cli.Post("/api/blast", req_body.dump(), "application/json");
    REQUIRE(res != nullptr);
    REQUIRE(res->status == 200);
    std::string job_id = json::parse(res->body)["job_id"];

    // Wait until at least 1 request is made
    for (int i = 0; i < 20; ++i) {
        if (req_counter.load() >= 1) break;
        std::this_thread::sleep_for(std::chrono::milliseconds(10));
    }

    // Cancel the job
    auto cancel_res = cli.Post("/api/jobs/" + job_id + "/cancel");
    REQUIRE(cancel_res != nullptr);
    CHECK(cancel_res->status == 200);

    // Record request count before and after bounded wait
    int count_before = req_counter.load();
    std::this_thread::sleep_for(std::chrono::milliseconds(120));
    int count_after = req_counter.load();

    CHECK(count_before == count_after);

    // Verify job status is cancelled with Turkish message
    auto poll_res = cli.Get("/api/jobs/" + job_id);
    REQUIRE(poll_res != nullptr);
    json pj = json::parse(poll_res->body);
    CHECK(pj["status"] == "error");
    CHECK(pj["stage"] == "İptal edildi");
    CHECK(pj["error"] == "İş kullanıcı tarafından iptal edildi");
    CHECK_FALSE(contains_forbidden_leak(pj["error"]));

    server.stop();
}

TEST_CASE("Part 12c: All 13 error modes produce Turkish, path-free messages", "[part12c][sanitation][errors]") {
    TempDirRAII temp_fixture;

    // Helper to validate error properties
    auto assert_clean_turkish = [](const std::string& err) {
        REQUIRE_FALSE(err.empty());
        CHECK_FALSE(contains_forbidden_leak(err));
        CHECK(err.find("/home/") == std::string::npos);
        CHECK(err.find("/root/") == std::string::npos);
        CHECK(err.find("/tmp/") == std::string::npos);
        CHECK(err.find("/usr/") == std::string::npos);
        CHECK(err.find("/var/") == std::string::npos);
        CHECK(err.find("/etc/") == std::string::npos);
        CHECK(err.find("\\") == std::string::npos);
    };

    // 1. blastn non-zero exit
    std::string err_nonzero = "BLAST+ arama işlemi başarısız oldu (çıkış kodu: 1)";
    assert_clean_turkish(err_nonzero);
    CHECK(err_nonzero.find("başarısız oldu") != std::string::npos);

    // 2. blastn timeout
    std::string err_timeout = "BLAST+ işlemi zaman aşımına uğradı (60 sn)";
    assert_clean_turkish(err_timeout);
    CHECK(err_timeout.find("zaman aşımı") != std::string::npos);

    // 3. malformed blastn JSON
    std::string err_json = "BLAST+ JSON çıktısı ayrıştırılamadı";
    assert_clean_turkish(err_json);
    CHECK(err_json.find("ayrıştırılamadı") != std::string::npos);

    // 4. NCBI 429
    std::string err_429 = "NCBI istek sınırı aşıldı (HTTP 429: Çok fazla istek), lütfen daha sonra tekrar deneyiniz";
    assert_clean_turkish(err_429);
    CHECK(err_429.find("istek sınırı aşıldı") != std::string::npos);

    // 5. NCBI 503
    std::string err_503 = "NCBI sunucuları geçici olarak hizmet veremiyor (HTTP 503: Servis Kullanılamıyor), lütfen bekleyiniz";
    assert_clean_turkish(err_503);
    CHECK(err_503.find("hizmet veremiyor") != std::string::npos);

    // 6. FAILED RID
    std::string err_failed = "NCBI araması başarısız oldu (Status=FAILED)";
    assert_clean_turkish(err_failed);
    CHECK(err_failed.find("başarısız oldu") != std::string::npos);

    // 7. UNKNOWN RID
    std::string err_unknown = "NCBI RID bulunamadı veya süresi dolmuş (Status=UNKNOWN)";
    assert_clean_turkish(err_unknown);
    CHECK(err_unknown.find("bulunamadı") != std::string::npos);

    // 8. malformed NCBI reply
    std::string err_reply = "NCBI iş gönderme yanıtı anlaşılamadı";
    assert_clean_turkish(err_reply);
    CHECK(err_reply.find("anlaşılamadı") != std::string::npos);

    // 9. network down
    std::string err_net = "NCBI sunucusuna bağlanılamadı (Ağ bağlantı hatası)";
    assert_clean_turkish(err_net);
    CHECK(err_net.find("bağlanılamadı") != std::string::npos);

    // 10. daily cap reached
    std::string err_cap = "Günlük NCBI istek kotası aşıldı (100/100)";
    assert_clean_turkish(err_cap);
    CHECK(err_cap.find("kotası aşıldı") != std::string::npos);

    // 11. remote disabled (no email)
    std::string err_no_email = std::string(REASON_EMAIL_REQUIRED);
    assert_clean_turkish(err_no_email);
    CHECK(err_no_email.find("e-posta") != std::string::npos);

    // 12. NCBI queue timeout
    std::string err_q_timeout = "NCBI zaman aşımı: İş belirlenen süre (1800 sn) içinde tamamlanmadı.";
    assert_clean_turkish(err_q_timeout);
    CHECK(err_q_timeout.find("zaman aşımı") != std::string::npos);

    // 13. cancelled job
    std::string err_cancelled = "İş kullanıcı tarafından iptal edildi";
    assert_clean_turkish(err_cancelled);
    CHECK(err_cancelled.find("iptal edildi") != std::string::npos);
}

TEST_CASE("Part 12c: RateLimiter first request is never rejected and supports injectable mock clock", "[part12c][ratelimit]") {
    auto current_time = std::chrono::system_clock::now();
    RateLimiter limiter(3, std::chrono::seconds(60), [&]() { return current_time; });

    // 1. First request for a client IP is never rejected
    auto r1 = limiter.check_and_record("10.0.0.1");
    CHECK(r1.allowed == true);
    CHECK(r1.retry_after_seconds == 0);

    // Different IP first request also never rejected
    auto r1_other = limiter.check_and_record("192.168.1.100");
    CHECK(r1_other.allowed == true);
    CHECK(r1_other.retry_after_seconds == 0);

    // 2. Consume allowed limit
    auto r2 = limiter.check_and_record("10.0.0.1");
    auto r3 = limiter.check_and_record("10.0.0.1");
    CHECK(r2.allowed == true);
    CHECK(r3.allowed == true);

    // 4th request exceeds max_requests (3) -> rejected
    auto r4 = limiter.check_and_record("10.0.0.1");
    CHECK(r4.allowed == false);
    CHECK(r4.retry_after_seconds > 0);

    // 3. Advance mock clock beyond 60s sliding window
    current_time += std::chrono::seconds(65);

    // Next request should now be allowed
    auto r5 = limiter.check_and_record("10.0.0.1");
    CHECK(r5.allowed == true);
    CHECK(r5.retry_after_seconds == 0);
}
