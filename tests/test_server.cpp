#include <catch2/catch_test_macros.hpp>
#include "blastcpp/server.hpp"
#include "blastcpp/fasta.hpp"
#include "blastcpp/index.hpp"
#include <httplib.h>
#include <nlohmann/json.hpp>
#include <random>
#include <thread>
#include <chrono>
#include <future>

using namespace blastcpp;
using json = nlohmann::json;

namespace {

std::string make_test_seq(size_t len, uint32_t seed_val = 42) {
    static const char bases[] = {'A', 'C', 'G', 'T'};
    std::mt19937 rng(seed_val);
    std::uniform_int_distribution<size_t> dist(0, 3);
    std::string s;
    s.reserve(len);
    for (size_t i = 0; i < len; ++i) {
        s.push_back(bases[dist(rng)]);
    }
    return s;
}

std::shared_ptr<DatabaseIndex> create_mock_database(uint32_t k = 11) {
    std::vector<SeqRecord> records;
    records.push_back(SeqRecord{
        .id = "test_chrom1",
        .description = "Test chromosome 1",
        .codes = encode("ACGTGTCGATCGATCGATCGATCGATCGATCGAATCGATCGATCGTAGCTAGCTAGCATCGATCGATCGA")
    });
    // Add a longer background
    std::string long_seq = make_test_seq(10000, 12345);
    // Plant a specific target in long_seq
    std::string planted = "GATTACAGATTACAGATTACAGATTACAGATTACA";
    long_seq.replace(500, planted.size(), planted);

    records.push_back(SeqRecord{
        .id = "test_chrom2",
        .description = "Test chromosome 2 with planted target",
        .codes = encode(long_seq)
    });

    Database db(records);
    WordIndex index(k, 0);
    index.build(db);
    return std::make_shared<DatabaseIndex>(std::move(db), std::move(index));
}

} // anonymous namespace


TEST_CASE("Server: Lifecycle and database listing", "[server]") {
    ServerConfig config;
    config.host = "127.0.0.1";
    config.port = 0; // random port
    config.data_dir = ""; // no disk load for unit test
    config.web_dir = "";
    config.num_threads = 2;

    BlastServer server(config);
    auto mock_db = create_mock_database(11);
    server.registry().add("mock_db", mock_db);

    REQUIRE(server.start(true));
    int port = server.bound_port();
    REQUIRE(port > 0);

    httplib::Client cli("127.0.0.1", port);
    cli.set_connection_timeout(5, 0);
    cli.set_read_timeout(5, 0);

    auto res = cli.Get("/api/databases");
    REQUIRE(res != nullptr);
    CHECK(res->status == 200);

    auto j = json::parse(res->body);
    REQUIRE(j.is_array());
    REQUIRE(j.size() == 1);
    CHECK(j[0]["name"] == "mock_db");
    CHECK(j[0]["sequences"] == 2);
    CHECK(j[0]["word_size"] == 11);

    server.stop();
}

TEST_CASE("Server: Full BLAST job submission, polling, and result formatting", "[server]") {
    ServerConfig config;
    config.host = "127.0.0.1";
    config.port = 0;
    config.data_dir = "";
    config.web_dir = "";
    config.num_threads = 2;

    BlastServer server(config);
    auto mock_db = create_mock_database(11);
    server.registry().add("test_db", mock_db);

    REQUIRE(server.start(true));
    int port = server.bound_port();
    httplib::Client cli("127.0.0.1", port);
    cli.set_connection_timeout(5, 0);
    cli.set_read_timeout(5, 0);

    // 1. Submit query containing the planted target
    json req_body = {
        {"query", ">query1\nGATTACAGATTACAGATTACAGATTACAGATTACA"},
        {"db", "test_db"},
        {"evalue", 10.0},
        {"strand", "both"}
    };

    auto post_res = cli.Post("/api/blast", req_body.dump(), "application/json");
    REQUIRE(post_res != nullptr);
    CHECK(post_res->status == 200);

    auto post_json = json::parse(post_res->body);
    REQUIRE(post_json.contains("job_id"));
    std::string job_id = post_json["job_id"];
    REQUIRE(!job_id.empty());

    // 2. Poll until job completes
    bool done = false;
    bool any_invalid_status = false;
    bool any_invalid_progress = false;
    int final_progress = -1;
    for (int retry = 0; retry < 50; ++retry) {
        auto job_res = cli.Get("/api/jobs/" + job_id);
        if (!job_res || job_res->status != 200) {
            any_invalid_status = true;
            break;
        }

        auto job_json = json::parse(job_res->body);
        std::string status = job_json["status"];
        int progress = job_json["progress"];
        if (progress < 0 || progress > 100) {
            any_invalid_progress = true;
        }

        if (status == "done") {
            done = true;
            final_progress = progress;
            break;
        } else if (status == "error") {
            FAIL("Job failed with error: " + job_json.value("error", "unknown"));
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(20));
    }
    CHECK(!any_invalid_status);
    CHECK(!any_invalid_progress);
    CHECK(final_progress == 100);
    REQUIRE(done);

    // 3. Fetch JSON results
    auto res_json_resp = cli.Get("/api/jobs/" + job_id + "/result?format=json");
    REQUIRE(res_json_resp != nullptr);
    CHECK(res_json_resp->status == 200);
    auto res_json = json::parse(res_json_resp->body);
    REQUIRE(res_json.contains("queries"));
    REQUIRE(res_json["queries"].size() == 1);
    CHECK(res_json["queries"][0]["hits"].size() >= 1);
    CHECK(res_json["queries"][0]["hits"][0]["subject_id"] == "test_chrom2");

    // 4. Fetch TSV (outfmt 6) results
    auto res_tsv_resp = cli.Get("/api/jobs/" + job_id + "/result?format=tsv");
    REQUIRE(res_tsv_resp != nullptr);
    CHECK(res_tsv_resp->status == 200);
    CHECK(res_tsv_resp->body.find("query1\ttest_chrom2\t100.00") != std::string::npos);

    // 5. Fetch TXT (outfmt 0) results
    auto res_txt_resp = cli.Get("/api/jobs/" + job_id + "/result?format=txt");
    REQUIRE(res_txt_resp != nullptr);
    CHECK(res_txt_resp->status == 200);
    CHECK(res_txt_resp->body.find("Query= query1") != std::string::npos);
    CHECK(res_txt_resp->body.find("> test_chrom2") != std::string::npos);


    server.stop();
}

TEST_CASE("Server: Input validation returns HTTP 400 with Turkish messages", "[server]") {
    ServerConfig config;
    config.host = "127.0.0.1";
    config.port = 0;
    config.data_dir = "";
    config.web_dir = "";
    config.num_threads = 2;
    config.max_query_length = 500; // small limit for testing

    BlastServer server(config);
    auto mock_db = create_mock_database(11);
    server.registry().add("valid_db", mock_db);

    REQUIRE(server.start(true));
    int port = server.bound_port();
    httplib::Client cli("127.0.0.1", port);
    cli.set_connection_timeout(5, 0);
    cli.set_read_timeout(5, 0);

    // Case 1: Malformed JSON
    {
        auto res = cli.Post("/api/blast", "{bad json", "application/json");
        REQUIRE(res != nullptr);
        CHECK(res->status == 400);
        auto j = json::parse(res->body);
        CHECK(j["error"] == "Geçersiz JSON formatı");
    }

    // Case 2: Missing required fields
    {
        json body = {{"query", "ACGT"}}; // missing db
        auto res = cli.Post("/api/blast", body.dump(), "application/json");
        REQUIRE(res != nullptr);
        CHECK(res->status == 400);
        auto j = json::parse(res->body);
        CHECK(j["error"] == "Zorunlu alanlar eksik (query, db)");
    }

    // Case 3: Empty query
    {
        json body = {{"query", "   \n\t  "}, {"db", "valid_db"}};
        auto res = cli.Post("/api/blast", body.dump(), "application/json");
        REQUIRE(res != nullptr);
        CHECK(res->status == 400);
        auto j = json::parse(res->body);
        CHECK(j["error"] == "Sorgu dizisi boş olamaz");
    }

    // Case 4: Non-existent database
    {
        json body = {{"query", "ACGTACGTACGT"}, {"db", "nonexistent_db"}};
        auto res = cli.Post("/api/blast", body.dump(), "application/json");
        REQUIRE(res != nullptr);
        CHECK(res->status == 400);
        auto j = json::parse(res->body);
        std::string err = j["error"];
        CHECK(err.find("Belirtilen veritabanı bulunamadı") != std::string::npos);
    }

    // Case 5: Invalid character in sequence
    {
        json body = {{"query", "ACGT123ACGT"}, {"db", "valid_db"}};
        auto res = cli.Post("/api/blast", body.dump(), "application/json");
        REQUIRE(res != nullptr);
        CHECK(res->status == 400);
        auto j = json::parse(res->body);
        CHECK(j["error"] == "Geçersiz karakter bulundu");
    }

    // Case 6: Query exceeding max length
    {
        std::string long_query = make_test_seq(600, 999);
        json body = {{"query", long_query}, {"db", "valid_db"}};
        auto res = cli.Post("/api/blast", body.dump(), "application/json");
        REQUIRE(res != nullptr);
        CHECK(res->status == 400);
        auto j = json::parse(res->body);
        std::string err = j["error"];
        CHECK(err.find("Sorgu dizisi çok uzun") != std::string::npos);
    }

    // Case 7a: Invalid word size - rejected first value above upper bound (k=14)
    {
        json body = {{"query", "ACGTACGTACGT"}, {"db", "valid_db"}, {"word_size", 14}};
        auto res = cli.Post("/api/blast", body.dump(), "application/json");
        REQUIRE(res != nullptr);
        CHECK(res->status == 400);
        auto j = json::parse(res->body);
        std::string err = j["error"];
        CHECK(err.find("Geçersiz kelime boyutu") != std::string::npos);
    }

    // Case 7b: Valid word size - highest accepted value (k=13)
    {
        json body = {{"query", "ACGTACGTACGT"}, {"db", "valid_db"}, {"word_size", 13}};
        auto res = cli.Post("/api/blast", body.dump(), "application/json");
        REQUIRE(res != nullptr);
        CHECK(res->status == 200);
        auto j = json::parse(res->body);
        CHECK(j.contains("job_id"));
    }

    // Case 7c: Invalid word size - rejected value below lower bound (k=6)
    {
        json body = {{"query", "ACGTACGTACGT"}, {"db", "valid_db"}, {"word_size", 6}};
        auto res = cli.Post("/api/blast", body.dump(), "application/json");
        REQUIRE(res != nullptr);
        CHECK(res->status == 400);
        auto j = json::parse(res->body);
        std::string err = j["error"];
        CHECK(err.find("Geçersiz kelime boyutu") != std::string::npos);
    }

    // Case 8: Invalid E-value (<= 0)
    {
        json body = {{"query", "ACGTACGTACGT"}, {"db", "valid_db"}, {"evalue", -1.0}};
        auto res = cli.Post("/api/blast", body.dump(), "application/json");
        REQUIRE(res != nullptr);
        CHECK(res->status == 400);
        auto j = json::parse(res->body);
        std::string err = j["error"];
        CHECK(err.find("Geçersiz E-değeri") != std::string::npos);
    }

    // Case 9: Invalid strand option
    {
        json body = {{"query", "ACGTACGTACGT"}, {"db", "valid_db"}, {"strand", "diagonal"}};
        auto res = cli.Post("/api/blast", body.dump(), "application/json");
        REQUIRE(res != nullptr);
        CHECK(res->status == 400);
        auto j = json::parse(res->body);
        std::string err = j["error"];
        CHECK(err.find("Geçersiz iplikçik seçeneği") != std::string::npos);
    }

    // Case 10: Unsupported scoring scheme returns 400 with list of supported schemes
    {
        json body = {
            {"query", "ACGTACGTACGT"},
            {"db", "valid_db"},
            {"scoring", {{"match", 5}, {"mismatch", -4}, {"gap_open", 10}, {"gap_extend", 3}}}
        };
        auto res = cli.Post("/api/blast", body.dump(), "application/json");
        REQUIRE(res != nullptr);
        CHECK(res->status == 400);
        auto j = json::parse(res->body);
        std::string err = j["error"];
        CHECK(err.find("Unsupported scoring scheme") != std::string::npos);
        CHECK(err.find("Supported schemes are:") != std::string::npos);
        CHECK(err.find("Gapped: match=+2, mismatch=-3") != std::string::npos);
    }

    // Case 11: Top-level unsupported scoring parameters return 400 with list of supported schemes
    {
        json body = {
            {"query", "ACGTACGTACGT"},
            {"db", "valid_db"},
            {"match", 1},
            {"mismatch", -2}
        };
        auto res = cli.Post("/api/blast", body.dump(), "application/json");
        REQUIRE(res != nullptr);
        CHECK(res->status == 400);
        auto j = json::parse(res->body);
        std::string err = j["error"];
        CHECK(err.find("Unsupported scoring scheme") != std::string::npos);
        CHECK(err.find("Supported schemes are:") != std::string::npos);
    }

    // Case 12: Non-existent job query returns 404
    {
        auto res = cli.Get("/api/jobs/nonexistent-uuid-12345");
        REQUIRE(res != nullptr);
        CHECK(res->status == 404);
        auto j = json::parse(res->body);
        CHECK(j["error"] == "İş bulunamadı");
    }

    server.stop();
}

TEST_CASE("Server: Concurrent submission of 8 jobs all succeed", "[server]") {
    ServerConfig config;
    config.host = "127.0.0.1";
    config.port = 0;
    config.data_dir = "";
    config.web_dir = "";
    config.num_threads = 4; // 4 worker threads

    BlastServer server(config);
    auto mock_db = create_mock_database(11);
    server.registry().add("concurrent_db", mock_db);

    REQUIRE(server.start(true));
    int port = server.bound_port();

    constexpr int NUM_JOBS = 8;
    std::vector<std::string> queries = {
        "GATTACAGATTACAGATTACAGATTACAGATTACA",
        "ACGTGTCGATCGATCGATCGATCGATCGATCGAATCGATCGATCGTAGCTA",
        "GATTACAGATTACAGATTACA",
        "CGATCGATCGATCGATCGATCGATCGAATCGATCGATCGTAGCTAGCTAGC",
        "GATTACAGATTACAGATTACAGATTACAGATTACA",
        "ATCGATCGATCGAATCGATCGATCGTAGCTAGCTAGCATCGATCGATCGA",
        "GATTACAGATTACAGATTACAGATTACA",
        "GATTACAGATTACAGATTACAGATTACAGATTACA"
    };

    std::vector<std::future<bool>> futures;
    for (int i = 0; i < NUM_JOBS; ++i) {
        futures.push_back(std::async(std::launch::async, [port, query = queries[i]]() {
            httplib::Client client("127.0.0.1", port);
            client.set_connection_timeout(5, 0);
            client.set_read_timeout(5, 0);

            json body = {
                {"query", query},
                {"db", "concurrent_db"},
                {"evalue", 10.0}
            };

            auto post_res = client.Post("/api/blast", body.dump(), "application/json");
            if (!post_res || post_res->status != 200) {
                return false;
            }

            auto post_json = json::parse(post_res->body);
            std::string job_id = post_json["job_id"];

            // Poll until complete
            for (int retry = 0; retry < 100; ++retry) {
                auto poll_res = client.Get("/api/jobs/" + job_id);
                if (!poll_res || poll_res->status != 200) {
                    return false;
                }
                auto poll_json = json::parse(poll_res->body);
                std::string status = poll_json["status"];
                if (status == "done") {
                    auto result_res = client.Get("/api/jobs/" + job_id + "/result?format=json");
                    return result_res && result_res->status == 200;
                } else if (status == "error") {
                    return false;
                }
                std::this_thread::sleep_for(std::chrono::milliseconds(20));
            }
            return false;
        }));
    }

    for (auto& f : futures) {
        REQUIRE(f.get() == true);
    }

    server.stop();
}

TEST_CASE("Server: Custom word_size dynamic indexing and search", "[server]") {
    ServerConfig config;
    config.host = "127.0.0.1";
    config.port = 0;
    config.data_dir = "";
    config.web_dir = "";
    config.num_threads = 2;

    BlastServer server(config);
    auto mock_db = create_mock_database(11);
    server.registry().add("test_db_k11", mock_db);

    REQUIRE(server.start(true));
    int port = server.bound_port();
    httplib::Client cli("127.0.0.1", port);
    cli.set_connection_timeout(5, 0);
    cli.set_read_timeout(5, 0);

    // Query with short seed (k=7) that requires dynamic index
    json req_body = {
        {"query", ">query_short\nGATTACA"},
        {"db", "test_db_k11"},
        {"word_size", 7},
        {"evalue", 100.0}
    };

    auto post_res = cli.Post("/api/blast", req_body.dump(), "application/json");
    REQUIRE(post_res != nullptr);
    CHECK(post_res->status == 200);

    auto post_json = json::parse(post_res->body);
    REQUIRE(post_json.contains("job_id"));
    std::string job_id = post_json["job_id"];

    bool done = false;
    bool req_ok = true;
    for (int retry = 0; retry < 50; ++retry) {
        auto job_res = cli.Get("/api/jobs/" + job_id);
        if (!job_res) {
            req_ok = false;
            break;
        }
        auto job_json = json::parse(job_res->body);
        if (job_json["status"] == "done") {
            done = true;
            break;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(20));
    }
    CHECK(req_ok);
    REQUIRE(done);

    auto res_res = cli.Get("/api/jobs/" + job_id + "/result?format=json");
    REQUIRE(res_res != nullptr);
    CHECK(res_res->status == 200);

    auto res_json = json::parse(res_res->body);
    CHECK(res_json.contains("queries"));

    server.stop();
}
