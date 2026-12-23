#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "blastcpp/backend.hpp"
#include "blastcpp/backend_local.hpp"
#include "blastcpp/backend_blastplus.hpp"
#include "blastcpp/server.hpp"
#include "blastcpp/fasta.hpp"
#include "blastcpp/output.hpp"
#include <fstream>
#include <filesystem>

#ifndef _WIN32
#include <unistd.h>
#include <sys/stat.h>
#endif

using namespace blastcpp;

TEST_CASE("AppConfig: load and validation", "[backend][config]") {
    SECTION("Default values are valid") {
        AppConfig cfg;
        CHECK(cfg.blastn_path == "blastn");
        CHECK(cfg.blastdb_dir == "data");
        CHECK(cfg.enabled_backends.size() == 3);
        CHECK(cfg.enabled_backends[0] == "local_engine");
        CHECK(cfg.enabled_backends[1] == "blastplus");
        CHECK(cfg.enabled_backends[2] == "ncbi_remote");
        CHECK(cfg.limits.max_query_length == 100'000);
        CHECK(cfg.limits.timeout_seconds == 600);
        CHECK(cfg.limits.max_blastn_processes == 2);
    }

    SECTION("Parses valid JSON") {
        nlohmann::json j = {
            {"blastn_path", "/usr/bin/blastn"},
            {"blastdb_dir", "/var/blast/db"},
            {"enabled_backends", {"local_engine"}},
            {"limits", {
                {"max_query_length", 50000},
                {"max_concurrent_jobs", 8},
                {"timeout_seconds", 300},
                {"max_blastn_processes", 4}
            }}
        };
        auto cfg = AppConfig::from_json(j);
        CHECK(cfg.blastn_path == "/usr/bin/blastn");
        CHECK(cfg.blastdb_dir == "/var/blast/db");
        CHECK(cfg.enabled_backends.size() == 1);
        CHECK(cfg.limits.max_query_length == 50000);
        CHECK(cfg.limits.max_concurrent_jobs == 8);
        CHECK(cfg.limits.timeout_seconds == 300);
        CHECK(cfg.limits.max_blastn_processes == 4);
    }

    SECTION("Rejects unknown top-level key") {
        nlohmann::json j = {
            {"invalid_key", "foo"}
        };
        CHECK_THROWS_WITH(AppConfig::from_json(j), Catch::Matchers::ContainsSubstring("Bilinmeyen yapılandırma anahtarı"));
    }

    SECTION("Rejects unknown limits key") {
        nlohmann::json j = {
            {"limits", {
                {"unknown_limit", 123}
            }}
        };
        CHECK_THROWS_WITH(AppConfig::from_json(j), Catch::Matchers::ContainsSubstring("Bilinmeyen yapılandırma anahtarı (limits)"));
    }

    SECTION("Rejects invalid bounds") {
        nlohmann::json j = {
            {"limits", {
                {"timeout_seconds", 0}
            }}
        };
        CHECK_THROWS_WITH(AppConfig::from_json(j), Catch::Matchers::ContainsSubstring("timeout_seconds"));
    }
}

TEST_CASE("BackendRegistry: registration and lookup", "[backend][registry]") {
    BackendRegistry registry;
    auto db_reg = std::make_shared<DatabaseRegistry>();
    auto local_backend = std::make_shared<LocalEngineBackend>(db_reg, 2);

    registry.register_backend(local_backend);

    CHECK(registry.contains("local_engine"));
    CHECK(!registry.contains("non_existent"));
    CHECK(registry.get("local_engine") == local_backend);
    CHECK(registry.get("non_existent") == nullptr);

    auto all = registry.list_all();
    REQUIRE(all.size() == 1);
    CHECK(all[0]->name() == "local_engine");

    auto avail = registry.list_available();
    REQUIRE(avail.size() == 1);
    CHECK(avail[0]->name() == "local_engine");
}

namespace {

struct TempDirRAII {
    std::filesystem::path path;
    TempDirRAII() {
        path = std::filesystem::temp_directory_path() / ("blastcpp_test_" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
        std::filesystem::create_directories(path);
    }
    ~TempDirRAII() {
        std::error_code ec;
        std::filesystem::remove_all(path, ec);
    }
};

} // anonymous namespace

TEST_CASE("BlastPlusBackend: Parameter injection rejection", "[backend][blastplus][security]") {
    TempDirRAII temp_fixture;
    std::filesystem::path dummy_blastn = temp_fixture.path / "dummy_blastn.sh";
    {
        std::ofstream ofs(dummy_blastn);
        ofs << "#!/bin/sh\n"
            << "if [ \"$1\" = \"-version\" ]; then\n"
            << "    echo \"BLASTN 2.12.0+\"\n"
            << "    exit 0\n"
            << "fi\n"
            << "exit 0\n";
    }
#ifndef _WIN32
    chmod(dummy_blastn.c_str(), 0755);
#endif
    {
        std::ofstream(temp_fixture.path / "mock_db.nin");
        std::ofstream(temp_fixture.path / "mock_db.nhr");
        std::ofstream(temp_fixture.path / "mock_db.nsq");
    }

    BlastPlusConfig cfg;
    cfg.blastn_path = dummy_blastn.string();
    cfg.blastdb_dir = temp_fixture.path.string();
    BlastPlusBackend backend(cfg);

    // Shell injection payloads
    CHECK(!backend.validate_db_name("db; rm -rf /"));
    CHECK(!backend.validate_db_name("db && cat /etc/passwd"));
    CHECK(!backend.validate_db_name("$(id)"));
    CHECK(!backend.validate_db_name("`whoami`"));
    CHECK(!backend.validate_db_name("db|echo foo"));
    CHECK(!backend.validate_db_name("db\nnewline"));
    CHECK(!backend.validate_db_name("db\rreturn"));
    CHECK(!backend.validate_db_name("../../etc/shadow"));
    CHECK(!backend.validate_db_name("../data/ecoli"));
    CHECK(!backend.validate_db_name(""));
    CHECK(!backend.validate_db_name(" "));
    CHECK(!backend.validate_db_name("db name with spaces"));

    // Submitting with malicious db name throws invalid_argument
    std::vector<SeqRecord> queries = read_fasta(">q\nACGTACGTACGT");
    SearchParams params;
    CHECK_THROWS_AS(backend.submit("x; rm -rf /", queries, params), std::invalid_argument);
    CHECK_THROWS_AS(backend.submit("../../etc/passwd", queries, params), std::invalid_argument);
}

TEST_CASE("BlastPlusBackend: Parameter validation constraints", "[backend][blastplus]") {
    SearchParams params;

    SECTION("Valid parameters pass") {
        CHECK_NOTHROW(BlastPlusBackend::validate_parameters(params, "blastn"));
        CHECK_NOTHROW(BlastPlusBackend::validate_parameters(params, "megablast"));
        CHECK_NOTHROW(BlastPlusBackend::validate_parameters(params, "dc-megablast"));
    }

    SECTION("Invalid task throws") {
        CHECK_THROWS_AS(BlastPlusBackend::validate_parameters(params, "invalid_task"), std::invalid_argument);
    }

    SECTION("Invalid word_size throws") {
        params.word_size = 2;
        CHECK_THROWS_AS(BlastPlusBackend::validate_parameters(params, "blastn"), std::invalid_argument);
        params.word_size = 100;
        CHECK_THROWS_AS(BlastPlusBackend::validate_parameters(params, "blastn"), std::invalid_argument);
    }

    SECTION("Invalid evalue throws") {
        params.evalue_threshold = -1.0;
        CHECK_THROWS_AS(BlastPlusBackend::validate_parameters(params, "blastn"), std::invalid_argument);
        params.evalue_threshold = 0.0;
        CHECK_THROWS_AS(BlastPlusBackend::validate_parameters(params, "blastn"), std::invalid_argument);
    }

    SECTION("Invalid scoring throws") {
        params.scoring.match = -1;
        CHECK_THROWS_AS(BlastPlusBackend::validate_parameters(params, "blastn"), std::invalid_argument);
        params.scoring.match = 2;
        params.scoring.mismatch = 1;
        CHECK_THROWS_AS(BlastPlusBackend::validate_parameters(params, "blastn"), std::invalid_argument);
    }

    SECTION("SearchParams::validate rejects unsupported Karlin scoring scheme") {
        SearchParams p;
        p.scoring = ScoringScheme(5, -4, 10, 3);
        CHECK_THROWS_AS(p.validate(), std::invalid_argument);
    }
}

namespace {

std::filesystem::path get_test_data_dir() {
    if (std::filesystem::exists("data")) return "data";
    if (std::filesystem::exists("../data")) return "../data";
    if (std::filesystem::exists("../../data")) return "../../data";
    return "data";
}

} // anonymous namespace

TEST_CASE("BlastPlusBackend: outfmt 15 JSON parser", "[backend][blastplus][parser]") {
    const std::string canned_json = R"({
      "BlastOutput2": [
        {
          "report": {
            "program": "blastn",
            "version": "BLASTN 2.12.0+",
            "search_target": {
              "db": "data/lambda_phage"
            },
            "results": {
              "search": {
                "query_id": "Query_1",
                "query_title": "test_query Sample synthetic sequence",
                "query_len": 120,
                "hits": [
                  {
                    "num": 1,
                    "description": [
                      {
                        "id": "NC_001416.1",
                        "title": "NC_001416.1 Enterobacteria phage lambda complete"
                      }
                    ],
                    "len": 48502,
                    "hsps": [
                      {
                        "num": 1,
                        "bit_score": 182.5,
                        "score": 100,
                        "evalue": 1.5e-42,
                        "identity": 115,
                        "query_from": 1,
                        "query_to": 120,
                        "query_strand": "Plus",
                        "hit_from": 501,
                        "hit_to": 620,
                        "hit_strand": "Plus",
                        "align_len": 120,
                        "gaps": 2,
                        "qseq": "ACGTACGTACGT--ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT",
                        "hseq": "ACGTACGTACGTAAACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT",
                        "midline": "||||||||||||  ||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||"
                      }
                    ]
                  }
                ],
                "stat": {
                  "db_num": 1,
                  "db_len": 48502
                }
              }
            }
          }
        }
      ]
    })";

    SearchParams params;
    auto sr = BlastPlusBackend::parse_outfmt15_json(canned_json, "lambda_phage", params);

    CHECK(sr.backend == "blastplus");
    CHECK(sr.db_name == "lambda_phage");
    CHECK(sr.db_num_sequences == 1);
    CHECK(sr.db_total_length == 48502);

    REQUIRE(sr.results.size() == 1);
    const auto& qr = sr.results[0];
    CHECK(qr.query_id == "test_query");
    CHECK(qr.query_description == "Sample synthetic sequence");
    CHECK(qr.query_length == 120);

    REQUIRE(qr.hits.size() == 1);
    const auto& hit = qr.hits[0];
    CHECK(hit.subj_id == "NC_001416.1");
    CHECK(hit.subj_length == 48502);
    CHECK(hit.max_score == 100);
    CHECK(hit.best_bit_score == 182.5);
    CHECK(hit.lowest_evalue == 1.5e-42);
    REQUIRE(hit.hsps.size() == 1);

    const auto& hsp = hit.hsps[0];
    CHECK(hsp.score == 100);
    CHECK(hsp.bit_score == 182.5);
    CHECK(hsp.evalue == 1.5e-42);
    CHECK(hsp.identities == 115);
    CHECK(hsp.gaps == 2);
    CHECK(hsp.query_start == 0);
    CHECK(hsp.query_end == 120);
    CHECK(hsp.subj_start == 500);
    CHECK(hsp.subj_end == 620);
    CHECK(hsp.strand == Strand::Plus);
    CHECK(hsp.query_align.has_value());
    CHECK(hsp.subj_align.has_value());
    CHECK(hsp.midline.has_value());
    CHECK(hsp.cigar.has_value());
    CHECK(*hsp.cigar == "12M2D120M");

    // Test output formatting overloads
    std::string tsv = format_outfmt6(sr.results);
    CHECK(tsv.find("test_query\tNC_001416.1") != std::string::npos);

    std::string txt = format_outfmt0(sr);
    CHECK(txt.find("Query= test_query Sample synthetic sequence") != std::string::npos);
    CHECK(txt.find("Score = 182.5 bits") != std::string::npos);

    std::string json_str = format_json(sr);
    CHECK(json_str.find("\"backend\": \"blastplus\"") != std::string::npos);
}

TEST_CASE("BlastPlusBackend: Stub failure modes", "[backend][blastplus][stub]") {
#ifndef _WIN32
    TempDirRAII temp_fixture;
    const std::filesystem::path stub_path = temp_fixture.path / "blastn_stub.sh";
    {
        std::ofstream(temp_fixture.path / "mock_db.nin");
        std::ofstream(temp_fixture.path / "mock_db.nhr");
        std::ofstream(temp_fixture.path / "mock_db.nsq");
    }
    
    SECTION("Stub non-zero exit sets error message") {
        {
            std::ofstream ofs(stub_path);
            ofs << "#!/bin/sh\n"
                << "if [ \"$1\" = \"-version\" ]; then\n"
                << "    echo \"BLASTN 2.12.0+\"\n"
                << "    exit 0\n"
                << "fi\n"
                << "echo 'BLAST Database error: could not read DB' >&2\n"
                << "exit 2\n";
        }
        chmod(stub_path.c_str(), 0755);

        BlastPlusConfig cfg;
        cfg.blastn_path = stub_path.string();
        cfg.blastdb_dir = temp_fixture.path.string();
        BlastPlusBackend backend(cfg);

        // Submit query to mock_db
        auto queries = read_fasta(">q\nACGTACGTACGT");
        std::string job_id = backend.submit("mock_db", queries, SearchParams{});

        // Wait for background execution
        for (int i = 0; i < 50; ++i) {
            auto st = backend.poll(job_id);
            if (st.status == JobStatus::Error || st.status == JobStatus::Done) break;
            std::this_thread::sleep_for(std::chrono::milliseconds(20));
        }

        auto st = backend.poll(job_id);
        CHECK(st.status == JobStatus::Error);
        CHECK(st.error_message.find("BLAST+") != std::string::npos);
        CHECK_THROWS_AS(backend.fetch(job_id), std::runtime_error);
    }

    SECTION("Stub timeout is terminated and reported") {
        {
            std::ofstream ofs(stub_path);
            ofs << "#!/bin/sh\n"
                << "if [ \"$1\" = \"-version\" ]; then\n"
                << "    echo \"BLASTN 2.12.0+\"\n"
                << "    exit 0\n"
                << "fi\n"
                << "if [ -x /usr/bin/sleep ]; then\n"
                << "    /usr/bin/sleep 10\n"
                << "elif [ -x /bin/sleep ]; then\n"
                << "    /bin/sleep 10\n"
                << "else\n"
                << "    while :; do :; done\n"
                << "fi\n"
                << "exit 0\n";
        }
        chmod(stub_path.c_str(), 0755);

        BlastPlusConfig cfg;
        cfg.blastn_path = stub_path.string();
        cfg.blastdb_dir = temp_fixture.path.string();
        cfg.timeout_seconds = 1; // 1 second timeout
        BlastPlusBackend backend(cfg);

        auto queries = read_fasta(">q\nACGTACGTACGT");
        std::string job_id = backend.submit("mock_db", queries, SearchParams{});

        for (int i = 0; i < 100; ++i) {
            auto st = backend.poll(job_id);
            if (st.status == JobStatus::Error || st.status == JobStatus::Done) break;
            std::this_thread::sleep_for(std::chrono::milliseconds(50));
        }

        auto st = backend.poll(job_id);
        CHECK(st.status == JobStatus::Error);
        CHECK(st.error_message.find("zaman aşımı") != std::string::npos);
    }
#endif
}

TEST_CASE("BlastPlusBackend & LocalEngineBackend: Real alignment schema parity", "[backend][integration]") {
    const std::filesystem::path data_dir = get_test_data_dir();
    BlastPlusConfig bp_cfg;
    bp_cfg.blastn_path = "blastn";
    bp_cfg.blastdb_dir = data_dir;
    BlastPlusBackend bp_backend(bp_cfg);

    if (!bp_backend.is_available().available) {
        SKIP("blastn is not installed or available, skipping real execution test.");
    }

    if (!bp_backend.validate_db_name("lambda_phage")) {
        SKIP("lambda_phage blastdb is not built, skipping real execution test.");
    }

    // Local engine backend setup
    auto db_reg = std::make_shared<DatabaseRegistry>();
    db_reg->load_directory(data_dir);
    if (!db_reg->get("lambda_phage")) {
        SKIP("lambda_phage local database is not built, skipping real execution test.");
    }
    LocalEngineBackend local_backend(db_reg, 2);

    // A 250 bp fragment of the lambda_phage test database itself (positions
    // 20001-20250 of NC_001416.1). The database is a synthetic sequence, so a
    // fragment of the real lambda genome only produced chance hits here.
    const std::string query_fasta = ">test_q lambda_phage 20001-20250\nTCCCCAGATGAAACTCAAATAATTTGCGTAATATCCTCGAAACGATAAACTGGATCGCTAGTCTTTTATCTTGTCAATATCAATACCTTAAGGTCATGGTCGAGAGTCGATACCATGCACCCCATGCTGCGGAGGGCAGTTTAAAGATTGATTTTTAACGAATCAAAACATTTCTATACCGTACGGGGAATAATCACAGCGGGATTTATATTCTGGTAACACCCATCGTGGTCTAACAACACTTCCGGTC";
    auto queries = read_fasta(query_fasta);

    SearchParams params;
    params.word_size = 11;
    params.evalue_threshold = 10.0;

    // Run LocalEngineBackend
    std::string local_job = local_backend.submit("lambda_phage", queries, params);
    for (int i = 0; i < 100; ++i) {
        auto st = local_backend.poll(local_job);
        if (st.status == JobStatus::Done || st.status == JobStatus::Error) break;
        std::this_thread::sleep_for(std::chrono::milliseconds(20));
    }
    auto local_st = local_backend.poll(local_job);
    REQUIRE(local_st.status == JobStatus::Done);
    SearchResult local_res = local_backend.fetch(local_job);

    // Run BlastPlusBackend
    std::string bp_job = bp_backend.submit("lambda_phage", queries, params);
    for (int i = 0; i < 100; ++i) {
        auto st = bp_backend.poll(bp_job);
        if (st.status == JobStatus::Done || st.status == JobStatus::Error) break;
        std::this_thread::sleep_for(std::chrono::milliseconds(20));
    }
    auto bp_st = bp_backend.poll(bp_job);
    REQUIRE(bp_st.status == JobStatus::Done);
    SearchResult bp_res = bp_backend.fetch(bp_job);

    // Verify both produced valid results with identical schema
    CHECK(local_res.results.size() == 1);
    CHECK(bp_res.results.size() == 1);

    REQUIRE(!local_res.results[0].hits.empty());
    REQUIRE(!bp_res.results[0].hits.empty());

    const auto& local_top = local_res.results[0].hits[0];
    const auto& bp_top = bp_res.results[0].hits[0];

    CHECK(local_top.subj_id.find("NC_001416.1") != std::string::npos);
    CHECK(bp_top.subj_id.find("NC_001416.1") != std::string::npos);

    REQUIRE(!local_top.hsps.empty());
    REQUIRE(!bp_top.hsps.empty());

    CHECK(local_top.hsps[0].identities == bp_top.hsps[0].identities);
    CHECK(local_top.hsps[0].identities == 250);
    CHECK(local_top.hsps[0].query_start == bp_top.hsps[0].query_start);
    CHECK(local_top.hsps[0].query_end == bp_top.hsps[0].query_end);
    CHECK(local_top.hsps[0].subj_start == bp_top.hsps[0].subj_start);

    // Formatted JSON and TSV schemas
    std::string local_json = format_json(local_res);
    std::string bp_json = format_json(bp_res);
    CHECK(local_json.find("\"backend\": \"local_engine\"") != std::string::npos);
    CHECK(bp_json.find("\"backend\": \"blastplus\"") != std::string::npos);
}

TEST_CASE("Database size_info: Multi-volume disk size and sequence label formatting", "[backend][db_info]") {
    TempDirRAII temp_fixture;

    {
        std::ofstream(temp_fixture.path / "multi_db.00.nin") << std::string(1000, 'A');
        std::ofstream(temp_fixture.path / "multi_db.00.nsq") << std::string(5000, 'B');
        std::ofstream(temp_fixture.path / "multi_db.01.nin") << std::string(1000, 'C');
        std::ofstream(temp_fixture.path / "multi_db.01.nsq") << std::string(5000, 'D');
        std::ofstream(temp_fixture.path / "multi_db.nal") << std::string(200, 'E');
        std::ofstream(temp_fixture.path / "single_db.nin") << std::string(1024, 'X');
        std::ofstream(temp_fixture.path / "single_db.nsq") << std::string(2048, 'Y');
    }

    BlastPlusConfig cfg;
    cfg.blastdb_dir = temp_fixture.path.string();
    cfg.blastn_path = "blastn";
    BlastPlusBackend backend(cfg);

    auto list = backend.list_databases();
    REQUIRE(list.size() == 2);

    auto it_multi = std::find_if(list.begin(), list.end(), [](const DbInfo& d) { return d.name == "multi_db"; });
    REQUIRE(it_multi != list.end());
    CHECK(it_multi->size_info.find("toplam disk boyutu") != std::string::npos);
    CHECK(it_multi->size_info.find("dosya/hacim") != std::string::npos);
    CHECK(it_multi->size_info.find("11.9 KB") != std::string::npos);

    auto it_single = std::find_if(list.begin(), list.end(), [](const DbInfo& d) { return d.name == "single_db"; });
    REQUIRE(it_single != list.end());
    CHECK(it_single->size_info.find("toplam disk boyutu") != std::string::npos);
    CHECK(it_single->size_info.find("3.0 KB") != std::string::npos);

    // Test LocalEngineBackend list_databases with disk_bytes
    auto reg = std::make_shared<DatabaseRegistry>();
    std::vector<SeqRecord> recs = {
        SeqRecord{"seq1", "First", encode("ACGTACGTACGTACGT")},
        SeqRecord{"seq2", "Second", encode("TGCATGCATGCATGCA")}
    };
    auto db_idx = std::make_shared<DatabaseIndex>(DatabaseIndex::build_from_records(recs, 11));
    reg->add("test_local", db_idx, 1024 * 1024 * 5); // 5 MB disk

    LocalEngineBackend local_backend(reg, 2);
    auto local_list = local_backend.list_databases();
    REQUIRE(local_list.size() == 1);
    CHECK(local_list[0].size_info.find("32 bp (2 dizi") != std::string::npos);
    CHECK(local_list[0].size_info.find("5.0 MB disk") != std::string::npos);
}
