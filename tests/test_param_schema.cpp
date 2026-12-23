// Tests for the shared search-parameter schema used by the REST API and the
// CLI (search_params_schema.hpp).

#include <catch2/catch_test_macros.hpp>
#include "blastcpp/encoding.hpp"
#include "blastcpp/search_params_schema.hpp"
#include "blastcpp/server.hpp"

#include <httplib.h>
#include <nlohmann/json.hpp>

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <random>
#include <set>
#include <string>

using namespace blastcpp;
using json = nlohmann::json;

namespace {

struct TestServer {
    std::filesystem::path dir;
    std::unique_ptr<BlastServer> server;
    std::unique_ptr<httplib::Client> cli;

    TestServer() {
        dir = std::filesystem::temp_directory_path() / ("blastcpp_params_" + std::to_string(std::random_device{}()));
        std::filesystem::create_directories(dir);
        ServerConfig cfg;
        cfg.host = "127.0.0.1";
        cfg.port = 0;
        cfg.data_dir = "";
        cfg.web_dir = "";
        cfg.config_file = dir / "missing_config.json";
        cfg.num_threads = 1;
        server = std::make_unique<BlastServer>(cfg);
        server->registry().add("db", std::make_shared<DatabaseIndex>(DatabaseIndex::build_from_records(
            {SeqRecord{"s", "", encode("ACGTACGTTGCAACGTAGCTAGCTAGGATCGATCGTAGCTAGCATCG")}}, 11)));
        REQUIRE(server->start(true));
        cli = std::make_unique<httplib::Client>("127.0.0.1", server->bound_port());
        cli->set_read_timeout(5, 0);
    }
    ~TestServer() {
        server->stop();
        std::error_code ec;
        std::filesystem::remove_all(dir, ec);
    }

    std::pair<int, std::string> post(json body) {
        body["query"] = "ACGTACGTTGCAACGTAGCTAGCTAGG";
        body["db"] = "db";
        auto res = cli->Post("/api/blast", body.dump(), "application/json");
        if (!res) return {-1, ""};
        const json j = json::parse(res->body, nullptr, false);
        return {res->status, j.is_object() && j.contains("error") ? j["error"].get<std::string>() : ""};
    }
};

} // namespace

// ---------------------------------------------------------------------------
// REST API
// ---------------------------------------------------------------------------

TEST_CASE("API: wrong parameter types are a 400 naming the field", "[params][api]") {
    TestServer ts;
    // Previously json::get<int>() threw on these and the server answered 500.
    for (const auto& [field, value] : std::vector<std::pair<std::string, json>>{
             {"word_size", "eleven"}, {"evalue", "small"}, {"dust", "yes"}, {"strand", 1},
             {"max_target_seqs", 2.5}, {"gap_trigger", true}}) {
        INFO(field << " = " << value.dump());
        const auto [status, error] = ts.post({{field, value}});
        CHECK(status == 400);
        CHECK(error.find("Geçersiz parametre türü: " + field) != std::string::npos);
    }
    // Inside the scoring object too.
    const auto [status, error] = ts.post({{"scoring", {{"reward", "two"}}}});
    CHECK(status == 400);
    CHECK(error.find("reward") != std::string::npos);
}

TEST_CASE("API: out-of-range integers are rejected instead of narrowed", "[params][api]") {
    TestServer ts;
    // 2^32 + 2 used to be narrowed to int (2) and accepted.
    const auto [status, error] = ts.post({{"max_target_seqs", 4294967298ULL}});
    CHECK(status == 400);
    CHECK(error.find("maksimum hedef dizi") != std::string::npos);
}

TEST_CASE("API: existing validation messages are unchanged", "[params][api]") {
    TestServer ts;
    CHECK(ts.post({{"evalue", -1}}).second == "Geçersiz E-değeri parametresi (pozitif olmalıdır)");
    CHECK(ts.post({{"strand", "sideways"}}).second == "Geçersiz iplikçik seçeneği (both, plus, minus olmalıdır)");
    CHECK(ts.post({{"word_size", 5}}).second == "Geçersiz kelime boyutu (word size 7 ile 13 arasında olmalıdır)");
    CHECK(ts.post({{"xdrop", 0}}).second == "Geçersiz X-dropoff parametresi (pozitif olmalıdır)");
    CHECK(ts.post({{"band_width", 0}}).second == "Geçersiz bant genişliği parametresi (pozitif olmalıdır)");
    CHECK(ts.post({{"flank", -1}}).second == "Geçersiz flank parametresi (negatif olamaz)");
    CHECK(ts.post({{"gap_trigger", 2000}}).second == "Geçersiz gap trigger parametresi (0 ile 1000 bit arasında olmalıdır)");
    CHECK(ts.post({{"max_target_seqs", 0}}).second == "Geçersiz maksimum hedef dizi sayısı (en az 1 olmalıdır)");
    CHECK(ts.post({{"evalue", 1e-5}, {"dust", false}, {"strand", "plus"}}).first == 200);
}

TEST_CASE("apply_search_params_json: scoring object, aliases and context", "[params]") {
    SearchParams p;
    apply_search_params_json(json{{"scoring", {{"reward", 1}, {"penalty", 2}, {"gapopen", 3}, {"gapextend", 1}}},
                                  {"match", 4}},
                             p, ParamContext::LocalEngine);
    CHECK(p.scoring.match == 4);      // top level overrides the scoring object
    CHECK(p.scoring.mismatch == -2);  // positive penalties are negated
    CHECK(p.scoring.gap_open == 3);
    CHECK(p.scoring.gap_extend == 1);

    SearchParams q;
    CHECK_THROWS_AS(apply_search_params_json(json{{"word_size", 20}}, q, ParamContext::LocalEngine), ParamError);
    CHECK_NOTHROW(apply_search_params_json(json{{"word_size", 20}}, q, ParamContext::External));
    CHECK(q.word_size == 20);
    CHECK_THROWS_AS(apply_search_params_json(json{{"word_size", 70}}, q, ParamContext::External), ParamError);

    // CLI-only parameters are not accepted from the API.
    SearchParams r;
    apply_search_params_json(json{{"threads", 64}, {"max_flank", 99}}, r, ParamContext::LocalEngine);
    CHECK(r.num_threads == SearchParams{}.num_threads);
    CHECK(r.max_flank == SearchParams{}.max_flank);
}

// ---------------------------------------------------------------------------
// CLI
// ---------------------------------------------------------------------------

TEST_CASE("apply_search_param_cli: values are converted strictly", "[params][cli]") {
    auto apply = [](std::string_view flag, std::string_view value) {
        SearchParams p;
        apply_search_param_cli(*find_search_param_by_flag(flag), flag, value, p);
        return p;
    };
    // std::stoi/std::stoul used to accept these.
    CHECK_THROWS_AS(apply("--xdrop", "12abc"), ParamError);
    CHECK_THROWS_AS(apply("--max-target-seqs", "-1"), ParamError);
    CHECK_THROWS_AS(apply("--evalue", "1e-5x"), ParamError);
    CHECK_THROWS_AS(apply("--dust", "maybe"), ParamError);
    CHECK_THROWS_AS(apply("--word-size", "5"), ParamError);

    CHECK(apply("--evalue", "1e-5").evalue_threshold == 1e-5);
    CHECK(apply("--xdrop", "25").x_drop_ungapped == 25);
    CHECK_FALSE(apply("--dust", "no").dust);
    CHECK(apply("--penalty", "4").scoring.mismatch == -4);
    CHECK(apply("--threads", "3").num_threads == 3);
}

TEST_CASE("Schema: flags are unique and every parameter is in the help", "[params]") {
    std::set<std::string_view> flags;
    std::set<std::string_view> keys;
    const std::string help = search_params_cli_help();
    for (const auto& spec : search_param_specs()) {
        CHECK(keys.insert(spec.key).second);
        REQUIRE_FALSE(spec.cli_flags.empty());
        CHECK(help.find(spec.cli_flags.front()) != std::string::npos);
        for (const auto f : spec.cli_flags) {
            INFO(f);
            CHECK(flags.insert(f).second);
            CHECK(find_search_param_by_flag(f) == &spec);
        }
    }
    // Spellings used in the README examples.
    CHECK(find_search_param_by_flag("--x-drop") != nullptr);
    CHECK(find_search_param_by_flag("--band-width") != nullptr);
}

#if !defined(_WIN32) && defined(BLASTCPP_CLI_PATH)
TEST_CASE("CLI search: README flag spellings are accepted", "[params][cli]") {
    const auto dir = std::filesystem::temp_directory_path() / ("blastcpp_cliflags_" + std::to_string(std::random_device{}()));
    std::filesystem::create_directories(dir);
    const std::string subject = "ACGTACGTTGCAACGTAGCTAGCTAGGATCGATCGTAGCTAGCATCGGATCGATTTAGCGCGATAT";
    std::ofstream(dir / "db.fasta") << ">s\n" << subject << '\n';
    std::ofstream(dir / "q.fasta") << ">q\n" << subject.substr(5, 40) << '\n';
    const std::string cli = BLASTCPP_CLI_PATH;
    const std::string d = dir.string();
    REQUIRE(std::system((cli + " makedb --in " + d + "/db.fasta --out " + d + "/db > /dev/null").c_str()) == 0);

    // The README documents --x-drop and --band-width; the CLI used to reject
    // them as unrecognized options.
    const int rc = std::system((cli + " search --db " + d + "/db --query " + d +
                                "/q.fasta --x-drop 20 --band-width 32 --dust true > /dev/null 2>&1").c_str());
    CHECK(rc == 0);
    const int bad = std::system((cli + " search --db " + d + "/db --query " + d +
                                 "/q.fasta --xdrop 12abc > /dev/null 2>&1").c_str());
    CHECK(bad != 0);

    std::error_code ec;
    std::filesystem::remove_all(dir, ec);
}
#endif
