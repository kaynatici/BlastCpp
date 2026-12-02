// Regression tests for NCBI JSON2 results delivered as ZIP archives.
//
// NCBI's URL API returns FORMAT_TYPE=JSON2 as a ZIP archive (Biopython's
// qblast asserts the "PK\x03\x04" signature for this format). The backend
// previously parsed the response as plain JSON, so every real NCBI job ended
// with "NCBI JSON sonuç ayrıştırma hatası"; the existing tests did not notice
// because their mock server returned plain JSON.

#include <catch2/catch_test_macros.hpp>
#include "blastcpp/backend_ncbi.hpp"
#include "blastcpp/fasta.hpp"
#include "blastcpp/ziparchive.hpp"

#include <httplib.h>
#include <nlohmann/json.hpp>
#include <zlib.h>

#include <chrono>
#include <cstdint>
#include <filesystem>
#include <random>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

using namespace blastcpp;
using namespace std::chrono_literals;
using json = nlohmann::json;

namespace {

// ---- Minimal ZIP writer for building test archives ------------------------

void put16(std::string& out, uint16_t v) {
    out.push_back(static_cast<char>(v & 0xFF));
    out.push_back(static_cast<char>(v >> 8));
}

void put32(std::string& out, uint32_t v) {
    put16(out, static_cast<uint16_t>(v & 0xFFFF));
    put16(out, static_cast<uint16_t>(v >> 16));
}

std::string deflate_raw(const std::string& in) {
    z_stream zs{};
    REQUIRE(deflateInit2(&zs, Z_BEST_COMPRESSION, Z_DEFLATED, -MAX_WBITS, 8, Z_DEFAULT_STRATEGY) == Z_OK);
    std::string out(deflateBound(&zs, static_cast<uLong>(in.size())), '\0');
    zs.next_in = reinterpret_cast<Bytef*>(const_cast<char*>(in.data()));
    zs.avail_in = static_cast<uInt>(in.size());
    zs.next_out = reinterpret_cast<Bytef*>(out.data());
    zs.avail_out = static_cast<uInt>(out.size());
    REQUIRE(deflate(&zs, Z_FINISH) == Z_STREAM_END);
    out.resize(zs.total_out);
    deflateEnd(&zs);
    return out;
}

struct TestFile {
    std::string name;
    std::string content;
    bool compress{true};
};

std::string make_zip(const std::vector<TestFile>& files) {
    std::string out;
    std::string central;
    for (const auto& f : files) {
        const uint32_t crc = static_cast<uint32_t>(
            crc32(crc32(0L, Z_NULL, 0), reinterpret_cast<const Bytef*>(f.content.data()),
                  static_cast<uInt>(f.content.size())));
        const std::string payload = f.compress ? deflate_raw(f.content) : f.content;
        const uint16_t method = f.compress ? 8 : 0;
        const uint32_t offset = static_cast<uint32_t>(out.size());

        put32(out, 0x04034b50); put16(out, 20); put16(out, 0); put16(out, method);
        put16(out, 0); put16(out, 0); put32(out, crc);
        put32(out, static_cast<uint32_t>(payload.size())); put32(out, static_cast<uint32_t>(f.content.size()));
        put16(out, static_cast<uint16_t>(f.name.size())); put16(out, 0);
        out += f.name;
        out += payload;

        put32(central, 0x02014b50); put16(central, 20); put16(central, 20); put16(central, 0);
        put16(central, method); put16(central, 0); put16(central, 0); put32(central, crc);
        put32(central, static_cast<uint32_t>(payload.size())); put32(central, static_cast<uint32_t>(f.content.size()));
        put16(central, static_cast<uint16_t>(f.name.size())); put16(central, 0); put16(central, 0);
        put16(central, 0); put16(central, 0); put32(central, 0); put32(central, offset);
        central += f.name;
    }
    const uint32_t cd_offset = static_cast<uint32_t>(out.size());
    out += central;
    put32(out, 0x06054b50); put16(out, 0); put16(out, 0);
    put16(out, static_cast<uint16_t>(files.size())); put16(out, static_cast<uint16_t>(files.size()));
    put32(out, static_cast<uint32_t>(central.size())); put32(out, cd_offset); put16(out, 0);
    return out;
}

// ---- BLAST JSON fixtures ---------------------------------------------------

json report(const std::string& query, const std::string& accession, double evalue) {
    return {{"report", {{"results", {{"search", {
        {"query_title", query},
        {"query_len", 40},
        {"hits", {{
            {"num", 1},
            {"len", 1000},
            {"description", {{{"accession", accession}, {"title", accession + " subject"}}}},
            {"hsps", {{
                {"score", 74}, {"bit_score", 69.4}, {"evalue", evalue}, {"identity", 40},
                {"query_from", 1}, {"query_to", 40}, {"hit_from", 101}, {"hit_to", 140},
                {"align_len", 40}, {"gaps", 0},
                {"qseq", std::string(40, 'A')}, {"hseq", std::string(40, 'A')}, {"midline", std::string(40, '|')},
            }}},
        }}},
    }}}}}}};
}

// Archive laid out as per-query files plus an index listing them in query
// order. The files are stored in reverse order to check that the index wins.
std::string json2_archive() {
    const json index = {{"BlastJSON", {{{"File", "RID_1.json"}}, {{"File", "RID_2.json"}}}}};
    return make_zip({
        {"RID_2.json", json{{"BlastOutput2", report("query_two", "NM_000002", 1e-20)}}.dump()},
        {"RID_1.json", json{{"BlastOutput2", report("query_one", "NM_000001", 1e-30)}}.dump(), false},
        {"RID.json", index.dump()},
    });
}

struct TempDir {
    std::filesystem::path path;
    TempDir() {
        path = std::filesystem::temp_directory_path() /
               ("blastcpp_zip_" + std::to_string(std::random_device{}()));
        std::filesystem::create_directories(path);
    }
    ~TempDir() {
        std::error_code ec;
        std::filesystem::remove_all(path, ec);
    }
};

} // namespace

// ---------------------------------------------------------------------------
// ZIP reader
// ---------------------------------------------------------------------------

TEST_CASE("read_zip_archive: stored and deflated entries", "[zip]") {
    const std::string big(100'000, 'x');
    const std::string zip = make_zip({
        {"a.txt", "hello", false},
        {"dir/", "", false},
        {"dir/b.txt", big, true},
    });
    REQUIRE(is_zip_archive(zip));
    CHECK_FALSE(is_zip_archive("{\"BlastOutput2\":[]}"));

    const auto entries = read_zip_archive(zip);
    REQUIRE(entries.size() == 2); // the directory entry is skipped
    CHECK(entries[0].name == "a.txt");
    CHECK(entries[0].data == "hello");
    CHECK(entries[1].name == "dir/b.txt");
    CHECK(entries[1].data == big);
}

TEST_CASE("read_zip_archive: malformed or hostile archives are rejected", "[zip]") {
    const std::string good = make_zip({{"a.json", std::string(10'000, 'y'), true}});

    SECTION("truncated") {
        CHECK_THROWS_AS(read_zip_archive(good.substr(0, good.size() / 2)), std::runtime_error);
    }
    SECTION("corrupted data fails the CRC or the inflate") {
        std::string bad = good;
        bad[40] = static_cast<char>(bad[40] ^ 0x55);
        CHECK_THROWS_AS(read_zip_archive(bad), std::runtime_error);
    }
    SECTION("uncompressed size above the limit (decompression bomb)") {
        CHECK_THROWS_AS(read_zip_archive(good, 1000), std::runtime_error);
    }
    SECTION("central directory offset out of bounds") {
        std::string bad = good;
        const size_t eocd = bad.size() - 22;
        bad[eocd + 16] = '\xFF';
        bad[eocd + 17] = '\xFF';
        CHECK_THROWS_AS(read_zip_archive(bad), std::runtime_error);
    }
    SECTION("not a ZIP at all") {
        CHECK_THROWS_AS(read_zip_archive(std::string(100, 'z')), std::runtime_error);
    }
}

// ---------------------------------------------------------------------------
// JSON2 report collection
// ---------------------------------------------------------------------------

TEST_CASE("collect_json2_reports: ZIP archives and plain JSON", "[ncbi][zip]") {
    SECTION("archive with an index file: query order follows the index") {
        const auto reports = NcbiRemoteBackend::collect_json2_reports(json2_archive());
        REQUIRE(reports.size() == 2);
        CHECK(reports[0]["report"]["results"]["search"]["query_title"] == "query_one");
        CHECK(reports[1]["report"]["results"]["search"]["query_title"] == "query_two");
    }
    SECTION("archive without an index: numeric file order") {
        const std::string zip = make_zip({
            {"RID_10.json", json{{"BlastOutput2", report("q10", "A", 1e-5)}}.dump()},
            {"RID_2.json", json{{"BlastOutput2", report("q2", "B", 1e-5)}}.dump()},
        });
        const auto reports = NcbiRemoteBackend::collect_json2_reports(zip);
        REQUIRE(reports.size() == 2);
        CHECK(reports[0]["report"]["results"]["search"]["query_title"] == "q2");
        CHECK(reports[1]["report"]["results"]["search"]["query_title"] == "q10");
    }
    SECTION("plain single-file JSON is still accepted") {
        const json doc = {{"BlastOutput2", {report("a", "X", 1e-5), report("b", "Y", 1e-5)}}};
        CHECK(NcbiRemoteBackend::collect_json2_reports(doc.dump()).size() == 2);
    }
}

TEST_CASE("parse_json2_response: hits are read from a JSON2 ZIP archive", "[ncbi][zip]") {
    const SearchResult sr = NcbiRemoteBackend::parse_json2_response(json2_archive(), {}, "nt", SearchParams{});
    REQUIRE(sr.results.size() == 2);
    CHECK(sr.results[0].query_id == "query_one");
    REQUIRE(sr.results[0].hits.size() == 1);
    CHECK(sr.results[0].hits[0].subj_id == "NM_000001");
    CHECK(sr.results[0].hits[0].hsps.front().evalue == 1e-30);
    CHECK(sr.results[0].hits[0].hsps.front().subj_start == 100);
    CHECK(sr.results[1].hits[0].subj_id == "NM_000002");
}

// ---------------------------------------------------------------------------
// End to end through the backend
// ---------------------------------------------------------------------------

TEST_CASE("NcbiRemoteBackend: a job whose results arrive as a ZIP archive completes", "[backend][ncbi][zip]") {
    TempDir tmp;
    httplib::Server mock;
    mock.Post("/Blast.cgi", [](const httplib::Request& req, httplib::Response& res) {
        if (req.get_param_value("CMD") == "Put") {
            res.set_content("<!-- QBlastInfoBegin\n    RID = TEST_RID\n    RTOE = 1\nQBlastInfoEnd -->\n", "text/plain");
        } else if (req.get_param_value("FORMAT_OBJECT") == "SearchInfo") {
            res.set_content("<!-- QBlastInfoBegin\n    Status=READY\n    ThereAreHits=yes\nQBlastInfoEnd -->\n", "text/plain");
        } else {
            CHECK(req.get_param_value("FORMAT_TYPE") == "JSON2");
            res.set_content(json2_archive(), "application/zip");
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
        NcbiRemoteBackend backend(cfg);
        REQUIRE(backend.is_available().available);

        const auto id = backend.submit("nt", read_fasta(">query_one\nACGTGTCGATCGATCGATCGATCGATCGATCGAATCGATCG"), SearchParams{});
        const auto deadline = std::chrono::steady_clock::now() + 10s;
        JobStatus status = JobStatus::Queued;
        while (std::chrono::steady_clock::now() < deadline) {
            status = backend.poll(id).status;
            if (status == JobStatus::Done || status == JobStatus::Error) break;
            std::this_thread::sleep_for(10ms);
        }
        INFO(backend.poll(id).error_message);
        // Previously: Error, "NCBI JSON sonuç ayrıştırma hatası".
        REQUIRE(status == JobStatus::Done);
        const SearchResult result = backend.fetch(id);
        REQUIRE(result.results.size() == 2);
        CHECK(result.results[0].hits.front().subj_id == "NM_000001");
    }
    mock.stop();
    server_thread.join();
}
