// Regression tests for user-visible result correctness:
//  - minus-strand alignments use the BLAST+ orientation (query on the plus
//    strand, subject reverse-complemented) so pairwise output is consistent
//    with its coordinates;
//  - small E-value thresholds reach blastn / NCBI without being rounded to 0;
//  - multi-volume databases report their real totals in fetched results.

#include <catch2/catch_test_macros.hpp>
#include "blastcpp/backend_blastplus.hpp"
#include "blastcpp/backend_local.hpp"
#include "blastcpp/backend_ncbi.hpp"
#include "blastcpp/encoding.hpp"
#include "blastcpp/fasta.hpp"
#include "blastcpp/gapped.hpp"
#include "blastcpp/output.hpp"
#include "blastcpp/search.hpp"
#include "blastcpp/server.hpp"

#include <httplib.h>

#include <chrono>
#include <filesystem>
#include <fstream>
#include <mutex>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#ifndef _WIN32
#include <sys/stat.h>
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

std::string revcomp(const std::string& s) {
    return decode(reverse_complement(encode(s)));
}

std::string ungapped(const std::string& s) {
    std::string out;
    for (char c : s) {
        if (c != '-') out.push_back(c);
    }
    return out;
}

struct TempDir {
    std::filesystem::path path;
    TempDir() {
        path = std::filesystem::temp_directory_path() /
               ("blastcpp_output_" + std::to_string(std::random_device{}()));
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

// Subject plus a query that is the reverse complement of subject[100, 260)
// with two bases deleted, so the minus-strand alignment contains a gap.
struct MinusFixture {
    std::string subject = random_dna(400, 7);
    std::string query;
    MinusFixture() {
        std::string segment = subject.substr(100, 160);
        segment.erase(80, 2);
        query = revcomp(segment);
    }
};

void check_alignment_matches_sequences(const Hsp& hsp, const std::string& query, const std::string& subject) {
    REQUIRE(hsp.query_align.has_value());
    REQUIRE(hsp.subj_align.has_value());
    const std::string q_plus = query.substr(hsp.query_start, hsp.query_end - hsp.query_start);
    const std::string s_plus = subject.substr(hsp.subj_start, hsp.subj_end - hsp.subj_start);
    CHECK(ungapped(*hsp.query_align) == q_plus);
    if (hsp.strand == Strand::Minus) {
        CHECK(ungapped(*hsp.subj_align) == revcomp(s_plus));
    } else {
        CHECK(ungapped(*hsp.subj_align) == s_plus);
    }
    CHECK(build_cigar(*hsp.query_align, *hsp.subj_align) == hsp.cigar.value_or(""));
}

} // namespace

// ---------------------------------------------------------------------------
// B1: minus-strand alignment orientation
// ---------------------------------------------------------------------------

TEST_CASE("search: minus-strand alignments read along the plus-strand query", "[output][minus]") {
    const MinusFixture f;
    const auto db = DatabaseIndex::build_from_records({SeqRecord{"subj", "", encode(f.subject)}}, 11);
    const auto res = search(db, SeqRecord{"q", "", encode(f.query)});

    REQUIRE(res.hits.size() == 1);
    const Hsp& hsp = res.hits.front().hsps.front();
    REQUIRE(hsp.strand == Strand::Minus);
    CHECK(hsp.gaps == 2);
    check_alignment_matches_sequences(hsp, f.query, f.subject);
}

TEST_CASE("search_gapped_both_strands: minus-strand alignments use the same orientation", "[output][minus]") {
    const MinusFixture f;
    const Database db({SeqRecord{"subj", "", encode(f.subject)}});
    WordIndex index(11);
    index.build(db);

    const auto hsps = search_gapped_both_strands(encode(f.query), db, index);
    bool saw_minus = false;
    for (const auto& hsp : hsps) {
        if (hsp.strand == Strand::Minus) {
            saw_minus = true;
            check_alignment_matches_sequences(hsp, f.query, f.subject);
        }
    }
    CHECK(saw_minus);
}

TEST_CASE("outfmt 0: minus-strand rows agree with their coordinates", "[output][minus]") {
    const MinusFixture f;
    const auto db = DatabaseIndex::build_from_records({SeqRecord{"subj", "", encode(f.subject)}}, 11);
    const auto res = search(db, SeqRecord{"q", "", encode(f.query)});
    REQUIRE(res.hits.size() == 1);
    const Hsp& hsp = res.hits.front().hsps.front();

    std::ostringstream os;
    write_results(os, {res}, db, OutputFormat::Pairwise);
    const std::string text = os.str();

    // First block: "Query  <start>  <bases>  <end>" / "Sbjct  <start>  <bases>  <end>".
    auto row = [&](const std::string& label) {
        std::istringstream in(text.substr(text.find(label + " ")));
        std::string tag, bases;
        size_t start = 0;
        in >> tag >> start >> bases;
        return std::pair{start, bases};
    };
    const auto [q_start, q_bases] = row("Query");
    const auto [s_start, s_bases] = row("Sbjct");

    // Previously the query row showed the reverse-complemented query and the
    // subject row showed plus-strand bases under descending coordinates.
    CHECK(q_start == hsp.query_start + 1);
    CHECK(ungapped(q_bases) == f.query.substr(q_start - 1, ungapped(q_bases).size()));
    CHECK(s_start == hsp.subj_end);
    const std::string s_ungapped = ungapped(s_bases);
    CHECK(s_ungapped == revcomp(f.subject.substr(s_start - s_ungapped.size(), s_ungapped.size())));
}

TEST_CASE("orient_minus_strand_alignment: reverse-complements rows and keeps gaps aligned", "[output][minus]") {
    Hsp hsp;
    hsp.strand = Strand::Minus;
    hsp.query_align = "AC-GTN";
    hsp.subj_align = "ACTG-A";
    hsp.midline = "||  | ";
    orient_minus_strand_alignment(hsp);
    CHECK(*hsp.query_align == "NAC-GT");
    CHECK(*hsp.subj_align == "T-CAGT");
    CHECK(*hsp.midline == " |  ||");
    CHECK(*hsp.cigar == "1M1I1M1D2M");
}

// ---------------------------------------------------------------------------
// B3: E-value thresholds passed to external tools
// ---------------------------------------------------------------------------

TEST_CASE("format_numeric_arg: small E-values are not rounded to zero", "[backend][evalue]") {
    CHECK(std::to_string(1e-10) == "0.000000"); // the old, lossy behaviour
    CHECK(format_numeric_arg(1e-10) == "1e-10");
    CHECK(format_numeric_arg(1e-300) == "1e-300");
    CHECK(format_numeric_arg(0.001) == "0.001");
    CHECK(format_numeric_arg(10.0) == "10");
    CHECK(std::stod(format_numeric_arg(3.7e-42)) == 3.7e-42);
}

#ifndef _WIN32
TEST_CASE("BlastPlusBackend: a small E-value reaches blastn unchanged", "[backend][blastplus][evalue]") {
    TempDir tmp;
    const auto args_file = tmp.path / "args.txt";
    const auto script = tmp.path / "fake_blastn.sh";
    {
        std::ofstream ofs(script);
        ofs << "#!/bin/sh\n"
            << "if [ \"$1\" = \"-version\" ]; then echo \"blastn: 2.12.0+\"; exit 0; fi\n"
            << "for a in \"$@\"; do echo \"$a\"; done > \"" << args_file.string() << "\"\n"
            << "echo '{\"BlastOutput2\":[]}'\n";
    }
    chmod(script.c_str(), 0755);
    std::ofstream(tmp.path / "mock_db.nin");

    BlastPlusConfig cfg;
    cfg.blastn_path = script.string();
    cfg.blastdb_dir = tmp.path;
    BlastPlusBackend backend(cfg);
    REQUIRE(backend.is_available().available);

    SearchParams params;
    params.evalue_threshold = 1e-10;
    const auto id = backend.submit("mock_db", read_fasta(">q\nACGTACGTACGTACGTACGT"), params);
    REQUIRE(wait_until([&] { return backend.poll(id).status == JobStatus::Done; }));

    std::ifstream in(args_file);
    std::vector<std::string> args;
    for (std::string line; std::getline(in, line);) args.push_back(line);
    const auto it = std::find(args.begin(), args.end(), "-evalue");
    REQUIRE(it != args.end());
    REQUIRE(std::next(it) != args.end());
    CHECK(*std::next(it) == "1e-10");
}
#endif

TEST_CASE("NcbiRemoteBackend: a small E-value reaches NCBI unchanged", "[backend][ncbi][evalue]") {
    TempDir tmp;
    httplib::Server mock;
    std::mutex m;
    std::string expect_param;
    mock.Post("/Blast.cgi", [&](const httplib::Request& req, httplib::Response& res) {
        if (req.get_param_value("CMD") == "Put") {
            std::lock_guard<std::mutex> lk(m);
            expect_param = req.get_param_value("EXPECT");
        }
        res.set_content("<!-- QBlastInfoBegin\n    Status=WAITING\nQBlastInfoEnd -->\n", "text/plain");
    });
    const int port = mock.bind_to_any_port("127.0.0.1");
    std::thread mock_thread([&] { mock.listen_after_bind(); });
    mock.wait_until_ready();

    {
        NcbiRemoteConfig cfg;
        cfg.email = "tester@example.com";
        cfg.base_url = "http://127.0.0.1:" + std::to_string(port) + "/Blast.cgi";
        cfg.min_request_interval_seconds = 0.01;
        cfg.min_poll_interval_seconds = 0.01;
        cfg.counter_file = tmp.path / "counter.json";
        cfg.jobs_file = tmp.path / "jobs.json";
        NcbiRemoteBackend backend(cfg);
        REQUIRE(backend.is_available().available);

        SearchParams params;
        params.evalue_threshold = 1e-25;
        static_cast<void>(backend.submit("nt", read_fasta(">q\nACGTGTCGATCGATCGATCGATCGATCGATCGAATCGATCG"), params));
        CHECK(wait_until([&] {
            std::lock_guard<std::mutex> lk(m);
            return !expect_param.empty();
        }));
    }
    mock.stop();
    mock_thread.join();

    CHECK(expect_param == "1e-25");
}

// ---------------------------------------------------------------------------
// B4: multi-volume totals in fetched results
// ---------------------------------------------------------------------------

TEST_CASE("LocalEngineBackend: fetch reports multi-volume database totals", "[backend][local][multivolume]") {
    const std::string s1 = random_dna(3000, 61);
    const std::string s2 = random_dna(2000, 62);
    const std::string s3 = random_dna(2500, 63);

    std::vector<DatabaseIndex> volumes;
    volumes.push_back(DatabaseIndex::build_from_records({SeqRecord{"a", "", encode(s1)}, SeqRecord{"b", "", encode(s2)}}, 11));
    volumes.push_back(DatabaseIndex::build_from_records({SeqRecord{"c", "", encode(s3)}}, 11));
    const uint64_t total = s1.size() + s2.size() + s3.size();

    auto registry = std::make_shared<DatabaseRegistry>();
    registry->add("multi", std::make_shared<DatabaseIndex>(std::move(volumes), total, 3));
    LocalEngineBackend backend(registry, 1);

    const auto id = backend.submit("multi", {SeqRecord{"q", "", encode(s3.substr(500, 300))}}, SearchParams{});
    REQUIRE(wait_until([&] { return backend.poll(id).status == JobStatus::Done; }));

    const SearchResult res = backend.fetch(id);
    // Previously both were 0 because the multi-volume placeholder was read.
    CHECK(res.db_num_sequences == 3);
    CHECK(res.db_total_length == total);
    REQUIRE(res.results.size() == 1);
    REQUIRE_FALSE(res.results.front().hits.empty());
    CHECK(res.results.front().hits.front().subj_id == "c");
}
