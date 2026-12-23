// Regression tests for the remaining core-library fixes:
//  - multi-volume totals come from the loaded volumes, not the alias file;
//  - a word size below the index's k is rejected, and the CLI defaults to it;
//  - moved-from Database / WordIndex objects are empty;
//  - search_all(Database, WordIndex) does not copy the database;
//  - index files are replaced atomically.

#include <catch2/catch_test_macros.hpp>
#include "blastcpp/encoding.hpp"
#include "blastcpp/fasta.hpp"
#include "blastcpp/index.hpp"
#include "blastcpp/search.hpp"

#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#ifndef _WIN32
#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

using namespace blastcpp;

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
               ("blastcpp_core_" + std::to_string(std::random_device{}()));
        std::filesystem::create_directories(path);
    }
    ~TempDir() {
        std::error_code ec;
        std::filesystem::remove_all(path, ec);
    }
};

std::vector<SeqRecord> records(size_t count, size_t len, uint32_t seed) {
    std::vector<SeqRecord> recs;
    for (size_t i = 0; i < count; ++i) {
        recs.push_back({"s" + std::to_string(i), "", encode(random_dna(len, seed + static_cast<uint32_t>(i)))});
    }
    return recs;
}

#ifndef _WIN32
// Peak RSS growth (MB) of fn, measured inside a forked child: its resident
// size before fn versus its peak afterwards. Returns -1 if the child failed.
template <typename Fn>
long child_peak_growth_mb(Fn&& fn) {
    int fds[2];
    if (pipe(fds) != 0) return -1;
    const pid_t pid = fork();
    if (pid == 0) {
        close(fds[0]);
        long resident_kb = 0;
        {
            std::ifstream statm("/proc/self/statm");
            long size_pages = 0, resident_pages = 0;
            statm >> size_pages >> resident_pages;
            resident_kb = resident_pages * (sysconf(_SC_PAGESIZE) / 1024);
        }
        const bool ok = fn();
        rusage usage{};
        getrusage(RUSAGE_SELF, &usage);
        const long grew_mb = std::max(0L, (usage.ru_maxrss - resident_kb) / 1024);
        const bool written = write(fds[1], &grew_mb, sizeof(grew_mb)) == static_cast<ssize_t>(sizeof(grew_mb));
        _exit(ok && written ? 0 : 1);
    }
    close(fds[1]);
    long grew_mb = -1;
    const bool got = pid > 0 && read(fds[0], &grew_mb, sizeof(grew_mb)) == static_cast<ssize_t>(sizeof(grew_mb));
    close(fds[0]);
    int status = 0;
    if (pid < 0 || waitpid(pid, &status, 0) != pid || !WIFEXITED(status) || WEXITSTATUS(status) != 0 || !got) {
        return -1;
    }
    return grew_mb;
}
#endif

} // namespace

// ---------------------------------------------------------------------------
// Multi-volume totals
// ---------------------------------------------------------------------------

TEST_CASE("DatabaseIndex::load: multi-volume totals come from the volumes", "[index][multivolume]") {
    TempDir tmp;
    const auto fasta = tmp.path / "in.fasta";
    {
        std::ofstream out(fasta);
        write_fasta(records(6, 4000, 1), out);
    }
    const auto prefix = tmp.path / "db";
    static_cast<void>(DatabaseIndex::build_multi_volume_from_fasta(fasta, prefix, 11, 9000));
    const auto alias = tmp.path / "db.nal";
    REQUIRE(std::filesystem::exists(alias));

    const SeqRecord query{"q", "", encode(random_dna(4000, 3).substr(500, 400))};
    const DatabaseIndex intact = DatabaseIndex::load(prefix);
    REQUIRE(intact.is_multi_volume());
    CHECK(intact.total_length() == 24000);
    CHECK(intact.num_sequences() == 6);
    const double expected_evalue = search(intact, query).hits.front().lowest_evalue;
    CHECK(expected_evalue > 0.0);

    SECTION("alias without LENGTH and NSEQ") {
        // Previously the total length read as 0 and every E-value became 0.
        std::stringstream kept;
        std::ifstream in(alias);
        for (std::string line; std::getline(in, line);) {
            if (line.rfind("LENGTH", 0) != 0 && line.rfind("NSEQ", 0) != 0) kept << line << '\n';
        }
        in.close();
        std::ofstream(alias, std::ios::trunc) << kept.str();
    }
    SECTION("alias with stale totals") {
        std::ofstream(alias, std::ios::app) << "NSEQ 1\nLENGTH 5\n";
    }

    const DatabaseIndex loaded = DatabaseIndex::load(prefix);
    CHECK(loaded.total_length() == 24000);
    CHECK(loaded.num_sequences() == 6);
    CHECK(search(loaded, query).hits.front().lowest_evalue == expected_evalue);
}

// ---------------------------------------------------------------------------
// Word size below the index's k
// ---------------------------------------------------------------------------

TEST_CASE("search: a word size below the database word size is rejected", "[search][wordsize]") {
    const DatabaseIndex db = DatabaseIndex::build_from_records(records(2, 2000, 10), 11);
    const SeqRecord query{"q", "", encode(random_dna(2000, 10).substr(100, 300))};

    SearchParams small;
    small.word_size = 7;
    // Previously the search silently used k = 11.
    CHECK_THROWS_AS(search(db, query, small), std::invalid_argument);

    SearchParams equal;
    equal.word_size = 11;
    CHECK_FALSE(search(db, query, equal).hits.empty());

    SearchParams larger;
    larger.word_size = 13;
    CHECK_FALSE(search(db, query, larger).hits.empty());
}

#if !defined(_WIN32) && defined(BLASTCPP_CLI_PATH)
TEST_CASE("CLI search: the word size defaults to the database's k", "[cli][wordsize]") {
    TempDir tmp;
    const std::string subject = random_dna(3000, 20);
    {
        std::ofstream(tmp.path / "db.fasta") << ">subj\n" << subject << '\n';
        std::ofstream(tmp.path / "q.fasta") << ">q\n" << subject.substr(1000, 300) << '\n';
    }
    const std::string cli = BLASTCPP_CLI_PATH;
    const std::string dir = tmp.path.string();
    REQUIRE(std::system((cli + " makedb --in " + dir + "/db.fasta --out " + dir + "/db --word-size 13 > /dev/null").c_str()) == 0);

    // Without --word-size the CLI used 11, which is smaller than k = 13.
    const std::string out_file = dir + "/out.tsv";
    const int rc = std::system((cli + " search --db " + dir + "/db --query " + dir + "/q.fasta --outfmt 6 > " + out_file + " 2>&1").c_str());
    std::ifstream in(out_file);
    const std::string output((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    INFO(output);
    CHECK(rc == 0);
    CHECK(output.find("q\tsubj\t100.00\t300") != std::string::npos);

    // An explicit word size below k is reported instead of being ignored.
    const int rc_small = std::system((cli + " search --db " + dir + "/db --query " + dir + "/q.fasta --word-size 9 > /dev/null 2>&1").c_str());
    CHECK(rc_small != 0);
}
#endif

// ---------------------------------------------------------------------------
// Moved-from objects
// ---------------------------------------------------------------------------

TEST_CASE("Database and WordIndex: moved-from objects are empty", "[index][move]") {
    Database source(records(3, 500, 30));
    REQUIRE(source.num_sequences() == 3);

    SECTION("move construction") {
        Database target(std::move(source));
        CHECK(target.num_sequences() == 3);
        CHECK(target.total_length() == 1500);
    }
    SECTION("move assignment") {
        Database target;
        target = std::move(source);
        CHECK(target.num_sequences() == 3);
    }
    // Previously the source still reported 3 sequences whose views pointed
    // into buffers now owned by the target.
    CHECK(source.empty());
    CHECK(source.num_sequences() == 0);
    CHECK(source.total_length() == 0);
    CHECK(source.raw_data().empty());

    WordIndex idx(11);
    idx.build(Database(records(3, 500, 30)));
    REQUIRE_FALSE(idx.empty());
    WordIndex moved(std::move(idx));
    CHECK_FALSE(moved.empty());
    CHECK(idx.empty());
    CHECK(idx.offsets().empty());
    CHECK(idx.positions().empty());
    CHECK(idx.lookup(0).empty());
}

// ---------------------------------------------------------------------------
// search_all(Database, WordIndex) without copying
// ---------------------------------------------------------------------------

#ifndef _WIN32
TEST_CASE("search_all(Database, WordIndex): the database is not copied", "[search][memory]") {
    // 10 Mb of sequence: about 10 MB of codes plus 40 MB of k-mer positions.
    const Database db(records(1, 10'000'000, 40));
    WordIndex index(7);
    index.build(db);
    const std::vector<SeqRecord> queries = {
        {"q1", "", encode(random_dna(40, 41))},
        {"q2", "", encode(random_dna(40, 42))},
    };
    SearchParams params;
    params.word_size = 7;
    params.num_threads = 1;
    params.gap_trigger_bits = 1000; // keep the search itself negligible

    const long grew_mb = child_peak_growth_mb([&] {
        return search_all(db, index, queries, params).size() == 2;
    });
    INFO("child peak RSS growth: " << grew_mb << " MB");
    REQUIRE(grew_mb >= 0);
#if defined(__SANITIZE_ADDRESS__) || defined(__SANITIZE_THREAD__)
    // Sanitizer allocators add tens of MB of their own bookkeeping to the
    // child, so the bound is only meaningful in regular builds.
    SUCCEED("memory bound not checked under sanitizers");
#else
    // Previously both were copied into a temporary DatabaseIndex (~50 MB).
    CHECK(grew_mb < 20);
#endif
}
#endif

// ---------------------------------------------------------------------------
// Atomic index file replacement
// ---------------------------------------------------------------------------

TEST_CASE("DatabaseIndex::save: replacing a memory-mapped index keeps the old mapping valid", "[index][atomic]") {
    TempDir tmp;
    const auto path = tmp.path / "db.bidx";
    DatabaseIndex::build_from_records(records(4, 50'000, 50), 11).save(path);

    const DatabaseIndex mapped = DatabaseIndex::load_mmap(path);
    REQUIRE(mapped.total_length() == 200'000);

    // Overwrite the file in place with a much smaller database. Previously the
    // file was truncated under the live mapping and reading it raised SIGBUS.
    DatabaseIndex::build_from_records(records(1, 1'000, 60), 11).save(path);

    uint64_t checksum = 0;
    for (size_t s = 0; s < mapped.database().num_sequences(); ++s) {
        for (uint8_t c : mapped.database().sequence(s)) checksum += c;
    }
    CHECK(checksum > 0);
    CHECK(DatabaseIndex::load(path).total_length() == 1'000);

    // No temporary files are left behind.
    size_t files = 0;
    for (const auto& entry : std::filesystem::directory_iterator(tmp.path)) {
        static_cast<void>(entry);
        ++files;
    }
    CHECK(files == 1);
}

TEST_CASE("DatabaseIndex::save: a failed save leaves the previous file intact", "[index][atomic]") {
    TempDir tmp;
    const auto path = tmp.path / "db.bidx";
    DatabaseIndex::build_from_records(records(2, 1'000, 70), 11).save(path);
    const auto before = std::filesystem::file_size(path);

    // Saving a multi-volume index as one stream throws after the file has been
    // opened. Previously the existing file was already truncated to 0 bytes.
    std::vector<DatabaseIndex> volumes;
    volumes.push_back(DatabaseIndex::build_from_records(records(1, 500, 80), 11));
    const DatabaseIndex multi(std::move(volumes), 500, 1);
    CHECK_THROWS(multi.save(path));

    CHECK(std::filesystem::file_size(path) == before);
    CHECK(DatabaseIndex::load(path).total_length() == 2'000);
    size_t files = 0;
    for (const auto& entry : std::filesystem::directory_iterator(tmp.path)) {
        static_cast<void>(entry);
        ++files;
    }
    CHECK(files == 1);
}
