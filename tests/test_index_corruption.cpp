// Regression tests for bounds validation in the .bidx / database / word index
// loaders. Every corrupted input must be rejected with std::runtime_error by
// both the memory-mapped and the stream loader instead of crashing or
// silently returning wrong results.

#include <catch2/catch_test_macros.hpp>
#include "blastcpp/index.hpp"
#include "blastcpp/encoding.hpp"
#include "blastcpp/search.hpp"

#include <cstring>
#include <filesystem>
#include <fstream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using namespace blastcpp;

namespace {

constexpr uint32_t kK = 7;
constexpr size_t kHeaderSize = 48;
constexpr size_t kNumSeqOffset = 20;
constexpr size_t kTotalLenOffset = 24;
constexpr size_t kNumPosOffset = 32;
constexpr size_t kNumBucketsOffset = 40;

std::string random_dna(size_t len, uint32_t seed) {
    std::mt19937 rng(seed);
    const char bases[] = "ACGT";
    std::string s(len, 'A');
    for (auto& c : s) c = bases[rng() % 4];
    return s;
}

// Two records whose names and lengths make the sequence section end on a
// non-multiple of 4, so save() has to insert alignment padding.
std::vector<SeqRecord> unaligned_records() {
    return {
        SeqRecord{"s1", "x", encode(random_dna(101, 1))},
        SeqRecord{"s2", "", encode(random_dna(57, 2))},
    };
}

struct TempDir {
    std::filesystem::path path;
    TempDir() {
        path = std::filesystem::temp_directory_path() /
               ("blastcpp_corrupt_" + std::to_string(std::random_device{}()));
        std::filesystem::create_directories(path);
    }
    ~TempDir() {
        std::error_code ec;
        std::filesystem::remove_all(path, ec);
    }
};

std::vector<char> read_bytes(const std::filesystem::path& p) {
    std::ifstream in(p, std::ios::binary);
    return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

void write_bytes(const std::filesystem::path& p, const std::vector<char>& bytes) {
    std::ofstream out(p, std::ios::binary | std::ios::trunc);
    out.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
}

template <typename T>
T get_at(const std::vector<char>& b, size_t off) {
    T v;
    std::memcpy(&v, b.data() + off, sizeof(T));
    return v;
}

template <typename T>
void put_at(std::vector<char>& b, size_t off, T v) {
    std::memcpy(b.data() + off, &v, sizeof(T));
}

// A valid unified .bidx image plus the offsets of its k-mer tables.
struct BidxImage {
    std::vector<char> bytes;
    size_t offsets_at{0};
    size_t positions_at{0};
    uint64_t num_pos{0};
    uint64_t total_len{0};
};

BidxImage make_image(const std::filesystem::path& dir) {
    const auto path = dir / "valid.bidx";
    DatabaseIndex::build_from_records(unaligned_records(), kK).save(path);
    BidxImage img;
    img.bytes = read_bytes(path);
    img.num_pos = get_at<uint64_t>(img.bytes, kNumPosOffset);
    img.total_len = get_at<uint64_t>(img.bytes, kTotalLenOffset);
    const uint64_t num_buckets = get_at<uint64_t>(img.bytes, kNumBucketsOffset);
    img.positions_at = img.bytes.size() - img.num_pos * 4;
    img.offsets_at = img.positions_at - (num_buckets + 1) * 4;
    return img;
}

// Writes the image and asserts that every loader rejects it.
void require_rejected(const std::filesystem::path& dir, const std::vector<char>& bytes) {
    const auto path = dir / "corrupt.bidx";
    write_bytes(path, bytes);
    CHECK_THROWS_AS(DatabaseIndex::load_mmap(path), std::runtime_error);
    CHECK_THROWS_AS(DatabaseIndex::load(path, false), std::runtime_error);
    CHECK_THROWS_AS(DatabaseIndex::load(path, true), std::runtime_error);
}

} // namespace

TEST_CASE("Index loaders: unaligned layout round-trips through both loaders", "[index][corruption]") {
    TempDir tmp;
    const auto path = tmp.path / "aligned.bidx";
    const DatabaseIndex orig = DatabaseIndex::build_from_records(unaligned_records(), kK);
    orig.save(path);

    // The sequence section must really be unaligned for this test to cover
    // the padding path (header + tables + names + data).
    const size_t names = (4 + 2 + 4 + 1) + (4 + 2 + 4 + 0);
    REQUIRE((kHeaderSize + 2 * 2 * 4 + names + 101 + 57) % 4 != 0);

    const DatabaseIndex via_stream = DatabaseIndex::load(path, false);
    const DatabaseIndex via_mmap = DatabaseIndex::load_mmap(path);
    CHECK(orig == via_stream);
    CHECK(via_stream.index() == via_mmap.index());

    // Searching through the stream-loaded index must find the planted match.
    SeqRecord query{"q", "", std::vector<uint8_t>(orig.database().sequence(0).begin() + 10,
                                                  orig.database().sequence(0).begin() + 70)};
    const QueryResult res = search(via_stream, query);
    REQUIRE_FALSE(res.hits.empty());
    CHECK(res.hits.front().subj_id == "s1");
}

TEST_CASE("Index loaders: corrupted headers are rejected", "[index][corruption]") {
    TempDir tmp;
    const BidxImage img = make_image(tmp.path);

    SECTION("file shorter than the header") {
        require_rejected(tmp.path, std::vector<char>(img.bytes.begin(), img.bytes.begin() + 20));
    }
    SECTION("huge sequence count (previously segfaulted in load_mmap)") {
        auto b = img.bytes;
        put_at<uint32_t>(b, kNumSeqOffset, 50'000'000);
        require_rejected(tmp.path, b);
    }
    SECTION("bucket count inconsistent with word size (previously returned no hits)") {
        auto b = img.bytes;
        put_at<uint64_t>(b, kNumBucketsOffset, 1);
        require_rejected(tmp.path, b);
    }
    SECTION("total sequence length larger than the file") {
        auto b = img.bytes;
        put_at<uint64_t>(b, kTotalLenOffset, 1'000'000'000);
        require_rejected(tmp.path, b);
    }
    SECTION("position count larger than the file") {
        auto b = img.bytes;
        put_at<uint64_t>(b, kNumPosOffset, img.total_len);
        require_rejected(tmp.path, b);
    }
}

TEST_CASE("Index loaders: corrupted sections are rejected", "[index][corruption]") {
    TempDir tmp;
    const BidxImage img = make_image(tmp.path);

    SECTION("sequence start past the end of the data") {
        auto b = img.bytes;
        put_at<uint32_t>(b, kHeaderSize, static_cast<uint32_t>(img.total_len));
        require_rejected(tmp.path, b);
    }
    SECTION("sequence length past the end of the data") {
        auto b = img.bytes;
        put_at<uint32_t>(b, kHeaderSize + 2 * 4, 0xFFFFFFF0u);
        require_rejected(tmp.path, b);
    }
    SECTION("sequence id length larger than the file") {
        auto b = img.bytes;
        put_at<uint32_t>(b, kHeaderSize + 4 * 4, 0x7FFFFFFFu);
        require_rejected(tmp.path, b);
    }
    SECTION("file truncated inside the k-mer offset table") {
        require_rejected(tmp.path, std::vector<char>(img.bytes.begin(), img.bytes.begin() + static_cast<std::ptrdiff_t>(img.offsets_at + 64)));
    }
    SECTION("k-mer offset table not starting at zero") {
        auto b = img.bytes;
        put_at<uint32_t>(b, img.offsets_at, 3);
        require_rejected(tmp.path, b);
    }
    SECTION("k-mer offset table not monotonic") {
        auto b = img.bytes;
        const size_t last = img.positions_at - 4;
        put_at<uint32_t>(b, last - 4 * 100, static_cast<uint32_t>(img.num_pos + 5));
        require_rejected(tmp.path, b);
    }
    SECTION("k-mer position outside the sequence data") {
        auto b = img.bytes;
        put_at<uint32_t>(b, img.positions_at, static_cast<uint32_t>(img.total_len + 7));
        require_rejected(tmp.path, b);
    }
}

TEST_CASE("Database::load rejects out-of-range layout and keeps prior state", "[index][corruption]") {
    const Database original(unaligned_records());
    std::stringstream ss;
    original.save(ss);
    std::string bytes = ss.str();

    // Database stream header: magic(8) version(4) num_seq(4) total_len(8).
    const uint32_t bad_start = static_cast<uint32_t>(original.total_length());
    std::memcpy(bytes.data() + 24, &bad_start, sizeof(bad_start));

    Database target(unaligned_records());
    std::stringstream bad(bytes);
    CHECK_THROWS_AS(target.load(bad), std::runtime_error);
    CHECK(target == original);
    CHECK(target.sequence(1).size() == 57);

    std::string truncated = ss.str().substr(0, 40);
    std::stringstream bad_len(truncated);
    CHECK_THROWS_AS(target.load(bad_len), std::runtime_error);
    CHECK(target == original);
}

TEST_CASE("WordIndex::load rejects broken CSR tables and keeps prior state", "[index][corruption]") {
    const Database db(unaligned_records());
    WordIndex original(kK);
    original.build(db);
    std::stringstream ss;
    original.save(ss);
    std::string bytes = ss.str();

    // WordIndex header: magic(8) version(4) k(4) max_occ(4) num_pos(8) num_buckets(8) = 36.
    const uint32_t bad_first_offset = 9;
    std::memcpy(bytes.data() + 36, &bad_first_offset, sizeof(bad_first_offset));

    WordIndex target(kK);
    target.build(db);
    std::stringstream bad(bytes);
    CHECK_THROWS_AS(target.load(bad), std::runtime_error);
    CHECK(target == original);

    std::string huge_pos = ss.str();
    const uint64_t num_pos = 0xFFFFFFFFULL;
    std::memcpy(huge_pos.data() + 20, &num_pos, sizeof(num_pos));
    std::stringstream bad_pos(huge_pos);
    CHECK_THROWS_AS(target.load(bad_pos), std::runtime_error);
    CHECK(target == original);
}
