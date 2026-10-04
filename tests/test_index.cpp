#include <catch2/catch_test_macros.hpp>
#include "blastcpp/index.hpp"
#include "blastcpp/fasta.hpp"
#include "blastcpp/encoding.hpp"
#include <sstream>
#include <filesystem>
#include <random>
#include <algorithm>

using namespace blastcpp;

TEST_CASE("Database: basic operations and boundary offsets", "[index][database]") {
    std::vector<SeqRecord> records;
    records.push_back(SeqRecord{"seq1", "First sequence", encode("ACGTACGTAC")});    // len 10, start 0
    records.push_back(SeqRecord{"seq2", "Second sequence", encode("TTTTGGGG")});     // len 8, start 10
    records.push_back(SeqRecord{"seq3", "Third sequence", encode("AAAACCCCGGGG")}); // len 12, start 18

    Database db(records);

    REQUIRE(db.num_sequences() == 3);
    REQUIRE(db.total_length() == 30);
    REQUIRE_FALSE(db.empty());

    CHECK(db.id(0) == "seq1");
    CHECK(db.description(0) == "First sequence");
    CHECK(db.seq_start(0) == 0);
    CHECK(db.seq_len(0) == 10);
    CHECK(decode(db.sequence(0)) == "ACGTACGTAC");

    CHECK(db.id(1) == "seq2");
    CHECK(db.description(1) == "Second sequence");
    CHECK(db.seq_start(1) == 10);
    CHECK(db.seq_len(1) == 8);
    CHECK(decode(db.sequence(1)) == "TTTTGGGG");

    CHECK(db.id(2) == "seq3");
    CHECK(db.description(2) == "Third sequence");
    CHECK(db.seq_start(2) == 18);
    CHECK(db.seq_len(2) == 12);
    CHECK(decode(db.sequence(2)) == "AAAACCCCGGGG");

    SECTION("Out-of-range sequence access throws") {
        CHECK_THROWS_AS(db.sequence(3), std::out_of_range);
        CHECK_THROWS_AS(db.id(3), std::out_of_range);
        CHECK_THROWS_AS(db.description(3), std::out_of_range);
        CHECK_THROWS_AS(db.seq_start(3), std::out_of_range);
        CHECK_THROWS_AS(db.seq_len(3), std::out_of_range);
    }
}

TEST_CASE("Database: global_to_local binary search mapping", "[index][database]") {
    std::vector<SeqRecord> records;
    records.push_back(SeqRecord{"s0", "", encode("AAAAA")});       // len 5: [0, 4]
    records.push_back(SeqRecord{"s1", "", encode("CCCCCC")});      // len 6: [5, 10]
    records.push_back(SeqRecord{"s2", "", encode("GGGGGGGG")});    // len 8: [11, 18]

    Database db(records);
    REQUIRE(db.total_length() == 19);

    // Sequence 0: 0..4
    CHECK(db.global_to_local(0) == SeqLocation{0, 0});
    CHECK(db.global_to_local(2) == SeqLocation{0, 2});
    CHECK(db.global_to_local(4) == SeqLocation{0, 4});

    // Sequence 1: 5..10
    CHECK(db.global_to_local(5) == SeqLocation{1, 0});
    CHECK(db.global_to_local(7) == SeqLocation{1, 2});
    CHECK(db.global_to_local(10) == SeqLocation{1, 5});

    // Sequence 2: 11..18
    CHECK(db.global_to_local(11) == SeqLocation{2, 0});
    CHECK(db.global_to_local(15) == SeqLocation{2, 4});
    CHECK(db.global_to_local(18) == SeqLocation{2, 7});

    // Out of bounds
    CHECK_THROWS_AS(db.global_to_local(19), std::out_of_range);
    CHECK_THROWS_AS(db.global_to_local(100), std::out_of_range);
}

TEST_CASE("WordIndex: matches naive search for every k-mer", "[index][wordindex]") {
    const uint32_t k = 7;
    std::vector<SeqRecord> records;
    // Tiny hand-made database with overlapping and repeating k-mers
    records.push_back(SeqRecord{"seqA", "rec A", encode("ACGTACGTACGTACGT")});
    records.push_back(SeqRecord{"seqB", "rec B", encode("GCTAGCTAGCTAGCTA")});
    records.push_back(SeqRecord{"seqC", "rec C", encode("ACGTACGTTTTTTTTT")});

    Database db(records);
    WordIndex index(k, 0);
    index.build(db);

    // Naive search: for all possible 4^k k-mers, find positions manually
    const uint64_t num_kmers = 1ULL << (2 * k);

    for (uint64_t kmer = 0; kmer < num_kmers; ++kmer) {
        // Collect naive positions
        std::vector<uint32_t> expected_positions;
        for (size_t s = 0; s < db.num_sequences(); ++s) {
            std::span<const uint8_t> seq = db.sequence(s);
            if (seq.size() >= k) {
                for (size_t pos = 0; pos <= seq.size() - k; ++pos) {
                    auto packed_opt = pack_kmer(seq.subspan(pos, k), k);
                    if (packed_opt.has_value() && *packed_opt == kmer) {
                        expected_positions.push_back(db.seq_start(s) + static_cast<uint32_t>(pos));
                    }
                }
            }
        }

        std::span<const uint32_t> index_positions = index.lookup(kmer);
        REQUIRE(index_positions.size() == expected_positions.size());

        for (size_t i = 0; i < expected_positions.size(); ++i) {
            CHECK(index_positions[i] == expected_positions[i]);
        }
    }
}

TEST_CASE("WordIndex: boundary-crossing k-mers are absent", "[index][wordindex]") {
    const uint32_t k = 7;
    // Sequence 1 ends with "ACGT" and Sequence 2 starts with "TGCA"
    // The artificial boundary concatenation would be "...ACGTTGCA..."
    // Neither sequence contains the 7-mer "ACGTTGC" or "CGTTGCA"
    std::vector<SeqRecord> records;
    records.push_back(SeqRecord{"seq1", "", encode("AAAAACGT")}); // len 8
    records.push_back(SeqRecord{"seq2", "", encode("TGCAAAAA")}); // len 8

    Database db(records);
    WordIndex index(k, 0);
    index.build(db);

    // The boundary cross 7-mer: "ACGTTGC"
    auto boundary_kmer1 = pack_kmer(encode("ACGTTGC"), k);
    REQUIRE(boundary_kmer1.has_value());
    CHECK(index.lookup(*boundary_kmer1).empty());

    // The boundary cross 7-mer: "CGTTGCA"
    auto boundary_kmer2 = pack_kmer(encode("CGTTGCA"), k);
    REQUIRE(boundary_kmer2.has_value());
    CHECK(index.lookup(*boundary_kmer2).empty());
}

TEST_CASE("WordIndex: N-containing k-mers are absent", "[index][wordindex]") {
    const uint32_t k = 7;
    // Sequence contains N in the middle
    std::vector<SeqRecord> records;
    records.push_back(SeqRecord{"seq1", "", encode("AAAAAAANAAAAAAA")}); // 7 A's, N, 7 A's

    Database db(records);
    WordIndex index(k, 0);
    index.build(db);

    auto poly_a = pack_kmer(encode("AAAAAAA"), k);
    REQUIRE(poly_a.has_value());

    std::span<const uint32_t> hits = index.lookup(*poly_a);
    // Should have 2 occurrences: pos 0 (before N) and pos 8 (after N)
    REQUIRE(hits.size() == 2);
    CHECK(hits[0] == 0);
    CHECK(hits[1] == 8);

    // Total indexed k-mers in the entire database must be exactly 2
    CHECK(index.num_positions() == 2);
}

TEST_CASE("WordIndex: max-occurrence cap filtering", "[index][wordindex]") {
    const uint32_t k = 7;
    std::vector<SeqRecord> records;
    // Repeat "AAAAAAA" 10 times in seq1, and a unique 7-mer "ACGTACG" once in seq2
    std::string repeated;
    for (int i = 0; i < 16; ++i) {
        repeated += "A";
    } // 10 occurrences of 7-mer "AAAAAAA"
    records.push_back(SeqRecord{"seq1", "", encode(repeated)});
    records.push_back(SeqRecord{"seq2", "", encode("ACGTACG")});

    auto poly_a = *pack_kmer(encode("AAAAAAA"), k);
    auto unique_kmer = *pack_kmer(encode("ACGTACG"), k);

    SECTION("Without cap (max_occ = 0), all occurrences indexed") {
        WordIndex idx(k, 0);
        idx.build(Database(records));
        CHECK(idx.lookup(poly_a).size() == 10);
        CHECK(idx.lookup(unique_kmer).size() == 1);
    }

    SECTION("With cap (max_occ = 5), over-represented k-mer is dropped") {
        WordIndex idx(k, 5);
        idx.build(Database(records));
        // Poly-A appeared 10 > 5 times, so it must be dropped
        CHECK(idx.lookup(poly_a).empty());
        // Unique k-mer appeared 1 <= 5 times, so it is retained
        CHECK(idx.lookup(unique_kmer).size() == 1);
    }
}

TEST_CASE("WordIndex: word size range constraints (7..13)", "[index][wordindex]") {
    CHECK_THROWS_AS(WordIndex(6), std::invalid_argument);
    CHECK_THROWS_AS(WordIndex(14), std::invalid_argument);
    CHECK_THROWS_AS(WordIndex(17), std::invalid_argument);
    CHECK_NOTHROW(WordIndex(7));
    CHECK_NOTHROW(WordIndex(11));
    CHECK_NOTHROW(WordIndex(13));
}

TEST_CASE("Serialization: Database round trip", "[index][serialization]") {
    std::vector<SeqRecord> records;
    records.push_back(SeqRecord{"chr1", "Chromosome 1 description", encode("ACGTACGTNNACGT")});
    records.push_back(SeqRecord{"chr2", "Chromosome 2 description", encode("TTTTCCCCGGGGAAAA")});

    Database orig_db(records);

    std::stringstream ss;
    orig_db.save(ss);

    Database loaded_db;
    loaded_db.load(ss);

    CHECK(orig_db == loaded_db);
    CHECK(loaded_db.num_sequences() == 2);
    CHECK(loaded_db.total_length() == orig_db.total_length());
    CHECK(loaded_db.id(0) == "chr1");
    CHECK(loaded_db.id(1) == "chr2");
    CHECK(loaded_db.description(0) == "Chromosome 1 description");
    CHECK(loaded_db.description(1) == "Chromosome 2 description");
    CHECK(decode(loaded_db.sequence(0)) == "ACGTACGTNNACGT");
    CHECK(decode(loaded_db.sequence(1)) == "TTTTCCCCGGGGAAAA");
}

TEST_CASE("Serialization: WordIndex round trip", "[index][serialization]") {
    std::vector<SeqRecord> records;
    records.push_back(SeqRecord{"s1", "", encode("ACGTACGTACGTACGT")});
    records.push_back(SeqRecord{"s2", "", encode("GCTAGCTAGCTAGCTA")});

    Database db(records);
    WordIndex orig_idx(8, 0);
    orig_idx.build(db);

    std::stringstream ss;
    orig_idx.save(ss);

    WordIndex loaded_idx;
    loaded_idx.load(ss);

    CHECK(orig_idx == loaded_idx);
    CHECK(loaded_idx.k() == 8);
    CHECK(loaded_idx.num_positions() == orig_idx.num_positions());

    auto kmer = *pack_kmer(encode("ACGTACGT"), 8);
    CHECK(loaded_idx.lookup(kmer).size() == orig_idx.lookup(kmer).size());
}

TEST_CASE("Serialization: DatabaseIndex unified round trip and file I/O", "[index][serialization]") {
    std::vector<SeqRecord> records;
    records.push_back(SeqRecord{"gene1", "Human gene A", encode("ACGTACGTACGTACGT")});
    records.push_back(SeqRecord{"gene2", "Human gene B", encode("TTTTGGGGAAAACCCC")});

    DatabaseIndex orig_db_idx = DatabaseIndex::build_from_records(records, 7, 0);

    const std::filesystem::path temp_file = std::filesystem::temp_directory_path() / "test_blastcpp_db.bidx";
    orig_db_idx.save(temp_file);

    DatabaseIndex loaded_db_idx = DatabaseIndex::load(temp_file);

    CHECK(orig_db_idx == loaded_db_idx);
    CHECK(loaded_db_idx.database().num_sequences() == 2);
    CHECK(loaded_db_idx.index().k() == 7);

    // Verify lookup through loaded index
    auto kmer = *pack_kmer(encode("ACGTACG"), 7);
    auto hits = loaded_db_idx.lookup(kmer);
    REQUIRE_FALSE(hits.empty());

    SeqLocation loc = loaded_db_idx.global_to_local(hits[0]);
    CHECK(loc.seq_idx == 0);
    CHECK(loc.local_pos == 0);

    // Clean up temporary file
    std::filesystem::remove(temp_file);
}

TEST_CASE("Serialization: Rejects corrupted or mismatched magic/version", "[index][serialization]") {
    std::vector<SeqRecord> records{SeqRecord{"s", "", encode("AAAAAAA")}};
    DatabaseIndex db_idx = DatabaseIndex::build_from_records(records, 7, 0);

    std::stringstream ss;
    db_idx.save(ss);
    std::string binary_data = ss.str();

    SECTION("Invalid magic header throws runtime_error") {
        std::string bad_magic = binary_data;
        bad_magic[0] = 'X'; // Corrupt magic
        std::stringstream bad_stream(bad_magic);
        DatabaseIndex loaded;
        CHECK_THROWS_AS(loaded.load(bad_stream), std::runtime_error);
    }

    SECTION("Unsupported version throws runtime_error") {
        std::string bad_version = binary_data;
        bad_version[8] = static_cast<char>(99); // Corrupt version
        std::stringstream bad_stream(bad_version);
        DatabaseIndex loaded;
        CHECK_THROWS_AS(loaded.load(bad_stream), std::runtime_error);
    }

    SECTION("Truncated stream throws runtime_error") {
        std::string truncated = binary_data.substr(0, 16);
        std::stringstream bad_stream(truncated);
        DatabaseIndex loaded;
        CHECK_THROWS_AS(loaded.load(bad_stream), std::runtime_error);
    }
}
