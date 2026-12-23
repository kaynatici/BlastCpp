#include <catch2/catch_test_macros.hpp>
#include "blastcpp/seed.hpp"
#include "blastcpp/index.hpp"
#include "blastcpp/encoding.hpp"
#include <vector>

using namespace blastcpp;

TEST_CASE("ScoringScheme: validation and default parameters", "[seed][scoring]") {
    ScoringScheme default_scheme;
    CHECK(default_scheme.match == 2);
    CHECK(default_scheme.mismatch == -3);
    CHECK(default_scheme.gap_open == 5);
    CHECK(default_scheme.gap_extend == 2);
    CHECK_NOTHROW(default_scheme.validate());

    SECTION("Valid custom scoring parameters") {
        ScoringScheme custom(1, -2, 5, 2);
        CHECK(custom.match == 1);
        CHECK(custom.mismatch == -2);
        CHECK_NOTHROW(custom.validate());
    }

    SECTION("Invalid match reward (<= 0) throws invalid_argument") {
        CHECK_THROWS_AS(ScoringScheme(0, -3), std::invalid_argument);
        CHECK_THROWS_AS(ScoringScheme(-1, -3), std::invalid_argument);
    }

    SECTION("Invalid mismatch penalty (>= 0) throws invalid_argument") {
        CHECK_THROWS_AS(ScoringScheme(2, 0), std::invalid_argument);
        CHECK_THROWS_AS(ScoringScheme(2, 1), std::invalid_argument);
    }

    SECTION("Invalid gap penalties throw invalid_argument") {
        CHECK_THROWS_AS(ScoringScheme(2, -3, -1, 2), std::invalid_argument);
        CHECK_THROWS_AS(ScoringScheme(2, -3, 5, 0), std::invalid_argument);
    }
}

TEST_CASE("Seeding: hit finding and diagonal grouping", "[seed]") {
    const uint32_t k = 7;
    std::vector<SeqRecord> records;
    // Subject 0: "AAAAAACGTACG" (12 bp, "ACGTACG" at pos 5)
    // Subject 1: "TTTTTTTACGTACGTTTT" (18 bp, "ACGTACG" at pos 7)
    records.push_back(SeqRecord{"subj0", "", encode("AAAAAACGTACG")});
    records.push_back(SeqRecord{"subj1", "", encode("TTTTTTTACGTACGTTTT")});

    Database db(records);
    WordIndex index(k, 0);
    index.build(db);

    // Query contains "ACGTACG" (7-mer) at query position 3
    // In subj0: "ACGTACG" is at s_pos = 5. Diagonal = 5 - 3 = +2
    // In subj1: "ACGTACG" is at s_pos = 7. Diagonal = 7 - 3 = +4
    std::string query_seq = "CCCACGTACGGGG"; // 13 bp, "ACGTACG" at pos 3
    std::vector<uint8_t> query_codes = encode(query_seq);

    std::vector<SeedHit> hits = find_seed_hits(query_codes, db, index);

    REQUIRE(hits.size() == 2);

    // Hits must be sorted by (subj_idx, diagonal, q_pos)
    CHECK(hits[0].subj_idx == 0);
    CHECK(hits[0].diagonal == 2);
    CHECK(hits[0].q_pos == 3);
    CHECK(hits[0].s_pos == 5);

    CHECK(hits[1].subj_idx == 1);
    CHECK(hits[1].diagonal == 4);
    CHECK(hits[1].q_pos == 3);
    CHECK(hits[1].s_pos == 7);
}

TEST_CASE("Seeding: negative diagonal calculation", "[seed]") {
    const uint32_t k = 7;
    std::vector<SeqRecord> records;
    // Subject has "ACGTACG" at s_pos = 2
    records.push_back(SeqRecord{"subj", "", encode("TTACGTACGAAAA")});

    Database db(records);
    WordIndex index(k, 0);
    index.build(db);

    // Query has "ACGTACG" at q_pos = 10
    std::string query_seq = "CCCCCCCCCCACGTACG"; // 17 bp, "ACGTACG" at pos 10
    std::vector<uint8_t> query_codes = encode(query_seq);

    std::vector<SeedHit> hits = find_seed_hits(query_codes, db, index);
    REQUIRE(hits.size() == 1);

    // Diagonal: s_pos - q_pos = 2 - 10 = -8
    CHECK(hits[0].subj_idx == 0);
    CHECK(hits[0].diagonal == -8);
    CHECK(hits[0].q_pos == 10);
    CHECK(hits[0].s_pos == 2);
}

TEST_CASE("Seeding: empty or short queries produce no hits", "[seed]") {
    const uint32_t k = 7;
    Database db({SeqRecord{"s", "", encode("ACGTACGTACGT")}});
    WordIndex index(k, 0);
    index.build(db);

    CHECK(find_seed_hits(encode(""), db, index).empty());
    CHECK(find_seed_hits(encode("ACGT"), db, index).empty());
}
