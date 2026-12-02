#include <catch2/catch_test_macros.hpp>
#include "blastcpp/extend.hpp"
#include "blastcpp/seed.hpp"
#include "blastcpp/index.hpp"
#include "blastcpp/encoding.hpp"
#include <string>
#include <vector>
#include <random>

using namespace blastcpp;

TEST_CASE("Ungapped X-drop: hand-made cases", "[extend]") {
    ScoringScheme scoring(2, -3, 5, 2); // match = +2, mismatch = -3
    const int32_t x_dropoff = 20;
    const uint32_t k = 7;

    SECTION("Perfect match extends to sequence boundaries") {
        // Query and subject are identical 50-bp sequences
        std::string seq = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC";
        auto q_codes = encode(seq);
        auto s_codes = encode(seq);

        // Seed at pos 20 (k=7)
        auto hsp_opt = extend_seed_ungapped(q_codes, s_codes, 20, 20, k, scoring, x_dropoff);
        REQUIRE(hsp_opt.has_value());

        CHECK(hsp_opt->query_start == 0);
        CHECK(hsp_opt->query_end == 50);
        CHECK(hsp_opt->subj_start == 0);
        CHECK(hsp_opt->subj_end == 50);
        CHECK(hsp_opt->score == 50 * 2); // 100
        CHECK(hsp_opt->identities == 50);
        CHECK(hsp_opt->mismatches == 0);
    }

    SECTION("Single mismatch inside is tolerated and recovered") {
        // Seed of 7 bp: "ACGTACG"
        // Left: 10 bp match
        // Right: 5 bp match, 1 mismatch ('A' vs 'C'), 10 bp match
        std::string q_left = "TTTTTTTTTT";
        std::string seed = "ACGTACG";
        std::string q_right = "GGGGGA" "CCCCCCCCCC";
        std::string s_right = "GGGGGC" "CCCCCCCCCC";

        std::string q_seq = q_left + seed + q_right;
        std::string s_seq = q_left + seed + s_right;

        auto q_codes = encode(q_seq);
        auto s_codes = encode(s_seq);

        const uint32_t q_pos = static_cast<uint32_t>(q_left.size());
        const uint32_t s_pos = static_cast<uint32_t>(q_left.size());

        auto hsp_opt = extend_seed_ungapped(q_codes, s_codes, q_pos, s_pos, k, scoring, x_dropoff);
        REQUIRE(hsp_opt.has_value());

        CHECK(hsp_opt->query_start == 0);
        CHECK(hsp_opt->query_end == q_seq.size());
        CHECK(hsp_opt->subj_start == 0);
        CHECK(hsp_opt->subj_end == s_seq.size());
        CHECK(hsp_opt->mismatches == 1);
        CHECK(hsp_opt->identities == q_seq.size() - 1);
        // Score: (total - 1)*2 - 3
        const int64_t expected_score = static_cast<int64_t>(q_seq.size() - 1) * 2 - 3;
        CHECK(hsp_opt->score == expected_score);
    }

    SECTION("Mismatch cluster triggers X-drop and stops extension") {
        // Seed of 7 bp: "ACGTACG"
        // Right: 4 matches, then 8 mismatches in a row (drop = 8 * 3 = 24 > 20)
        // Followed by more matches that should NOT be reached due to dropoff
        std::string seed = "ACGTACG";
        std::string q_right = "AAAA" "CCCCCCCC" "TTTTTTTTTTTTTTTT";
        std::string s_right = "AAAA" "GGGGGGGG" "TTTTTTTTTTTTTTTT";

        std::string q_seq = seed + q_right;
        std::string s_seq = seed + s_right;

        auto q_codes = encode(q_seq);
        auto s_codes = encode(s_seq);

        auto hsp_opt = extend_seed_ungapped(q_codes, s_codes, 0, 0, k, scoring, x_dropoff);
        REQUIRE(hsp_opt.has_value());

        // Alignment should end right after the 4 matches (length = 7 + 4 = 11)
        CHECK(hsp_opt->query_start == 0);
        CHECK(hsp_opt->query_end == 11);
        CHECK(hsp_opt->subj_start == 0);
        CHECK(hsp_opt->subj_end == 11);
        CHECK(hsp_opt->identities == 11);
        CHECK(hsp_opt->mismatches == 0);
        CHECK(hsp_opt->score == 11 * 2); // 22
    }

    SECTION("Ambiguous N base is treated as mismatch that never matches") {
        // Seed of 7 bp: "ACGTACG"
        // Right: 'N' in query vs 'A' in subject, followed by 5 matches
        std::string seed = "ACGTACG";
        std::string q_right = "N" "AAAAA";
        std::string s_right = "A" "AAAAA";

        std::string q_seq = seed + q_right;
        std::string s_seq = seed + s_right;

        auto q_codes = encode(q_seq);
        auto s_codes = encode(s_seq);

        auto hsp_opt = extend_seed_ungapped(q_codes, s_codes, 0, 0, k, scoring, x_dropoff);
        REQUIRE(hsp_opt.has_value());

        // Full extension should include N as 1 mismatch
        CHECK(hsp_opt->query_start == 0);
        CHECK(hsp_opt->query_end == q_seq.size());
        CHECK(hsp_opt->mismatches == 1);
        CHECK(hsp_opt->identities == q_seq.size() - 1);
        CHECK(hsp_opt->score == static_cast<int64_t>(q_seq.size() - 1) * 2 - 3);
    }
}

TEST_CASE("Search ungapped: seeds on the same diagonal produce one HSP", "[extend]") {
    const uint32_t k = 7;
    // 100-bp unique match has 94 overlapping 7-mers on diagonal 0
    std::string homo_seq = "GTGCACCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGG"; // 100 bp

    Database db({SeqRecord{"subj1", "target", encode(homo_seq)}});
    WordIndex index(k, 0);
    index.build(db);

    ExtensionOptions options;
    options.scoring = ScoringScheme(2, -3, 5, 2);
    options.seeding.hit_rule = HitRule::SingleHit;

    std::vector<Hsp> hsps = search_ungapped(encode(homo_seq), db, index, options);

    // Redundant seed filtering should produce exactly 1 HSP covering the full 100 bp
    REQUIRE(hsps.size() == 1);
    CHECK(hsps[0].query_start == 0);
    CHECK(hsps[0].query_end == 100);
    CHECK(hsps[0].subj_start == 0);
    CHECK(hsps[0].subj_end == 100);
    CHECK(hsps[0].identities == 100);
    CHECK(hsps[0].mismatches == 0);
    CHECK(hsps[0].score == 200);
}

TEST_CASE("Search ungapped: Two-hit rule suppresses isolated seed but keeps homolog", "[extend]") {
    const uint32_t k = 7;
    // Database with:
    // Subj 0: An isolated 7-mer match (no second hit on diagonal within window A = 40)
    // Subj 1: Two non-overlapping 7-mer matches within 25 bp on the same diagonal
    std::string subj0 = "TTTTTTTTTT" "ACGTACG" "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT";
    std::string subj1 = "AAAAAAAAAA" "ACGTACG" "GGGG" "ACGTACG" "AAAAAAAAAAAAAAAAAAAAAAAA";

    Database db({
        SeqRecord{"isolated", "", encode(subj0)},
        SeqRecord{"homolog", "", encode(subj1)}
    });
    WordIndex index(k, 0);
    index.build(db);

    // Query sequence with "ACGTACG" at pos 0 and pos 11 (distance 11 <= window 40)
    std::string query = "ACGTACG" "GGGG" "ACGTACG";

    SECTION("SingleHit rule extends both") {
        ExtensionOptions opts;
        opts.seeding.hit_rule = HitRule::SingleHit;
        std::vector<Hsp> hsps = search_ungapped(encode(query), db, index, opts);

        bool found_isolated = false;
        bool found_homolog = false;
        for (const auto& h : hsps) {
            if (h.subj_start == 10 && h.query_start == 0 && h.score == 14) found_isolated = true;
            if (h.identities == query.size()) found_homolog = true;
        }
        CHECK(found_isolated);
        CHECK(found_homolog);
    }

    SECTION("TwoHit rule suppresses isolated seed and retains homologous match") {
        ExtensionOptions opts;
        opts.seeding.hit_rule = HitRule::TwoHit;
        opts.seeding.window_a = 40;
        std::vector<Hsp> hsps = search_ungapped(encode(query), db, index, opts);

        // Only the homologous region on subj1 should be extended
        REQUIRE(hsps.size() == 1);
        CHECK(hsps[0].subj_start == 10);
        CHECK(hsps[0].query_start == 0);
        CHECK(hsps[0].query_end == query.size());
        CHECK(hsps[0].identities == query.size());
    }
}

TEST_CASE("Search ungapped: planted 200-bp exact copy in random 20-kb database", "[extend]") {
    const uint32_t k = 11;

    // Generate pseudo-random 20-kb background
    std::mt19937_64 rng(42);
    const char bases[] = {'A', 'C', 'G', 'T'};
    std::uniform_int_distribution<size_t> dist(0, 3);

    const size_t db_len = 20000;
    std::string db_seq(db_len, 'A');
    for (size_t i = 0; i < db_len; ++i) {
        db_seq[i] = bases[dist(rng)];
    }

    // Generate 200-bp planted query
    const size_t plant_len = 200;
    std::string query_seq(plant_len, 'A');
    for (size_t i = 0; i < plant_len; ++i) {
        query_seq[i] = bases[dist(rng)];
    }

    // Plant query at offset 5432
    const size_t plant_pos = 5432;
    for (size_t i = 0; i < plant_len; ++i) {
        db_seq[plant_pos + i] = query_seq[i];
    }

    Database db({SeqRecord{"genome", "20kb synthetic genome", encode(db_seq)}});
    WordIndex index(k, 0);
    index.build(db);

    ExtensionOptions options;
    options.scoring = ScoringScheme(2, -3, 5, 2);
    options.min_score = 50; // Cutoff

    std::vector<Hsp> hsps = search_ungapped(encode(query_seq), db, index, options);

    REQUIRE_FALSE(hsps.empty());

    // Find the planted HSP
    bool found_planted = false;
    for (const auto& h : hsps) {
        if (h.subj_start == plant_pos && h.subj_end == plant_pos + plant_len) {
            found_planted = true;
            CHECK(h.query_start == 0);
            CHECK(h.query_end == plant_len);
            CHECK(h.score == static_cast<int64_t>(plant_len * 2));
            CHECK(h.identities == plant_len);
            CHECK(h.mismatches == 0);
        }
    }

    CHECK(found_planted);
}

TEST_CASE("Search ungapped: min_score cutoff filter", "[extend]") {
    const uint32_t k = 7;
    std::string seq = "ACGTACG"; // 7 bp match -> score = 14
    Database db({SeqRecord{"s", "", encode(seq)}});
    WordIndex index(k, 0);
    index.build(db);

    SECTION("Score >= min_score is retained") {
        ExtensionOptions opts;
        opts.min_score = 14;
        std::vector<Hsp> hsps = search_ungapped(encode(seq), db, index, opts);
        CHECK(hsps.size() == 1);
    }

    SECTION("Score < min_score is discarded") {
        ExtensionOptions opts;
        opts.min_score = 15;
        std::vector<Hsp> hsps = search_ungapped(encode(seq), db, index, opts);
        CHECK(hsps.empty());
    }
}
