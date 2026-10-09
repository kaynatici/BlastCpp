#include <catch2/catch_test_macros.hpp>
#include "blastcpp/gapped.hpp"
#include "blastcpp/encoding.hpp"
#include "blastcpp/index.hpp"
#include "blastcpp/extend.hpp"
#include "reference_sw.hpp"
#include <string>
#include <vector>
#include <random>
#include <algorithm>

using namespace blastcpp;
using namespace blastcpp::testing;

namespace {

// Helper to remove gaps from an aligned string
std::string remove_gaps(std::string_view aligned) {
    std::string s;
    for (char c : aligned) {
        if (c != '-') s.push_back(c);
    }
    return s;
}

} // anonymous namespace

TEST_CASE("Gapped alignment: Identical sequences", "[gapped]") {
    ScoringScheme scoring(2, -3, 5, 2);
    GappedOptions opts;
    opts.scoring = scoring;
    opts.band_width = 16;
    opts.flank = 50;

    std::string seq = "ATGCGATCGATCGATCGATCGATCGATCGATCGATCGATC";
    auto q_codes = encode(seq);
    auto s_codes = encode(seq);

    Hsp seed;
    seed.query_start = 10;
    seed.query_end = 25;
    seed.subj_start = 10;
    seed.subj_end = 25;
    seed.strand = Strand::Plus;

    auto result = align_gapped_banded(q_codes, s_codes, seed, opts);
    REQUIRE(result.has_value());

    CHECK(result->query_start == 0);
    CHECK(result->query_end == seq.size());
    CHECK(result->subj_start == 0);
    CHECK(result->subj_end == seq.size());
    CHECK(result->score == static_cast<int64_t>(seq.size() * scoring.match));
    CHECK(result->identities == seq.size());
    CHECK(result->mismatches == 0);
    CHECK(result->gaps == 0);
    CHECK(result->gap_opens == 0);
    CHECK(result->cigar == std::to_string(seq.size()) + "M");
    CHECK(result->midline == std::string(seq.size(), '|'));

    // Rescoring check
    REQUIRE(result->query_align.has_value());
    REQUIRE(result->subj_align.has_value());
    CHECK(score_alignment(*result->query_align, *result->subj_align, scoring) == result->score);
}

TEST_CASE("Gapped alignment: Hand-made cases with known gaps and exact CIGAR", "[gapped]") {
    ScoringScheme scoring(2, -3, 5, 2); // match=+2, mm=-3, open=5, ext=2
    GappedOptions opts;
    opts.scoring = scoring;
    opts.band_width = 32;
    opts.flank = 50;

    SECTION("Insertion in query / Deletion in subject (CIGAR with I)") {
        // Query has 20 bp match, 3 inserted bases 'TTT', 20 bp match
        // Subject has 20 bp match, (gap of 3), 20 bp match
        std::string left = "ACGTACGTACGTACGTACGA"; // 20 bp, ends in A (no T ambiguity)
        std::string right = "GCTAGCTAGCTAGCTAGCTA"; // 20 bp, starts in G
        std::string q_seq = left + "TTT" + right;
        std::string s_seq = left + right;

        auto q_codes = encode(q_seq);
        auto s_codes = encode(s_seq);

        Hsp seed;
        seed.query_start = 5;
        seed.query_end = 15;
        seed.subj_start = 5;
        seed.subj_end = 15;

        auto result = align_gapped_banded(q_codes, s_codes, seed, opts);
        REQUIRE(result.has_value());

        CHECK(result->cigar.value() == "20M3I20M");
        CHECK(result->identities == 40);
        CHECK(result->mismatches == 0);
        CHECK(result->gaps == 3);
        CHECK(result->gap_opens == 1);

        // Score: 40 matches * 2 - (5 + 3 * 2) = 80 - 11 = 69
        const int64_t expected_score = 40 * 2 - (5 + 3 * 2);
        CHECK(result->score == expected_score);

        // Check rescoring
        REQUIRE(result->query_align.has_value());
        REQUIRE(result->subj_align.has_value());
        CHECK(score_alignment(*result->query_align, *result->subj_align, scoring) == expected_score);

        // Check stripped coordinates
        CHECK(remove_gaps(*result->query_align) == q_seq.substr(result->query_start, result->query_end - result->query_start));
        CHECK(remove_gaps(*result->subj_align) == s_seq.substr(result->subj_start, result->subj_end - result->subj_start));
    }

    SECTION("Deletion in query / Insertion in subject (CIGAR with D)") {
        // Query has 15 bp match, (gap of 2), 15 bp match
        // Subject has 15 bp match, 2 inserted bases 'AA', 15 bp match
        std::string left = "TGCATGCATGCATGC"; // 15 bp
        std::string right = "CGATCGATCGATCGA"; // 15 bp
        std::string q_seq = left + right;
        std::string s_seq = left + "AA" + right;

        auto q_codes = encode(q_seq);
        auto s_codes = encode(s_seq);

        Hsp seed;
        seed.query_start = 5;
        seed.query_end = 12;
        seed.subj_start = 5;
        seed.subj_end = 12;

        auto result = align_gapped_banded(q_codes, s_codes, seed, opts);
        REQUIRE(result.has_value());

        CHECK(result->cigar == "15M2D15M");
        CHECK(result->identities == 30);
        CHECK(result->mismatches == 0);
        CHECK(result->gaps == 2);
        CHECK(result->gap_opens == 1);

        // Score: 30 matches * 2 - (5 + 2 * 2) = 60 - 9 = 51
        const int64_t expected_score = 30 * 2 - (5 + 2 * 2);
        CHECK(result->score == expected_score);
        CHECK(score_alignment(*result->query_align, *result->subj_align, scoring) == expected_score);

        CHECK(remove_gaps(*result->query_align) == q_seq.substr(result->query_start, result->query_end - result->query_start));
        CHECK(remove_gaps(*result->subj_align) == s_seq.substr(result->subj_start, result->subj_end - result->subj_start));
    }

    SECTION("Complex alignment with both insertion and deletion") {
        std::string q_seq = "ACGTACGTACGT" "AAA" "TGCATGCATGCA"     "GGGGGGGGGG";
        std::string s_seq = "ACGTACGTACGT"       "TGCATGCATGCA" "CC" "GGGGGGGGGG";

        auto q_codes = encode(q_seq);
        auto s_codes = encode(s_seq);

        Hsp seed;
        seed.query_start = 2;
        seed.query_end = 10;
        seed.subj_start = 2;
        seed.subj_end = 10;

        auto result = align_gapped_banded(q_codes, s_codes, seed, opts);
        REQUIRE(result.has_value());

        CHECK(result->cigar == "12M3I12M2D10M");
        CHECK(result->identities == 34);
        CHECK(result->gaps == 5);
        CHECK(result->gap_opens == 2);

        // Score: 34 * 2 - (5 + 3 * 2) - (5 + 2 * 2) = 68 - 11 - 9 = 48
        const int64_t expected_score = 34 * 2 - (5 + 3 * 2) - (5 + 2 * 2);
        CHECK(result->score == expected_score);
        CHECK(score_alignment(*result->query_align, *result->subj_align, scoring) == expected_score);
    }
}

TEST_CASE("Gapped alignment: Ambiguous N handling", "[gapped]") {
    ScoringScheme scoring(2, -3, 5, 2);
    GappedOptions opts;
    opts.scoring = scoring;
    opts.band_width = 16;
    opts.flank = 50;

    std::string q_seq = "ACGTACGTACGT" "N" "ACGTACGTACGT";
    std::string s_seq = "ACGTACGTACGT" "N" "ACGTACGTACGT";

    auto q_codes = encode(q_seq);
    auto s_codes = encode(s_seq);

    Hsp seed;
    seed.query_start = 0;
    seed.query_end = 12;
    seed.subj_start = 0;
    seed.subj_end = 12;

    auto result = align_gapped_banded(q_codes, s_codes, seed, opts);
    REQUIRE(result.has_value());

    // N vs N does NOT match: scores as mismatch
    CHECK(result->identities == 24);
    CHECK(result->mismatches == 1);
    CHECK(result->gaps == 0);
    // Score: 24 * 2 - 3 = 45
    CHECK(result->score == 24 * 2 - 3);
    CHECK(result->midline->at(12) == ' '); // Midline is space at N
    CHECK(score_alignment(*result->query_align, *result->subj_align, scoring) == result->score);
}

TEST_CASE("Gapped alignment: Unrelated sequences give no significant alignment", "[gapped]") {
    ScoringScheme scoring(2, -3, 5, 2);
    GappedOptions opts;
    opts.scoring = scoring;
    opts.min_score = 50; // Cutoff

    // Poly-A vs Poly-C
    std::string q_seq(60, 'A');
    std::string s_seq(60, 'C');

    auto q_codes = encode(q_seq);
    auto s_codes = encode(s_seq);

    Hsp seed;
    seed.query_start = 0;
    seed.query_end = 5;
    seed.subj_start = 0;
    seed.subj_end = 5;

    auto result = align_gapped_banded(q_codes, s_codes, seed, opts);
    CHECK_FALSE(result.has_value());
}

TEST_CASE("Gapped alignment: Overlap removal", "[gapped]") {
    std::vector<Hsp> hsps;

    // HSP 1: high score, query [0, 100), subj [0, 100), score 180
    Hsp h1;
    h1.subj_idx = 0;
    h1.query_start = 0;
    h1.query_end = 100;
    h1.subj_start = 0;
    h1.subj_end = 100;
    h1.score = 180;
    h1.strand = Strand::Plus;

    // HSP 2: subordinate overlapping HSP, query [10, 90), subj [10, 90), score 140
    Hsp h2;
    h2.subj_idx = 0;
    h2.query_start = 10;
    h2.query_end = 90;
    h2.subj_start = 10;
    h2.subj_end = 90;
    h2.score = 140;
    h2.strand = Strand::Plus;

    // HSP 3: non-overlapping distinct HSP on same subject, query [200, 300), subj [500, 600), score 160
    Hsp h3;
    h3.subj_idx = 0;
    h3.query_start = 200;
    h3.query_end = 300;
    h3.subj_start = 500;
    h3.subj_end = 600;
    h3.score = 160;
    h3.strand = Strand::Plus;

    // HSP 4: overlapping query with h1, but on Minus strand, query [0, 100), score 150
    Hsp h4;
    h4.subj_idx = 0;
    h4.query_start = 0;
    h4.query_end = 100;
    h4.subj_start = 0;
    h4.subj_end = 100;
    h4.score = 150;
    h4.strand = Strand::Minus;

    hsps = {h2, h1, h3, h4};

    remove_overlapping_hsps(hsps, 0.5);

    // h2 should be dropped (redundant with h1 on Plus strand)
    // h1, h3, h4 should be retained
    REQUIRE(hsps.size() == 3);
    CHECK(hsps[0].score == 180); // h1
    CHECK(hsps[1].score == 160); // h3
    CHECK(hsps[2].score == 150); // h4
}

TEST_CASE("Gapped alignment: 1000+ randomized pairs vs Reference SW", "[gapped][stress]") {
    ScoringScheme scoring(2, -3, 5, 2);
    const int32_t band_w = 32;
    GappedOptions opts;
    opts.scoring = scoring;
    opts.band_width = band_w;
    opts.flank = 200;

    std::mt19937_64 rng(12345);
    const char bases[] = {'A', 'C', 'G', 'T'};
    std::uniform_int_distribution<size_t> base_dist(0, 3);
    std::uniform_int_distribution<size_t> len_dist(40, 90);
    std::uniform_real_distribution<double> prob_dist(0.0, 1.0);

    const size_t num_trials = 1000;
    size_t matched_exact_reference = 0;

    for (size_t trial = 0; trial < num_trials; ++trial) {
        // Generate random root sequence
        const size_t root_len = len_dist(rng);
        std::string root;
        root.reserve(root_len);
        for (size_t i = 0; i < root_len; ++i) {
            root.push_back(bases[base_dist(rng)]);
        }

        // Mutate root into query and subject with small substitutions and indels (1-3 bp)
        std::string q_seq;
        std::string s_seq;

        for (char c : root) {
            double r = prob_dist(rng);
            if (r < 0.05) {
                // Insertion in query
                q_seq.push_back(bases[base_dist(rng)]);
                s_seq.push_back(c);
            } else if (r < 0.10) {
                // Deletion in query / Insertion in subject
                s_seq.push_back(c);
                s_seq.push_back(bases[base_dist(rng)]);
            } else if (r < 0.18) {
                // Substitution
                q_seq.push_back(bases[base_dist(rng)]);
                s_seq.push_back(c);
            } else {
                q_seq.push_back(c);
                s_seq.push_back(c);
            }
        }

        if (q_seq.empty() || s_seq.empty()) continue;

        auto q_codes = encode(q_seq);
        auto s_codes = encode(s_seq);

        // 1. Reference full SW
        auto ref_hsp = reference_smith_waterman(q_codes, s_codes, scoring);

        // 2. Banded SW
        auto banded_hsp = align_gapped_banded(q_codes, s_codes, opts);

        if (!ref_hsp.has_value()) {
            CHECK_FALSE(banded_hsp.has_value());
            continue;
        }

        REQUIRE(banded_hsp.has_value());

        // Validate traceback properties of banded alignment
        REQUIRE(banded_hsp->query_align.has_value());
        REQUIRE(banded_hsp->subj_align.has_value());

        // 1. Traceback strings re-score to reported score
        int64_t rescored = score_alignment(*banded_hsp->query_align, *banded_hsp->subj_align, scoring);
        CHECK(rescored == banded_hsp->score);

        // 2. Coordinates consistent with aligned strings after removing '-'
        std::string stripped_q = remove_gaps(*banded_hsp->query_align);
        std::string stripped_s = remove_gaps(*banded_hsp->subj_align);
        CHECK(stripped_q == q_seq.substr(banded_hsp->query_start, banded_hsp->query_end - banded_hsp->query_start));
        CHECK(stripped_s == s_seq.substr(banded_hsp->subj_start, banded_hsp->subj_end - banded_hsp->subj_start));

        // 3. Compare with reference full SW
        // Whenever optimal path stays within band W, banded score == reference SW score
        int64_t diag_diff = std::abs(
            static_cast<int64_t>(ref_hsp->subj_start) - static_cast<int64_t>(ref_hsp->query_start)
        );
        if (diag_diff <= band_w) {
            CHECK(banded_hsp->score == ref_hsp->score);
            ++matched_exact_reference;
        }
    }

    // Verify that the vast majority matched the reference SW exactly
    CHECK(matched_exact_reference > 950);
}

TEST_CASE("Gapped search pipeline end-to-end", "[gapped]") {
    const uint32_t k = 7;
    // Database with 2 target sequences containing insertions and deletions
    std::string s1_seq = "ACGTACGTACGTACGTACGA" "TTT" "GCTAGCTAGCTAGCTAGCTA"; // 43 bp
    std::string s2_seq = "TGCATGCATGCATGC"       "AA"  "CGATCGATCGATCGA";     // 32 bp

    Database db({
        SeqRecord{"s1", "target 1", encode(s1_seq)},
        SeqRecord{"s2", "target 2", encode(s2_seq)}
    });
    WordIndex index(k, 0);
    index.build(db);

    // Query containing homologous regions to both targets
    // Query matches s1 without "TTT" (i.e. s1 has insertion relative to query)
    std::string q_seq = "ACGTACGTACGTACGTACGA" "GCTAGCTAGCTAGCTAGCTA"; // 40 bp

    ExtensionOptions ungapped_opts;
    ungapped_opts.seeding.hit_rule = HitRule::SingleHit;
    ungapped_opts.min_score = 20;

    GappedOptions gapped_opts;
    gapped_opts.band_width = 32;
    gapped_opts.flank = 50;
    gapped_opts.min_score = 40;

    std::vector<Hsp> results = search_gapped(encode(q_seq), db, index, ungapped_opts, gapped_opts);

    REQUIRE_FALSE(results.empty());

    // Best HSP should be against s1 (subj_idx 0) spanning the full region with 1 gap in query
    bool found_s1_gapped = false;
    for (const auto& h : results) {
        if (h.subj_idx == 0) {
            found_s1_gapped = true;
            CHECK(h.cigar.value() == "20M3D20M");
            CHECK(h.identities == 40);
            CHECK(h.gaps == 3);
            CHECK(h.gap_opens == 1);
            CHECK(h.query_start == 0);
            CHECK(h.query_end == 40);
            CHECK(h.subj_start == 0);
            CHECK(h.subj_end == 43);
            CHECK(h.score == 40 * 2 - (5 + 3 * 2)); // 69
        }
    }
    CHECK(found_s1_gapped);
}

TEST_CASE("Gapped: Flank boundary evaluation on multi-indel synthetic 1200bp sequence", "[gapped][benchmark]") {
    // Deterministic synthetic sequence pair with seed 42
    std::mt19937_64 rng(42);
    const char bases[] = {'A', 'C', 'G', 'T'};

    std::string subject_str;
    subject_str.reserve(1200);
    for (size_t i = 0; i < 1200; ++i) {
        subject_str.push_back(bases[rng() % 4]);
    }

    struct Indel {
        size_t pos;
        bool is_ins;
        size_t len;
    };
    std::vector<Indel> indels = {
        {150, true, 4},
        {300, false, 3},
        {450, true, 4},
        {600, false, 4},
        {750, true, 3},
        {900, false, 5},
        {1050, true, 4}
    };

    std::string query_str;
    size_t s_pos = 0;
    size_t indel_idx = 0;

    while (s_pos < subject_str.size()) {
        if (indel_idx < indels.size() && s_pos == indels[indel_idx].pos) {
            const auto& ind = indels[indel_idx++];
            if (ind.is_ins) {
                for (size_t k = 0; k < ind.len; ++k) {
                    query_str.push_back(bases[rng() % 4]);
                }
                query_str.push_back(subject_str[s_pos++]);
            } else {
                s_pos += ind.len;
            }
        } else {
            char b = subject_str[s_pos++];
            if ((rng() % 100) < 3) {
                query_str.push_back(bases[(rng() % 3 + 1 + (b == 'A' ? 0 : b == 'C' ? 1 : b == 'G' ? 2 : 3)) % 4]);
            } else {
                query_str.push_back(b);
            }
        }
    }

    Database db({SeqRecord{"subj_1200", "", encode(subject_str)}});
    WordIndex index(11, 0);
    index.build(db);

    ExtensionOptions ungapped_opts;
    ungapped_opts.seeding.hit_rule = HitRule::SingleHit;
    ungapped_opts.min_score = 20;

    // 1. Search with default flank = 100 bp and band_width = 32
    GappedOptions gapped_opts_default;
    gapped_opts_default.band_width = 32;
    gapped_opts_default.flank = 100;
    gapped_opts_default.min_score = 40;

    std::vector<Hsp> default_hsps = search_gapped(encode(query_str), db, index, ungapped_opts, gapped_opts_default);

    // Filter major homologous HSPs along the main alignment axis (score > 300)
    std::vector<Hsp> major_hsps;
    for (const auto& h : default_hsps) {
        if (h.score >= 300) major_hsps.push_back(h);
    }

    // With dynamic flank expansion, all 7 indels are unified into 1 single full-length HSP matching Biopython (score 2108)
    REQUIRE(major_hsps.size() == 1);
    CHECK(major_hsps[0].query_start == 0);
    CHECK(major_hsps[0].subj_start == 0);
    CHECK(major_hsps[0].query_end == 1201);
    CHECK(major_hsps[0].subj_end == 1198);
    CHECK(major_hsps[0].score == 2108);

    // 2. Search with expanded flank = 1200 bp (covering the full sequence length)
    GappedOptions gapped_opts_wide;
    gapped_opts_wide.band_width = 32;
    gapped_opts_wide.flank = 1200;
    gapped_opts_wide.min_score = 40;

    std::vector<Hsp> wide_hsps = search_gapped(encode(query_str), db, index, ungapped_opts, gapped_opts_wide);

    // With sufficient flank, banded DP unites all 7 indels into a single full-length alignment matching NCBI BLAST+
    std::vector<Hsp> wide_major_hsps;
    for (const auto& h : wide_hsps) {
        if (h.score >= 300) wide_major_hsps.push_back(h);
    }
    REQUIRE(wide_major_hsps.size() == 1);
    CHECK(wide_major_hsps[0].query_start == 0);
    CHECK(wide_major_hsps[0].subj_start == 0);
    CHECK(wide_major_hsps[0].query_end >= 1200);
    CHECK(wide_major_hsps[0].subj_end >= 1195);
    CHECK(wide_major_hsps[0].score > 2000);
}

TEST_CASE("Gapped: Dynamic flank expansion on 3kb sequence with indels every 100bp", "[gapped][benchmark]") {
    std::mt19937_64 rng(12345);
    const char bases[] = {'A', 'C', 'G', 'T'};

    std::string subject_str;
    subject_str.reserve(3000);
    for (size_t i = 0; i < 3000; ++i) subject_str.push_back(bases[rng() % 4]);

    // Indels every ~100 bp (alternating insertion / deletion of 3 bp)
    std::vector<std::pair<size_t, int>> indels;
    for (size_t p = 100; p < 2900; p += 100) {
        indels.push_back({p, (rng() % 2 == 0) ? 3 : -3});
    }

    std::string query_str;
    size_t s_pos = 0;
    size_t indel_idx = 0;
    while (s_pos < subject_str.size()) {
        if (indel_idx < indels.size() && s_pos == indels[indel_idx].first) {
            int delta = indels[indel_idx].second;
            indel_idx++;
            if (delta > 0) {
                for (int k = 0; k < delta; ++k) query_str.push_back(bases[rng() % 4]);
                query_str.push_back(subject_str[s_pos++]);
            } else {
                s_pos += static_cast<size_t>(-delta);
            }
        } else {
            char b = subject_str[s_pos++];
            if ((rng() % 100) < 3) {
                query_str.push_back(bases[(rng() % 3 + 1 + (b == 'A' ? 0 : b == 'C' ? 1 : b == 'G' ? 2 : 3)) % 4]);
            } else {
                query_str.push_back(b);
            }
        }
    }

    Database db({SeqRecord{"subj_3000", "", encode(subject_str)}});
    WordIndex index(11, 0);
    index.build(db);

    ExtensionOptions ungapped_opts;
    ungapped_opts.seeding.hit_rule = HitRule::SingleHit;
    ungapped_opts.min_score = 20;

    // 1. Search with default dynamic options (max_flank = 1000)
    // Substantially unifies indels compared to fixed flank=100 (which produced 13 fragments)
    GappedOptions opts_default;
    opts_default.band_width = 32;
    opts_default.min_score = 40;

    auto hsps_default = search_gapped(encode(query_str), db, index, ungapped_opts, opts_default);
    std::vector<Hsp> major_default;
    for (const auto& h : hsps_default) {
        if (h.score >= 500) major_default.push_back(h);
    }
    // With max_flank=1000, 13 fragments are reduced down to 2 large overarching HSPs
    CHECK(major_default.size() <= 2);
    for (const auto& h : major_default) {
        CHECK(h.score > 3000);
    }

    // 2. Search with expanded max_flank = 2000 and max_expansions = 4
    GappedOptions opts_extended = opts_default;
    opts_extended.max_flank = 2000;
    opts_extended.max_expansions = 4;

    auto hsps_extended = search_gapped(encode(query_str), db, index, ungapped_opts, opts_extended);
    std::vector<Hsp> major_extended;
    for (const auto& h : hsps_extended) {
        if (h.score >= 500) major_extended.push_back(h);
    }
    REQUIRE(major_extended.size() == 1);
    CHECK(major_extended[0].query_start == 0);
    CHECK(major_extended[0].subj_start == 0);
    CHECK(major_extended[0].query_end == query_str.size());
    CHECK(major_extended[0].subj_end == subject_str.size());
    CHECK(major_extended[0].score > 5000);
}

TEST_CASE("Gapped: Regression test for planted 1500bp region with 3-5% divergence and indels", "[gapped][regression]") {
    // Deterministic random seed
    std::mt19937_64 rng(54321);
    const char bases[] = {'A', 'C', 'G', 'T'};

    // 1. Generate subject sequence of 2500 bp with 1500 bp homologous core [500..2000)
    std::string subject_str;
    subject_str.reserve(2500);
    for (size_t i = 0; i < 2500; ++i) {
        subject_str.push_back(bases[rng() % 4]);
    }

    const size_t truth_subj_start = 500;
    const size_t truth_subj_end = 2000;
    std::string core_target = subject_str.substr(truth_subj_start, truth_subj_end - truth_subj_start);

    // 2. Mutate core to create query with 3-5% divergence (substitutions + indels)
    struct Indel {
        size_t pos;
        bool is_ins;
        size_t len;
    };
    std::vector<Indel> indels = {
        {250, true, 3},   // +3 ins in query
        {550, false, 3},  // -3 del in query (relative to subject)
        {850, true, 2},   // +2 ins
        {1150, false, 2}, // -2 del
        {1350, true, 3}   // +3 ins
    };

    std::string query_str;
    size_t s_pos = 0;
    size_t indel_idx = 0;

    while (s_pos < core_target.size()) {
        if (indel_idx < indels.size() && s_pos == indels[indel_idx].pos) {
            const auto& ind = indels[indel_idx++];
            if (ind.is_ins) {
                for (size_t k = 0; k < ind.len; ++k) {
                    query_str.push_back(bases[rng() % 4]);
                }
                query_str.push_back(core_target[s_pos++]);
            } else {
                s_pos += ind.len;
            }
        } else {
            char b = core_target[s_pos++];
            // ~4% substitution rate
            if ((rng() % 100) < 4) {
                query_str.push_back(bases[(rng() % 3 + 1 + (b == 'A' ? 0 : b == 'C' ? 1 : b == 'G' ? 2 : 3)) % 4]);
            } else {
                query_str.push_back(b);
            }
        }
    }

    const size_t truth_query_start = 0;
    const size_t truth_query_end = query_str.size();

    // 3. Compute reference Smith-Waterman O(m*n) score
    ScoringScheme scoring(2, -3, 5, 2);
    auto q_codes = encode(query_str);
    auto s_codes = encode(subject_str);
    auto ref_hsp = reference_smith_waterman(q_codes, s_codes, scoring);

    REQUIRE(ref_hsp.has_value());
    REQUIRE(ref_hsp->score > 2000);

    // 4. Build database and index
    Database db({SeqRecord{"subj_target", "planted 1500bp core", s_codes}});
    WordIndex index(11, 0);
    index.build(db);

    ExtensionOptions ungapped_opts;
    ungapped_opts.seeding.hit_rule = HitRule::SingleHit;
    ungapped_opts.min_score = 20;

    // 5. Search with Dynamic Flank Expansion (new behavior)
    GappedOptions dynamic_opts;
    dynamic_opts.band_width = 32;
    dynamic_opts.flank = 100;
    dynamic_opts.max_flank = 2000;
    dynamic_opts.max_expansions = 4;
    dynamic_opts.min_score = 40;

    auto dynamic_hsps = search_gapped(q_codes, db, index, ungapped_opts, dynamic_opts);
    REQUIRE_FALSE(dynamic_hsps.empty());

    // Best HSP must recover the 1500 bp region end-to-end
    const auto& best_hsp = dynamic_hsps[0];
    CHECK(std::abs(static_cast<int64_t>(best_hsp.query_start) - static_cast<int64_t>(truth_query_start)) <= 5);
    CHECK(std::abs(static_cast<int64_t>(best_hsp.query_end) - static_cast<int64_t>(truth_query_end)) <= 5);
    CHECK(std::abs(static_cast<int64_t>(best_hsp.subj_start) - static_cast<int64_t>(truth_subj_start)) <= 5);
    CHECK(std::abs(static_cast<int64_t>(best_hsp.subj_end) - static_cast<int64_t>(truth_subj_end)) <= 5);

    // Score must be >= 98% of reference SW score
    CHECK(best_hsp.score >= static_cast<int64_t>(0.98 * ref_hsp->score));

    // 6. Search with Fixed Flank (old behavior: max_expansions = 0, flank = 100)
    GappedOptions fixed_opts;
    fixed_opts.band_width = 32;
    fixed_opts.flank = 100;
    fixed_opts.max_flank = 100;
    fixed_opts.max_expansions = 0;
    fixed_opts.min_score = 40;

    auto fixed_hsps = search_gapped(q_codes, db, index, ungapped_opts, fixed_opts);
    REQUIRE_FALSE(fixed_hsps.empty());
    const auto& fixed_hsp = fixed_hsps[0];

    // Under fixed flank = 100, the alignment is prematurely truncated at window boundary
    CHECK(fixed_hsp.score < best_hsp.score);
    CHECK((fixed_hsp.query_end - fixed_hsp.query_start) < (truth_query_end - 200));
}


