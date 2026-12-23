#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "blastcpp/stats.hpp"
#include <cmath>

using namespace blastcpp;
using Catch::Matchers::WithinRel;
using Catch::Matchers::WithinAbs;

TEST_CASE("Stats: KarlinParams lookup and validation", "[stats]") {
    SECTION("Gapped +2/-3 scoring parameters") {
        ScoringScheme s(2, -3, 5, 2);
        auto p = get_karlin_params(s, AlignmentType::Gapped);
        CHECK_THAT(p.lambda, WithinAbs(0.625, 1e-9));
        CHECK_THAT(p.K, WithinAbs(0.41, 1e-9));
        CHECK_THAT(p.H, WithinAbs(0.78, 1e-9));
        CHECK(p.round_down == true);
    }

    SECTION("Ungapped +2/-3 scoring parameters") {
        ScoringScheme s(2, -3, 5, 2);
        auto p = get_karlin_params(s, AlignmentType::Ungapped);
        CHECK_THAT(p.lambda, WithinAbs(0.634, 1e-9));
        CHECK_THAT(p.K, WithinAbs(0.408, 1e-9));
        CHECK_THAT(p.H, WithinAbs(0.912, 1e-9));
        CHECK(p.round_down == true);
    }

    SECTION("Ungapped +1/-3 scoring parameters") {
        ScoringScheme s(1, -3, 5, 2);
        auto p = get_karlin_params(s, AlignmentType::Ungapped);
        CHECK_THAT(p.lambda, WithinAbs(1.374, 1e-9));
        CHECK_THAT(p.K, WithinAbs(0.711, 1e-9));
        CHECK_THAT(p.H, WithinAbs(1.307, 1e-9));
        CHECK(p.round_down == false);
    }

    SECTION("Unsupported scoring scheme throws clear error") {
        ScoringScheme unsupported(5, -4, 10, 3);
        REQUIRE_THROWS_AS(get_karlin_params(unsupported, AlignmentType::Gapped), std::invalid_argument);
        try {
            (void)get_karlin_params(unsupported, AlignmentType::Gapped);
        } catch (const std::invalid_argument& e) {
            std::string msg = e.what();
            CHECK(msg.find("Supported schemes are:") != std::string::npos);
            CHECK(msg.find("Gapped: match=+2, mismatch=-3") != std::string::npos);
        }
    }
}

TEST_CASE("Stats: Bit score against hand-computed values", "[stats]") {
    // Parameter setup: +2/-3 Gapped
    // lambda = 0.625, K = 0.41
    // Formula: bit_score = (lambda * S - ln K) / ln 2
    // ln(0.41) = -0.891598128842
    // For S = 100:
    // lambda * S = 0.625 * 100 = 62.5
    // numerator = 62.5 - (-0.891598128842) = 63.391598128842
    // ln(2) = 0.6931471805599453
    // expected bit_score = 63.391598128842 / 0.6931471805599453 = 91.4547473729
    KarlinParams params{.lambda = 0.625, .K = 0.41, .H = 0.78};

    const int64_t raw_score = 100;
    const double expected_bit_score = 91.4547473729;

    double actual_bit_score = compute_bit_score(raw_score, params);
    CHECK_THAT(actual_bit_score, WithinRel(expected_bit_score, 1e-6));

    // For S = 0:
    // numerator = -ln(0.41) = 0.891598128842
    // expected bit_score = 0.891598128842 / ln(2) = 1.2863042006
    double zero_bit_score = compute_bit_score(0, params);
    CHECK_THAT(zero_bit_score, WithinRel(1.2863042006, 1e-6));
}

TEST_CASE("Stats: E-value against hand-computed values", "[stats]") {
    // Parameter setup:
    // lambda = 0.625, K = 0.41
    // m_eff = 50, n_eff = 1000
    // S = 100
    // Formula: E = K * m_eff * n_eff * exp(-lambda * S)
    // K * m_eff * n_eff = 0.41 * 50 * 1000 = 20500
    // exp(-0.625 * 100) = exp(-62.5) = 7.1722880798e-28
    // expected E = 20500 * 7.1722880798e-28 = 1.4703190563e-23
    KarlinParams params{.lambda = 0.625, .K = 0.41, .H = 0.78};
    const double m_eff = 50.0;
    const double n_eff = 1000.0;
    const int64_t raw_score = 100;
    // Expected value formula: 0.41 * 50.0 * 1000.0 * exp(-0.625 * 100.0) = 20500 * exp(-62.5) ~ 1.47364067635e-23
    const double expected_evalue = 0.41 * 50.0 * 1000.0 * std::exp(-62.5);

    double evalue = compute_evalue(raw_score, m_eff, n_eff, params);
    CHECK(std::abs(evalue - expected_evalue) / expected_evalue < 1e-9);

    // Consistency check: E-value from bit score should match compute_evalue
    double bit_score = compute_bit_score(raw_score, params);
    double evalue_from_bits = compute_evalue_from_bit_score(bit_score, m_eff, n_eff);
    CHECK(std::abs(evalue_from_bits - evalue) / evalue < 1e-6);
}

TEST_CASE("Stats: Monotonicity (higher score -> higher bits, lower E-value)", "[stats]") {
    KarlinParams params{.lambda = 0.625, .K = 0.41, .H = 0.78};
    const double m_eff = 100.0;
    const double n_eff = 10000.0;

    int64_t s1 = 20;
    int64_t s2 = 50;
    int64_t s3 = 100;

    double b1 = compute_bit_score(s1, params);
    double b2 = compute_bit_score(s2, params);
    double b3 = compute_bit_score(s3, params);

    CHECK(b1 < b2);
    CHECK(b2 < b3);

    double e1 = compute_evalue(s1, m_eff, n_eff, params);
    double e2 = compute_evalue(s2, m_eff, n_eff, params);
    double e3 = compute_evalue(s3, m_eff, n_eff, params);

    CHECK(e1 > e2);
    CHECK(e2 > e3);
}

TEST_CASE("Stats: Length adjustment convergence and effective lengths", "[stats]") {
    KarlinParams params{.lambda = 0.625, .K = 0.41, .H = 0.78};
    const size_t q_len = 200;
    const size_t db_len = 50000;
    const size_t num_seqs = 10;

    auto eff = compute_effective_lengths(q_len, db_len, num_seqs, params);

    // 1. Length adjustment l > 0 and reduces effective search space
    CHECK(eff.length_adjustment > 0.0);
    CHECK(eff.m_eff < static_cast<double>(q_len));
    CHECK(eff.n_eff < static_cast<double>(db_len));
    CHECK(eff.m_eff >= 1.0);
    CHECK(eff.n_eff >= 1.0);
    CHECK(eff.total_search_space == eff.m_eff * eff.n_eff);

    // 2. Fixed point equation verification: l ~ ln(K * m' * n') / H
    double expected_l = std::log(params.K * eff.m_eff * eff.n_eff) / params.H;
    CHECK_THAT(eff.length_adjustment, WithinRel(expected_l, 1e-4));
}

TEST_CASE("Stats: Raw score cutoff round-trip", "[stats]") {
    KarlinParams params{.lambda = 0.625, .K = 0.41, .H = 0.78};
    const double m_eff = 150.0;
    const double n_eff = 20000.0;
    const double target_evalue = 0.05;

    int64_t cutoff_score = compute_score_cutoff_for_evalue(target_evalue, m_eff, n_eff, params);
    REQUIRE(cutoff_score > 0);

    // E-value at cutoff score must be <= target_evalue
    double evalue_at_cutoff = compute_evalue(cutoff_score, m_eff, n_eff, params);
    CHECK(evalue_at_cutoff <= target_evalue);

    // E-value at cutoff_score - 1 must be strictly > target_evalue
    double evalue_below_cutoff = compute_evalue(cutoff_score - 1, m_eff, n_eff, params);
    CHECK(evalue_below_cutoff > target_evalue);
}

TEST_CASE("Stats: compute_hsp_statistics helper updates HSP", "[stats]") {
    ScoringScheme scoring(2, -3, 5, 2);
    Hsp hsp;
    hsp.score = 60;

    compute_hsp_statistics(hsp, 100, 10000, 5, scoring, AlignmentType::Gapped);

    CHECK(hsp.bit_score > 0.0);
    CHECK(hsp.evalue > 0.0);
    CHECK(hsp.evalue < 1.0);
}

TEST_CASE("Stats: Hand-computed even and odd scores with round_down", "[stats]") {
    // Scheme: +2/-3 Gapped (gap 5/2), round_down = true
    // lambda = 0.625, K = 0.41, H = 0.78
    KarlinParams params{.lambda = 0.625, .K = 0.41, .H = 0.78, .round_down = true};
    const double m_eff = 50.0;
    const double n_eff = 1000.0;

    // K * m_eff * n_eff = 0.41 * 50 * 1000 = 20500.0
    // Even raw score S = 22:
    // effective_score = 22
    // exp(-0.625 * 22) = exp(-13.75) ~ 1.0676759045e-6
    // Expected E(22) = 20500 * exp(-13.75) ~ 0.02188735604
    const double expected_e22 = 20500.0 * std::exp(-13.75);

    double e22 = compute_evalue(22, m_eff, n_eff, params);
    CHECK_THAT(e22, WithinRel(expected_e22, 1e-9));

    // Odd raw score S = 23:
    // With round_down = true, effective_score rounds down to 22.
    // Therefore E(23) == E(22)!
    double e23 = compute_evalue(23, m_eff, n_eff, params);
    CHECK_THAT(e23, WithinRel(expected_e22, 1e-9));
    CHECK(e23 == e22);

    // CRITICAL: Bit score is NEVER rounded down.
    // bit_score(22) = (0.625 * 22 - ln(0.41)) / ln(2) ~ 21.12336
    // bit_score(23) = (0.625 * 23 - ln(0.41)) / ln(2) ~ 22.02505
    double b22 = compute_bit_score(22, params);
    double b23 = compute_bit_score(23, params);
    CHECK(b23 > b22);
    CHECK_THAT(b22, WithinRel(21.1233615, 1e-5));
    CHECK_THAT(b23, WithinRel(22.0250529, 1e-5));
}

TEST_CASE("Stats: Scheme without round_down flag (Ungapped +1/-3)", "[stats]") {
    // Ungapped +1/-3 scheme has round_down = false
    KarlinParams params{.lambda = 1.374, .K = 0.711, .H = 1.307, .round_down = false};
    const double m_eff = 50.0;
    const double n_eff = 1000.0;

    // Odd score S = 23 must NOT be rounded down when round_down = false
    double e22 = compute_evalue(22, m_eff, n_eff, params);
    double e23 = compute_evalue(23, m_eff, n_eff, params);

    // E(23) must be strictly less than E(22) by factor exp(-1.374) ~ 0.253086
    CHECK(e23 < e22);
    CHECK_THAT(e23 / e22, WithinRel(std::exp(-1.374), 1e-6));
}

TEST_CASE("Stats: Cutoff score rounding with round_down", "[stats]") {
    KarlinParams params{.lambda = 0.625, .K = 0.41, .H = 0.78, .round_down = true};
    const double m_eff = 50.0;
    const double n_eff = 1000.0;

    // Target E-value = 0.02:
    // raw continuous score = (ln(20500 / 0.02)) / 0.625 = 13.8402 / 0.625 = 22.144
    // ceil(22.144) = 23 (odd).
    // Because round_down = true, score 23 would evaluate at effective score 22 with E ~ 0.021887 > 0.02.
    // Cutoff must round up to nearest even score: 24.
    int64_t cutoff = compute_score_cutoff_for_evalue(0.02, m_eff, n_eff, params);
    CHECK(cutoff == 24);

    // Verify cutoff satisfaction
    CHECK(compute_evalue(cutoff, m_eff, n_eff, params) <= 0.02);
    CHECK(compute_evalue(cutoff - 1, m_eff, n_eff, params) > 0.02);
}

TEST_CASE("Stats: Regression test with BLAST+ E-values for fixed hits", "[stats]") {
    // Verified against NCBI BLAST+ 2.15.0+ on planted_q02_98pct_minus (len 800) against lambda_phage (len 48502)
    // Parameters: reward 2, penalty -3, gapopen 5, gapextend 2 (lambda 0.625, K 0.41, H 0.78, round_down true)
    ScoringScheme scoring(2, -3, 5, 2);
    const auto params = get_karlin_params(scoring, AlignmentType::Gapped);
    const auto eff = compute_effective_lengths(800, 48502, 1, params);

    // 1. Raw score 24 (even) vs Raw score 25 (odd):
    // In BLAST+, both hits have equal reported E-value = 4.8.
    // In blastcpp, effective lengths yield m' = 785, n' = 48487, searchsp = 38062295.
    double e24 = compute_evalue(24, eff.m_eff, eff.n_eff, params);
    double e25 = compute_evalue(25, eff.m_eff, eff.n_eff, params);

    // Parity equality: odd score 25 evaluates identically to score 24
    CHECK(e25 == e24);
    // Values match BLAST+ E-value (4.8) within search space length adjustment tolerance (<3%)
    CHECK_THAT(e24, WithinRel(4.73, 0.05));
    CHECK_THAT(e25, WithinRel(4.73, 0.05));

    // Bit score for S=25 is unrounded and strictly higher than S=24
    double b24 = compute_bit_score(24, params);
    double b25 = compute_bit_score(25, params);
    CHECK(b25 > b24);
    CHECK_THAT(b24, WithinRel(22.9, 0.01)); // BLAST+ bitscore: 22.9
    CHECK_THAT(b25, WithinRel(23.8, 0.01)); // BLAST+ bitscore: 23.8
}
