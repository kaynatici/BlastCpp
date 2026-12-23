#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "blastcpp/dust.hpp"
#include "blastcpp/encoding.hpp"
#include <string>
#include <vector>

using namespace blastcpp;

TEST_CASE("DUST: complexity score computation", "[dust]") {
    SECTION("Short sequences (< 3 bp) produce score 0.0") {
        CHECK(dust_score("") == 0.0);
        CHECK(dust_score("A") == 0.0);
        CHECK(dust_score("AC") == 0.0);
    }

    SECTION("Homopolymer poly-A (64 bp) exceeds threshold 20") {
        std::string poly_a(64, 'A');
        double score = dust_score(poly_a);
        // Window length L=64: 62 'AAA' triplets. Pairs: 62*61/2 = 1891. Score: 10 * 1891 / 63 = 300.16
        CHECK(score > 20.0);
        CHECK_THAT(score, Catch::Matchers::WithinRel(300.1587, 0.01));
    }

    SECTION("Dinucleotide repeat (64 bp) exceeds threshold 20") {
        std::string dinuc;
        for (int i = 0; i < 32; ++i) {
            dinuc += "AC";
        }
        REQUIRE(dinuc.size() == 64);
        double score = dust_score(dinuc);
        // 31 ACA, 31 CAC. Pairs: 2 * (31*30/2) = 930. Score: 10 * 930 / 63 = 147.62
        CHECK(score > 20.0);
        CHECK_THAT(score, Catch::Matchers::WithinRel(147.619, 0.01));
    }

    SECTION("Trinucleotide repeat (63 bp) exceeds threshold 20") {
        std::string trinuc;
        for (int i = 0; i < 21; ++i) {
            trinuc += "CAG";
        }
        REQUIRE(trinuc.size() == 63);
        double score = dust_score(trinuc);
        CHECK(score > 20.0);
    }

    SECTION("Random/high-complexity DNA (64 bp) falls well below threshold 20") {
        // Diverse sequence with balanced, non-repetitive triplets
        std::string varied_seq = "ATGCGATCGGTACTAAGCTGGTTGCTGATCGGTCATTCGATCGAATCGCTAGCTAGCATCGATC";
        REQUIRE(varied_seq.size() == 64);

        double score = dust_score(varied_seq);
        CHECK(score < 20.0);
    }

    SECTION("Sequences with N bases ignore ambiguous triplets") {
        std::string seq_with_n(64, 'N');
        CHECK(dust_score(seq_with_n) == 0.0);
    }
}

TEST_CASE("DUST: low-complexity masking", "[dust]") {
    SECTION("Preserves high-complexity sequence while masking low-complexity region") {
        std::string flank5 = "GTGCACCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGG"; // 100 bp
        std::string poly_a(64, 'A');
        std::string flank3 = "TCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGGGGATCTGTCCACTCCTGATGCTGTTATGGGCAACCCTAAGGTGAAGGCTCATGGCAAGAAAGT"; // 100 bp

        std::string full_seq = flank5 + poly_a + flank3;
        std::vector<uint8_t> codes = encode(full_seq);

        std::vector<uint8_t> masked = dust_mask(codes, 64, 20.0);
        REQUIRE(masked.size() == codes.size());

        // Far 5' flank should remain unmasked (no CODE_N)
        for (size_t i = 0; i < 20; ++i) {
            CHECK(masked[i] == codes[i]);
            CHECK(masked[i] != CODE_N);
        }
        // Far 3' flank should remain unmasked (no CODE_N)
        for (size_t i = flank5.size() + poly_a.size() + 50; i < masked.size(); ++i) {
            CHECK(masked[i] == codes[i]);
            CHECK(masked[i] != CODE_N);
        }

        // Center poly-A window must be masked with CODE_N
        for (size_t i = flank5.size(); i < flank5.size() + poly_a.size(); ++i) {
            CHECK(masked[i] == CODE_N);
        }
    }

    SECTION("In-place masking on SeqRecord") {
        SeqRecord rec{
            "test_rec",
            "test description",
            encode(std::string(64, 'A'))
        };
        dust_mask_record(rec, 64, 20.0);
        for (uint8_t c : rec.codes) {
            CHECK(c == CODE_N);
        }
    }
}
