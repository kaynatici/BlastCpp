#include <catch2/catch_test_macros.hpp>
#include "blastcpp/types.hpp"
#include "blastcpp/encoding.hpp"
#include <random>
#include <string>
#include <vector>

namespace {

using namespace blastcpp;

std::vector<KmerEntry> naive_extract_kmers(std::span<const uint8_t> codes, uint32_t k) {
    std::vector<KmerEntry> out;
    if (codes.size() < k) {
        return out;
    }
    for (size_t i = 0; i + k <= codes.size(); ++i) {
        auto sub = codes.subspan(i, k);
        auto packed = pack_kmer(sub, k);
        if (packed.has_value()) {
            out.push_back(KmerEntry{i, *packed});
        }
    }
    return out;
}

} // namespace

TEST_CASE("Nucleotide encoding and decoding", "[encoding]") {
    using namespace blastcpp;

    SECTION("Single base encoding") {
        REQUIRE(encode_base('A') == CODE_A);
        REQUIRE(encode_base('a') == CODE_A);
        REQUIRE(encode_base('C') == CODE_C);
        REQUIRE(encode_base('c') == CODE_C);
        REQUIRE(encode_base('G') == CODE_G);
        REQUIRE(encode_base('g') == CODE_G);
        REQUIRE(encode_base('T') == CODE_T);
        REQUIRE(encode_base('t') == CODE_T);
        REQUIRE(encode_base('U') == CODE_T);
        REQUIRE(encode_base('u') == CODE_T);
        REQUIRE(encode_base('N') == CODE_N);
        REQUIRE(encode_base('n') == CODE_N);
        REQUIRE(encode_base('R') == CODE_N);
        REQUIRE(encode_base('Y') == CODE_N);
        REQUIRE(encode_base('S') == CODE_N);
        REQUIRE(encode_base('W') == CODE_N);
        REQUIRE(encode_base('K') == CODE_N);
        REQUIRE(encode_base('M') == CODE_N);
        REQUIRE(encode_base('B') == CODE_N);
        REQUIRE(encode_base('D') == CODE_N);
        REQUIRE(encode_base('H') == CODE_N);
        REQUIRE(encode_base('V') == CODE_N);
        REQUIRE(encode_base('-') == CODE_N);
        REQUIRE(encode_base('*') == CODE_N);
    }

    SECTION("Single base decoding") {
        REQUIRE(decode_base(CODE_A) == 'A');
        REQUIRE(decode_base(CODE_C) == 'C');
        REQUIRE(decode_base(CODE_G) == 'G');
        REQUIRE(decode_base(CODE_T) == 'T');
        REQUIRE(decode_base(CODE_N) == 'N');
    }

    SECTION("Complement base") {
        REQUIRE(complement_base(CODE_A) == CODE_T);
        REQUIRE(complement_base(CODE_T) == CODE_A);
        REQUIRE(complement_base(CODE_C) == CODE_G);
        REQUIRE(complement_base(CODE_G) == CODE_C);
        REQUIRE(complement_base(CODE_N) == CODE_N);
    }

    SECTION("Round-trip encode and decode") {
        std::string raw = "ACGTNNTGCA";
        auto codes = encode(raw);
        REQUIRE(codes.size() == raw.size());
        REQUIRE(decode(codes) == raw);
        REQUIRE(encode_sequence(raw) == codes);
        REQUIRE(decode_sequence(codes) == raw);
    }

    SECTION("Reverse complement of known sequences") {
        // Single bases
        REQUIRE(decode(reverse_complement(encode("A"))) == "T");
        REQUIRE(decode(reverse_complement(encode("C"))) == "G");
        REQUIRE(decode(reverse_complement(encode("G"))) == "C");
        REQUIRE(decode(reverse_complement(encode("T"))) == "A");
        REQUIRE(decode(reverse_complement(encode("N"))) == "N");

        // Palindrome
        REQUIRE(decode(reverse_complement(encode("AACGTT"))) == "AACGTT");

        // Known asymmetric sequence
        REQUIRE(decode(reverse_complement(encode("AAAAGGG"))) == "CCCTTTT");
        REQUIRE(decode(reverse_complement(encode("ACGTN"))) == "NACGT");
        REQUIRE(decode(reverse_complement(encode("TGCA"))) == "TGCA");
        REQUIRE(decode(reverse_complement(encode("GATTACA"))) == "TGTAATC");
    }

    SECTION("Double reverse complement is identity: revcomp(revcomp(x)) == x") {
        std::vector<std::string> test_seqs = {
            "",
            "A",
            "C",
            "G",
            "T",
            "N",
            "ACGT",
            "CGTANNACGT",
            "NNNNNNNN",
            "GATTACAGATTACAACGTNNACGT",
            "CGCGCGATATATNNNNAAAA"
        };

        for (const auto& s : test_seqs) {
            auto codes = encode(s);
            auto rc = reverse_complement(codes);
            auto rc_rc = reverse_complement(rc);
            REQUIRE(rc_rc == codes);
            REQUIRE(decode(rc_rc) == s);
        }
    }
}

TEST_CASE("K-mer 2-bit packing hand-calculated values", "[kmer]") {
    using namespace blastcpp;

    SECTION("k=4 hand-calculated values") {
        // A=00, C=01, G=10, T=11
        // "AAAA" -> 0b00000000 = 0
        auto kmer_aaaa = pack_kmer(encode("AAAA"), 4);
        REQUIRE(kmer_aaaa.has_value());
        REQUIRE(*kmer_aaaa == 0ULL);

        // "AAAC" -> 0b00000001 = 1
        auto kmer_aaac = pack_kmer(encode("AAAC"), 4);
        REQUIRE(kmer_aaac.has_value());
        REQUIRE(*kmer_aaac == 1ULL);

        // "ACGT" -> 0b00011011 = 27
        auto kmer_acgt = pack_kmer(encode("ACGT"), 4);
        REQUIRE(kmer_acgt.has_value());
        REQUIRE(*kmer_acgt == 27ULL);

        // "TGCA" -> 0b11100100 = 3*64 + 2*16 + 1*4 + 0 = 228
        auto kmer_tgca = pack_kmer(encode("TGCA"), 4);
        REQUIRE(kmer_tgca.has_value());
        REQUIRE(*kmer_tgca == 228ULL);

        // "TTTT" -> 0b11111111 = 255
        auto kmer_tttt = pack_kmer(encode("TTTT"), 4);
        REQUIRE(kmer_tttt.has_value());
        REQUIRE(*kmer_tttt == 255ULL);

        // Sequences with N must return nullopt
        REQUIRE_FALSE(pack_kmer(encode("AANG"), 4).has_value());
        REQUIRE_FALSE(pack_kmer(encode("NAAA"), 4).has_value());
        REQUIRE_FALSE(pack_kmer(encode("AAAN"), 4).has_value());
        REQUIRE_FALSE(pack_kmer(encode("NNNN"), 4).has_value());
    }

    SECTION("k=5 and k=6 hand-calculated values") {
        // "ACGTA" -> (27 << 2) | 0 = 108
        auto kmer_acgta = pack_kmer(encode("ACGTA"), 5);
        REQUIRE(kmer_acgta.has_value());
        REQUIRE(*kmer_acgta == 108ULL);

        // "ACGTG" -> (27 << 2) | 2 = 110
        auto kmer_acgtg = pack_kmer(encode("ACGTG"), 5);
        REQUIRE(kmer_acgtg.has_value());
        REQUIRE(*kmer_acgtg == 110ULL);

        // "ACGTAC" -> (108 << 2) | 1 = 433
        auto kmer_acgtac = pack_kmer(encode("ACGTAC"), 6);
        REQUIRE(kmer_acgtac.has_value());
        REQUIRE(*kmer_acgtac == 433ULL);
    }

    SECTION("k bounds and validation (4 <= k <= 31)") {
        auto codes = encode("ACGTACGT");
        REQUIRE_THROWS_AS(pack_kmer(codes, 3), std::invalid_argument);
        REQUIRE_THROWS_AS(pack_kmer(codes, 0), std::invalid_argument);
        REQUIRE_THROWS_AS(pack_kmer(codes, 32), std::invalid_argument);
        REQUIRE_THROWS_AS(pack_kmer(codes, 50), std::invalid_argument);

        REQUIRE_THROWS_AS(extract_kmers(codes, 3), std::invalid_argument);
        REQUIRE_THROWS_AS(extract_kmers(codes, 32), std::invalid_argument);

        // k=31 is the maximum allowed
        std::string s31(31, 'A');
        auto kmer31 = pack_kmer(encode(s31), 31);
        REQUIRE(kmer31.has_value());
        REQUIRE(*kmer31 == 0ULL);
    }

    SECTION("Sequence shorter than k returns nullopt") {
        auto short_codes = encode("ACG");
        REQUIRE_FALSE(pack_kmer(short_codes, 4).has_value());
        REQUIRE(extract_kmers(short_codes, 4).empty());
    }
}

TEST_CASE("Rolling k-mer matches naive implementation", "[kmer][rolling]") {
    using namespace blastcpp;

    std::vector<uint32_t> test_k_values = {4, 5, 7, 11, 16, 28, 31};

    SECTION("Predefined edge cases") {
        std::vector<std::string> sequences = {
            "ACGTACGTACGT",
            "ACGTNNACGT",
            "NNNNACGT",
            "ACGTNNNN",
            "NNNNNNNN",
            "ACGT",
            "A",
            "ACGTNACGTNACGT",
            "ACGTACGTNNNNNNNNACGTACGT",
            "TGCATGCAACGTACGTTGCATGCA"
        };

        for (uint32_t k : test_k_values) {
            for (const auto& s : sequences) {
                auto codes = encode(s);
                auto expected = naive_extract_kmers(codes, k);
                auto actual = extract_kmers(codes, k);
                REQUIRE(actual == expected);
            }
        }
    }

    SECTION("Random sequences with various N frequencies") {
        std::mt19937_64 rng(1337);
        const char alphabet[] = {'A', 'C', 'G', 'T', 'N'};
        std::discrete_distribution<size_t> dist({30, 30, 30, 30, 10}); // ~7.7% N's

        for (int trial = 0; trial < 20; ++trial) {
            std::string random_seq;
            random_seq.reserve(300);
            for (size_t i = 0; i < 300; ++i) {
                random_seq.push_back(alphabet[dist(rng)]);
            }

            auto codes = encode(random_seq);

            for (uint32_t k : {4, 6, 11, 21, 31}) {
                auto expected = naive_extract_kmers(codes, k);
                auto actual = extract_kmers(codes, k);

                REQUIRE(actual.size() == expected.size());
                REQUIRE(actual == expected);
            }
        }
    }

    SECTION("Callback visitor interface (for_each_kmer)") {
        auto codes = encode("ACGTACGT");
        std::vector<KmerEntry> collected;
        for_each_kmer(codes, 4, [&](size_t pos, uint64_t kmer) {
            collected.push_back(KmerEntry{pos, kmer});
        });

        auto direct = extract_kmers(codes, 4);
        REQUIRE(collected == direct);
    }
}
