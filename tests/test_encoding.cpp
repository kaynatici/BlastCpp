#include <catch2/catch_test_macros.hpp>
#include "blastcpp/types.hpp"
#include "blastcpp/encoding.hpp"

TEST_CASE("Trivial sanity check", "[sanity]") {
    REQUIRE(1 + 1 == 2);
}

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
        REQUIRE(encode_base('X') == CODE_N);
        REQUIRE(encode_base('-') == CODE_N);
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

    SECTION("Sequence roundtrip") {
        std::string raw = "ACGTNNTGCA";
        auto codes = encode_sequence(raw);
        REQUIRE(codes.size() == raw.size());
        REQUIRE(codes[0] == CODE_A);
        REQUIRE(codes[1] == CODE_C);
        REQUIRE(codes[2] == CODE_G);
        REQUIRE(codes[3] == CODE_T);
        REQUIRE(codes[4] == CODE_N);
        REQUIRE(codes[5] == CODE_N);

        std::string roundtrip = decode_sequence(codes);
        REQUIRE(roundtrip == raw);
    }

    SECTION("Reverse complement") {
        std::string raw = "AACGTT";
        auto codes = encode_sequence(raw);
        auto rc_codes = reverse_complement(codes);
        std::string rc_str = decode_sequence(rc_codes);
        REQUIRE(rc_str == "AACGTT"); // Palindrome

        std::string raw2 = "ACGTN";
        auto rc2_codes = reverse_complement(encode_sequence(raw2));
        REQUIRE(decode_sequence(rc2_codes) == "NACGT");
    }
}

TEST_CASE("SeqRecord and Hsp basic properties", "[types]") {
    using namespace blastcpp;

    SeqRecord rec;
    rec.id = "seq1";
    rec.description = "test sequence 1";
    rec.codes = encode_sequence("ACGT");

    REQUIRE(rec.id == "seq1");
    REQUIRE(rec.codes.size() == 4);

    Hsp hsp;
    hsp.query_start = 0;
    hsp.query_end = 4;
    hsp.subj_start = 10;
    hsp.subj_end = 14;
    hsp.score = 8;
    hsp.strand = Strand::Plus;
    hsp.identities = 4;

    REQUIRE(hsp.score == 8);
    REQUIRE(hsp.strand == Strand::Plus);
}
