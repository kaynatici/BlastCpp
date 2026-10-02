#include <catch2/catch_test_macros.hpp>
#include "blastcpp/fasta.hpp"
#include "blastcpp/encoding.hpp"
#include <sstream>
#include <filesystem>

TEST_CASE("FASTA parsing basic and multi-record", "[fasta]") {
    using namespace blastcpp;

    SECTION("Single record parsing") {
        std::string input =
            ">seq1 Human hemoglobin subunit\n"
            "ACTG\n"
            "TGCA\n";
        auto records = read_fasta(input);
        REQUIRE(records.size() == 1);
        REQUIRE(records[0].id == "seq1");
        REQUIRE(records[0].description == "Human hemoglobin subunit");
        REQUIRE(decode(records[0].codes) == "ACTGTGCA");
    }

    SECTION("Multi-record parsing") {
        std::string input =
            ">geneA first gene\n"
            "AAAA\n"
            ">geneB second gene with extra info\n"
            "CCCCGGGG\n"
            ">geneC\n"
            "TTTT\n";
        auto records = read_fasta(input);
        REQUIRE(records.size() == 3);

        REQUIRE(records[0].id == "geneA");
        REQUIRE(records[0].description == "first gene");
        REQUIRE(decode(records[0].codes) == "AAAA");

        REQUIRE(records[1].id == "geneB");
        REQUIRE(records[1].description == "second gene with extra info");
        REQUIRE(decode(records[1].codes) == "CCCCGGGG");

        REQUIRE(records[2].id == "geneC");
        REQUIRE(records[2].description.empty());
        REQUIRE(decode(records[2].codes) == "TTTT");
    }
}

TEST_CASE("FASTA whitespace, CRLF, and formatting variations", "[fasta]") {
    using namespace blastcpp;

    SECTION("Windows CRLF line endings") {
        std::string input =
            ">seq_crlf Windows line endings\r\n"
            "ACGT\r\n"
            "TGCA\r\n";
        auto records = read_fasta(input);
        REQUIRE(records.size() == 1);
        REQUIRE(records[0].id == "seq_crlf");
        REQUIRE(records[0].description == "Windows line endings");
        REQUIRE(decode(records[0].codes) == "ACGTTGCA");
    }

    SECTION("Blank lines before, between, and within sequences") {
        std::string input =
            "\n\r\n"
            "   \n"
            ">rec1\n"
            "ACGT\n"
            "\n"
            "TGCA\n"
            "\n\n"
            ">rec2 with spaces\n"
            "\n"
            "GGGG\n"
            "\n";
        auto records = read_fasta(input);
        REQUIRE(records.size() == 2);
        REQUIRE(records[0].id == "rec1");
        REQUIRE(decode(records[0].codes) == "ACGTTGCA");
        REQUIRE(records[1].id == "rec2");
        REQUIRE(decode(records[1].codes) == "GGGG");
    }

    SECTION("Lowercase sequence normalization") {
        std::string input =
            ">seq_lower\n"
            "acgtugca\n";
        auto records = read_fasta(input);
        REQUIRE(records.size() == 1);
        // Note: 'u'/'U' decodes to 'T'
        REQUIRE(decode(records[0].codes) == "ACGTTGCA");
    }

    SECTION("Gap '-' and stop codon '*' stripped") {
        std::string input =
            ">aligned_seq\n"
            "AC--GT**TG--CA*\n";
        auto records = read_fasta(input);
        REQUIRE(records.size() == 1);
        REQUIRE(decode(records[0].codes) == "ACGTTGCA");
    }

    SECTION("IUPAC ambiguity codes mapped to N") {
        std::string input =
            ">ambig_seq\n"
            "ACGRYSWKMBDHVNTG\n";
        auto records = read_fasta(input);
        REQUIRE(records.size() == 1);
        // ACG followed by 11 ambiguity codes all mapped to N, then TG
        REQUIRE(decode(records[0].codes) == "ACGNNNNNNNNNNNTG");
    }
}

TEST_CASE("FASTA error handling and validation", "[fasta][errors]") {
    using namespace blastcpp;

    SECTION("Empty input throws FastaError") {
        REQUIRE_THROWS_AS(read_fasta(""), FastaError);
        REQUIRE_THROWS_AS(read_fasta("   \n\t\n  \r\n"), FastaError);
    }

    SECTION("Content before initial header throws FastaError") {
        std::string input =
            "Illegal preamble text before header\n"
            ">seq1\n"
            "ACGT\n";
        REQUIRE_THROWS_AS(read_fasta(input), FastaError);
    }

    SECTION("Header without sequence identifier throws FastaError") {
        REQUIRE_THROWS_AS(read_fasta(">\nACGT\n"), FastaError);
        REQUIRE_THROWS_AS(read_fasta(">   \nACGT\n"), FastaError);
    }

    SECTION("Record with empty sequence throws FastaError") {
        std::string no_seq = ">seq1\n";
        REQUIRE_THROWS_AS(read_fasta(no_seq), FastaError);

        std::string middle_empty =
            ">seq1\n"
            ">seq2\n"
            "ACGT\n";
        REQUIRE_THROWS_AS(read_fasta(middle_empty), FastaError);

        std::string only_gaps =
            ">seq1\n"
            "--**--\n";
        REQUIRE_THROWS_AS(read_fasta(only_gaps), FastaError);
    }

    SECTION("Invalid non-alphabetic characters throw FastaError") {
        std::string with_digits =
            ">seq1\n"
            "ACGT123TGCA\n";
        REQUIRE_THROWS_AS(read_fasta(with_digits), FastaError);

        std::string with_punctuation =
            ">seq1\n"
            "ACGT@TGCA\n";
        REQUIRE_THROWS_AS(read_fasta(with_punctuation), FastaError);

        std::string with_exclamation =
            ">seq1\n"
            "ACGT!TGCA\n";
        REQUIRE_THROWS_AS(read_fasta(with_exclamation), FastaError);
    }
}

TEST_CASE("FASTA writer and file round-trip", "[fasta][writer]") {
    using namespace blastcpp;

    std::vector<SeqRecord> records;
    SeqRecord r1;
    r1.id = "seq1";
    r1.description = "first test record";
    // 130 characters: should wrap into 60 + 60 + 10
    std::string s1(60, 'A');
    std::string s2(60, 'C');
    std::string s3(10, 'G');
    r1.codes = encode(s1 + s2 + s3);

    SeqRecord r2;
    r2.id = "seq2";
    r2.description = "";
    r2.codes = encode("TGCA");

    records.push_back(r1);
    records.push_back(r2);

    SECTION("Default 60-character line wrapping") {
        std::ostringstream oss;
        write_fasta(records, oss, 60);
        std::string out = oss.str();

        std::string expected =
            ">seq1 first test record\n" +
            s1 + "\n" +
            s2 + "\n" +
            s3 + "\n" +
            ">seq2\n" +
            "TGCA\n";
        REQUIRE(out == expected);

        // Read it back and verify identical content
        auto parsed = read_fasta(out);
        REQUIRE(parsed.size() == 2);
        REQUIRE(parsed[0].id == "seq1");
        REQUIRE(parsed[0].description == "first test record");
        REQUIRE(parsed[0].codes == r1.codes);
        REQUIRE(parsed[1].id == "seq2");
        REQUIRE(parsed[1].description.empty());
        REQUIRE(parsed[1].codes == r2.codes);
    }

    SECTION("Unwrapped sequence lines (width = 0)") {
        std::ostringstream oss;
        write_fasta(records, oss, 0);
        std::string out = oss.str();

        std::string expected =
            ">seq1 first test record\n" +
            s1 + s2 + s3 + "\n" +
            ">seq2\n" +
            "TGCA\n";
        REQUIRE(out == expected);
    }

    SECTION("File I/O round-trip") {
        std::filesystem::path temp_path = std::filesystem::temp_directory_path() / "blastcpp_test_roundtrip.fasta";

        write_fasta_file(records, temp_path, 40);
        REQUIRE(std::filesystem::exists(temp_path));

        auto from_file = read_fasta_file(temp_path);
        REQUIRE(from_file.size() == 2);
        REQUIRE(from_file[0].id == r1.id);
        REQUIRE(from_file[0].description == r1.description);
        REQUIRE(from_file[0].codes == r1.codes);
        REQUIRE(from_file[1].id == r2.id);
        REQUIRE(from_file[1].description == r2.description);
        REQUIRE(from_file[1].codes == r2.codes);

        std::filesystem::remove(temp_path);
    }

    SECTION("Reading non-existent file throws FastaError") {
        std::filesystem::path fake_path = "non_existent_file_123456789.fasta";
        REQUIRE_THROWS_AS(read_fasta_file(fake_path), FastaError);
    }
}
