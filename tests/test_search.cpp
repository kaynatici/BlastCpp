#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "blastcpp/search.hpp"
#include "blastcpp/output.hpp"
#include "blastcpp/encoding.hpp"
#include "blastcpp/index.hpp"
#include <nlohmann/json.hpp>
#include <string>
#include <vector>
#include <sstream>
#include <random>
#include <algorithm>

using namespace blastcpp;

namespace {

std::string generate_random_dna(size_t len, uint64_t seed) {
    std::mt19937_64 rng(seed);
    const char bases[] = {'A', 'C', 'G', 'T'};
    std::uniform_int_distribution<size_t> dist(0, 3);
    std::string seq;
    seq.reserve(len);
    for (size_t i = 0; i < len; ++i) {
        seq.push_back(bases[dist(rng)]);
    }
    return seq;
}

} // anonymous namespace

TEST_CASE("Search pipeline: End-to-end integration with planted Plus and Minus homologs", "[search]") {
    const uint32_t k = 11;

    // 1. Generate 50-kb random background across 3 database sequences
    std::string db_seq1 = generate_random_dna(20000, 101);
    std::string db_seq2 = generate_random_dna(20000, 202);
    std::string db_seq3 = generate_random_dna(10000, 303);

    // 2. Generate a 500-bp master homologous sequence
    const size_t homolog_len = 500;
    std::string master_homolog = generate_random_dna(homolog_len, 404);

    // 3. Mutate master homolog to create query (5% substitutions, 2 small indels)
    std::string query_seq = master_homolog;
    // 5% substitutions (25 bases)
    for (size_t i = 10; i < homolog_len; i += 20) {
        query_seq[i] = (query_seq[i] == 'A') ? 'T' : 'A';
    }
    // Plant a 2-bp deletion at pos 100 and a 3-bp insertion at pos 300
    query_seq.erase(100, 2);
    query_seq.insert(300, "GGG");

    // 4. Plant homolog on Plus strand in db_seq1 at offset 5000
    const size_t plus_plant_pos = 5000;
    for (size_t i = 0; i < homolog_len; ++i) {
        db_seq1[plus_plant_pos + i] = master_homolog[i];
    }

    // 5. Plant reverse-complement of homolog on db_seq2 at offset 8000
    const size_t minus_plant_pos = 8000;
    std::string rc_homolog = decode(reverse_complement(encode(master_homolog)));
    for (size_t i = 0; i < homolog_len; ++i) {
        db_seq2[minus_plant_pos + i] = rc_homolog[i];
    }

    // Build database and CSR index
    Database db({
        SeqRecord{"target_plus", "chromosome 1", encode(db_seq1)},
        SeqRecord{"target_minus", "chromosome 2", encode(db_seq2)},
        SeqRecord{"target_unrelated", "chromosome 3", encode(db_seq3)}
    });

    WordIndex index(k, 0);
    index.build(db);

    SeqRecord query_rec{"query_plant", "planted homolog", encode(query_seq)};

    SearchParams params;
    params.word_size = k;
    params.flank = 500;
    params.evalue_threshold = 1e-10;
    params.strand = StrandOption::Both;

    // Run search
    QueryResult result = search(db, index, query_rec, params);

    // Assert both targets are found
    REQUIRE(result.hits.size() >= 2);

    bool found_plus = false;
    bool found_minus = false;

    for (const auto& hit : result.hits) {
        if (hit.subj_id == "target_plus") {
            found_plus = true;
            REQUIRE_FALSE(hit.hsps.empty());
            const auto& hsp = hit.hsps.front();
            CHECK(hsp.strand == Strand::Plus);
            // Subject coordinates within a few bases of 5000
            CHECK(std::abs(static_cast<int64_t>(hsp.subj_start) - static_cast<int64_t>(plus_plant_pos)) <= 5);
            CHECK(std::abs(static_cast<int64_t>(hsp.subj_end) - static_cast<int64_t>(plus_plant_pos + homolog_len)) <= 5);
            CHECK(hit.percent_identity > 90.0);
            CHECK(hsp.evalue < 1e-50);
        } else if (hit.subj_id == "target_minus") {
            found_minus = true;
            REQUIRE_FALSE(hit.hsps.empty());
            const auto& hsp = hit.hsps.front();
            CHECK(hsp.strand == Strand::Minus);
            // Subject coordinates within a few bases of 8000
            CHECK(std::abs(static_cast<int64_t>(hsp.subj_start) - static_cast<int64_t>(minus_plant_pos)) <= 5);
            CHECK(std::abs(static_cast<int64_t>(hsp.subj_end) - static_cast<int64_t>(minus_plant_pos + homolog_len)) <= 5);
            CHECK(hit.percent_identity > 90.0);
            CHECK(hsp.evalue < 1e-50);
        }
    }

    CHECK(found_plus);
    CHECK(found_minus);

    // 6. Test unrelated random query returns nothing at E <= 1e-4
    std::string unrelated_seq = generate_random_dna(500, 9999);
    SeqRecord unrelated_rec{"unrelated_query", "no homolog", encode(unrelated_seq)};

    SearchParams strict_params = params;
    strict_params.evalue_threshold = 1e-4;
    QueryResult unrelated_result = search(db, index, unrelated_rec, strict_params);
    CHECK(unrelated_result.hits.empty());
}

TEST_CASE("Search output: outfmt 6 TSV formatting and Minus-strand coordinate convention", "[search][output]") {
    // Non-palindromic 20-bp query
    std::string q_plus = "GATTACAGATTACAGATTAC"; // 20 bp
    std::string q_rc = decode(reverse_complement(encode(q_plus)));

    Database db({
        SeqRecord{"chr1", "target 1", encode("AAAAAAAAAAAAAAAAAAAA" + q_plus + "GGGGGGGGGGGGGGGGGGGG")},
        SeqRecord{"chr2", "target 2", encode("TTTTTTTTTTTTTTTTTTTT" + q_rc   + "CCCCCCCCCCCCCCCCCCCC")}
    });
    WordIndex index(7, 0);
    index.build(db);

    SeqRecord q_rec{"test_query", "test desc", encode(q_plus)};

    SearchParams params;
    params.word_size = 7;
    params.evalue_threshold = 10.0;
    params.strand = StrandOption::Both;

    QueryResult result = search(db, index, q_rec, params);
    REQUIRE(result.hits.size() == 2);

    std::ostringstream oss;
    write_outfmt6(oss, result);
    std::string tsv = oss.str();

    std::istringstream iss(tsv);
    std::string line;
    size_t line_count = 0;

    while (std::getline(iss, line)) {
        if (line.empty()) continue;
        ++line_count;

        std::vector<std::string> tokens;
        std::istringstream line_ss(line);
        std::string token;
        while (std::getline(line_ss, token, '\t')) {
            tokens.push_back(token);
        }

        // Must have exactly 12 columns
        REQUIRE(tokens.size() == 12);
        CHECK(tokens[0] == "test_query");

        const size_t qstart = std::stoul(tokens[6]);
        const size_t qend = std::stoul(tokens[7]);
        const size_t sstart = std::stoul(tokens[8]);
        const size_t send = std::stoul(tokens[9]);

        // Query coordinates are always 5' to 3' (qstart < qend)
        CHECK(qstart < qend);

        if (tokens[1] == "chr1") {
            // Plus strand: sstart < send
            CHECK(sstart < send);
            CHECK(sstart == 21);
            CHECK(send == 40);
        } else if (tokens[1] == "chr2") {
            // Minus strand (reverse complement hit): sstart > send
            CHECK(sstart > send);
            CHECK(sstart == 40);
            CHECK(send == 21);
        }
    }

    CHECK(line_count == 2);
}

TEST_CASE("Search output: outfmt 0 pairwise report and JSON format", "[search][output]") {
    Database db({
        SeqRecord{"ref_seq", "Reference genome scaffold", encode("AACCGGTTAACCGGTTACGTACGTACGTACGTACGTTTGGAACCGGTT")}
    });
    WordIndex index(7, 0);
    index.build(db);

    SeqRecord q_rec{"qry01", "example query", encode("ACGTACGTACGTACGTACGT")};
    QueryResult result = search(db, index, q_rec);

    SECTION("outfmt 0 Pairwise Report") {
        std::ostringstream oss;
        write_outfmt0(oss, result, db);
        std::string text = oss.str();

        CHECK(text.find("Query= qry01 example query") != std::string::npos);
        CHECK(text.find("Database: 1 sequences") != std::string::npos);
        CHECK(text.find("> ref_seq Reference genome scaffold") != std::string::npos);
        CHECK(text.find("Score =") != std::string::npos);
        CHECK(text.find("Expect =") != std::string::npos);
        CHECK(text.find("Query  ") != std::string::npos);
        CHECK(text.find("Sbjct  ") != std::string::npos);
        CHECK(text.find("||||||||||||||||||||") != std::string::npos);
    }

    SECTION("JSON format") {
        std::ostringstream oss;
        write_json(oss, result);
        std::string json_str = oss.str();

        nlohmann::json j = nlohmann::json::parse(json_str);
        CHECK(j["query_id"] == "qry01");
        CHECK(j["query_length"] == 20);
        REQUIRE(j["hits"].is_array());
        REQUIRE_FALSE(j["hits"].empty());
        CHECK(j["hits"][0]["subject_id"] == "ref_seq");
        CHECK(j["hits"][0]["hsps"][0]["cigar"] == "20M");
    }
}
