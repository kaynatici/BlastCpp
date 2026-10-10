#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "blastcpp/search.hpp"
#include "blastcpp/output.hpp"
#include "blastcpp/encoding.hpp"
#include "blastcpp/index.hpp"
#include <string>
#include <vector>
#include <sstream>
#include <random>
#include <filesystem>
#include <fstream>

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

TEST_CASE("Part 12b: Database alias (.nal) serialization and parsing", "[part12b][alias]") {
    const std::filesystem::path temp_dir = std::filesystem::temp_directory_path() / "blastcpp_alias_test";
    std::filesystem::create_directories(temp_dir);

    DatabaseAlias orig_alias;
    orig_alias.title = "test_alias_db";
    orig_alias.volume_paths = {
        temp_dir / "vol_00.bidx",
        temp_dir / "vol_01.bidx",
        temp_dir / "vol_02.bidx"
    };
    orig_alias.total_length = 123456789ULL;
    orig_alias.num_sequences = 42;

    const std::filesystem::path nal_path = temp_dir / "test_alias_db.nal";
    write_database_alias(nal_path, orig_alias);

    auto parsed_alias_opt = read_database_alias(nal_path);
    REQUIRE(parsed_alias_opt.has_value());

    const auto& parsed = *parsed_alias_opt;
    CHECK(parsed.title == orig_alias.title);
    CHECK(parsed.total_length == orig_alias.total_length);
    CHECK(parsed.num_sequences == orig_alias.num_sequences);
    REQUIRE(parsed.volume_paths.size() == 3);
    CHECK(parsed.volume_paths[0] == temp_dir / "vol_00.bidx");
    CHECK(parsed.volume_paths[1] == temp_dir / "vol_01.bidx");
    CHECK(parsed.volume_paths[2] == temp_dir / "vol_02.bidx");

    std::filesystem::remove_all(temp_dir);
}

TEST_CASE("Part 12b: Multi-volume vs single-volume search produces identical hits and global statistics", "[part12b][multivol]") {
    const uint32_t k = 11;

    // 1. Generate 3 database sequences
    std::string s1 = generate_random_dna(15000, 101);
    std::string s2 = generate_random_dna(15000, 102);
    std::string s3 = generate_random_dna(15000, 103);

    // Plant a homolog in s1 and s3
    std::string homolog = generate_random_dna(400, 777);
    s1.replace(2000, homolog.size(), homolog);
    s3.replace(5000, homolog.size(), homolog);

    std::vector<SeqRecord> all_records = {
        SeqRecord{"subj1", "Subject 1", encode(s1)},
        SeqRecord{"subj2", "Subject 2", encode(s2)},
        SeqRecord{"subj3", "Subject 3", encode(s3)}
    };

    // Single-volume index
    DatabaseIndex single_idx = DatabaseIndex::build_from_records(all_records, k);

    // Multi-volume index: vol0 has subj1 & subj2, vol1 has subj3
    std::vector<SeqRecord> vol0_records = {
        SeqRecord{"subj1", "Subject 1", encode(s1)},
        SeqRecord{"subj2", "Subject 2", encode(s2)}
    };
    std::vector<SeqRecord> vol1_records = {
        SeqRecord{"subj3", "Subject 3", encode(s3)}
    };

    DatabaseIndex vol0_idx = DatabaseIndex::build_from_records(vol0_records, k);
    DatabaseIndex vol1_idx = DatabaseIndex::build_from_records(vol1_records, k);

    std::vector<DatabaseIndex> volumes;
    volumes.push_back(std::move(vol0_idx));
    volumes.push_back(std::move(vol1_idx));

    const uint64_t total_bases = s1.size() + s2.size() + s3.size();
    DatabaseIndex multi_idx(std::move(volumes), total_bases, 3);

    REQUIRE(multi_idx.is_multi_volume());
    REQUIRE(multi_idx.total_length() == single_idx.total_length());
    REQUIRE(multi_idx.num_sequences() == single_idx.num_sequences());

    // Query sequence is the homolog with 2 substitutions
    std::string q_str = homolog;
    q_str[50] = (q_str[50] == 'A') ? 'T' : 'A';
    q_str[150] = (q_str[150] == 'C') ? 'G' : 'C';

    SeqRecord query{"q1", "Homolog Query", encode(q_str)};

    SearchParams params;
    params.scoring = ScoringScheme{2, -3, 5, 2};
    params.evalue_threshold = 10.0;

    // Search both single and multi-volume
    QueryResult res_single = search(single_idx, query, params);
    QueryResult res_multi = search(multi_idx, query, params);

    REQUIRE(res_single.hits.size() == res_multi.hits.size());
    REQUIRE(res_single.hits.size() >= 2);

    for (size_t i = 0; i < res_single.hits.size(); ++i) {
        const auto& hs = res_single.hits[i];
        const auto& hm = res_multi.hits[i];

        CHECK(hs.subj_id == hm.subj_id);
        CHECK_THAT(hs.lowest_evalue, Catch::Matchers::WithinRel(hm.lowest_evalue, 1e-9));
        CHECK_THAT(hs.best_bit_score, Catch::Matchers::WithinRel(hm.best_bit_score, 1e-9));
        CHECK(hs.total_score == hm.total_score);
        CHECK(hs.hsps.size() == hm.hsps.size());

        for (size_t j = 0; j < hs.hsps.size(); ++j) {
            CHECK(hs.hsps[j].query_start == hm.hsps[j].query_start);
            CHECK(hs.hsps[j].query_end == hm.hsps[j].query_end);
            CHECK(hs.hsps[j].subj_start == hm.hsps[j].subj_start);
            CHECK(hs.hsps[j].subj_end == hm.hsps[j].subj_end);
            CHECK(hs.hsps[j].score == hm.hsps[j].score);
            CHECK_THAT(hs.hsps[j].bit_score, Catch::Matchers::WithinRel(hm.hsps[j].bit_score, 1e-9));
            CHECK_THAT(hs.hsps[j].evalue, Catch::Matchers::WithinRel(hm.hsps[j].evalue, 1e-9));
        }
    }
}

TEST_CASE("Part 12b: Single vs multi-thread search produces byte-identical output", "[part12b][threads]") {
    const uint32_t k = 11;

    std::string s1 = generate_random_dna(12000, 201);
    std::string s2 = generate_random_dna(12000, 202);
    std::string homolog1 = generate_random_dna(300, 301);
    std::string homolog2 = generate_random_dna(300, 302);
    s1.replace(1000, homolog1.size(), homolog1);
    s2.replace(2000, homolog2.size(), homolog2);

    std::vector<SeqRecord> records = {
        SeqRecord{"subj1", "Subject 1", encode(s1)},
        SeqRecord{"subj2", "Subject 2", encode(s2)}
    };

    DatabaseIndex db_idx = DatabaseIndex::build_from_records(records, k);

    std::vector<SeqRecord> queries = {
        SeqRecord{"q1", "Query 1", encode(homolog1)},
        SeqRecord{"q2", "Query 2", encode(homolog2)},
        SeqRecord{"q3_nomatch", "Query 3 No Match", encode(generate_random_dna(300, 999))}
    };

    SearchParams params_t1;
    params_t1.num_threads = 1;

    SearchParams params_t4;
    params_t4.num_threads = 4;

    auto results_t1 = search_all(db_idx, queries, params_t1);
    auto results_t4 = search_all(db_idx, queries, params_t4);

    std::string tsv_t1 = format_outfmt6(results_t1);
    std::string tsv_t4 = format_outfmt6(results_t4);

    CHECK(tsv_t1 == tsv_t4);
    CHECK(!tsv_t1.empty());
}

TEST_CASE("Part 12b: Memory-mapped index loading consistency", "[part12b][mmap]") {
    const std::filesystem::path temp_dir = std::filesystem::temp_directory_path() / "blastcpp_mmap_test";
    std::filesystem::create_directories(temp_dir);

    const uint32_t k = 11;
    std::string s1 = generate_random_dna(5000, 401);
    std::string s2 = generate_random_dna(6000, 402);

    std::vector<SeqRecord> records = {
        SeqRecord{"chr1", "Chromosome 1", encode(s1)},
        SeqRecord{"chr2", "Chromosome 2", encode(s2)}
    };

    DatabaseIndex orig_idx = DatabaseIndex::build_from_records(records, k);
    const std::filesystem::path bidx_path = temp_dir / "test_mmap.bidx";
    orig_idx.save(bidx_path);

    // Stream load (use_mmap = false)
    DatabaseIndex stream_idx = DatabaseIndex::load(bidx_path, false);

    // Mmap load (load_mmap)
    DatabaseIndex mmap_idx = DatabaseIndex::load_mmap(bidx_path);

    CHECK(orig_idx == stream_idx);
    CHECK(stream_idx.total_length() == mmap_idx.total_length());
    CHECK(stream_idx.num_sequences() == mmap_idx.num_sequences());

    for (size_t s = 0; s < stream_idx.database().num_sequences(); ++s) {
        CHECK(stream_idx.database().id(s) == mmap_idx.database().id(s));
        CHECK(stream_idx.database().description(s) == mmap_idx.database().description(s));
        CHECK(stream_idx.database().seq_len(s) == mmap_idx.database().seq_len(s));
        auto seq_stream = stream_idx.database().sequence(s);
        auto seq_mmap = mmap_idx.database().sequence(s);
        CHECK(std::equal(seq_stream.begin(), seq_stream.end(), seq_mmap.begin()));
    }

    // Sample k-mer lookups
    for (size_t i = 0; i < 50; ++i) {
        uint64_t kmer = (i * 1234567ULL) & ((1ULL << (2 * k)) - 1);
        auto pos_stream = stream_idx.index().lookup(kmer);
        auto pos_mmap = mmap_idx.index().lookup(kmer);
        CHECK(pos_stream.size() == pos_mmap.size());
        CHECK(std::equal(pos_stream.begin(), pos_stream.end(), pos_mmap.begin()));
    }

    std::filesystem::remove_all(temp_dir);
}

TEST_CASE("Part 12b: Fast mode megablast (k=28) word size filtering", "[part12b][megablast]") {
    const uint32_t k = 11;

    std::string s = generate_random_dna(10000, 501);

    // Plant a 20-bp match at pos 1000 (< 28 bp)
    std::string match20 = generate_random_dna(20, 601);
    s.replace(1000, 20, match20);

    // Plant a 35-bp match at pos 3000 (>= 28 bp)
    std::string match35 = generate_random_dna(35, 602);
    s.replace(3000, 35, match35);

    std::vector<SeqRecord> records = {
        SeqRecord{"subj1", "Subject 1", encode(s)}
    };

    DatabaseIndex db_idx = DatabaseIndex::build_from_records(records, k);

    SeqRecord q_short{"q_short", "20bp query", encode(match20)};
    SeqRecord q_long{"q_long", "35bp query", encode(match35)};

    // Standard blastn (word_size = 11)
    SearchParams blastn_params;
    blastn_params.word_size = 11;

    auto blastn_res_short = search(db_idx, q_short, blastn_params);
    auto blastn_res_long = search(db_idx, q_long, blastn_params);

    CHECK(!blastn_res_short.hits.empty());
    CHECK(!blastn_res_long.hits.empty());

    // Megablast (word_size = 28)
    SearchParams megablast_params;
    megablast_params.word_size = 28;

    auto megablast_res_short = search(db_idx, q_short, megablast_params);
    auto megablast_res_long = search(db_idx, q_long, megablast_params);

    // 20 bp cannot seed in megablast
    CHECK(megablast_res_short.hits.empty());
    // 35 bp seeds in megablast
    REQUIRE(!megablast_res_long.hits.empty());
    CHECK(megablast_res_long.hits[0].hsps[0].identities >= 28);
}



TEST_CASE("Part 12b: Wide-window re-extension bridges high-divergence valleys into single HSP", "[part12b][reextension]") {
    // Uses the empirical R169 80% divergent 300bp sequence that fragments under fixed flank
    // but bridges into a single 302bp alignment under wide-window re-extension
    std::string q_str = "ATACGAATCCAGCAGTCGGGTTGGTGCTCACTGTGTGTGACTGTATTAAGTCAAATAGTTATGCGCGGTAGTATGAGCTGGTTATTACTCTCGCCGACCATGTCTTCCTCGTTGTGTATCCAAGGTGCAATTTCTTTTGAATGGCGGCGGTGCTTGGCGGCGAGATTGAATGGATAGTGAGACTACCACTGGCACGTGTCCCCTCTTTCGTGGAACTCAGAAGAAGCAGGTCAACATGTGGACTACTGAGGTCGGATCTATAAAAGTTTCTATGTGGGCCGTATCTATACACGCAAACGA";

    // Build subject with homologous target matching R169 in-memory
    std::string s_target = "GCGTTTGTGTGTGTAGAAGCGGCCCACATAGAAACTTTTAAGATACGAGCTCATTAGTCCACATGTTGACCTCGCTTTTTCTGAGTTCGACGAAAGAGGGACTGACGCGAGGGGTAGTCTAACTATCCATGCAATCTACCGGCGAAGCTCCACCGTCCGTCAAAAGACATTGAGCCTAGGATCACACAACGAGGTCGAAATCGCCTGCGAGAATAATAAGCAGCTCGGATACCCCACATAACGTATTTGAATGCGTACAGTCACACGCAGTGCGCACCAACCAGACTGCTAGACTCGTAT";
    std::string flank_prefix(100, 'A');
    std::string flank_suffix(100, 'C');
    std::string s_full = flank_prefix + s_target + flank_suffix;
    SeqRecord subject{"synth_target", "R169 homologous subject", encode(s_full)};
    auto db = DatabaseIndex::build_from_records({subject}, 11);
    SeqRecord query{"sens_L300_ID80_R169_Minus", "R169 80% divergent query", encode(q_str)};

    SearchParams params;
    params.dust = false;
    params.strand = StrandOption::Both;

    auto result = search(db.database(), db.index(), query, params);
    REQUIRE(!result.hits.empty());
    const auto& top_hsp = result.hits[0].hsps[0];
    CHECK(top_hsp.query_start <= 5);
    CHECK(top_hsp.query_end >= 295);
    CHECK(top_hsp.bit_score > 260.0);
}
