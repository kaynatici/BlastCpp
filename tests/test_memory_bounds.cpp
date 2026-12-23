// Regression tests for bounded memory in the search pipeline and for the
// gapped-extension trigger:
//  - A1: the banded DP keeps one traceback byte per band cell and never
//        exceeds GappedOptions::max_dp_cells;
//  - A2: seed hits are materialised in subject batches of at most
//        SearchParams::max_seed_hits, with identical results;
//  - A3: only ungapped HSPs reaching gap_trigger_bits are gapped-extended.

#include <catch2/catch_test_macros.hpp>
#include "blastcpp/dust.hpp"
#include "blastcpp/encoding.hpp"
#include "blastcpp/gapped.hpp"
#include "blastcpp/output.hpp"
#include "blastcpp/search.hpp"
#include "blastcpp/seed.hpp"
#include "reference_sw.hpp"

#include <algorithm>
#include <limits>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#ifndef _WIN32
#include <fstream>
#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

using namespace blastcpp;

namespace {

std::string random_dna(size_t len, uint32_t seed) {
    std::mt19937 rng(seed);
    const char bases[] = "ACGT";
    std::string s(len, 'A');
    for (auto& c : s) c = bases[rng() % 4];
    return s;
}

// Copy of s with substitutions and short indels.
std::string mutate(const std::string& s, uint32_t seed, double sub_rate, double indel_rate) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    const char bases[] = "ACGT";
    std::string out;
    for (char c : s) {
        const double r = u(rng);
        if (r < indel_rate / 2) continue;
        if (r < indel_rate) out.push_back(bases[rng() % 4]);
        out.push_back(u(rng) < sub_rate ? bases[rng() % 4] : c);
    }
    return out;
}

std::string tabular(const std::vector<QueryResult>& results) {
    std::ostringstream os;
    for (const auto& r : results) write_outfmt6(os, r);
    return os.str();
}

Hsp seed_for(size_t q_start, size_t q_end, size_t s_start) {
    Hsp seed;
    seed.query_start = q_start;
    seed.query_end = q_end;
    seed.subj_start = s_start;
    seed.subj_end = s_start + (q_end - q_start);
    return seed;
}

} // namespace

// ---------------------------------------------------------------------------
// A1: banded DP memory
// ---------------------------------------------------------------------------

TEST_CASE("align_gapped_banded: compact traceback matches the full Smith-Waterman reference", "[gapped][memory]") {
    for (uint32_t seed = 1; seed <= 30; ++seed) {
        const std::string s = random_dna(400, seed);
        const std::string q = mutate(s.substr(50, 300), seed + 100, 0.08, 0.03);
        const auto q_codes = encode(q);
        const auto s_codes = encode(s);

        GappedOptions opts;
        opts.band_width = 64;
        const auto banded = align_gapped_banded(q_codes, s_codes, opts);
        const auto reference = testing::reference_smith_waterman(q_codes, s_codes, opts.scoring);
        REQUIRE(banded.has_value());
        REQUIRE(reference.has_value());
        INFO("seed " << seed);
        CHECK(banded->score == reference->score);
        CHECK(score_alignment(*banded->query_align, *banded->subj_align, opts.scoring) == banded->score);
    }
}

TEST_CASE("align_gapped_banded: a seed longer than the DP budget yields its gapless alignment", "[gapped][memory]") {
    const std::string s = random_dna(6000, 7);
    std::string q = s.substr(1000, 4000);
    q[2000] = (q[2000] == 'A') ? 'C' : 'A'; // one mismatch inside the seed
    const auto q_codes = encode(q);
    const auto s_codes = encode(s);

    GappedOptions opts;
    opts.max_dp_cells = 65 * 1000; // at most 999 rows: the 4000 bp seed cannot fit
    const auto hsp = align_gapped_banded(q_codes, s_codes, seed_for(0, 4000, 1000), opts);

    REQUIRE(hsp.has_value());
    CHECK(hsp->query_start == 0);
    CHECK(hsp->query_end == 4000);
    CHECK(hsp->subj_start == 1000);
    CHECK(hsp->subj_end == 5000);
    CHECK(hsp->gaps == 0);
    CHECK(hsp->identities == 3999);
    CHECK(hsp->mismatches == 1);
    CHECK(hsp->score == 3999 * 2 - 3);
    CHECK(*hsp->query_align == q);
    CHECK(*hsp->subj_align == s.substr(1000, 4000));
}

TEST_CASE("align_gapped_banded: the DP budget narrows the window but still aligns", "[gapped][memory]") {
    const std::string s = random_dna(5000, 11);
    const std::string q = mutate(s.substr(1000, 2000), 12, 0.05, 0.02);
    const auto q_codes = encode(q);
    const auto s_codes = encode(s);
    const Hsp seed = seed_for(900, 950, 1900);

    GappedOptions unlimited;
    unlimited.max_dp_cells = 0;
    unlimited.flank = 3000;
    unlimited.max_flank = 3000;
    const auto full = align_gapped_banded(q_codes, s_codes, seed, unlimited);

    GappedOptions capped = unlimited;
    capped.max_dp_cells = 65 * 600; // window limited to ~600 query rows
    const auto narrow = align_gapped_banded(q_codes, s_codes, seed, capped);

    REQUIRE(full.has_value());
    REQUIRE(narrow.has_value());
    CHECK(narrow->query_end - narrow->query_start < 600);
    CHECK(narrow->score <= full->score);
    CHECK(score_alignment(*narrow->query_align, *narrow->subj_align, capped.scoring) == narrow->score);
}

#ifndef _WIN32
TEST_CASE("align_gapped_banded: peak memory stays within the DP budget", "[gapped][memory]") {
    // A 1.2 Mb identical seed: the previous 12-byte-per-cell matrix needed
    // 1.2M x 65 x 12 bytes (about 940 MB). The work runs in a child process
    // so its peak RSS can be measured on its own.
    const std::string s = random_dna(1'300'000, 21);
    const auto q_codes = encode(s.substr(50'000, 1'200'000));
    const auto s_codes = encode(s);

    long base_kb = 0;
    {
        std::ifstream statm("/proc/self/statm");
        long size_pages = 0, resident_pages = 0;
        statm >> size_pages >> resident_pages;
        base_kb = resident_pages * (sysconf(_SC_PAGESIZE) / 1024);
    }

    const pid_t pid = fork();
    REQUIRE(pid >= 0);
    if (pid == 0) {
        const auto hsp = align_gapped_banded(q_codes, s_codes, seed_for(0, 1'200'000, 50'000), GappedOptions{});
        _exit(hsp && hsp->identities == 1'200'000 ? 0 : 1);
    }
    int status = 0;
    rusage usage{};
    REQUIRE(wait4(pid, &status, 0, &usage) == pid);
    REQUIRE(WIFEXITED(status));
    CHECK(WEXITSTATUS(status) == 0);

    const long grew_mb = (usage.ru_maxrss - base_kb) / 1024;
    INFO("child peak RSS growth: " << grew_mb << " MB");
    // One traceback byte per cell would still need about 78 MB here.
    CHECK(grew_mb < 50);
}
#endif

// ---------------------------------------------------------------------------
// A2: seed hits processed in subject batches
// ---------------------------------------------------------------------------

namespace {

DatabaseIndex related_database(size_t subjects) {
    std::vector<SeqRecord> recs;
    const std::string base = random_dna(3000, 31);
    for (size_t i = 0; i < subjects; ++i) {
        recs.push_back({"s" + std::to_string(i), "",
                        encode(i % 2 == 0 ? mutate(base, 40 + static_cast<uint32_t>(i), 0.06, 0.01)
                                          : random_dna(3000, 60 + static_cast<uint32_t>(i)))});
    }
    return DatabaseIndex::build_from_records(std::move(recs), 11);
}

} // namespace

TEST_CASE("seed counting: per-subject counts match the materialised hits", "[seed][memory]") {
    const DatabaseIndex db = related_database(9);
    const auto query = encode(random_dna(3000, 31).substr(200, 1500));

    const auto hits = find_seed_hits(query, db.database(), db.index());
    const auto per_subject = count_seed_hits_per_subject(query, db.database(), db.index());
    CHECK(count_seed_hits(query, db.index()) == hits.size());

    std::vector<uint64_t> expected(db.database().num_sequences(), 0);
    for (const auto& h : hits) ++expected[h.subj_idx];
    CHECK(per_subject == expected);

    // Consecutive subject ranges concatenate to the full, sorted hit list.
    std::vector<SeedHit> joined;
    for (uint32_t s = 0; s < db.database().num_sequences(); s += 2) {
        const auto part = find_seed_hits_in_subjects(query, db.database(), db.index(), s, s + 2);
        joined.insert(joined.end(), part.begin(), part.end());
    }
    CHECK(joined == hits);
}

TEST_CASE("search: batched seed processing gives identical results", "[search][memory]") {
    const DatabaseIndex db = related_database(9);
    std::vector<SeqRecord> queries;
    for (uint32_t i = 0; i < 4; ++i) {
        queries.push_back({"q" + std::to_string(i), "",
                           encode(mutate(random_dna(3000, 31).substr(300 * i, 900), 90 + i, 0.05, 0.01))});
    }

    SearchParams all_at_once;
    all_at_once.num_threads = 1;
    // Budget = the largest per-subject count: every subject still fits, but
    // the queries' hits no longer fit at once, so several batches are used.
    uint64_t largest_subject = 0;
    uint64_t largest_total = 0;
    for (const auto& q : queries) {
        const auto masked = dust_mask(q.codes);
        for (const auto& seq : {masked, reverse_complement(masked)}) {
            for (uint64_t c : count_seed_hits_per_subject(seq, db.database(), db.index())) {
                largest_subject = std::max(largest_subject, c);
            }
            largest_total = std::max(largest_total, count_seed_hits(seq, db.index()));
        }
    }
    SearchParams batched = all_at_once;
    batched.max_seed_hits = largest_subject;
    REQUIRE(largest_total > 2 * batched.max_seed_hits);
    const std::string expected = tabular(search_all(db, queries, all_at_once));
    CHECK_FALSE(expected.empty());
    CHECK(tabular(search_all(db, queries, batched)) == expected);
}

TEST_CASE("search: too many seed hits on one subject fail with a clear error", "[search][memory]") {
    // Previously the hit vector for a repetitive query against a repetitive
    // subject was allocated in one piece and failed with std::bad_alloc.
    const DatabaseIndex db = DatabaseIndex::build_from_records(
        {SeqRecord{"polyA", "", encode(std::string(20'000, 'A') + random_dna(100, 3))}}, 11);
    const SeqRecord query{"q", "", encode(std::string(1'000, 'A'))};

    SearchParams params;
    params.dust = false;
    params.max_seed_hits = 1'000'000; // the query has about 2 x 10^7 hits on one subject

    try {
        static_cast<void>(search(db, query, params));
        FAIL("expected the search to be rejected");
    } catch (const std::runtime_error& e) {
        const std::string msg = e.what();
        CHECK(msg.find("Too many seed hits") != std::string::npos);
        CHECK(msg.find("polyA") != std::string::npos);
    }
}

// ---------------------------------------------------------------------------
// A3: gap trigger
// ---------------------------------------------------------------------------

TEST_CASE("search: the gap trigger drops weak seeds and keeps real hits", "[search][gaptrigger]") {
    // Subject: a planted 300 bp homolog of the query plus unrelated sequence
    // that only shares short random words with it.
    const std::string query = random_dna(1200, 71);
    const std::string subject = random_dna(20'000, 72) + mutate(query.substr(400, 300), 73, 0.05, 0.01) +
                                random_dna(20'000, 74);
    const DatabaseIndex db = DatabaseIndex::build_from_records({SeqRecord{"subj", "", encode(subject)}}, 11);
    const SeqRecord q{"q", "", encode(query)};

    SearchParams off;
    off.gap_trigger_bits = 0.0;
    SearchParams on; // default: 27 bits, as NCBI BLAST+ blastn

    const auto all_hsps = search(db, q, off).hits.front().hsps;
    const auto kept_hsps = search(db, q, on).hits.front().hsps;

    // The planted homolog is found identically with and without the trigger.
    REQUIRE_FALSE(kept_hsps.empty());
    CHECK(kept_hsps.front().score == all_hsps.front().score);
    CHECK(kept_hsps.front().query_start == all_hsps.front().query_start);
    CHECK(kept_hsps.front().subj_start == all_hsps.front().subj_start);

    // Short chance matches (11-13 bp, ungapped score below 27 bits, i.e. raw
    // 28 with the ungapped +2/-3 parameters) are not gapped-extended. As in
    // BLAST+, they are still reported, as ungapped alignments.
    size_t below = 0;
    for (const auto& h : kept_hsps) {
        if (h.score < 28) {
            ++below;
            CHECK(h.gaps == 0);
        }
    }
    CHECK(below > 0);
}

namespace {

// Query = random | W (exact word of length `len`) | T (30 bp tail) | random.
// Subject = random | W | one inserted base | T' | random, where T' is T with
// mismatches at positions 9 and 19, so T contains no exact 11-mer and cannot
// seed on its own. The five bases around the planted region are forced to
// mismatch. The only seed is W (ungapped score 2 * len); the tail is reached
// only by gapped extension from W across the insertion.
std::vector<Hsp> planted_word_hsps(size_t len) {
    const auto other = [](char c) { return c == 'A' ? 'C' : 'A'; };
    const auto differs_from = [](char a, char b, char c = 'N') {
        for (char x : {'A', 'C', 'G', 'T'}) {
            if (x != a && x != b && x != c) return x;
        }
        return 'N';
    };
    std::string query = random_dna(300, 81);
    std::string subject = random_dna(5'000, 82);
    const size_t qpos = 120, spos = 2'500, tail = 30;
    // Tail without two equal neighbours: shifted by the insertion, it
    // mismatches everywhere on the word's diagonal (and vice versa), so
    // neither diagonal extends ungapped past the insertion.
    std::mt19937 rng(83);
    for (size_t i = qpos + len; i < qpos + len + tail; ++i) {
        do {
            query[i] = "ACGT"[rng() % 4];
        } while (query[i] == query[i - 1]);
    }
    const std::string word = query.substr(qpos, len);
    std::string tail_s = query.substr(qpos + len, tail);
    tail_s[9] = differs_from(tail_s[8], tail_s[9], tail_s[10]);
    tail_s[19] = differs_from(tail_s[18], tail_s[19], tail_s[20]);
    const char inserted = differs_from(query[qpos + len - 1], query[qpos + len]);
    subject.replace(spos, len + 1 + tail, word + std::string(1, inserted) + tail_s);
    for (size_t i = 1; i <= 5; ++i) {
        subject[spos - i] = other(query[qpos - i]);
        subject[spos + len + tail + i] = other(query[qpos + len + tail - 1 + i]);
    }
    const DatabaseIndex db = DatabaseIndex::build_from_records({SeqRecord{"subj", "", encode(subject)}}, 11);
    SearchParams params; // default gap trigger: 27 bits
    params.dust = false;
    const auto result = search(db, SeqRecord{"q", "", encode(query)}, params);
    std::vector<Hsp> planted;
    for (const auto& hit : result.hits) {
        for (const auto& h : hit.hsps) {
            if (h.query_start <= qpos && h.query_end >= qpos + len && h.subj_start <= spos && h.subj_end > spos) {
                planted.push_back(h);
            }
        }
    }
    return planted;
}

} // namespace

TEST_CASE("search: 27-bit gap trigger matches BLAST+ (ungapped raw score 28)", "[search][gaptrigger]") {
    // NCBI BLAST+ converts the 27-bit trigger with the ungapped +2/-3
    // parameters lambda 0.634, K 0.408, giving a raw cutoff of 28. With the
    // old lambda 0.55, K 0.21 the cutoff was 31, so a seed scoring 28 was not
    // gapped-extended.
    const auto fourteen = planted_word_hsps(14);
    REQUIRE(fourteen.size() == 1);
    CHECK(fourteen.front().score > 28);        // extended across the insertion
    CHECK(fourteen.front().gap_opens == 1);
    CHECK(fourteen.front().query_end > 120 + 14 + 20);
}

TEST_CASE("search: HSPs below the gap trigger are reported ungapped, as in BLAST+", "[search][gaptrigger]") {
    // A 13 bp seed (score 26) is below the trigger: it is not gapped-extended
    // but, like in BLAST+, it is still reported as an ungapped alignment.
    // It used to be discarded.
    const auto thirteen = planted_word_hsps(13);
    REQUIRE(thirteen.size() == 1);
    CHECK(thirteen.front().score == 26);
    CHECK(thirteen.front().gaps == 0);
    CHECK(thirteen.front().query_start == 120);
    CHECK(thirteen.front().query_end == 133);
    REQUIRE(thirteen.front().query_align.has_value());
    CHECK(thirteen.front().query_align == thirteen.front().subj_align);  // exact, gapless
}

TEST_CASE("SearchParams: gap trigger validation", "[search][gaptrigger]") {
    SearchParams p;
    CHECK(p.gap_trigger_bits == 27.0);
    CHECK_NOTHROW(p.validate());
    p.gap_trigger_bits = 0.0;
    CHECK_NOTHROW(p.validate());
    p.gap_trigger_bits = -1.0;
    CHECK_THROWS_AS(p.validate(), std::invalid_argument);
    p.gap_trigger_bits = std::numeric_limits<double>::quiet_NaN();
    CHECK_THROWS_AS(p.validate(), std::invalid_argument);
}
