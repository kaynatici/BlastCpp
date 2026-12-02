// Regression tests for long alignments whose diagonal drifts further than the
// band half-width (perf/long-queries):
//  - the wide re-extension uses a band that follows the alignment, so a
//    single re-extension recovers the whole alignment;
//  - HSPs already covered by a re-extended alignment are not re-extended
//    again. Previously every piece of a long alignment was re-aligned over a
//    query-length window (quadratic run time), and on very long queries the
//    fixed band still lost the path (a 400 kb E. coli query scored 488,875
//    bits instead of BLAST+'s 532,597).

#include <catch2/catch_test_macros.hpp>
#include "blastcpp/encoding.hpp"
#include "blastcpp/gapped.hpp"
#include "blastcpp/search.hpp"

#include <random>
#include <string>

using namespace blastcpp;

namespace {

constexpr size_t kLength = 6'000;
constexpr size_t kInsertEvery = 60;  // one extra subject base every 60 bp
constexpr size_t kInsertions = kLength / kInsertEvery - 1;  // drift of 99 diagonals

std::string random_dna(size_t len, uint32_t seed) {
    std::mt19937 rng(seed);
    const char bases[] = "ACGT";
    std::string s(len, 'A');
    for (auto& c : s) c = bases[rng() % 4];
    return s;
}

// Subject = query with one inserted base after every kInsertEvery bases, so
// the alignment diagonal moves by kInsertions in total (well beyond the band
// half-width of 32). The inserted base differs from both neighbours, so the
// optimal alignment is unique.
std::string drifting_subject(const std::string& query) {
    std::string subject;
    for (size_t i = 0; i < query.size(); ++i) {
        subject.push_back(query[i]);
        if ((i + 1) % kInsertEvery == 0 && i + 1 < query.size()) {
            char c = 'A';
            while (c == query[i] || c == query[i + 1]) c = c == 'A' ? 'C' : c == 'C' ? 'G' : 'T';
            subject.push_back(c);
        }
    }
    return subject;
}

constexpr int64_t kExpectedScore = 2 * static_cast<int64_t>(kLength) - static_cast<int64_t>(kInsertions) * (5 + 2);

} // namespace

TEST_CASE("gapped: adaptive band follows a diagonal drift beyond the band width", "[gapped][adaptive]") {
    const auto query = encode(random_dna(kLength, 101));
    const auto subject = encode(drifting_subject(random_dna(kLength, 101)));

    Hsp seed;  // short ungapped seed at the start of the alignment
    seed.query_start = 0;
    seed.query_end = 40;
    seed.subj_start = 0;
    seed.subj_end = 40;

    GappedOptions opts;
    opts.flank = static_cast<int32_t>(kLength + kInsertions);
    opts.max_flank = opts.flank;
    opts.max_expansions = 0;

    opts.adaptive_band = false;
    const auto fixed = align_gapped_banded(query, subject, seed, opts);
    REQUIRE(fixed.has_value());
    CHECK(fixed->score < kExpectedScore);       // the fixed band loses the path
    CHECK(fixed->query_end < kLength);

    opts.adaptive_band = true;
    const auto adaptive = align_gapped_banded(query, subject, seed, opts);
    REQUIRE(adaptive.has_value());
    CHECK(adaptive->score == kExpectedScore);
    CHECK(adaptive->query_start == 0);
    CHECK(adaptive->query_end == kLength);
    CHECK(adaptive->subj_end == kLength + kInsertions);
    CHECK(adaptive->gap_opens == kInsertions);
    CHECK(adaptive->mismatches == 0);
}

TEST_CASE("gapped: adaptive band changes nothing when the diagonal does not drift", "[gapped][adaptive]") {
    const std::string q = random_dna(3'000, 7);
    std::string s = q;
    std::mt19937 rng(8);
    for (size_t i = 0; i < s.size(); i += 17) s[i] = "ACGT"[rng() % 4];  // substitutions only
    const auto query = encode(q);
    const auto subject = encode(s);
    Hsp seed;
    seed.query_start = 1'000;
    seed.query_end = 1'016;
    seed.subj_start = 1'000;
    seed.subj_end = 1'016;

    GappedOptions opts;
    opts.flank = 3'000;
    opts.max_flank = 3'000;
    const auto fixed = align_gapped_banded(query, subject, seed, opts);
    opts.adaptive_band = true;
    const auto adaptive = align_gapped_banded(query, subject, seed, opts);
    REQUIRE(fixed.has_value());
    REQUIRE(adaptive.has_value());
    CHECK(adaptive->score == fixed->score);
    CHECK(adaptive->query_start == fixed->query_start);
    CHECK(adaptive->query_end == fixed->query_end);
    CHECK(adaptive->cigar == fixed->cigar);
}

TEST_CASE("search: a long alignment with diagonal drift is reported whole", "[search][adaptive]") {
    const std::string q = random_dna(kLength, 101);
    const std::string subject = random_dna(3'000, 102) + drifting_subject(q) + random_dna(3'000, 103);
    const DatabaseIndex db = DatabaseIndex::build_from_records({SeqRecord{"subj", "", encode(subject)}}, 11);

    SearchParams params;
    params.dust = false;
    const auto result = search(db, SeqRecord{"q", "", encode(q)}, params);
    REQUIRE(result.hits.size() == 1);
    const auto& best = result.hits.front().hsps.front();
    CHECK(best.score == kExpectedScore);
    CHECK(best.query_start == 0);
    CHECK(best.query_end == kLength);
    CHECK(best.subj_start == 3'000);
    CHECK(best.subj_end == 3'000 + kLength + kInsertions);
}
