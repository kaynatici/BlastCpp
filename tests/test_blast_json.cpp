// Tests for the shared BLAST JSON HSP parser and query coverage helper that
// replaced duplicated code in the BLAST+ and NCBI backends.

#include <catch2/catch_test_macros.hpp>
#include "blastcpp/backend_blastplus.hpp"
#include "blastcpp/backend_ncbi.hpp"
#include "blastcpp/blast_json.hpp"
#include "blastcpp/search.hpp"

#include <nlohmann/json.hpp>

using namespace blastcpp;
using json = nlohmann::json;

namespace {

json hsp_json(size_t hit_from, size_t hit_to, const std::string& strand) {
    return {
        {"score", 41}, {"bit_score", 38.5}, {"evalue", 2e-5}, {"identity", 9}, {"gaps", 2},
        {"align_len", 12}, {"query_from", 3}, {"query_to", 13},
        {"hit_from", hit_from}, {"hit_to", hit_to}, {"hit_strand", strand},
        {"qseq", "ACG-TACGT-AC"}, {"hseq", "ACGTTACG-AAC"}, {"midline", "||| ||||  ||"},
    };
}

json blast_output(const json& hsp) {
    json hit = {{"num", 1}, {"len", 500}};
    hit["description"] = json::array({json{{"accession", "S1"}, {"title", "S1 subject"}}});
    hit["hsps"] = json::array({hsp});
    json search = {{"query_title", "q"}, {"query_len", 20}};
    search["hits"] = json::array({hit});
    json report;
    report["report"]["results"]["search"] = search;
    json doc;
    doc["BlastOutput2"] = json::array({report});
    return doc;
}

} // namespace

TEST_CASE("parse_blast_json_hsp: coordinates, strand and derived fields", "[blastjson]") {
    SECTION("plus strand") {
        const Hsp h = parse_blast_json_hsp(hsp_json(101, 112, "Plus"));
        CHECK(h.strand == Strand::Plus);
        CHECK(h.query_start == 2);
        CHECK(h.query_end == 13);
        CHECK(h.subj_start == 100);
        CHECK(h.subj_end == 112);
        CHECK(h.score == 41);
        CHECK(h.mismatches == 1);
        CHECK(h.gap_opens == 3);
        CHECK(h.cigar == "3M1D4M1I1D2M");
    }
    SECTION("minus strand reported with descending subject coordinates") {
        const Hsp h = parse_blast_json_hsp(hsp_json(112, 101, "Minus"));
        CHECK(h.strand == Strand::Minus);
        CHECK(h.subj_start == 100);
        CHECK(h.subj_end == 112);
    }
    SECTION("non-string alignment rows are ignored") {
        json j = hsp_json(101, 112, "Plus");
        j["qseq"] = 5;
        const Hsp h = parse_blast_json_hsp(j);
        CHECK_FALSE(h.query_align.has_value());
        CHECK(h.gap_opens == 0);
        CHECK_FALSE(h.cigar.has_value());
    }
}

TEST_CASE("BLAST+ and NCBI parsers report the same HSP fields", "[blastjson]") {
    const json doc = blast_output(hsp_json(101, 112, "Plus"));
    const SearchResult bp = BlastPlusBackend::parse_outfmt15_json(doc.dump(), "db", SearchParams{});
    const SearchResult ncbi = NcbiRemoteBackend::parse_json2_response(doc.dump(), {}, "nt", SearchParams{});
    const Hsp& a = bp.results.front().hits.front().hsps.front();
    const Hsp& b = ncbi.results.front().hits.front().hsps.front();

    // The NCBI parser used to leave gap_opens at 0, so its tabular output
    // reported no gap openings.
    CHECK(b.gap_opens == 3);
    CHECK(a.gap_opens == b.gap_opens);
    CHECK(a.cigar == b.cigar);
    CHECK(a.subj_start == b.subj_start);
    CHECK(a.subj_end == b.subj_end);
    CHECK(a.mismatches == b.mismatches);
}

TEST_CASE("query_coverage_percent: union of query intervals", "[blastjson]") {
    auto hsp = [](size_t s, size_t e) { Hsp h; h.query_start = s; h.query_end = e; return h; };
    CHECK(query_coverage_percent(100, {}) == 0.0);
    CHECK(query_coverage_percent(0, {hsp(0, 10)}) == 0.0);
    CHECK(query_coverage_percent(100, {hsp(0, 50)}) == 50.0);
    CHECK(query_coverage_percent(100, {hsp(40, 60), hsp(0, 50), hsp(90, 100)}) == 70.0);
}
