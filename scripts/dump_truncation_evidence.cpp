#include "blastcpp/types.hpp"
#include "blastcpp/encoding.hpp"
#include "blastcpp/fasta.hpp"
#include "blastcpp/index.hpp"
#include "blastcpp/seed.hpp"
#include "blastcpp/extend.hpp"
#include "blastcpp/gapped.hpp"
#include "blastcpp/stats.hpp"
#include <iostream>
#include <vector>
#include <string>
#include <iomanip>
#include <algorithm>

using namespace blastcpp;

void diagnose_query(const std::string& q_id, const Database& db, const WordIndex& index, const std::vector<SeqRecord>& queries) {
    const SeqRecord* q_rec = nullptr;
    for (const auto& q : queries) {
        if (q.id == q_id) {
            q_rec = &q;
            break;
        }
    }
    if (!q_rec) {
        std::cerr << "Query not found: " << q_id << "\n";
        return;
    }

    std::cout << "======================================================================\n";
    std::cout << "DIAGNOSIS FOR QUERY: " << q_id << " (len: " << q_rec->codes.size() << ")\n";
    std::cout << "======================================================================\n";

    bool is_minus = (q_id.find("minus") != std::string::npos);
    Strand strand = is_minus ? Strand::Minus : Strand::Plus;

    std::vector<uint8_t> query_codes = q_rec->codes;
    if (strand == Strand::Minus) {
        query_codes = reverse_complement(query_codes);
    }

    // Seeding
    std::vector<SeedHit> hits = find_seed_hits(query_codes, db, index);
    std::cout << "1. Seed Hits Found: " << hits.size() << "\n";

    // Ungapped extension
    ExtensionOptions ungapped_opts;
    ungapped_opts.scoring = ScoringScheme{2, -3, 5, 2};
    ungapped_opts.x_dropoff = 20;
    ungapped_opts.seeding.hit_rule = HitRule::SingleHit;

    std::vector<Hsp> ungapped_hsps;
    for (const auto& hit : hits) {
        auto hsp_opt = extend_seed_ungapped(
            query_codes,
            db.sequence(hit.subj_idx),
            hit.q_pos,
            hit.s_pos,
            index.k(),
            ungapped_opts.scoring,
            ungapped_opts.x_dropoff,
            strand
        );
        if (hsp_opt) {
            hsp_opt->subj_idx = hit.subj_idx;
            ungapped_hsps.push_back(*hsp_opt);
        }
    }

    if (ungapped_hsps.empty()) {
        std::cout << "No ungapped HSPs found!\n";
        return;
    }

    std::sort(ungapped_hsps.begin(), ungapped_hsps.end(), [](const Hsp& a, const Hsp& b) {
        return a.score > b.score;
    });

    const auto& top_uhsp = ungapped_hsps[0];
    std::cout << "2. Top Ungapped HSP:\n";
    std::cout << "   Score: " << top_uhsp.score << "\n";
    std::cout << "   Query span:  [" << top_uhsp.query_start << ".." << top_uhsp.query_end << ") (len: " << (top_uhsp.query_end - top_uhsp.query_start) << ")\n";
    std::cout << "   Subj span:   [" << top_uhsp.subj_start << ".." << top_uhsp.subj_end << ") (len: " << (top_uhsp.subj_end - top_uhsp.subj_start) << ")\n";
    std::cout << "   Strand:      " << (top_uhsp.strand == Strand::Plus ? "Plus" : "Minus") << "\n";

    const auto subj = db.sequence(top_uhsp.subj_idx);

    // Test with Fixed Flank = 100 (max_expansions = 0, old behavior)
    std::cout << "\n3. OLD BEHAVIOR: Fixed Flank (flank=100, max_expansions=0):\n";
    GappedOptions old_opts;
    old_opts.band_width = 32;
    old_opts.flank = 100;
    old_opts.max_expansions = 0;
    old_opts.max_flank = 100;

    size_t q_flank = 100;
    size_t s_flank = 100;
    size_t q_win_start = (top_uhsp.query_start > q_flank) ? (top_uhsp.query_start - q_flank) : 0;
    size_t q_win_end = std::min(query_codes.size(), top_uhsp.query_end + q_flank);
    size_t s_win_start = (top_uhsp.subj_start > s_flank) ? (top_uhsp.subj_start - s_flank) : 0;
    size_t s_win_end = std::min(subj.size(), top_uhsp.subj_end + s_flank);

    std::cout << "   Subwindow bounds:\n";
    std::cout << "     Query window:   [" << q_win_start << ".." << q_win_end << ") of [0.." << query_codes.size() << ") (m = " << (q_win_end - q_win_start) << ")\n";
    std::cout << "     Subject window: [" << s_win_start << ".." << s_win_end << ") of [0.." << subj.size() << ") (n = " << (s_win_end - s_win_start) << ")\n";

    auto old_hsp_opt = align_gapped_banded(query_codes, subj, top_uhsp, old_opts);
    if (old_hsp_opt) {
        const auto& h = *old_hsp_opt;
        std::cout << "   Gapped Alignment Result:\n";
        std::cout << "     Score: " << h.score << "\n";
        std::cout << "     Query span:   [" << h.query_start << ".." << h.query_end << ") (len: " << (h.query_end - h.query_start) << ")\n";
        std::cout << "     Subject span: [" << h.subj_start << ".." << h.subj_end << ") (len: " << (h.subj_end - h.subj_start) << ")\n";
        
        bool hit_q_left = (h.query_start == q_win_start && q_win_start > 0);
        bool hit_q_right = (h.query_end == q_win_end && q_win_end < query_codes.size());
        bool hit_s_left = (h.subj_start == s_win_start && s_win_start > 0);
        bool hit_s_right = (h.subj_end == s_win_end && s_win_end < subj.size());

        std::cout << "     Boundary Termination Diagnosis:\n";
        std::cout << "       Left window edge hit:  Query: " << (hit_q_left ? "YES (TRUNCATED)" : "No")
                  << ", Subject: " << (hit_s_left ? "YES (TRUNCATED)" : "No") << "\n";
        std::cout << "       Right window edge hit: Query: " << (hit_q_right ? "YES (TRUNCATED)" : "No")
                  << ", Subject: " << (hit_s_right ? "YES (TRUNCATED)" : "No") << "\n";
    }

    // Test with Dynamic Flank Expansion (max_expansions = 3, max_flank = 1000)
    std::cout << "\n4. CURRENT BEHAVIOR: Dynamic Flank Expansion (flank=100 -> 250 -> 500 -> 1000, max_expansions=3):\n";
    GappedOptions new_opts;
    new_opts.band_width = 32;
    new_opts.flank = 100;
    new_opts.max_expansions = 3;
    new_opts.max_flank = 1000;

    auto new_hsp_opt = align_gapped_banded(query_codes, subj, top_uhsp, new_opts);
    if (new_hsp_opt) {
        const auto& h = *new_hsp_opt;
        std::cout << "   Gapped Alignment Result:\n";
        std::cout << "     Score: " << h.score << "\n";
        std::cout << "     Query span:   [" << h.query_start << ".." << h.query_end << ") (len: " << (h.query_end - h.query_start) << ")\n";
        std::cout << "     Subject span: [" << h.subj_start << ".." << h.subj_end << ") (len: " << (h.subj_end - h.subj_start) << ")\n";
        size_t align_len = h.query_align.has_value() ? h.query_align->size() : 0;
        std::cout << "     Identities:   " << h.identities << "/" << align_len << " (" << (align_len > 0 ? (100.0 * h.identities / align_len) : 0.0) << "%)\n";
    }
    std::cout << "\n";
}

int main() {
    auto db_records = read_fasta_file("data/lambda_phage.fasta");
    Database db(db_records);
    WordIndex index(11, 0);
    index.build(db);

    auto query_records = read_fasta_file("data/planted_queries.fasta");

    diagnose_query("planted_q02_98pct_minus", db, index, query_records);
    diagnose_query("planted_q10_95pct_plus", db, index, query_records);
    diagnose_query("planted_q15_90pct_plus", db, index, query_records);

    return 0;
}
