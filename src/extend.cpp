#include "blastcpp/extend.hpp"
#include "blastcpp/encoding.hpp"
#include <algorithm>

namespace blastcpp {

std::optional<Hsp> extend_seed_ungapped(
    std::span<const uint8_t> query,
    std::span<const uint8_t> subject,
    uint32_t q_pos,
    uint32_t s_pos,
    uint32_t k,
    const ScoringScheme& scoring,
    int32_t x_dropoff,
    Strand strand
) {
    const size_t q_len = query.size();
    const size_t s_len = subject.size();

    // Verify seed bounds
    if (q_pos + k > q_len || s_pos + k > s_len) {
        return std::nullopt;
    }

    // Verify seed exact match and no N bases
    for (size_t i = 0; i < k; ++i) {
        const uint8_t qb = query[q_pos + i];
        const uint8_t sb = subject[s_pos + i];
        if (qb >= CODE_N || sb >= CODE_N || qb != sb) {
            return std::nullopt;
        }
    }

    const int64_t seed_score = static_cast<int64_t>(k) * scoring.match;

    // --- 1. Extend Right ---
    int64_t cur_score = seed_score;
    int64_t max_score_right = seed_score;
    size_t best_q_end = q_pos + k;
    size_t best_s_end = s_pos + k;

    size_t q = q_pos + k;
    size_t s = s_pos + k;

    while (q < q_len && s < s_len) {
        const uint8_t qb = query[q];
        const uint8_t sb = subject[s];
        const int32_t delta = (qb < CODE_N && sb < CODE_N && qb == sb)
                                  ? scoring.match
                                  : scoring.mismatch;
        cur_score += delta;

        if (cur_score > max_score_right) {
            max_score_right = cur_score;
            best_q_end = q + 1;
            best_s_end = s + 1;
        } else if (max_score_right - cur_score > x_dropoff) {
            break;
        }

        ++q;
        ++s;
    }

    // --- 2. Extend Left ---
    cur_score = max_score_right;
    int64_t max_score_left = cur_score;
    size_t best_q_start = q_pos;
    size_t best_s_start = s_pos;

    int64_t q_left = static_cast<int64_t>(q_pos) - 1;
    int64_t s_left = static_cast<int64_t>(s_pos) - 1;

    while (q_left >= 0 && s_left >= 0) {
        const uint8_t qb = query[static_cast<size_t>(q_left)];
        const uint8_t sb = subject[static_cast<size_t>(s_left)];
        const int32_t delta = (qb < CODE_N && sb < CODE_N && qb == sb)
                                  ? scoring.match
                                  : scoring.mismatch;
        cur_score += delta;

        if (cur_score > max_score_left) {
            max_score_left = cur_score;
            best_q_start = static_cast<size_t>(q_left);
            best_s_start = static_cast<size_t>(s_left);
        } else if (max_score_left - cur_score > x_dropoff) {
            break;
        }

        --q_left;
        --s_left;
    }

    // --- 3. Build HSP ---
    Hsp hsp;
    hsp.query_start = best_q_start;
    hsp.query_end = best_q_end;
    hsp.subj_start = best_s_start;
    hsp.subj_end = best_s_end;
    hsp.score = max_score_left;
    hsp.strand = strand;
    hsp.gaps = 0;

    const size_t align_len = best_q_end - best_q_start;
    for (size_t i = 0; i < align_len; ++i) {
        const uint8_t qb = query[best_q_start + i];
        const uint8_t sb = subject[best_s_start + i];
        if (qb < CODE_N && sb < CODE_N && qb == sb) {
            ++hsp.identities;
        } else {
            ++hsp.mismatches;
        }
    }

    return hsp;
}

std::vector<Hsp> search_ungapped(
    std::span<const uint8_t> query,
    const Database& db,
    const WordIndex& index,
    const ExtensionOptions& options,
    Strand strand
) {
    std::vector<Hsp> hsps;
    if (query.size() < index.k() || db.empty() || index.empty()) {
        return hsps;
    }

    std::vector<SeedHit> hits = find_seed_hits(query, db, index);
    if (hits.empty()) {
        return hsps;
    }

    const uint32_t k = index.k();
    const size_t num_hits = hits.size();
    size_t i = 0;

    while (i < num_hits) {
        // Find the range of hits on the same (subject, diagonal)
        const uint32_t current_subj = hits[i].subj_idx;
        const int32_t current_diag = hits[i].diagonal;
        size_t j = i + 1;
        while (j < num_hits &&
               hits[j].subj_idx == current_subj &&
               hits[j].diagonal == current_diag) {
            ++j;
        }

        const size_t diag_end = j;
        std::span<const uint8_t> subject = db.sequence(current_subj);
        uint32_t furthest_q_end = 0;

        if (options.seeding.hit_rule == HitRule::SingleHit) {
            for (size_t idx = i; idx < diag_end; ++idx) {
                const auto& hit = hits[idx];
                if (hit.q_pos < furthest_q_end) {
                    continue; // Already covered by earlier HSP on this diagonal
                }

                auto hsp_opt = extend_seed_ungapped(
                    query,
                    subject,
                    hit.q_pos,
                    hit.s_pos,
                    k,
                    options.scoring,
                    options.x_dropoff,
                    strand
                );

                if (hsp_opt.has_value() && hsp_opt->score >= options.min_score) {
                    hsp_opt->subj_idx = current_subj;
                    furthest_q_end = std::max(furthest_q_end, static_cast<uint32_t>(hsp_opt->query_end));
                    hsps.push_back(std::move(*hsp_opt));
                }
            }
        } else { // HitRule::TwoHit
            for (size_t idx = i; idx < diag_end; ++idx) {
                const auto& h1 = hits[idx];
                if (h1.q_pos < furthest_q_end) {
                    continue;
                }

                // Look for second hit on same diagonal within window_a
                bool triggered = false;
                for (size_t k_idx = idx + 1; k_idx < diag_end; ++k_idx) {
                    const auto& h2 = hits[k_idx];
                    if (h2.q_pos - h1.q_pos > options.seeding.window_a) {
                        break; // Exceeded window A
                    }
                    if (h2.q_pos >= h1.q_pos + k) {
                        // Non-overlapping second hit found within window A!
                        triggered = true;
                        break;
                    }
                }

                if (triggered) {
                    auto hsp_opt = extend_seed_ungapped(
                        query,
                        subject,
                        h1.q_pos,
                        h1.s_pos,
                        k,
                        options.scoring,
                        options.x_dropoff,
                        strand
                    );

                    if (hsp_opt.has_value() && hsp_opt->score >= options.min_score) {
                        hsp_opt->subj_idx = current_subj;
                        furthest_q_end = std::max(furthest_q_end, static_cast<uint32_t>(hsp_opt->query_end));
                        hsps.push_back(std::move(*hsp_opt));
                    }
                }
            }
        }

        i = diag_end;
    }

    return hsps;
}

std::vector<Hsp> search_ungapped_both_strands(
    std::span<const uint8_t> query,
    const Database& db,
    const WordIndex& index,
    const ExtensionOptions& options
) {
    std::vector<Hsp> results = search_ungapped(query, db, index, options, Strand::Plus);

    // Search Minus strand (reverse complement of query)
    const std::vector<uint8_t> query_rev = reverse_complement(query);
    const size_t q_len = query.size();

    std::vector<Hsp> minus_hsps = search_ungapped(query_rev, db, index, options, Strand::Minus);

    for (auto& hsp : minus_hsps) {
        // Map reverse complement query coordinates back to original query coordinates
        const size_t orig_q_start = q_len - hsp.query_end;
        const size_t orig_q_end = q_len - hsp.query_start;
        hsp.query_start = orig_q_start;
        hsp.query_end = orig_q_end;
        hsp.strand = Strand::Minus;
        results.push_back(std::move(hsp));
    }

    return results;
}

} // namespace blastcpp
