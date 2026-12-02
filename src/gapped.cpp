#include "blastcpp/gapped.hpp"
#include "blastcpp/encoding.hpp"
#include <algorithm>
#include <cassert>
#include <limits>
#include <unordered_map>

namespace blastcpp {

namespace {

constexpr int32_t kNegInf = -1'000'000'000;

struct DpCell {
    int32_t H{kNegInf};
    int32_t E{kNegInf};
    int32_t F{kNegInf};
};

enum class MatrixState : uint8_t {
    InH = 0,
    InE = 1,
    InF = 2
};

} // anonymous namespace

int64_t score_alignment(
    std::string_view q_align,
    std::string_view s_align,
    const ScoringScheme& scoring
) {
    if (q_align.size() != s_align.size()) {
        throw std::invalid_argument("Aligned strings must have identical lengths");
    }

    int64_t score = 0;
    bool in_gap_q = false;
    bool in_gap_s = false;

    for (size_t k = 0; k < q_align.size(); ++k) {
        const char qc = q_align[k];
        const char sc = s_align[k];

        if (qc != '-' && sc != '-') {
            in_gap_q = false;
            in_gap_s = false;
            if (qc != 'N' && sc != 'N' && qc == sc) {
                score += scoring.match;
            } else {
                score += scoring.mismatch;
            }
        } else if (qc == '-' && sc != '-') {
            // Gap in query (deletion relative to subject)
            in_gap_s = false;
            if (!in_gap_q) {
                score -= (scoring.gap_open + scoring.gap_extend);
                in_gap_q = true;
            } else {
                score -= scoring.gap_extend;
            }
        } else if (qc != '-' && sc == '-') {
            // Gap in subject (insertion relative to subject)
            in_gap_q = false;
            if (!in_gap_s) {
                score -= (scoring.gap_open + scoring.gap_extend);
                in_gap_s = true;
            } else {
                score -= scoring.gap_extend;
            }
        }
    }

    return score;
}

std::string build_midline(std::string_view q_align, std::string_view s_align) {
    if (q_align.size() != s_align.size()) {
        throw std::invalid_argument("Aligned strings must have identical lengths");
    }

    std::string mid;
    mid.reserve(q_align.size());
    for (size_t i = 0; i < q_align.size(); ++i) {
        const char qc = q_align[i];
        const char sc = s_align[i];
        if (qc != '-' && sc != '-' && qc != 'N' && sc != 'N' && qc == sc) {
            mid.push_back('|');
        } else {
            mid.push_back(' ');
        }
    }
    return mid;
}

std::string build_cigar(std::string_view q_align, std::string_view s_align) {
    if (q_align.empty()) {
        return "";
    }
    if (q_align.size() != s_align.size()) {
        throw std::invalid_argument("Aligned strings must have identical lengths");
    }

    std::string cigar;
    char current_op = 0;
    size_t count = 0;

    for (size_t i = 0; i < q_align.size(); ++i) {
        char op = 0;
        if (q_align[i] != '-' && s_align[i] != '-') {
            op = 'M';
        } else if (q_align[i] != '-' && s_align[i] == '-') {
            op = 'I';
        } else {
            op = 'D';
        }

        if (op == current_op) {
            ++count;
        } else {
            if (count > 0) {
                cigar += std::to_string(count);
                cigar += current_op;
            }
            current_op = op;
            count = 1;
        }
    }

    if (count > 0) {
        cigar += std::to_string(count);
        cigar += current_op;
    }

    return cigar;
}

static std::optional<Hsp> align_gapped_banded_single_window(
    std::span<const uint8_t> query,
    std::span<const uint8_t> subject,
    const Hsp& seed_hsp,
    const GappedOptions& options,
    int32_t current_flank,
    bool& hit_left,
    bool& hit_right
) {
    hit_left = false;
    hit_right = false;

    if (query.empty() || subject.empty()) {
        return std::nullopt;
    }

    const size_t q_flank = static_cast<size_t>(std::max(0, current_flank));
    const size_t s_flank = static_cast<size_t>(std::max(0, current_flank));

    const size_t q_start = (seed_hsp.query_start > q_flank) ? (seed_hsp.query_start - q_flank) : 0;
    const size_t q_end = std::min(query.size(), seed_hsp.query_end + q_flank);

    const size_t s_start = (seed_hsp.subj_start > s_flank) ? (seed_hsp.subj_start - s_flank) : 0;
    const size_t s_end = std::min(subject.size(), seed_hsp.subj_end + s_flank);

    if (q_end <= q_start || s_end <= s_start) {
        return std::nullopt;
    }

    const auto q_sub = query.subspan(q_start, q_end - q_start);
    const auto s_sub = subject.subspan(s_start, s_end - s_start);

    const int64_t m = static_cast<int64_t>(q_sub.size());
    const int64_t n = static_cast<int64_t>(s_sub.size());

    // Center diagonal in global coordinates
    const int64_t global_d0 = static_cast<int64_t>(seed_hsp.subj_start) - static_cast<int64_t>(seed_hsp.query_start);
    // Center diagonal translated into local window coordinates
    const int64_t d_target = global_d0 - (static_cast<int64_t>(s_start) - static_cast<int64_t>(q_start));

    const int32_t W = std::max(1, options.band_width);
    const int32_t K = 2 * W + 1;

    const int32_t match_score = options.scoring.match;
    const int32_t mismatch_score = options.scoring.mismatch;
    const int32_t gap_open = options.scoring.gap_open;
    const int32_t gap_extend = options.scoring.gap_extend;
    const int32_t open_cost = gap_open + gap_extend;

    // Grid indexed as: grid[i * K + k] where k = j - (i + d_target - W)
    std::vector<DpCell> grid(static_cast<size_t>((m + 1) * K));

    // Initialize row 0
    for (int32_t k = 0; k < K; ++k) {
        const int64_t j = 0 + d_target - W + k;
        if (j >= 0 && j <= n) {
            grid[0 * K + k].H = 0;
        }
    }

    int32_t best_score = 0;
    int64_t best_i = 0;
    int64_t best_j = 0;

    for (int64_t i = 1; i <= m; ++i) {
        DpCell* const row_curr = &grid[static_cast<size_t>(i * K)];
        const DpCell* const row_prev = &grid[static_cast<size_t>((i - 1) * K)];
        const uint8_t q_c = q_sub[static_cast<size_t>(i - 1)];

        for (int32_t k = 0; k < K; ++k) {
            const int64_t j = i + d_target - W + k;
            if (j < 0 || j > n) {
                continue;
            }

            if (j == 0) {
                row_curr[k].H = 0;
                continue;
            }

            // 1. Compute E(i, j): gap in subject (query base consumed from row i-1, col j)
            // In row i-1: k_up = j - ((i-1) + d_target - W) = k + 1
            int32_t e_val = kNegInf;
            if (k + 1 < K) {
                const int64_t prev_j = (i - 1) + d_target - W + (k + 1);
                if (prev_j >= 0 && prev_j <= n) {
                    const auto& up_cell = row_prev[k + 1];
                    const int32_t from_h = (up_cell.H > kNegInf / 2) ? (up_cell.H - open_cost) : kNegInf;
                    const int32_t from_e = (up_cell.E > kNegInf / 2) ? (up_cell.E - gap_extend) : kNegInf;
                    e_val = std::max(from_h, from_e);
                }
            }
            row_curr[k].E = e_val;

            // 2. Compute F(i, j): gap in query (subject base consumed from row i, col j-1)
            // In row i: k_left = (j - 1) - (i + d_target - W) = k - 1
            int32_t f_val = kNegInf;
            if (k > 0) {
                const int64_t prev_j = i + d_target - W + (k - 1);
                if (prev_j >= 0 && prev_j <= n) {
                    const auto& left_cell = row_curr[k - 1];
                    const int32_t from_h = (left_cell.H > kNegInf / 2) ? (left_cell.H - open_cost) : kNegInf;
                    const int32_t from_f = (left_cell.F > kNegInf / 2) ? (left_cell.F - gap_extend) : kNegInf;
                    f_val = std::max(from_h, from_f);
                }
            }
            row_curr[k].F = f_val;

            // 3. Compute H(i, j): match/mismatch diagonal
            // Diagonal cell is (i-1, j-1): in row i-1, k_diag = (j-1) - ((i-1) + d_target - W) = k
            int32_t h_diag = kNegInf;
            const int64_t diag_j = (i - 1) + d_target - W + k;
            if (diag_j >= 0 && diag_j <= n) {
                const int32_t prev_h = row_prev[k].H;
                if (prev_h >= 0) {
                    const uint8_t s_c = s_sub[static_cast<size_t>(j - 1)];
                    const int32_t sub_score = (q_c < CODE_N && s_c < CODE_N && q_c == s_c)
                                              ? match_score
                                              : mismatch_score;
                    h_diag = prev_h + sub_score;
                }
            }

            const int32_t h_val = std::max({0, h_diag, e_val, f_val});
            row_curr[k].H = h_val;

            if (h_val > best_score) {
                best_score = h_val;
                best_i = i;
                best_j = j;
            }
        }
    }

    if (best_score <= 0 || best_score < options.min_score) {
        return std::nullopt;
    }

    // Traceback
    std::string q_aligned;
    std::string s_aligned;
    q_aligned.reserve(static_cast<size_t>((m + n)));
    s_aligned.reserve(static_cast<size_t>((m + n)));

    int64_t curr_i = best_i;
    int64_t curr_j = best_j;
    MatrixState curr_state = MatrixState::InH;

    while (curr_i > 0 || curr_j > 0) {
        const int64_t k_idx = curr_j - (curr_i + d_target - W);
        if (k_idx < 0 || k_idx >= K) {
            break;
        }

        const size_t cell_idx = static_cast<size_t>(curr_i * K + k_idx);

        if (curr_state == MatrixState::InH) {
            if (grid[cell_idx].H == 0) {
                break;
            }

            if (curr_i > 0 && curr_j > 0) {
                const uint8_t q_c = q_sub[static_cast<size_t>(curr_i - 1)];
                const uint8_t s_c = s_sub[static_cast<size_t>(curr_j - 1)];
                const int32_t sub_score = (q_c < CODE_N && s_c < CODE_N && q_c == s_c)
                                          ? match_score
                                          : mismatch_score;
                const size_t diag_idx = static_cast<size_t>((curr_i - 1) * K + k_idx);
                const int32_t prev_h = grid[diag_idx].H;

                if (grid[cell_idx].H == prev_h + sub_score) {
                    q_aligned.push_back(decode_base(q_c));
                    s_aligned.push_back(decode_base(s_c));
                    --curr_i;
                    --curr_j;
                    continue;
                }
            }

            if (grid[cell_idx].H == grid[cell_idx].E) {
                curr_state = MatrixState::InE;
                continue;
            }

            if (grid[cell_idx].H == grid[cell_idx].F) {
                curr_state = MatrixState::InF;
                continue;
            }

            break;
        }

        if (curr_state == MatrixState::InE) {
            // Gap in subject (query base consumed, subject '-')
            if (curr_i <= 0) {
                break;
            }
            const uint8_t q_c = q_sub[static_cast<size_t>(curr_i - 1)];
            q_aligned.push_back(decode_base(q_c));
            s_aligned.push_back('-');

            const int64_t up_k = k_idx + 1;
            if (up_k < K) {
                const size_t up_idx = static_cast<size_t>((curr_i - 1) * K + up_k);
                const int32_t h_up = grid[up_idx].H;
                if (grid[cell_idx].E == h_up - open_cost) {
                    --curr_i;
                    curr_state = MatrixState::InH;
                } else {
                    --curr_i;
                    curr_state = MatrixState::InE;
                }
            } else {
                --curr_i;
                curr_state = MatrixState::InH;
            }
            continue;
        }

        if (curr_state == MatrixState::InF) {
            // Gap in query (subject base consumed, query '-')
            if (curr_j <= 0) {
                break;
            }
            const uint8_t s_c = s_sub[static_cast<size_t>(curr_j - 1)];
            q_aligned.push_back('-');
            s_aligned.push_back(decode_base(s_c));

            const int64_t left_k = k_idx - 1;
            if (left_k >= 0) {
                const size_t left_idx = static_cast<size_t>(curr_i * K + left_k);
                const int32_t h_left = grid[left_idx].H;
                if (grid[cell_idx].F == h_left - open_cost) {
                    --curr_j;
                    curr_state = MatrixState::InH;
                } else {
                    --curr_j;
                    curr_state = MatrixState::InF;
                }
            } else {
                --curr_j;
                curr_state = MatrixState::InH;
            }
            continue;
        }
    }

    std::reverse(q_aligned.begin(), q_aligned.end());
    std::reverse(s_aligned.begin(), s_aligned.end());

    size_t identities = 0;
    size_t mismatches = 0;
    size_t gap_opens = 0;
    size_t gaps = 0;
    bool in_gap_q = false;
    bool in_gap_s = false;

    for (size_t k = 0; k < q_aligned.size(); ++k) {
        const char qc = q_aligned[k];
        const char sc = s_aligned[k];

        if (qc == '-') {
            ++gaps;
            if (!in_gap_q) {
                ++gap_opens;
                in_gap_q = true;
            }
        } else {
            in_gap_q = false;
        }

        if (sc == '-') {
            ++gaps;
            if (!in_gap_s) {
                ++gap_opens;
                in_gap_s = true;
            }
        } else {
            in_gap_s = false;
        }

        if (qc != '-' && sc != '-') {
            if (qc != 'N' && sc != 'N' && qc == sc) {
                ++identities;
            } else {
                ++mismatches;
            }
        }
    }

    hit_left = (curr_i == 0 && q_start > 0) || (curr_j == 0 && s_start > 0);
    hit_right = (best_i == m && q_end < query.size()) || (best_j == n && s_end < subject.size());

    Hsp res;
    res.query_start = q_start + static_cast<size_t>(curr_i);
    res.query_end = q_start + static_cast<size_t>(best_i);
    res.subj_start = s_start + static_cast<size_t>(curr_j);
    res.subj_end = s_start + static_cast<size_t>(best_j);
    res.score = best_score;
    res.strand = seed_hsp.strand;
    res.midline = build_midline(q_aligned, s_aligned);
    res.cigar = build_cigar(q_aligned, s_aligned);
    res.query_align = std::move(q_aligned);
    res.subj_align = std::move(s_aligned);
    res.identities = identities;
    res.mismatches = mismatches;
    res.gap_opens = gap_opens;
    res.gaps = gaps;

    return res;
}

std::optional<Hsp> align_gapped_banded(
    std::span<const uint8_t> query,
    std::span<const uint8_t> subject,
    const Hsp& seed_hsp,
    const GappedOptions& options
) {
    if (query.empty() || subject.empty()) {
        return std::nullopt;
    }

    int32_t current_flank = std::max(0, options.flank);
    const int32_t max_flank = std::max(current_flank, options.max_flank);
    const int32_t max_expansions = std::max(0, options.max_expansions);

    std::optional<Hsp> best_hsp = std::nullopt;

    for (int32_t exp_step = 0; exp_step <= max_expansions; ++exp_step) {
        bool hit_left = false;
        bool hit_right = false;

        auto hsp_opt = align_gapped_banded_single_window(
            query, subject, seed_hsp, options, current_flank, hit_left, hit_right
        );

        if (hsp_opt) {
            best_hsp = std::move(hsp_opt);
        }

        // If neither boundary of the subwindow was reached, alignment terminated naturally.
        // Guarantees bit-exact reproduction for non-boundary alignments.
        if (!hit_left && !hit_right) {
            break;
        }

        // Stop if expansion limits reached
        if (exp_step >= max_expansions || current_flank >= max_flank) {
            break;
        }

        // Advance flank schedule: 100 -> 250 -> 500 -> 1000
        int32_t next_flank = current_flank;
        if (current_flank < 250) {
            next_flank = std::min(max_flank, 250);
        } else if (current_flank < 500) {
            next_flank = std::min(max_flank, 500);
        } else if (current_flank < 1000) {
            next_flank = std::min(max_flank, 1000);
        } else {
            next_flank = std::min(max_flank, current_flank * 2);
        }

        if (next_flank <= current_flank) {
            break;
        }
        current_flank = next_flank;
    }

    return best_hsp;
}

std::optional<Hsp> align_gapped_banded(
    std::span<const uint8_t> query,
    std::span<const uint8_t> subject,
    const GappedOptions& options,
    Strand strand
) {
    Hsp dummy_seed;
    dummy_seed.query_start = 0;
    dummy_seed.query_end = query.size();
    dummy_seed.subj_start = 0;
    dummy_seed.subj_end = subject.size();
    dummy_seed.strand = strand;

    // For whole-sequence alignment, flank should cover the full sequence length
    GappedOptions full_opts = options;
    full_opts.flank = static_cast<int32_t>(std::max(query.size(), subject.size()));

    return align_gapped_banded(query, subject, dummy_seed, full_opts);
}

namespace {

std::string reverse_complement_aligned(std::string_view aligned) {
    std::string out(aligned.rbegin(), aligned.rend());
    for (char& c : out) {
        if (c != '-') {
            c = decode_base(complement_base(encode_base(c)));
        }
    }
    return out;
}

} // anonymous namespace

void orient_minus_strand_alignment(Hsp& hsp) {
    if (!hsp.query_align || !hsp.subj_align) {
        return;
    }
    hsp.query_align = reverse_complement_aligned(*hsp.query_align);
    hsp.subj_align = reverse_complement_aligned(*hsp.subj_align);
    if (hsp.midline) {
        std::reverse(hsp.midline->begin(), hsp.midline->end());
    }
    hsp.cigar = build_cigar(*hsp.query_align, *hsp.subj_align);
}

void remove_overlapping_hsps(
    std::vector<Hsp>& hsps,
    double max_overlap_fraction
) {
    if (hsps.size() <= 1) {
        return;
    }

    // Sort descending by score; break ties by alignment length, then coordinates for determinism
    std::stable_sort(hsps.begin(), hsps.end(), [](const Hsp& a, const Hsp& b) {
        if (a.score != b.score) {
            return a.score > b.score;
        }
        const size_t len_a = (a.query_end - a.query_start) + (a.subj_end - a.subj_start);
        const size_t len_b = (b.query_end - b.query_start) + (b.subj_end - b.subj_start);
        if (len_a != len_b) {
            return len_a > len_b;
        }
        if (a.subj_idx != b.subj_idx) return a.subj_idx < b.subj_idx;
        if (a.query_start != b.query_start) return a.query_start < b.query_start;
        return a.subj_start < b.subj_start;
    });

    std::vector<Hsp> kept;
    kept.reserve(hsps.size());
    std::unordered_map<uint64_t, std::vector<size_t>> subject_accepted;

    for (const auto& cand : hsps) {
        bool redundant = false;
        const uint64_t key = (static_cast<uint64_t>(cand.subj_idx) << 1) |
                             (cand.strand == Strand::Plus ? 0ULL : 1ULL);
        auto it = subject_accepted.find(key);
        if (it != subject_accepted.end()) {
            for (size_t acc_idx : it->second) {
                const auto& acc = kept[acc_idx];

                const int64_t q_overlap = std::max<int64_t>(0,
                    std::min<int64_t>(static_cast<int64_t>(cand.query_end), static_cast<int64_t>(acc.query_end)) -
                    std::max<int64_t>(static_cast<int64_t>(cand.query_start), static_cast<int64_t>(acc.query_start))
                );

                const int64_t s_overlap = std::max<int64_t>(0,
                    std::min<int64_t>(static_cast<int64_t>(cand.subj_end), static_cast<int64_t>(acc.subj_end)) -
                    std::max<int64_t>(static_cast<int64_t>(cand.subj_start), static_cast<int64_t>(acc.subj_start))
                );

                const int64_t cand_q_len = static_cast<int64_t>(cand.query_end - cand.query_start);
                const int64_t acc_q_len = static_cast<int64_t>(acc.query_end - acc.query_start);
                const int64_t q_min_len = std::min(cand_q_len, acc_q_len);

                const int64_t cand_s_len = static_cast<int64_t>(cand.subj_end - cand.subj_start);
                const int64_t acc_s_len = static_cast<int64_t>(acc.subj_end - acc.subj_start);
                const int64_t s_min_len = std::min(cand_s_len, acc_s_len);

                if (q_min_len > 0 && s_min_len > 0) {
                    const double frac_q = static_cast<double>(q_overlap) / static_cast<double>(q_min_len);
                    const double frac_s = static_cast<double>(s_overlap) / static_cast<double>(s_min_len);

                    if (frac_q >= max_overlap_fraction && frac_s >= max_overlap_fraction) {
                        redundant = true;
                        break;
                    }
                }
            }
        }

        if (!redundant) {
            subject_accepted[key].push_back(kept.size());
            kept.push_back(cand);
        }
    }

    hsps = std::move(kept);
}

std::vector<Hsp> extend_hsps_gapped(
    std::span<const uint8_t> query,
    const Database& db,
    const std::vector<Hsp>& ungapped_hsps,
    const GappedOptions& options,
    std::stop_token stop
) {
    std::vector<Hsp> gapped_results;
    gapped_results.reserve(ungapped_hsps.size());

    // Sort ungapped seeds descending by score so high-scoring seeds expand first
    std::vector<Hsp> sorted_uhsps = ungapped_hsps;
    std::stable_sort(sorted_uhsps.begin(), sorted_uhsps.end(), [](const Hsp& a, const Hsp& b) {
        if (a.score != b.score) {
            return a.score > b.score;
        }
        const size_t len_a = (a.query_end - a.query_start) + (a.subj_end - a.subj_start);
        const size_t len_b = (b.query_end - b.query_start) + (b.subj_end - b.subj_start);
        return len_a > len_b;
    });

    std::unordered_map<uint64_t, std::vector<size_t>> gapped_by_subject;

    for (const auto& uhsp : sorted_uhsps) {
        throw_if_cancelled(stop);
        if (uhsp.subj_idx >= db.size()) {
            continue;
        }

        const uint64_t key = (static_cast<uint64_t>(uhsp.subj_idx) << 1) |
                             (uhsp.strand == Strand::Plus ? 0ULL : 1ULL);

        // Check if uhsp is already fully covered by a previously computed gapped alignment for this subject
        bool covered = false;
        auto it = gapped_by_subject.find(key);
        if (it != gapped_by_subject.end()) {
            for (size_t acc_idx : it->second) {
                const auto& acc = gapped_results[acc_idx];
                if (uhsp.query_start >= acc.query_start && uhsp.query_end <= acc.query_end &&
                    uhsp.subj_start >= acc.subj_start && uhsp.subj_end <= acc.subj_end) {
                    const int64_t d_seed = static_cast<int64_t>(uhsp.subj_start) - static_cast<int64_t>(uhsp.query_start);
                    const int64_t d_acc = static_cast<int64_t>(acc.subj_start) - static_cast<int64_t>(acc.query_start);
                    if (std::abs(d_seed - d_acc) <= options.band_width) {
                        covered = true;
                        break;
                    }
                }
            }
        }

        if (covered) {
            continue; // Skip running banded DP for redundant covered seed
        }

        const auto subj_codes = db.sequence(uhsp.subj_idx);

        auto gapped_opt = align_gapped_banded(query, subj_codes, uhsp, options);
        if (gapped_opt) {
            gapped_opt->subj_idx = uhsp.subj_idx;

            if (gapped_opt->score >= options.min_score) {
                gapped_by_subject[key].push_back(gapped_results.size());
                gapped_results.push_back(std::move(*gapped_opt));
            }
        }
    }

    remove_overlapping_hsps(gapped_results, options.max_overlap_fraction);
    return gapped_results;
}

std::vector<Hsp> search_gapped(
    std::span<const uint8_t> query,
    const Database& db,
    const WordIndex& index,
    const ExtensionOptions& ungapped_opts,
    const GappedOptions& gapped_opts,
    Strand strand
) {
    const auto ungapped_hsps = search_ungapped(query, db, index, ungapped_opts, strand);
    return extend_hsps_gapped(query, db, ungapped_hsps, gapped_opts);
}

std::vector<Hsp> search_gapped_both_strands(
    std::span<const uint8_t> query,
    const Database& db,
    const WordIndex& index,
    const ExtensionOptions& ungapped_opts,
    const GappedOptions& gapped_opts
) {
    std::vector<Hsp> all_hsps;

    // 1. Plus strand search
    auto plus_ungapped = search_ungapped(query, db, index, ungapped_opts, Strand::Plus);
    auto plus_gapped = extend_hsps_gapped(query, db, plus_ungapped, gapped_opts);
    all_hsps.insert(all_hsps.end(),
                    std::make_move_iterator(plus_gapped.begin()),
                    std::make_move_iterator(plus_gapped.end()));

    // 2. Minus strand search (using reverse complement of query)
    const auto rc_query = reverse_complement(query);
    auto minus_ungapped = search_ungapped(rc_query, db, index, ungapped_opts, Strand::Minus);

    // Map minus-strand ungapped HSP coordinates back before gapped extension or extend on RC query
    // In search_ungapped with Strand::Minus, query_start and query_end are already in RC query coordinates.
    // Let's extend gapped on rc_query, then map query_start/query_end to plus-strand query coordinates!
    auto minus_gapped = extend_hsps_gapped(rc_query, db, minus_ungapped, gapped_opts);

    const size_t q_len = query.size();
    for (auto& hsp : minus_gapped) {
        hsp.strand = Strand::Minus;
        const size_t rc_start = hsp.query_start;
        const size_t rc_end = hsp.query_end;
        hsp.query_start = q_len - rc_end;
        hsp.query_end = q_len - rc_start;
        orient_minus_strand_alignment(hsp);
    }

    all_hsps.insert(all_hsps.end(),
                    std::make_move_iterator(minus_gapped.begin()),
                    std::make_move_iterator(minus_gapped.end()));

    remove_overlapping_hsps(all_hsps, gapped_opts.max_overlap_fraction);
    return all_hsps;
}

} // namespace blastcpp
