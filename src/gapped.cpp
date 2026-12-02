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

namespace {

// Per-cell traceback flags. Only these decisions are kept for the whole band;
// the scores themselves live in two rolling rows. This replaces a 12-byte
// DpCell per band cell with one byte while reproducing the original
// traceback decisions exactly (diagonal first, then E, then F).
enum TraceBits : uint8_t {
    kTraceHZero  = 1u << 0, ///< H(i,j) == 0: local alignment starts here
    kTraceHDiag  = 1u << 1, ///< H(i,j) == H(i-1,j-1) + s(i,j)
    kTraceHFromE = 1u << 2, ///< H(i,j) == E(i,j)
    kTraceHFromF = 1u << 3, ///< H(i,j) == F(i,j)
    kTraceEOpen  = 1u << 4, ///< E(i,j) == H(i-1,j) - (open + extend)
    kTraceFOpen  = 1u << 5, ///< F(i,j) == H(i,j-1) - (open + extend)
};

enum class WindowOutcome : uint8_t {
    Aligned,   ///< DP ran (an HSP may or may not have been found)
    TooLarge,  ///< even the seed span alone exceeds the DP cell budget
};

// Fills `out` with a gapless alignment of the seed span. Used when the seed
// is too long for a banded DP within the cell budget; the seed of the
// gapped stage is an ungapped HSP, so this alignment is exact.
Hsp gapless_alignment(
    std::span<const uint8_t> query,
    std::span<const uint8_t> subject,
    const Hsp& seed,
    const ScoringScheme& scoring
) {
    const size_t len = std::min(seed.query_end - seed.query_start, seed.subj_end - seed.subj_start);
    std::string q_aligned = decode(query.subspan(seed.query_start, len));
    std::string s_aligned = decode(subject.subspan(seed.subj_start, len));

    Hsp res;
    res.query_start = seed.query_start;
    res.query_end = seed.query_start + len;
    res.subj_start = seed.subj_start;
    res.subj_end = seed.subj_start + len;
    res.strand = seed.strand;
    res.score = score_alignment(q_aligned, s_aligned, scoring);
    for (size_t i = 0; i < len; ++i) {
        const uint8_t qc = query[seed.query_start + i];
        const uint8_t sc = subject[seed.subj_start + i];
        if (qc < CODE_N && sc < CODE_N && qc == sc) {
            ++res.identities;
        } else {
            ++res.mismatches;
        }
    }
    res.midline = build_midline(q_aligned, s_aligned);
    res.cigar = build_cigar(q_aligned, s_aligned);
    res.query_align = std::move(q_aligned);
    res.subj_align = std::move(s_aligned);
    return res;
}

} // anonymous namespace

static std::optional<Hsp> align_gapped_banded_single_window(
    std::span<const uint8_t> query,
    std::span<const uint8_t> subject,
    const Hsp& seed_hsp,
    const GappedOptions& options,
    int32_t current_flank,
    bool& hit_left,
    bool& hit_right,
    bool& window_capped,
    WindowOutcome& outcome
) {
    hit_left = false;
    hit_right = false;
    window_capped = false;
    outcome = WindowOutcome::Aligned;

    if (query.empty() || subject.empty()) {
        return std::nullopt;
    }

    const int32_t W = std::max(1, options.band_width);
    const int32_t K = 2 * W + 1;

    size_t flank = static_cast<size_t>(std::max(0, current_flank));

    // Bound the traceback matrix ((rows + 1) * K bytes) by shrinking the
    // flank around the seed. Rows are query positions in the window.
    if (options.max_dp_cells > 0) {
        const size_t max_rows = options.max_dp_cells / static_cast<size_t>(K);
        const size_t seed_rows = seed_hsp.query_end - seed_hsp.query_start;
        if (max_rows < 1 || seed_rows + 1 > max_rows) {
            outcome = WindowOutcome::TooLarge;
            return std::nullopt;
        }
        const size_t affordable_flank = (max_rows - 1 - seed_rows) / 2;
        if (flank > affordable_flank) {
            flank = affordable_flank;
            window_capped = true;
        }
    }

    const size_t q_start = (seed_hsp.query_start > flank) ? (seed_hsp.query_start - flank) : 0;
    const size_t q_end = std::min(query.size(), seed_hsp.query_end + flank);

    const size_t s_start = (seed_hsp.subj_start > flank) ? (seed_hsp.subj_start - flank) : 0;
    const size_t s_end = std::min(subject.size(), seed_hsp.subj_end + flank);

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

    const int32_t match_score = options.scoring.match;
    const int32_t mismatch_score = options.scoring.mismatch;
    const int32_t gap_extend = options.scoring.gap_extend;
    const int32_t open_cost = options.scoring.gap_open + gap_extend;

    // Band cell k of row i is column j = i + row_diag[i] - W + k. The band
    // centre is d_target on every row unless options.adaptive_band is set.
    std::vector<int64_t> row_diag(static_cast<size_t>(m + 1), d_target);
    std::vector<uint8_t> trace(static_cast<size_t>((m + 1) * K), 0);
    std::vector<DpCell> prev_row(static_cast<size_t>(K));
    std::vector<DpCell> curr_row(static_cast<size_t>(K));

    // Row 0
    for (int32_t k = 0; k < K; ++k) {
        const int64_t j = 0 + d_target - W + k;
        if (j >= 0 && j <= n) {
            prev_row[static_cast<size_t>(k)].H = 0;
            trace[static_cast<size_t>(k)] = kTraceHZero;
        }
    }

    int32_t best_score = 0;
    int64_t best_i = 0;
    int64_t best_j = 0;
    int32_t prev_row_best = 0;
    int64_t prev_row_best_j = 0;

    for (int64_t i = 1; i <= m; ++i) {
        std::fill(curr_row.begin(), curr_row.end(), DpCell{});
        uint8_t* const trace_row = &trace[static_cast<size_t>(i * K)];
        const uint8_t q_c = q_sub[static_cast<size_t>(i - 1)];

        int64_t diag_i = row_diag[static_cast<size_t>(i - 1)];
        if (options.adaptive_band && prev_row_best > 0) {
            const int64_t wanted = prev_row_best_j - (i - 1);
            diag_i += std::clamp<int64_t>(wanted - diag_i, -1, 1);
        }
        row_diag[static_cast<size_t>(i)] = diag_i;
        // Band index of column j in row i-1 is k + shift.
        const int64_t shift = diag_i - row_diag[static_cast<size_t>(i - 1)];
        int32_t row_best = 0;
        int64_t row_best_j = 0;

        for (int32_t k = 0; k < K; ++k) {
            const int64_t j = i + diag_i - W + k;
            if (j < 0 || j > n) {
                continue;
            }

            DpCell& cell = curr_row[static_cast<size_t>(k)];
            if (j == 0) {
                cell.H = 0;
                trace_row[k] = kTraceHZero;
                continue;
            }

            uint8_t flags = 0;

            // E(i, j): gap in subject, from row i-1 at band index k+1.
            int32_t e_val = kNegInf;
            const int64_t k_up = k + shift + 1;
            if (k_up >= 0 && k_up < K) {
                const int64_t prev_j = (i - 1) + row_diag[static_cast<size_t>(i - 1)] - W + k_up;
                if (prev_j >= 0 && prev_j <= n) {
                    const DpCell& up = prev_row[static_cast<size_t>(k_up)];
                    const int32_t from_h = (up.H > kNegInf / 2) ? (up.H - open_cost) : kNegInf;
                    const int32_t from_e = (up.E > kNegInf / 2) ? (up.E - gap_extend) : kNegInf;
                    e_val = std::max(from_h, from_e);
                    if (from_h != kNegInf && e_val == from_h) {
                        flags |= kTraceEOpen;
                    }
                }
            }
            cell.E = e_val;

            // F(i, j): gap in query, from row i at band index k-1.
            int32_t f_val = kNegInf;
            if (k > 0) {
                const int64_t prev_j = i + diag_i - W + (k - 1);
                if (prev_j >= 0 && prev_j <= n) {
                    const DpCell& left = curr_row[static_cast<size_t>(k - 1)];
                    const int32_t from_h = (left.H > kNegInf / 2) ? (left.H - open_cost) : kNegInf;
                    const int32_t from_f = (left.F > kNegInf / 2) ? (left.F - gap_extend) : kNegInf;
                    f_val = std::max(from_h, from_f);
                    if (from_h != kNegInf && f_val == from_h) {
                        flags |= kTraceFOpen;
                    }
                }
            }
            cell.F = f_val;

            // H(i, j): diagonal from (i-1, j-1), same band index k.
            int32_t h_diag = kNegInf;
            const int64_t k_diag = k + shift;
            const int64_t diag_j = (i - 1) + row_diag[static_cast<size_t>(i - 1)] - W + k_diag;
            if (k_diag >= 0 && k_diag < K && diag_j >= 0 && diag_j <= n) {
                const int32_t prev_h = prev_row[static_cast<size_t>(k_diag)].H;
                if (prev_h >= 0) {
                    const uint8_t s_c = s_sub[static_cast<size_t>(j - 1)];
                    const int32_t sub_score = (q_c < CODE_N && s_c < CODE_N && q_c == s_c)
                                              ? match_score
                                              : mismatch_score;
                    h_diag = prev_h + sub_score;
                }
            }

            const int32_t h_val = std::max({0, h_diag, e_val, f_val});
            cell.H = h_val;

            if (h_val == 0) flags |= kTraceHZero;
            if (h_diag != kNegInf && h_val == h_diag) flags |= kTraceHDiag;
            if (h_val == e_val) flags |= kTraceHFromE;
            if (h_val == f_val) flags |= kTraceHFromF;
            trace_row[k] = flags;

            if (h_val > best_score) {
                best_score = h_val;
                best_i = i;
                best_j = j;
            }
            if (h_val > row_best) {
                row_best = h_val;
                row_best_j = j;
            }
        }

        prev_row_best = row_best;
        prev_row_best_j = row_best_j;
        std::swap(prev_row, curr_row);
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
        const int64_t k_idx = curr_j - (curr_i + row_diag[static_cast<size_t>(curr_i)] - W);
        if (k_idx < 0 || k_idx >= K) {
            break;
        }

        const uint8_t flags = trace[static_cast<size_t>(curr_i * K + k_idx)];

        if (curr_state == MatrixState::InH) {
            if (flags & kTraceHZero) {
                break;
            }
            if (curr_i > 0 && curr_j > 0 && (flags & kTraceHDiag)) {
                q_aligned.push_back(decode_base(q_sub[static_cast<size_t>(curr_i - 1)]));
                s_aligned.push_back(decode_base(s_sub[static_cast<size_t>(curr_j - 1)]));
                --curr_i;
                --curr_j;
                continue;
            }
            if (flags & kTraceHFromE) {
                curr_state = MatrixState::InE;
                continue;
            }
            if (flags & kTraceHFromF) {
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
            q_aligned.push_back(decode_base(q_sub[static_cast<size_t>(curr_i - 1)]));
            s_aligned.push_back('-');
            const int64_t k_up = k_idx + (row_diag[static_cast<size_t>(curr_i)] -
                                          row_diag[static_cast<size_t>(curr_i - 1)]) + 1;
            curr_state = (k_up < 0 || k_up >= K || (flags & kTraceEOpen)) ? MatrixState::InH : MatrixState::InE;
            --curr_i;
            continue;
        }

        if (curr_state == MatrixState::InF) {
            // Gap in query (subject base consumed, query '-')
            if (curr_j <= 0) {
                break;
            }
            q_aligned.push_back('-');
            s_aligned.push_back(decode_base(s_sub[static_cast<size_t>(curr_j - 1)]));
            curr_state = (k_idx - 1 < 0 || (flags & kTraceFOpen)) ? MatrixState::InH : MatrixState::InF;
            --curr_j;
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
        bool window_capped = false;
        WindowOutcome outcome = WindowOutcome::Aligned;

        auto hsp_opt = align_gapped_banded_single_window(
            query, subject, seed_hsp, options, current_flank, hit_left, hit_right, window_capped, outcome
        );

        if (outcome == WindowOutcome::TooLarge) {
            // The seed span alone does not fit the DP budget. A gapless seed
            // (no alignment rows yet, i.e. an ungapped HSP) is reported as is;
            // an already gapped HSP cannot be improved within the budget.
            const bool seed_in_bounds = seed_hsp.query_end <= query.size() &&
                                        seed_hsp.subj_end <= subject.size() &&
                                        seed_hsp.query_start < seed_hsp.query_end;
            if (!seed_hsp.query_align && seed_hsp.gaps == 0 && seed_in_bounds) {
                Hsp gapless = gapless_alignment(query, subject, seed_hsp, options.scoring);
                if (gapless.score > 0 && gapless.score >= options.min_score) {
                    return gapless;
                }
            }
            return best_hsp;
        }

        if (hsp_opt) {
            best_hsp = std::move(hsp_opt);
        }

        // If neither boundary of the subwindow was reached, alignment terminated naturally.
        // Guarantees bit-exact reproduction for non-boundary alignments.
        if (!hit_left && !hit_right) {
            break;
        }

        // Stop if expansion limits reached, or the DP budget already capped the window.
        if (window_capped || exp_step >= max_expansions || current_flank >= max_flank) {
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
    // An explicit whole-sequence alignment is not subject to the DP budget.
    full_opts.max_dp_cells = 0;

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
