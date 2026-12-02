#pragma once

#include "blastcpp/types.hpp"
#include "blastcpp/encoding.hpp"
#include <vector>
#include <span>
#include <string>
#include <string_view>
#include <optional>
#include <algorithm>

namespace blastcpp::testing {

/**
 * @brief Plain full O(m*n) Gotoh affine-gap Smith-Waterman reference implementation.
 * Used exclusively for test verification and validation against banded DP.
 */
inline std::optional<Hsp> reference_smith_waterman(
    std::span<const uint8_t> query,
    std::span<const uint8_t> subject,
    const ScoringScheme& scoring
) {
    if (query.empty() || subject.empty()) {
        return std::nullopt;
    }

    const int64_t m = static_cast<int64_t>(query.size());
    const int64_t n = static_cast<int64_t>(subject.size());
    const int32_t kNegInf = -1'000'000'000;

    const int32_t open_cost = scoring.gap_open + scoring.gap_extend;
    const int32_t ge = scoring.gap_extend;

    const size_t rows = static_cast<size_t>(m + 1);
    const size_t cols = static_cast<size_t>(n + 1);

    std::vector<int32_t> H(rows * cols, 0);
    std::vector<int32_t> E(rows * cols, kNegInf);
    std::vector<int32_t> F(rows * cols, kNegInf);

    auto idx = [cols](int64_t r, int64_t c) -> size_t {
        return static_cast<size_t>(r * static_cast<int64_t>(cols) + c);
    };

    int32_t max_score = 0;
    int64_t best_i = 0;
    int64_t best_j = 0;

    for (int64_t i = 1; i <= m; ++i) {
        for (int64_t j = 1; j <= n; ++j) {
            // E(i, j): Gap in subject (query base consumed)
            int32_t e_val = kNegInf;
            {
                int32_t h_up = H[idx(i - 1, j)];
                int32_t e_up = E[idx(i - 1, j)];
                int32_t from_h = (h_up > kNegInf / 2) ? (h_up - open_cost) : kNegInf;
                int32_t from_e = (e_up > kNegInf / 2) ? (e_up - ge) : kNegInf;
                e_val = std::max(from_h, from_e);
            }
            E[idx(i, j)] = e_val;

            // F(i, j): Gap in query (subject base consumed)
            int32_t f_val = kNegInf;
            {
                int32_t h_left = H[idx(i, j - 1)];
                int32_t f_left = F[idx(i, j - 1)];
                int32_t from_h = (h_left > kNegInf / 2) ? (h_left - open_cost) : kNegInf;
                int32_t from_f = (f_left > kNegInf / 2) ? (f_left - ge) : kNegInf;
                f_val = std::max(from_h, from_f);
            }
            F[idx(i, j)] = f_val;

            // Match / Mismatch
            uint8_t q_c = query[static_cast<size_t>(i - 1)];
            uint8_t s_c = subject[static_cast<size_t>(j - 1)];
            int32_t sub_score = (q_c < CODE_N && s_c < CODE_N && q_c == s_c)
                                ? scoring.match
                                : scoring.mismatch;

            int32_t h_diag = H[idx(i - 1, j - 1)] + sub_score;
            int32_t h_val = std::max({0, h_diag, e_val, f_val});
            H[idx(i, j)] = h_val;

            if (h_val > max_score) {
                max_score = h_val;
                best_i = i;
                best_j = j;
            }
        }
    }

    if (max_score <= 0) {
        return std::nullopt;
    }

    // Traceback
    std::string q_aligned;
    std::string s_aligned;
    q_aligned.reserve(rows + cols);
    s_aligned.reserve(rows + cols);

    enum class State { H_state, E_state, F_state };
    State curr_state = State::H_state;
    int64_t curr_i = best_i;
    int64_t curr_j = best_j;

    while (curr_i > 0 || curr_j > 0) {
        if (curr_state == State::H_state) {
            if (H[idx(curr_i, curr_j)] == 0) {
                break;
            }

            if (curr_i > 0 && curr_j > 0) {
                uint8_t q_c = query[static_cast<size_t>(curr_i - 1)];
                uint8_t s_c = subject[static_cast<size_t>(curr_j - 1)];
                int32_t sub_score = (q_c < CODE_N && s_c < CODE_N && q_c == s_c)
                                    ? scoring.match
                                    : scoring.mismatch;

                if (H[idx(curr_i, curr_j)] == H[idx(curr_i - 1, curr_j - 1)] + sub_score) {
                    q_aligned.push_back(decode_base(q_c));
                    s_aligned.push_back(decode_base(s_c));
                    --curr_i;
                    --curr_j;
                    continue;
                }
            }

            if (H[idx(curr_i, curr_j)] == E[idx(curr_i, curr_j)]) {
                curr_state = State::E_state;
                continue;
            }

            if (H[idx(curr_i, curr_j)] == F[idx(curr_i, curr_j)]) {
                curr_state = State::F_state;
                continue;
            }

            break;
        }

        if (curr_state == State::E_state) {
            if (curr_i <= 0) break;
            uint8_t q_c = query[static_cast<size_t>(curr_i - 1)];
            q_aligned.push_back(decode_base(q_c));
            s_aligned.push_back('-');

            if (E[idx(curr_i, curr_j)] == H[idx(curr_i - 1, curr_j)] - open_cost) {
                --curr_i;
                curr_state = State::H_state;
            } else {
                --curr_i;
                curr_state = State::E_state;
            }
            continue;
        }

        if (curr_state == State::F_state) {
            if (curr_j <= 0) break;
            uint8_t s_c = subject[static_cast<size_t>(curr_j - 1)];
            q_aligned.push_back('-');
            s_aligned.push_back(decode_base(s_c));

            if (F[idx(curr_i, curr_j)] == H[idx(curr_i, curr_j - 1)] - open_cost) {
                --curr_j;
                curr_state = State::H_state;
            } else {
                --curr_j;
                curr_state = State::F_state;
            }
            continue;
        }
    }

    std::reverse(q_aligned.begin(), q_aligned.end());
    std::reverse(s_aligned.begin(), s_aligned.end());

    Hsp hsp;
    hsp.query_start = static_cast<size_t>(curr_i);
    hsp.query_end = static_cast<size_t>(best_i);
    hsp.subj_start = static_cast<size_t>(curr_j);
    hsp.subj_end = static_cast<size_t>(best_j);
    hsp.score = max_score;
    hsp.strand = Strand::Plus;
    hsp.query_align = std::move(q_aligned);
    hsp.subj_align = std::move(s_aligned);

    return hsp;
}

} // namespace blastcpp::testing
