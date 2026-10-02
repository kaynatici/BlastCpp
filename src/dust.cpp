#include "blastcpp/dust.hpp"
#include <algorithm>

namespace blastcpp {

double dust_score(std::span<const uint8_t> window) noexcept {
    const size_t len = window.size();
    if (len < 3) {
        return 0.0;
    }

    std::array<uint32_t, 64> triplet_counts{};
    uint32_t packed = 0;
    size_t valid_run = 0;

    for (size_t i = 0; i < len; ++i) {
        const uint8_t code = window[i];
        if (code < CODE_N) {
            packed = ((packed << 2) & 0x3F) | static_cast<uint32_t>(code);
            ++valid_run;
            if (valid_run >= 3) {
                ++triplet_counts[packed];
            }
        } else {
            valid_run = 0;
            packed = 0;
        }
    }

    uint64_t sum_pairs = 0;
    for (size_t t = 0; t < 64; ++t) {
        const uint64_t count = triplet_counts[t];
        if (count > 1) {
            sum_pairs += (count * (count - 1)) / 2;
        }
    }

    return (10.0 * static_cast<double>(sum_pairs)) / static_cast<double>(len - 1);
}

double dust_score(std::string_view window_seq) {
    std::vector<uint8_t> codes = encode(window_seq);
    return dust_score(std::span<const uint8_t>(codes));
}

void dust_mask_in_place(
    std::span<uint8_t> seq,
    size_t window_size,
    double threshold
) {
    const size_t len = seq.size();
    if (len == 0) {
        return;
    }

    if (len < window_size) {
        if (dust_score(seq) >= threshold) {
            std::fill(seq.begin(), seq.end(), CODE_N);
        }
        return;
    }

    std::vector<bool> should_mask(len, false);
    for (size_t i = 0; i + window_size <= len; ++i) {
        const double score = dust_score(seq.subspan(i, window_size));
        if (score >= threshold) {
            for (size_t j = i; j < i + window_size; ++j) {
                should_mask[j] = true;
            }
        }
    }

    for (size_t i = 0; i < len; ++i) {
        if (should_mask[i]) {
            seq[i] = CODE_N;
        }
    }
}

std::vector<uint8_t> dust_mask(
    std::span<const uint8_t> seq,
    size_t window_size,
    double threshold
) {
    std::vector<uint8_t> result(seq.begin(), seq.end());
    dust_mask_in_place(std::span<uint8_t>(result), window_size, threshold);
    return result;
}

} // namespace blastcpp
