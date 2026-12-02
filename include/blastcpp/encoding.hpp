#pragma once

#include "blastcpp/types.hpp"
#include <cstdint>
#include <cstddef>
#include <string_view>
#include <span>
#include <vector>
#include <string>
#include <optional>
#include <stdexcept>

namespace blastcpp {

/**
 * @brief Nucleotide code constants.
 * A=0, C=1, G=2, T=3, and N=4 (ambiguous / non-ACGT).
 */
inline constexpr uint8_t CODE_A = 0;
inline constexpr uint8_t CODE_C = 1;
inline constexpr uint8_t CODE_G = 2;
inline constexpr uint8_t CODE_T = 3;
inline constexpr uint8_t CODE_N = 4;

/**
 * @brief Converts an ASCII nucleotide character to its 1-byte code representation.
 * Case-insensitive: 'A'/'a' -> 0, 'C'/'c' -> 1, 'G'/'g' -> 2, 'T'/'t'/'U'/'u' -> 3, other -> 4.
 *
 * @param c ASCII character.
 * @return Encoded byte code (0-4).
 */
[[nodiscard]] constexpr uint8_t encode_base(char c) noexcept {
    switch (c) {
        case 'A': case 'a': return CODE_A;
        case 'C': case 'c': return CODE_C;
        case 'G': case 'g': return CODE_G;
        case 'T': case 't':
        case 'U': case 'u': return CODE_T;
        default:            return CODE_N;
    }
}

/**
 * @brief Converts an encoded nucleotide code back to an uppercase ASCII character.
 *
 * @param code Encoded byte code (0-4).
 * @return Uppercase ASCII character ('A', 'C', 'G', 'T', or 'N').
 */
[[nodiscard]] constexpr char decode_base(uint8_t code) noexcept {
    switch (code) {
        case CODE_A: return 'A';
        case CODE_C: return 'C';
        case CODE_G: return 'G';
        case CODE_T: return 'T';
        default:     return 'N';
    }
}

/**
 * @brief Computes the reverse complement of a nucleotide code.
 *
 * A <-> T, C <-> G, N -> N.
 *
 * @param code Encoded nucleotide code.
 * @return Complement encoded code.
 */
[[nodiscard]] constexpr uint8_t complement_base(uint8_t code) noexcept {
    switch (code) {
        case CODE_A: return CODE_T;
        case CODE_C: return CODE_G;
        case CODE_G: return CODE_C;
        case CODE_T: return CODE_A;
        default:     return CODE_N;
    }
}

/**
 * @brief Encodes a raw ASCII nucleotide sequence string into a vector of codes.
 *
 * @param seq Sequence string view.
 * @return Vector of encoded nucleotide codes.
 */
[[nodiscard]] std::vector<uint8_t> encode(std::string_view seq);

/**
 * @brief Alias for encode(std::string_view).
 */
[[nodiscard]] std::vector<uint8_t> encode_sequence(std::string_view seq);

/**
 * @brief Decodes a span of nucleotide codes back into an uppercase ASCII string.
 *
 * @param codes Span of encoded nucleotide codes.
 * @return Decoded string.
 */
[[nodiscard]] std::string decode(std::span<const uint8_t> codes);

/**
 * @brief Alias for decode(std::span<const uint8_t>).
 */
[[nodiscard]] std::string decode_sequence(std::span<const uint8_t> codes);

/**
 * @brief Returns the reverse complement of an encoded nucleotide sequence.
 * N codes remain N.
 *
 * @param codes Input span of encoded codes.
 * @return Reverse complement vector of codes.
 */
[[nodiscard]] std::vector<uint8_t> reverse_complement(std::span<const uint8_t> codes);

/**
 * @brief Packs a k-mer sequence window into a 2-bit-per-base integer (MSB first).
 *
 * If the window contains any ambiguous/wildcard base (N) or has size < k, returns std::nullopt.
 * Valid k values are between 4 and 31 inclusive.
 *
 * @param codes Span containing at least k encoded nucleotide codes.
 * @param k Word length (4 <= k <= 31).
 * @return 2-bit packed 64-bit integer, or std::nullopt if an N is present or span is too short.
 * @throws std::invalid_argument if k is outside [4, 31].
 */
[[nodiscard]] inline std::optional<uint64_t> pack_kmer(std::span<const uint8_t> codes, uint32_t k) {
    if (k < 4 || k > 31) {
        throw std::invalid_argument("k must be between 4 and 31 inclusive");
    }
    if (codes.size() < k) {
        return std::nullopt;
    }

    uint64_t packed = 0;
    for (size_t i = 0; i < k; ++i) {
        const uint8_t c = codes[i];
        if (c >= CODE_N) {
            return std::nullopt;
        }
        packed = (packed << 2) | static_cast<uint64_t>(c);
    }
    return packed;
}

/**
 * @brief Represents a valid k-mer match and its start offset within a sequence.
 */
struct KmerEntry {
    size_t position{0};  ///< 0-based start offset in the sequence
    uint64_t kmer{0};    ///< 2-bit packed representation of the k-mer

    bool operator==(const KmerEntry& other) const noexcept = default;
};

/**
 * @brief Yields (position, packed_kmer) for all valid k-mers in O(n) using rolling update.
 *
 * Automatically resets after encountering any ambiguous base (N), preventing
 * any k-mer containing N from being emitted.
 *
 * @tparam Callback Callable with signature void(size_t pos, uint64_t kmer).
 * @param codes Sequence codes to scan.
 * @param k Word length (4 <= k <= 31).
 * @param callback Invocable receiving (position, packed_kmer).
 * @throws std::invalid_argument if k is outside [4, 31].
 */
template <typename Callback>
void for_each_kmer(std::span<const uint8_t> codes, uint32_t k, Callback&& callback) {
    if (k < 4 || k > 31) {
        throw std::invalid_argument("k must be between 4 and 31 inclusive");
    }
    if (codes.size() < k) {
        return;
    }

    const uint64_t mask = (1ULL << (2 * k)) - 1;
    uint64_t packed = 0;
    size_t valid_run = 0;

    for (size_t i = 0; i < codes.size(); ++i) {
        const uint8_t c = codes[i];
        if (c < CODE_N) {
            packed = ((packed << 2) & mask) | static_cast<uint64_t>(c);
            ++valid_run;
            if (valid_run >= k) {
                callback(i + 1 - k, packed);
            }
        } else {
            valid_run = 0;
            packed = 0;
        }
    }
}

/**
 * @brief Extracts all valid (position, packed_kmer) pairs using an O(n) rolling window.
 *
 * @param codes Sequence codes to scan.
 * @param k Word length (4 <= k <= 31).
 * @return Vector of valid KmerEntry objects.
 * @throws std::invalid_argument if k is outside [4, 31].
 */
[[nodiscard]] inline std::vector<KmerEntry> extract_kmers(std::span<const uint8_t> codes, uint32_t k) {
    std::vector<KmerEntry> results;
    if (codes.size() >= k) {
        results.reserve(codes.size() - k + 1);
    }
    for_each_kmer(codes, k, [&](size_t pos, uint64_t kmer) {
        results.push_back(KmerEntry{pos, kmer});
    });
    return results;
}

} // namespace blastcpp
