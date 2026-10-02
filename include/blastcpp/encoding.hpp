#pragma once

#include "blastcpp/types.hpp"
#include <cstdint>
#include <string_view>
#include <span>
#include <vector>
#include <string>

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
[[nodiscard]] std::vector<uint8_t> encode_sequence(std::string_view seq);

/**
 * @brief Decodes a span of nucleotide codes back into an ASCII string.
 *
 * @param codes Span of encoded nucleotide codes.
 * @return Decoded string.
 */
[[nodiscard]] std::string decode_sequence(std::span<const uint8_t> codes);

/**
 * @brief Returns the reverse complement of an encoded nucleotide sequence.
 *
 * @param codes Input span of encoded codes.
 * @return Reverse complement vector of codes.
 */
[[nodiscard]] std::vector<uint8_t> reverse_complement(std::span<const uint8_t> codes);

} // namespace blastcpp
