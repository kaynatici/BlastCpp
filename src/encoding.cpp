#include "blastcpp/encoding.hpp"
#include <algorithm>

namespace blastcpp {

std::vector<uint8_t> encode(std::string_view seq) {
    std::vector<uint8_t> codes;
    codes.reserve(seq.size());
    for (char c : seq) {
        codes.push_back(encode_base(c));
    }
    return codes;
}

std::vector<uint8_t> encode_sequence(std::string_view seq) {
    return encode(seq);
}

std::string decode(std::span<const uint8_t> codes) {
    std::string s;
    s.reserve(codes.size());
    for (uint8_t code : codes) {
        s.push_back(decode_base(code));
    }
    return s;
}

std::string decode_sequence(std::span<const uint8_t> codes) {
    return decode(codes);
}

std::vector<uint8_t> reverse_complement(std::span<const uint8_t> codes) {
    std::vector<uint8_t> rc;
    rc.reserve(codes.size());
    for (auto it = codes.rbegin(); it != codes.rend(); ++it) {
        rc.push_back(complement_base(*it));
    }
    return rc;
}

} // namespace blastcpp
