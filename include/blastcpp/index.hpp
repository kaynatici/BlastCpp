#pragma once

#include "blastcpp/types.hpp"
#include <cstdint>
#include <vector>
#include <span>

namespace blastcpp {

/**
 * @brief Represents an exact occurrence location of a k-mer in a target database sequence.
 */
struct KmerLocation {
    uint32_t seq_idx{0};     ///< Index of the sequence in the database
    uint32_t position{0};    ///< 0-based offset within the sequence
};

/**
 * @brief Index structure for fast k-mer lookup across a collection of nucleotide sequences.
 */
class KmerIndex {
public:
    /**
     * @brief Constructs an empty k-mer index for words of length k.
     *
     * @param k Length of the word / seed (e.g. 11 for standard blastn).
     */
    explicit KmerIndex(uint32_t k = 11);

    /**
     * @brief Builds the index from a collection of sequence records.
     *
     * @param db Database sequences to index.
     */
    void build(std::span<const SeqRecord> db);

    /**
     * @brief Finds all occurrences of a specific k-mer hash in the index.
     *
     * @param kmer_code Encoded 2-bit-per-base integer representation of the k-mer.
     * @return Span of occurrences.
     */
    [[nodiscard]] std::span<const KmerLocation> lookup(uint64_t kmer_code) const noexcept;

    /**
     * @brief Returns the k-mer length used by this index.
     */
    [[nodiscard]] uint32_t k() const noexcept { return k_; }

private:
    uint32_t k_{11};
    // Internal index storage will be populated in subsequent milestones
};

} // namespace blastcpp
