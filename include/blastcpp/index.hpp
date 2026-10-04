#pragma once

#include "blastcpp/types.hpp"
#include "blastcpp/encoding.hpp"
#include <cstdint>
#include <cstddef>
#include <vector>
#include <span>
#include <string>
#include <string_view>
#include <filesystem>
#include <istream>
#include <ostream>
#include <stdexcept>

namespace blastcpp {

/**
 * @brief Represents a sequence location mapped from a global database offset.
 */
struct SeqLocation {
    uint32_t seq_idx{0};     ///< Index of the sequence in the database (0-based)
    uint32_t local_pos{0};    ///< 0-based offset within the individual sequence

    bool operator==(const SeqLocation& other) const noexcept = default;
};

/// Alias for backwards compatibility with Part 0 skeleton
using KmerLocation = SeqLocation;

/**
 * @brief In-memory database holding multiple nucleotide sequences concatenated into
 * a contiguous byte vector, with sequence headers and boundary offsets.
 */
class Database {
public:
    Database() = default;

    /**
     * @brief Constructs a Database from a collection of parsed SeqRecords.
     *
     * @param records Collection of sequence records.
     * @throws std::runtime_error if total database size exceeds 4 GB (uint32 offset limit).
     */
    explicit Database(std::vector<SeqRecord> records);

    /**
     * @brief Creates a Database from a collection of parsed SeqRecords.
     */
    [[nodiscard]] static Database from_records(std::vector<SeqRecord> records);

    /**
     * @brief Creates a Database by reading and parsing a FASTA file.
     *
     * @param fasta_path Path to the input FASTA file.
     */
    [[nodiscard]] static Database from_fasta(const std::filesystem::path& fasta_path);

    /**
     * @brief Returns the total number of sequences in the database.
     */
    [[nodiscard]] size_t num_sequences() const noexcept { return seq_start_.size(); }

    /**
     * @brief Alias for num_sequences().
     */
    [[nodiscard]] size_t size() const noexcept { return num_sequences(); }

    /**
     * @brief Returns true if the database contains no sequences.
     */
    [[nodiscard]] bool empty() const noexcept { return seq_start_.empty(); }

    /**
     * @brief Returns the total sequence length (in bases) concatenated across all sequences.
     */
    [[nodiscard]] uint64_t total_length() const noexcept { return data_.size(); }

    /**
     * @brief Returns a span over the encoded sequence bytes for sequence seq_idx.
     *
     * @param seq_idx 0-based sequence index.
     * @throws std::out_of_range if seq_idx >= num_sequences().
     */
    [[nodiscard]] std::span<const uint8_t> sequence(size_t seq_idx) const;

    /**
     * @brief Returns the raw concatenated sequence byte array.
     */
    [[nodiscard]] std::span<const uint8_t> raw_data() const noexcept { return data_; }

    /**
     * @brief Returns the sequence identifier for sequence seq_idx.
     */
    [[nodiscard]] std::string_view id(size_t seq_idx) const;

    /**
     * @brief Returns the sequence description for sequence seq_idx.
     */
    [[nodiscard]] std::string_view description(size_t seq_idx) const;

    /**
     * @brief Returns the global start offset of sequence seq_idx in the concatenated array.
     */
    [[nodiscard]] uint32_t seq_start(size_t seq_idx) const;

    /**
     * @brief Returns the length (in bases) of sequence seq_idx.
     */
    [[nodiscard]] uint32_t seq_len(size_t seq_idx) const;

    /**
     * @brief Returns all sequence start offsets.
     */
    [[nodiscard]] std::span<const uint32_t> seq_starts() const noexcept { return seq_start_; }

    /**
     * @brief Returns all sequence lengths.
     */
    [[nodiscard]] std::span<const uint32_t> seq_lengths() const noexcept { return seq_len_; }

    /**
     * @brief Maps a global database position back to (sequence index, local position)
     * using binary search over sequence start offsets.
     *
     * @param global_pos Global 0-based offset across the entire concatenated database.
     * @return Mapped SeqLocation.
     * @throws std::out_of_range if global_pos >= total_length() or database is empty.
     */
    [[nodiscard]] SeqLocation global_to_local(uint32_t global_pos) const;

    /**
     * @brief Serializes the database to a binary output stream.
     */
    void save(std::ostream& os) const;

    /**
     * @brief Deserializes the database from a binary input stream.
     */
    void load(std::istream& is);

    /**
     * @brief Serializes the database to a binary file.
     */
    void save(const std::filesystem::path& path) const;

    /**
     * @brief Deserializes the database from a binary file.
     */
    [[nodiscard]] static Database load(const std::filesystem::path& path);

    /**
     * @brief Clears all database data.
     */
    void clear() noexcept;

    bool operator==(const Database& other) const noexcept;

private:
    std::vector<uint8_t> data_;
    std::vector<uint32_t> seq_start_;
    std::vector<uint32_t> seq_len_;
    std::vector<std::string> seq_ids_;
    std::vector<std::string> seq_descs_;
};

/**
 * @brief High-performance direct-addressed CSR (Compressed Sparse Row / counting-sort)
 * k-mer index for fast seed lookup across database sequences.
 *
 * Direct addressing is supported for word sizes 7 <= k <= 13:
 * - k < 7: produces excessive spurious seed matches, unsuited for blastn indexing.
 * - k > 13: requires >= 4^14 (268M..4.29B) table entries exceeding safe memory feasibility
 *           (4^13 = 67.1M entries, ~268 MB; 4^14 = 268.4M entries, ~1.07 GB table alone).
 *
 * The index uses an offsets array of size 4^k + 1 and a contiguous positions array of
 * global 32-bit offsets (for databases < 4 GB).
 */
class WordIndex {
public:
    static constexpr uint32_t MIN_K = 7;
    static constexpr uint32_t MAX_K = 13;

    /**
     * @brief Constructs an empty WordIndex.
     *
     * @param k Word size (7 <= k <= 13, default 11).
     * @param max_occ Max-occurrence cap (0 = disabled). K-mers appearing more than
     *                max_occ times are excluded from the index.
     * @throws std::invalid_argument if k is outside [7, 13].
     */
    explicit WordIndex(uint32_t k = 11, uint32_t max_occ = 0);

    /**
     * @brief Builds the CSR counting-sort index from a Database.
     *
     * K-mers never cross sequence boundaries and never contain ambiguous base 'N'.
     *
     * @param db Input Database.
     */
    void build(const Database& db);

    /**
     * @brief Builds the CSR counting-sort index from parsed SeqRecords.
     *
     * @param records Span of SeqRecords.
     */
    void build(std::span<const SeqRecord> records);

    /**
     * @brief Looks up all global database positions for a 2-bit packed k-mer.
     *
     * @param packed_kmer 2-bit-per-base encoded k-mer integer.
     * @return Contiguous span of global 32-bit database offsets.
     */
    [[nodiscard]] std::span<const uint32_t> lookup(uint64_t packed_kmer) const noexcept;

    /**
     * @brief Returns the word size k.
     */
    [[nodiscard]] uint32_t k() const noexcept { return k_; }

    /**
     * @brief Returns the max-occurrence cap (0 = disabled).
     */
    [[nodiscard]] uint32_t max_occ() const noexcept { return max_occ_; }

    /**
     * @brief Returns the total number of indexed k-mer occurrences.
     */
    [[nodiscard]] size_t num_positions() const noexcept { return positions_.size(); }

    /**
     * @brief Alias for num_positions().
     */
    [[nodiscard]] size_t num_kmers() const noexcept { return positions_.size(); }

    /**
     * @brief Returns true if the index has not been built.
     */
    [[nodiscard]] bool empty() const noexcept { return offsets_.empty(); }

    /**
     * @brief Returns the CSR offsets array.
     */
    [[nodiscard]] std::span<const uint32_t> offsets() const noexcept { return offsets_; }

    /**
     * @brief Returns the CSR positions array.
     */
    [[nodiscard]] std::span<const uint32_t> positions() const noexcept { return positions_; }

    /**
     * @brief Serializes the index to a binary output stream.
     */
    void save(std::ostream& os) const;

    /**
     * @brief Deserializes the index from a binary input stream.
     */
    void load(std::istream& is);

    /**
     * @brief Serializes the index to a binary file.
     */
    void save(const std::filesystem::path& path) const;

    /**
     * @brief Deserializes the index from a binary file.
     */
    [[nodiscard]] static WordIndex load(const std::filesystem::path& path);

    /**
     * @brief Clears the index data.
     */
    void clear() noexcept;

    bool operator==(const WordIndex& other) const noexcept;

private:
    uint32_t k_{11};
    uint32_t max_occ_{0};
    std::vector<uint32_t> offsets_;
    std::vector<uint32_t> positions_;
};

/// Alias for backwards compatibility with Part 0 skeleton
using KmerIndex = WordIndex;

/**
 * @brief Combined container encapsulating a sequence Database and its pre-built WordIndex.
 */
class DatabaseIndex {
public:
    DatabaseIndex() = default;
    DatabaseIndex(Database db, WordIndex index)
        : db_(std::move(db)), index_(std::move(index)) {}

    /**
     * @brief Builds a complete DatabaseIndex directly from a FASTA file.
     *
     * @param fasta_path Path to input FASTA file.
     * @param k Word size (default 11, allowed 7..16).
     * @param max_occ Max occurrence cap (default 0 = disabled).
     */
    [[nodiscard]] static DatabaseIndex build_from_fasta(
        const std::filesystem::path& fasta_path,
        uint32_t k = 11,
        uint32_t max_occ = 0
    );

    /**
     * @brief Builds a complete DatabaseIndex from SeqRecord instances.
     */
    [[nodiscard]] static DatabaseIndex build_from_records(
        std::vector<SeqRecord> records,
        uint32_t k = 11,
        uint32_t max_occ = 0
    );

    /**
     * @brief Looks up all global positions for a packed k-mer.
     */
    [[nodiscard]] std::span<const uint32_t> lookup(uint64_t packed_kmer) const noexcept {
        return index_.lookup(packed_kmer);
    }

    /**
     * @brief Maps a global database position to (seq_idx, local_pos).
     */
    [[nodiscard]] SeqLocation global_to_local(uint32_t global_pos) const {
        return db_.global_to_local(global_pos);
    }

    [[nodiscard]] const Database& database() const noexcept { return db_; }
    [[nodiscard]] const WordIndex& index() const noexcept { return index_; }
    [[nodiscard]] Database& database() noexcept { return db_; }
    [[nodiscard]] WordIndex& index() noexcept { return index_; }

    /**
     * @brief Serializes the combined Database and WordIndex to a binary stream.
     */
    void save(std::ostream& os) const;

    /**
     * @brief Deserializes the combined Database and WordIndex from a binary stream.
     */
    void load(std::istream& is);

    /**
     * @brief Saves the database index to a file prefix (writes prefix.bidx or prefix if already .bidx).
     */
    void save(const std::filesystem::path& path_or_prefix) const;

    /**
     * @brief Loads the database index from a file path or prefix.
     */
    [[nodiscard]] static DatabaseIndex load(const std::filesystem::path& path_or_prefix);

    bool operator==(const DatabaseIndex& other) const noexcept {
        return db_ == other.db_ && index_ == other.index_;
    }

private:
    Database db_;
    WordIndex index_;
};

} // namespace blastcpp
