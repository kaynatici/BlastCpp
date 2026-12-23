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
#include <memory>
#include <optional>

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
 * @brief Forward declaration of RAII memory-mapping holder.
 */
class MmapHandle;

/**
 * @brief In-memory database holding multiple nucleotide sequences concatenated into
 * a contiguous byte vector, with sequence headers and boundary offsets. Supports both
 * heap-owned buffers and zero-copy mmap backing.
 */
class Database {
public:
    Database();
    ~Database();

    Database(const Database& other);
    Database& operator=(const Database& other);
    Database(Database&& other) noexcept;
    Database& operator=(Database&& other) noexcept;

    /**
     * @brief Constructs a Database from a collection of parsed SeqRecords.
     */
    explicit Database(std::vector<SeqRecord> records);

    [[nodiscard]] static Database from_records(std::vector<SeqRecord> records);
    [[nodiscard]] static Database from_fasta(const std::filesystem::path& fasta_path);

    [[nodiscard]] size_t num_sequences() const noexcept { return seq_start_view_.size(); }
    [[nodiscard]] size_t size() const noexcept { return num_sequences(); }
    [[nodiscard]] bool empty() const noexcept { return seq_start_view_.empty(); }
    [[nodiscard]] uint64_t total_length() const noexcept { return data_view_.size(); }

    [[nodiscard]] std::span<const uint8_t> sequence(size_t seq_idx) const;
    [[nodiscard]] std::span<const uint8_t> raw_data() const noexcept { return data_view_; }
    [[nodiscard]] std::string_view id(size_t seq_idx) const;
    [[nodiscard]] std::string_view description(size_t seq_idx) const;
    [[nodiscard]] uint32_t seq_start(size_t seq_idx) const;
    [[nodiscard]] uint32_t seq_len(size_t seq_idx) const;

    [[nodiscard]] std::span<const uint32_t> seq_starts() const noexcept { return seq_start_view_; }
    [[nodiscard]] std::span<const uint32_t> seq_lengths() const noexcept { return seq_len_view_; }

    [[nodiscard]] SeqLocation global_to_local(uint32_t global_pos) const;
    [[nodiscard]] SeqLocation global_to_local_hint(uint32_t global_pos, size_t& hint_idx) const;

    void save(std::ostream& os) const;
    void load(std::istream& is);
    void save(const std::filesystem::path& path) const;
    [[nodiscard]] static Database load(const std::filesystem::path& path);

    void clear() noexcept;
    bool operator==(const Database& other) const noexcept;

        void set_owned(
        uint32_t k,
        uint32_t max_occ,
        std::vector<uint32_t> offsets,
        std::vector<uint32_t> positions
    );

    void set_mmap_view(
        std::shared_ptr<const MmapHandle> handle,
        std::span<const uint8_t> data_view,
        std::span<const uint32_t> seq_start_view,
        std::span<const uint32_t> seq_len_view,
        std::vector<std::string_view> id_views,
        std::vector<std::string_view> desc_views
    );

private:
    void sync_views();

    std::vector<uint8_t> owned_data_;
    std::vector<uint32_t> owned_seq_start_;
    std::vector<uint32_t> owned_seq_len_;
    std::vector<std::string> owned_seq_ids_;
    std::vector<std::string> owned_seq_descs_;

    std::shared_ptr<const MmapHandle> mmap_handle_;
    std::span<const uint8_t> data_view_;
    std::span<const uint32_t> seq_start_view_;
    std::span<const uint32_t> seq_len_view_;
    std::vector<std::string_view> seq_id_views_;
    std::vector<std::string_view> seq_desc_views_;
};

/**
 * @brief High-performance direct-addressed CSR and sorted-table k-mer index.
 * Supports direct addressing (7 <= k <= 13) and fast sorted table (14 <= k <= 32, e.g. k=28).
 */
class WordIndex {
public:
    static constexpr uint32_t MIN_K = 7;
    static constexpr uint32_t MAX_K = 13;

    WordIndex();
    explicit WordIndex(uint32_t k, uint32_t max_occ = 0);
    ~WordIndex();

    WordIndex(const WordIndex& other);
    WordIndex& operator=(const WordIndex& other);
    WordIndex(WordIndex&& other) noexcept;
    WordIndex& operator=(WordIndex&& other) noexcept;

    void build(const Database& db);
    void build(std::span<const SeqRecord> records);

    [[nodiscard]] std::span<const uint32_t> lookup(uint64_t packed_kmer) const noexcept;

    [[nodiscard]] uint32_t k() const noexcept { return k_; }
    [[nodiscard]] uint32_t max_occ() const noexcept { return max_occ_; }
    [[nodiscard]] size_t num_positions() const noexcept { return positions_view_.size(); }
    [[nodiscard]] size_t num_kmers() const noexcept { return positions_view_.size(); }
    [[nodiscard]] bool empty() const noexcept { return positions_view_.empty(); }

    [[nodiscard]] bool is_direct_addressed() const noexcept { return true; }

    [[nodiscard]] std::span<const uint32_t> offsets() const noexcept { return offsets_view_; }
    [[nodiscard]] std::span<const uint32_t> positions() const noexcept { return positions_view_; }

    void save(std::ostream& os) const;
    void load(std::istream& is);
    void save(const std::filesystem::path& path) const;
    [[nodiscard]] static WordIndex load(const std::filesystem::path& path);

    void clear() noexcept;
    bool operator==(const WordIndex& other) const noexcept;

        void set_owned(
        uint32_t k,
        uint32_t max_occ,
        std::vector<uint32_t> offsets,
        std::vector<uint32_t> positions
    );

    void set_mmap_view(
        std::shared_ptr<const MmapHandle> handle,
        uint32_t k,
        uint32_t max_occ,
        std::span<const uint32_t> offsets_view,
        std::span<const uint32_t> positions_view
    );

private:
    void sync_views();

    uint32_t k_{11};
    uint32_t max_occ_{0};

    std::vector<uint32_t> owned_offsets_;
    std::vector<uint32_t> owned_positions_;

    std::shared_ptr<const MmapHandle> mmap_handle_;
    std::span<const uint32_t> offsets_view_;
    std::span<const uint32_t> positions_view_;
};

using KmerIndex = WordIndex;

/**
 * @brief Representation of a multi-volume database alias file (.nal).
 */
struct DatabaseAlias {
    std::string title;
    std::vector<std::filesystem::path> volume_paths;
    uint64_t total_length{0};
    size_t num_sequences{0};
};

[[nodiscard]] std::optional<DatabaseAlias> read_database_alias(const std::filesystem::path& path_or_prefix);
void write_database_alias(const std::filesystem::path& alias_path, const DatabaseAlias& alias);

/**
 * @brief Combined container encapsulating a sequence Database and WordIndex,
 * supporting both single-volume (.bidx) and multi-volume (.nal) databases with mmap.
 */
class DatabaseIndex {
public:
    DatabaseIndex() = default;
    DatabaseIndex(Database db, WordIndex index);

    // Multi-volume constructor
    DatabaseIndex(std::vector<DatabaseIndex> volumes, uint64_t total_len, size_t total_seqs);

    [[nodiscard]] static DatabaseIndex build_from_fasta(
        const std::filesystem::path& fasta_path,
        uint32_t k = 11,
        uint32_t max_occ = 0
    );

    [[nodiscard]] static DatabaseIndex build_from_records(
        std::vector<SeqRecord> records,
        uint32_t k = 11,
        uint32_t max_occ = 0
    );

    [[nodiscard]] static DatabaseIndex build_multi_volume_from_fasta(
        const std::filesystem::path& fasta_path,
        const std::filesystem::path& out_prefix,
        uint32_t k = 11,
        uint64_t max_vol_bases = 256'000'000,
        uint32_t max_occ = 0
    );

    [[nodiscard]] std::span<const uint32_t> lookup(uint64_t packed_kmer) const noexcept {
        return index_.lookup(packed_kmer);
    }

    [[nodiscard]] SeqLocation global_to_local(uint32_t global_pos) const {
        return db_.global_to_local(global_pos);
    }

    [[nodiscard]] const Database& database() const noexcept { return db_; }
    [[nodiscard]] const WordIndex& index() const noexcept { return index_; }
    [[nodiscard]] Database& database() noexcept { return db_; }
    [[nodiscard]] WordIndex& index() noexcept { return index_; }

    [[nodiscard]] bool is_multi_volume() const noexcept { return !volumes_.empty(); }
    [[nodiscard]] size_t num_volumes() const noexcept { return volumes_.empty() ? 1 : volumes_.size(); }
    [[nodiscard]] const std::vector<DatabaseIndex>& volumes() const noexcept { return volumes_; }
    [[nodiscard]] std::vector<DatabaseIndex>& volumes() noexcept { return volumes_; }

    [[nodiscard]] uint64_t total_length() const noexcept {
        return is_multi_volume() ? multi_total_length_ : db_.total_length();
    }
    [[nodiscard]] size_t num_sequences() const noexcept {
        return is_multi_volume() ? multi_num_sequences_ : db_.num_sequences();
    }

    void save(std::ostream& os) const;
    void load(std::istream& is);
    void save(const std::filesystem::path& path_or_prefix) const;

    [[nodiscard]] static DatabaseIndex load(const std::filesystem::path& path_or_prefix, bool use_mmap = true);
    [[nodiscard]] static DatabaseIndex load_mmap(const std::filesystem::path& path_or_prefix);

    bool operator==(const DatabaseIndex& other) const noexcept;

private:
    Database db_;
    WordIndex index_;
    std::vector<DatabaseIndex> volumes_;
    uint64_t multi_total_length_{0};
    size_t multi_num_sequences_{0};
};

} // namespace blastcpp
