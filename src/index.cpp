#include "blastcpp/index.hpp"
#include "blastcpp/fasta.hpp"
#include <fstream>
#include <sstream>
#include <cstring>
#include <algorithm>
#include <type_traits>

namespace blastcpp {

namespace {

constexpr char MAGIC_DB[8] = {'B', 'L', 'S', 'T', 'D', 'B', '0', '1'};
constexpr char MAGIC_SEQ[8] = {'B', 'L', 'S', 'T', 'S', 'E', 'Q', '1'};
constexpr char MAGIC_IDX[8] = {'B', 'L', 'S', 'T', 'I', 'D', 'X', '1'};
constexpr uint32_t FORMAT_VERSION = 1;

template <typename T>
void write_val(std::ostream& os, const T& val) {
    static_assert(std::is_trivially_copyable_v<T>);
    os.write(reinterpret_cast<const char*>(&val), sizeof(T));
}

template <typename T>
void write_span(std::ostream& os, std::span<const T> span) {
    static_assert(std::is_trivially_copyable_v<T>);
    if (!span.empty()) {
        os.write(reinterpret_cast<const char*>(span.data()), static_cast<std::streamsize>(span.size_bytes()));
    }
}

template <typename T>
void read_val(std::istream& is, T& val) {
    static_assert(std::is_trivially_copyable_v<T>);
    is.read(reinterpret_cast<char*>(&val), sizeof(T));
    if (!is) {
        throw std::runtime_error("Corrupted database index file: unexpected end of stream");
    }
}

template <typename T>
void read_span(std::istream& is, std::span<T> span) {
    static_assert(std::is_trivially_copyable_v<T>);
    if (!span.empty()) {
        is.read(reinterpret_cast<char*>(span.data()), static_cast<std::streamsize>(span.size_bytes()));
        if (!is) {
            throw std::runtime_error("Corrupted database index file: unexpected end of stream");
        }
    }
}

void write_str(std::ostream& os, std::string_view s) {
    const uint32_t len = static_cast<uint32_t>(s.size());
    write_val(os, len);
    if (len > 0) {
        os.write(s.data(), static_cast<std::streamsize>(len));
    }
}

std::string read_str(std::istream& is) {
    uint32_t len = 0;
    read_val(is, len);
    std::string s(len, '\0');
    if (len > 0) {
        is.read(s.data(), static_cast<std::streamsize>(len));
        if (!is) {
            throw std::runtime_error("Corrupted database index file: unexpected end of stream");
        }
    }
    return s;
}

std::filesystem::path resolve_load_path(const std::filesystem::path& path_or_prefix) {
    if (std::filesystem::exists(path_or_prefix)) {
        return path_or_prefix;
    }
    std::filesystem::path with_ext = path_or_prefix;
    with_ext += ".bidx";
    if (std::filesystem::exists(with_ext)) {
        return with_ext;
    }
    throw std::runtime_error("Database file not found: " + path_or_prefix.string());
}

std::filesystem::path resolve_save_path(const std::filesystem::path& path_or_prefix) {
    std::filesystem::path out = path_or_prefix;
    if (out.extension() != ".bidx") {
        out += ".bidx";
    }
    return out;
}

} // anonymous namespace

// -----------------------------------------------------------------------------
// Database implementation
// -----------------------------------------------------------------------------

Database::Database(std::vector<SeqRecord> records) {
    static_assert(sizeof(uint32_t) == 4, "uint32_t must be 4 bytes");

    size_t total_bases = 0;
    for (const auto& rec : records) {
        total_bases += rec.codes.size();
    }

    if (total_bases > 0xFFFFFFFFULL) {
        throw std::runtime_error(
            "Database total sequence length (" + std::to_string(total_bases) +
            " bases) exceeds 4 GB limit supported by 32-bit offsets."
        );
    }

    const size_t n = records.size();
    seq_start_.reserve(n);
    seq_len_.reserve(n);
    seq_ids_.reserve(n);
    seq_descs_.reserve(n);
    data_.reserve(total_bases);

    uint32_t current_offset = 0;
    for (auto& rec : records) {
        const uint32_t len = static_cast<uint32_t>(rec.codes.size());
        seq_start_.push_back(current_offset);
        seq_len_.push_back(len);
        seq_ids_.push_back(std::move(rec.id));
        seq_descs_.push_back(std::move(rec.description));

        data_.insert(data_.end(), rec.codes.begin(), rec.codes.end());
        current_offset += len;
    }
}

Database Database::from_records(std::vector<SeqRecord> records) {
    return Database(std::move(records));
}

Database Database::from_fasta(const std::filesystem::path& fasta_path) {
    auto records = read_fasta_file(fasta_path);
    return Database(std::move(records));
}

std::span<const uint8_t> Database::sequence(size_t seq_idx) const {
    if (seq_idx >= seq_start_.size()) {
        throw std::out_of_range("Sequence index " + std::to_string(seq_idx) + " out of range");
    }
    return std::span<const uint8_t>(data_.data() + seq_start_[seq_idx], seq_len_[seq_idx]);
}

std::string_view Database::id(size_t seq_idx) const {
    if (seq_idx >= seq_ids_.size()) {
        throw std::out_of_range("Sequence index " + std::to_string(seq_idx) + " out of range");
    }
    return seq_ids_[seq_idx];
}

std::string_view Database::description(size_t seq_idx) const {
    if (seq_idx >= seq_descs_.size()) {
        throw std::out_of_range("Sequence index " + std::to_string(seq_idx) + " out of range");
    }
    return seq_descs_[seq_idx];
}

uint32_t Database::seq_start(size_t seq_idx) const {
    if (seq_idx >= seq_start_.size()) {
        throw std::out_of_range("Sequence index " + std::to_string(seq_idx) + " out of range");
    }
    return seq_start_[seq_idx];
}

uint32_t Database::seq_len(size_t seq_idx) const {
    if (seq_idx >= seq_len_.size()) {
        throw std::out_of_range("Sequence index " + std::to_string(seq_idx) + " out of range");
    }
    return seq_len_[seq_idx];
}

SeqLocation Database::global_to_local(uint32_t global_pos) const {
    if (seq_start_.empty() || global_pos >= data_.size()) {
        throw std::out_of_range(
            "Global position " + std::to_string(global_pos) +
            " is out of range for database with total length " + std::to_string(data_.size())
        );
    }

    if (seq_start_.size() == 1) {
        return SeqLocation{0, global_pos};
    }

    auto it = std::upper_bound(seq_start_.begin(), seq_start_.end(), global_pos);
    const size_t seq_idx = static_cast<size_t>(std::distance(seq_start_.begin(), it) - 1);
    const uint32_t local_pos = global_pos - seq_start_[seq_idx];

    return SeqLocation{static_cast<uint32_t>(seq_idx), local_pos};
}

void Database::clear() noexcept {
    data_.clear();
    seq_start_.clear();
    seq_len_.clear();
    seq_ids_.clear();
    seq_descs_.clear();
}

bool Database::operator==(const Database& other) const noexcept {
    return data_ == other.data_ &&
           seq_start_ == other.seq_start_ &&
           seq_len_ == other.seq_len_ &&
           seq_ids_ == other.seq_ids_ &&
           seq_descs_ == other.seq_descs_;
}

void Database::save(std::ostream& os) const {
    os.write(MAGIC_SEQ, 8);
    write_val(os, FORMAT_VERSION);
    const uint32_t num_seq = static_cast<uint32_t>(seq_start_.size());
    write_val(os, num_seq);
    const uint64_t total_len = static_cast<uint64_t>(data_.size());
    write_val(os, total_len);

    write_span<uint32_t>(os, seq_start_);
    write_span<uint32_t>(os, seq_len_);

    for (size_t i = 0; i < num_seq; ++i) {
        write_str(os, seq_ids_[i]);
        write_str(os, seq_descs_[i]);
    }

    write_span<uint8_t>(os, data_);
}

void Database::load(std::istream& is) {
    char magic[8];
    is.read(magic, 8);
    if (!is || std::memcmp(magic, MAGIC_SEQ, 8) != 0) {
        throw std::runtime_error("Invalid database file format: magic number mismatch");
    }

    uint32_t version = 0;
    read_val(is, version);
    if (version != FORMAT_VERSION) {
        throw std::runtime_error("Unsupported database format version: " + std::to_string(version));
    }

    uint32_t num_seq = 0;
    read_val(is, num_seq);
    uint64_t total_len = 0;
    read_val(is, total_len);

    if (total_len > 0xFFFFFFFFULL) {
        throw std::runtime_error("Database total length in file exceeds 4 GB limit");
    }

    seq_start_.resize(num_seq);
    seq_len_.resize(num_seq);
    seq_ids_.resize(num_seq);
    seq_descs_.resize(num_seq);
    data_.resize(static_cast<size_t>(total_len));

    read_span<uint32_t>(is, seq_start_);
    read_span<uint32_t>(is, seq_len_);

    for (size_t i = 0; i < num_seq; ++i) {
        seq_ids_[i] = read_str(is);
        seq_descs_[i] = read_str(is);
    }

    read_span<uint8_t>(is, data_);
}

void Database::save(const std::filesystem::path& path) const {
    std::ofstream out(path, std::ios::binary);
    if (!out) {
        throw std::runtime_error("Failed to open file for writing: " + path.string());
    }
    save(out);
}

Database Database::load(const std::filesystem::path& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        throw std::runtime_error("Failed to open file for reading: " + path.string());
    }
    Database db;
    db.load(in);
    return db;
}

// -----------------------------------------------------------------------------
// WordIndex implementation
// -----------------------------------------------------------------------------

WordIndex::WordIndex(uint32_t k, uint32_t max_occ)
    : k_(k), max_occ_(max_occ) {
    if (k < MIN_K || k > MAX_K) {
        throw std::invalid_argument(
            "Word size k=" + std::to_string(k) +
            " is out of allowed range [" + std::to_string(MIN_K) + ", " +
            std::to_string(MAX_K) + "] for direct-addressed CSR index."
        );
    }
}

void WordIndex::build(const Database& db) {
    static_assert(sizeof(uint32_t) == 4, "uint32_t must be 4 bytes");

    if (k_ < MIN_K || k_ > MAX_K) {
        throw std::invalid_argument(
            "Word size k=" + std::to_string(k_) +
            " is out of allowed range [" + std::to_string(MIN_K) + ", " +
            std::to_string(MAX_K) + "] for direct-addressed CSR index."
        );
    }

    if (db.total_length() > 0xFFFFFFFFULL) {
        throw std::runtime_error("Database total sequence length exceeds 4 GB limit for uint32_t index positions.");
    }

    const uint64_t num_buckets = 1ULL << (2 * k_);
    offsets_.assign(static_cast<size_t>(num_buckets + 1), 0);

    const size_t num_seqs = db.num_sequences();

    // Pass 1: Count frequencies of every k-mer
    for (size_t s = 0; s < num_seqs; ++s) {
        std::span<const uint8_t> seq = db.sequence(s);
        for_each_kmer(seq, k_, [&](size_t /*pos*/, uint64_t kmer) {
            ++offsets_[kmer + 1];
        });
    }

    // Pass 2: Apply max-occurrence cap (if enabled)
    if (max_occ_ > 0) {
        for (uint64_t b = 0; b < num_buckets; ++b) {
            if (offsets_[b + 1] > max_occ_) {
                offsets_[b + 1] = 0;
            }
        }
    }

    // Pass 3: Cumulative sum for CSR offsets
    for (uint64_t b = 0; b < num_buckets; ++b) {
        offsets_[b + 1] += offsets_[b];
    }

    const uint32_t total_positions = offsets_[num_buckets];
    positions_.resize(total_positions);

    // Pass 4: Populate positions array
    std::vector<uint32_t> write_heads(offsets_.begin(), offsets_.begin() + static_cast<size_t>(num_buckets));

    for (size_t s = 0; s < num_seqs; ++s) {
        const uint32_t start = db.seq_start(s);
        std::span<const uint8_t> seq = db.sequence(s);
        for_each_kmer(seq, k_, [&](size_t pos, uint64_t kmer) {
            if (offsets_[kmer + 1] > offsets_[kmer]) {
                const uint32_t global_pos = start + static_cast<uint32_t>(pos);
                positions_[write_heads[kmer]++] = global_pos;
            }
        });
    }
}

void WordIndex::build(std::span<const SeqRecord> records) {
    Database db(std::vector<SeqRecord>(records.begin(), records.end()));
    build(db);
}

std::span<const uint32_t> WordIndex::lookup(uint64_t packed_kmer) const noexcept {
    if (offsets_.empty()) {
        return {};
    }
    const uint64_t num_buckets = 1ULL << (2 * k_);
    if (packed_kmer >= num_buckets) {
        return {};
    }

    const uint32_t start_idx = offsets_[packed_kmer];
    const uint32_t end_idx = offsets_[packed_kmer + 1];

    return std::span<const uint32_t>(positions_.data() + start_idx, end_idx - start_idx);
}

void WordIndex::clear() noexcept {
    offsets_.clear();
    positions_.clear();
}

bool WordIndex::operator==(const WordIndex& other) const noexcept {
    return k_ == other.k_ &&
           max_occ_ == other.max_occ_ &&
           offsets_ == other.offsets_ &&
           positions_ == other.positions_;
}

void WordIndex::save(std::ostream& os) const {
    os.write(MAGIC_IDX, 8);
    write_val(os, FORMAT_VERSION);
    write_val(os, k_);
    write_val(os, max_occ_);
    const uint64_t num_pos = static_cast<uint64_t>(positions_.size());
    write_val(os, num_pos);
    const uint64_t num_buckets = 1ULL << (2 * k_);
    write_val(os, num_buckets);

    write_span<uint32_t>(os, offsets_);
    write_span<uint32_t>(os, positions_);
}

void WordIndex::load(std::istream& is) {
    char magic[8];
    is.read(magic, 8);
    if (!is || std::memcmp(magic, MAGIC_IDX, 8) != 0) {
        throw std::runtime_error("Invalid index file format: magic number mismatch");
    }

    uint32_t version = 0;
    read_val(is, version);
    if (version != FORMAT_VERSION) {
        throw std::runtime_error("Unsupported index format version: " + std::to_string(version));
    }

    read_val(is, k_);
    if (k_ < MIN_K || k_ > MAX_K) {
        throw std::runtime_error("Invalid k-mer size in index file: " + std::to_string(k_));
    }

    read_val(is, max_occ_);
    uint64_t num_pos = 0;
    read_val(is, num_pos);
    uint64_t num_buckets = 0;
    read_val(is, num_buckets);

    const uint64_t expected_buckets = 1ULL << (2 * k_);
    if (num_buckets != expected_buckets) {
        throw std::runtime_error("Index bucket count mismatch in file");
    }

    offsets_.resize(static_cast<size_t>(num_buckets + 1));
    positions_.resize(static_cast<size_t>(num_pos));

    read_span<uint32_t>(is, offsets_);
    read_span<uint32_t>(is, positions_);
}

void WordIndex::save(const std::filesystem::path& path) const {
    std::ofstream out(path, std::ios::binary);
    if (!out) {
        throw std::runtime_error("Failed to open file for writing: " + path.string());
    }
    save(out);
}

WordIndex WordIndex::load(const std::filesystem::path& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        throw std::runtime_error("Failed to open file for reading: " + path.string());
    }
    WordIndex idx;
    idx.load(in);
    return idx;
}

// -----------------------------------------------------------------------------
// DatabaseIndex implementation
// -----------------------------------------------------------------------------

DatabaseIndex DatabaseIndex::build_from_fasta(
    const std::filesystem::path& fasta_path,
    uint32_t k,
    uint32_t max_occ
) {
    Database db = Database::from_fasta(fasta_path);
    WordIndex idx(k, max_occ);
    idx.build(db);
    return DatabaseIndex(std::move(db), std::move(idx));
}

DatabaseIndex DatabaseIndex::build_from_records(
    std::vector<SeqRecord> records,
    uint32_t k,
    uint32_t max_occ
) {
    Database db = Database::from_records(std::move(records));
    WordIndex idx(k, max_occ);
    idx.build(db);
    return DatabaseIndex(std::move(db), std::move(idx));
}

void DatabaseIndex::save(std::ostream& os) const {
    os.write(MAGIC_DB, 8);
    write_val(os, FORMAT_VERSION);
    const uint32_t k = index_.k();
    write_val(os, k);
    const uint32_t max_occ = index_.max_occ();
    write_val(os, max_occ);
    const uint32_t num_seq = static_cast<uint32_t>(db_.num_sequences());
    write_val(os, num_seq);
    const uint64_t total_len = static_cast<uint64_t>(db_.total_length());
    write_val(os, total_len);
    const uint64_t num_pos = static_cast<uint64_t>(index_.num_positions());
    write_val(os, num_pos);
    const uint64_t num_buckets = 1ULL << (2 * k);
    write_val(os, num_buckets);

    // Database section
    write_span<uint32_t>(os, db_.seq_starts());
    write_span<uint32_t>(os, db_.seq_lengths());

    for (size_t i = 0; i < num_seq; ++i) {
        write_str(os, db_.id(i));
        write_str(os, db_.description(i));
    }

    write_span<uint8_t>(os, db_.raw_data());

    // WordIndex section
    write_span<uint32_t>(os, index_.offsets());
    write_span<uint32_t>(os, index_.positions());
}

void DatabaseIndex::load(std::istream& is) {
    char magic[8];
    is.read(magic, 8);
    if (!is || std::memcmp(magic, MAGIC_DB, 8) != 0) {
        throw std::runtime_error("Invalid database file format: magic number mismatch");
    }

    uint32_t version = 0;
    read_val(is, version);
    if (version != FORMAT_VERSION) {
        throw std::runtime_error("Unsupported database format version: " + std::to_string(version));
    }

    uint32_t k = 0;
    read_val(is, k);
    if (k < WordIndex::MIN_K || k > WordIndex::MAX_K) {
        throw std::runtime_error("Invalid k-mer size in database index file: " + std::to_string(k));
    }

    uint32_t max_occ = 0;
    read_val(is, max_occ);
    uint32_t num_seq = 0;
    read_val(is, num_seq);
    uint64_t total_len = 0;
    read_val(is, total_len);
    uint64_t num_pos = 0;
    read_val(is, num_pos);
    uint64_t num_buckets = 0;
    read_val(is, num_buckets);

    const uint64_t expected_buckets = 1ULL << (2 * k);
    if (num_buckets != expected_buckets) {
        throw std::runtime_error("Database bucket count mismatch in file");
    }

    if (total_len > 0xFFFFFFFFULL) {
        throw std::runtime_error("Database total sequence length exceeds 4 GB limit");
    }

    std::vector<uint32_t> seq_start(num_seq);
    std::vector<uint32_t> seq_len(num_seq);
    std::vector<std::string> seq_ids(num_seq);
    std::vector<std::string> seq_descs(num_seq);
    std::vector<uint8_t> data(static_cast<size_t>(total_len));

    read_span<uint32_t>(is, seq_start);
    read_span<uint32_t>(is, seq_len);

    for (size_t i = 0; i < num_seq; ++i) {
        seq_ids[i] = read_str(is);
        seq_descs[i] = read_str(is);
    }

    read_span<uint8_t>(is, data);

    std::vector<uint32_t> offsets(static_cast<size_t>(num_buckets + 1));
    std::vector<uint32_t> positions(static_cast<size_t>(num_pos));

    read_span<uint32_t>(is, offsets);
    read_span<uint32_t>(is, positions);

    // Reconstruct Database and WordIndex
    std::vector<SeqRecord> records;
    records.reserve(num_seq);
    for (size_t i = 0; i < num_seq; ++i) {
        SeqRecord rec;
        rec.id = std::move(seq_ids[i]);
        rec.description = std::move(seq_descs[i]);
        rec.codes.assign(
            data.begin() + seq_start[i],
            data.begin() + seq_start[i] + seq_len[i]
        );
        records.push_back(std::move(rec));
    }

    db_ = Database(std::move(records));
    index_ = WordIndex(k, max_occ);
    // Reload directly from loaded arrays into index_ by accessing methods
    // We can save/load cleanly or rebuild. Since we read exact offsets & positions,
    // let's assign them using an internal or load path:
    std::stringstream ss;
    ss.write(MAGIC_IDX, 8);
    write_val(ss, FORMAT_VERSION);
    write_val(ss, k);
    write_val(ss, max_occ);
    write_val(ss, num_pos);
    write_val(ss, num_buckets);
    write_span<uint32_t>(ss, offsets);
    write_span<uint32_t>(ss, positions);
    index_.load(ss);
}

void DatabaseIndex::save(const std::filesystem::path& path_or_prefix) const {
    const std::filesystem::path out_path = resolve_save_path(path_or_prefix);
    std::ofstream out(out_path, std::ios::binary);
    if (!out) {
        throw std::runtime_error("Failed to open file for writing: " + out_path.string());
    }
    save(out);
}

DatabaseIndex DatabaseIndex::load(const std::filesystem::path& path_or_prefix) {
    const std::filesystem::path in_path = resolve_load_path(path_or_prefix);
    std::ifstream in(in_path, std::ios::binary);
    if (!in) {
        throw std::runtime_error("Failed to open file for reading: " + in_path.string());
    }
    DatabaseIndex db_idx;
    db_idx.load(in);
    return db_idx;
}

} // namespace blastcpp
