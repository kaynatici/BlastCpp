#include "blastcpp/index.hpp"
#include "blastcpp/fasta.hpp"
#include <fstream>
#include <sstream>
#include <cstring>
#include <algorithm>
#include <type_traits>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>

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
    if (std::filesystem::exists(path_or_prefix) && !std::filesystem::is_directory(path_or_prefix)) {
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
// MmapHandle implementation
// -----------------------------------------------------------------------------

class MmapHandle {
public:
    MmapHandle() = default;
    explicit MmapHandle(const std::filesystem::path& path) {
        fd_ = ::open(path.string().c_str(), O_RDONLY);
        if (fd_ < 0) {
            throw std::runtime_error("Failed to open file for memory mapping: " + path.string());
        }
        struct stat st;
        if (::fstat(fd_, &st) != 0) {
            ::close(fd_);
            fd_ = -1;
            throw std::runtime_error("Failed to stat file for memory mapping: " + path.string());
        }
        size_ = static_cast<size_t>(st.st_size);
        if (size_ == 0) {
            addr_ = nullptr;
            return;
        }
        addr_ = ::mmap(nullptr, size_, PROT_READ, MAP_SHARED, fd_, 0);
        if (addr_ == MAP_FAILED) {
            ::close(fd_);
            fd_ = -1;
            addr_ = nullptr;
            throw std::runtime_error("mmap failed for file: " + path.string());
        }
#ifdef MADV_WILLNEED
        ::madvise(addr_, size_, MADV_WILLNEED);
#endif
    }

    ~MmapHandle() {
        if (addr_ && addr_ != MAP_FAILED && size_ > 0) {
            ::munmap(addr_, size_);
        }
        if (fd_ >= 0) {
            ::close(fd_);
        }
    }

    MmapHandle(const MmapHandle&) = delete;
    MmapHandle& operator=(const MmapHandle&) = delete;

    [[nodiscard]] const uint8_t* data() const noexcept { return static_cast<const uint8_t*>(addr_); }
    [[nodiscard]] size_t size() const noexcept { return size_; }

private:
    int fd_{-1};
    void* addr_{nullptr};
    size_t size_{0};
};

// -----------------------------------------------------------------------------
// Database implementation
// -----------------------------------------------------------------------------

Database::Database() {
    sync_views();
}

Database::~Database() = default;

void Database::sync_views() {
    if (mmap_handle_) {
        return; // mmap views are managed externally
    }
    data_view_ = owned_data_;
    seq_start_view_ = owned_seq_start_;
    seq_len_view_ = owned_seq_len_;

    seq_id_views_.clear();
    seq_id_views_.reserve(owned_seq_ids_.size());
    for (const auto& s : owned_seq_ids_) {
        seq_id_views_.emplace_back(s);
    }

    seq_desc_views_.clear();
    seq_desc_views_.reserve(owned_seq_descs_.size());
    for (const auto& s : owned_seq_descs_) {
        seq_desc_views_.emplace_back(s);
    }
}

Database::Database(const Database& other)
    : owned_data_(other.owned_data_),
      owned_seq_start_(other.owned_seq_start_),
      owned_seq_len_(other.owned_seq_len_),
      owned_seq_ids_(other.owned_seq_ids_),
      owned_seq_descs_(other.owned_seq_descs_),
      mmap_handle_(other.mmap_handle_) {
    if (mmap_handle_) {
        data_view_ = other.data_view_;
        seq_start_view_ = other.seq_start_view_;
        seq_len_view_ = other.seq_len_view_;
        seq_id_views_ = other.seq_id_views_;
        seq_desc_views_ = other.seq_desc_views_;
    } else {
        sync_views();
    }
}

Database& Database::operator=(const Database& other) {
    if (this != &other) {
        owned_data_ = other.owned_data_;
        owned_seq_start_ = other.owned_seq_start_;
        owned_seq_len_ = other.owned_seq_len_;
        owned_seq_ids_ = other.owned_seq_ids_;
        owned_seq_descs_ = other.owned_seq_descs_;
        mmap_handle_ = other.mmap_handle_;
        if (mmap_handle_) {
            data_view_ = other.data_view_;
            seq_start_view_ = other.seq_start_view_;
            seq_len_view_ = other.seq_len_view_;
            seq_id_views_ = other.seq_id_views_;
            seq_desc_views_ = other.seq_desc_views_;
        } else {
            sync_views();
        }
    }
    return *this;
}

Database::Database(Database&& other) noexcept
    : owned_data_(std::move(other.owned_data_)),
      owned_seq_start_(std::move(other.owned_seq_start_)),
      owned_seq_len_(std::move(other.owned_seq_len_)),
      owned_seq_ids_(std::move(other.owned_seq_ids_)),
      owned_seq_descs_(std::move(other.owned_seq_descs_)),
      mmap_handle_(std::move(other.mmap_handle_)),
      data_view_(other.data_view_),
      seq_start_view_(other.seq_start_view_),
      seq_len_view_(other.seq_len_view_),
      seq_id_views_(std::move(other.seq_id_views_)),
      seq_desc_views_(std::move(other.seq_desc_views_)) {
    if (!mmap_handle_) {
        sync_views();
    }
}

Database& Database::operator=(Database&& other) noexcept {
    if (this != &other) {
        owned_data_ = std::move(other.owned_data_);
        owned_seq_start_ = std::move(other.owned_seq_start_);
        owned_seq_len_ = std::move(other.owned_seq_len_);
        owned_seq_ids_ = std::move(other.owned_seq_ids_);
        owned_seq_descs_ = std::move(other.owned_seq_descs_);
        mmap_handle_ = std::move(other.mmap_handle_);
        data_view_ = other.data_view_;
        seq_start_view_ = other.seq_start_view_;
        seq_len_view_ = other.seq_len_view_;
        seq_id_views_ = std::move(other.seq_id_views_);
        seq_desc_views_ = std::move(other.seq_desc_views_);
        if (!mmap_handle_) {
            sync_views();
        }
    }
    return *this;
}

void Database::set_mmap_view(
    std::shared_ptr<const MmapHandle> handle,
    std::span<const uint8_t> data_view,
    std::span<const uint32_t> seq_start_view,
    std::span<const uint32_t> seq_len_view,
    std::vector<std::string_view> id_views,
    std::vector<std::string_view> desc_views
) {
    mmap_handle_ = std::move(handle);
    data_view_ = data_view;
    seq_start_view_ = seq_start_view;
    seq_len_view_ = seq_len_view;
    seq_id_views_ = std::move(id_views);
    seq_desc_views_ = std::move(desc_views);
    owned_data_.clear();
    owned_seq_start_.clear();
    owned_seq_len_.clear();
    owned_seq_ids_.clear();
    owned_seq_descs_.clear();
}

Database::Database(std::vector<SeqRecord> records) {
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
    owned_seq_start_.reserve(n);
    owned_seq_len_.reserve(n);
    owned_seq_ids_.reserve(n);
    owned_seq_descs_.reserve(n);
    owned_data_.reserve(total_bases);

    uint32_t current_offset = 0;
    for (auto& rec : records) {
        const uint32_t len = static_cast<uint32_t>(rec.codes.size());
        owned_seq_start_.push_back(current_offset);
        owned_seq_len_.push_back(len);
        owned_seq_ids_.push_back(std::move(rec.id));
        owned_seq_descs_.push_back(std::move(rec.description));

        owned_data_.insert(owned_data_.end(), rec.codes.begin(), rec.codes.end());
        current_offset += len;
    }

    sync_views();
}

Database Database::from_records(std::vector<SeqRecord> records) {
    return Database(std::move(records));
}

Database Database::from_fasta(const std::filesystem::path& fasta_path) {
    auto records = read_fasta_file(fasta_path);
    return Database(std::move(records));
}

std::span<const uint8_t> Database::sequence(size_t seq_idx) const {
    if (seq_idx >= seq_start_view_.size()) {
        throw std::out_of_range("Sequence index " + std::to_string(seq_idx) + " out of range");
    }
    return data_view_.subspan(seq_start_view_[seq_idx], seq_len_view_[seq_idx]);
}

std::string_view Database::id(size_t seq_idx) const {
    if (seq_idx >= seq_id_views_.size()) {
        throw std::out_of_range("Sequence index " + std::to_string(seq_idx) + " out of range");
    }
    return seq_id_views_[seq_idx];
}

std::string_view Database::description(size_t seq_idx) const {
    if (seq_idx >= seq_desc_views_.size()) {
        throw std::out_of_range("Sequence index " + std::to_string(seq_idx) + " out of range");
    }
    return seq_desc_views_[seq_idx];
}

uint32_t Database::seq_start(size_t seq_idx) const {
    if (seq_idx >= seq_start_view_.size()) {
        throw std::out_of_range("Sequence index " + std::to_string(seq_idx) + " out of range");
    }
    return seq_start_view_[seq_idx];
}

uint32_t Database::seq_len(size_t seq_idx) const {
    if (seq_idx >= seq_len_view_.size()) {
        throw std::out_of_range("Sequence index " + std::to_string(seq_idx) + " out of range");
    }
    return seq_len_view_[seq_idx];
}

SeqLocation Database::global_to_local_hint(uint32_t global_pos, size_t& hint_idx) const {
    if (seq_start_view_.empty() || global_pos >= data_view_.size()) {
        throw std::out_of_range(
            "Global position " + std::to_string(global_pos) +
            " is out of range for database with total length " + std::to_string(data_view_.size())
        );
    }

    if (seq_start_view_.size() == 1) {
        hint_idx = 0;
        return SeqLocation{0, global_pos};
    }

    const size_t n = seq_start_view_.size();
    if (hint_idx < n) {
        const uint32_t start = seq_start_view_[hint_idx];
        const uint32_t next_start = (hint_idx + 1 < n) ? seq_start_view_[hint_idx + 1] : static_cast<uint32_t>(data_view_.size());
        if (global_pos >= start && global_pos < next_start) {
            return SeqLocation{static_cast<uint32_t>(hint_idx), global_pos - start};
        }
        if (hint_idx + 1 < n) {
            const uint32_t next_next_start = (hint_idx + 2 < n) ? seq_start_view_[hint_idx + 2] : static_cast<uint32_t>(data_view_.size());
            if (global_pos >= next_start && global_pos < next_next_start) {
                hint_idx += 1;
                return SeqLocation{static_cast<uint32_t>(hint_idx), global_pos - next_start};
            }
        }
    }

    auto begin_it = (hint_idx < n && global_pos >= seq_start_view_[hint_idx])
                        ? (seq_start_view_.begin() + hint_idx)
                        : seq_start_view_.begin();
    auto it = std::upper_bound(begin_it, seq_start_view_.end(), global_pos);
    const size_t seq_idx = static_cast<size_t>(std::distance(seq_start_view_.begin(), it) - 1);
    hint_idx = seq_idx;

    return SeqLocation{static_cast<uint32_t>(seq_idx), global_pos - seq_start_view_[seq_idx]};
}

SeqLocation Database::global_to_local(uint32_t global_pos) const {
    size_t hint = 0;
    return global_to_local_hint(global_pos, hint);
}

void Database::clear() noexcept {
    owned_data_.clear();
    owned_seq_start_.clear();
    owned_seq_len_.clear();
    owned_seq_ids_.clear();
    owned_seq_descs_.clear();
    mmap_handle_.reset();
    sync_views();
}

bool Database::operator==(const Database& other) const noexcept {
    if (total_length() != other.total_length() || num_sequences() != other.num_sequences()) {
        return false;
    }
    if (!std::equal(raw_data().begin(), raw_data().end(), other.raw_data().begin())) {
        return false;
    }
    if (!std::equal(seq_starts().begin(), seq_starts().end(), other.seq_starts().begin())) {
        return false;
    }
    if (!std::equal(seq_lengths().begin(), seq_lengths().end(), other.seq_lengths().begin())) {
        return false;
    }
    for (size_t i = 0; i < num_sequences(); ++i) {
        if (id(i) != other.id(i) || description(i) != other.description(i)) {
            return false;
        }
    }
    return true;
}

void Database::save(std::ostream& os) const {
    os.write(MAGIC_SEQ, 8);
    write_val(os, FORMAT_VERSION);
    const uint32_t num_seq = static_cast<uint32_t>(seq_start_view_.size());
    write_val(os, num_seq);
    const uint64_t total_len = static_cast<uint64_t>(data_view_.size());
    write_val(os, total_len);

    write_span<uint32_t>(os, seq_start_view_);
    write_span<uint32_t>(os, seq_len_view_);

    for (size_t i = 0; i < num_seq; ++i) {
        write_str(os, id(i));
        write_str(os, description(i));
    }

    write_span<uint8_t>(os, data_view_);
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

    mmap_handle_.reset();
    owned_seq_start_.resize(num_seq);
    owned_seq_len_.resize(num_seq);
    owned_seq_ids_.resize(num_seq);
    owned_seq_descs_.resize(num_seq);
    owned_data_.resize(static_cast<size_t>(total_len));

    read_span<uint32_t>(is, owned_seq_start_);
    read_span<uint32_t>(is, owned_seq_len_);

    for (size_t i = 0; i < num_seq; ++i) {
        owned_seq_ids_[i] = read_str(is);
        owned_seq_descs_[i] = read_str(is);
    }

    read_span<uint8_t>(is, owned_data_);
    sync_views();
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

WordIndex::WordIndex() {
    sync_views();
}

WordIndex::WordIndex(uint32_t k, uint32_t max_occ)
    : k_(k), max_occ_(max_occ) {
    if (k < MIN_K || k > MAX_K) {
        throw std::invalid_argument(
            "Word size k=" + std::to_string(k) +
            " is out of allowed range [" + std::to_string(MIN_K) + ", " +
            std::to_string(MAX_K) + "]."
        );
    }
    sync_views();
}

WordIndex::~WordIndex() = default;

void WordIndex::sync_views() {
    if (mmap_handle_) {
        return;
    }
    offsets_view_ = owned_offsets_;
    positions_view_ = owned_positions_;
}

WordIndex::WordIndex(const WordIndex& other)
    : k_(other.k_),
      max_occ_(other.max_occ_),
      owned_offsets_(other.owned_offsets_),
      owned_positions_(other.owned_positions_),
      mmap_handle_(other.mmap_handle_) {
    if (mmap_handle_) {
        offsets_view_ = other.offsets_view_;
        positions_view_ = other.positions_view_;
    } else {
        sync_views();
    }
}

WordIndex& WordIndex::operator=(const WordIndex& other) {
    if (this != &other) {
        k_ = other.k_;
        max_occ_ = other.max_occ_;
        owned_offsets_ = other.owned_offsets_;
        owned_positions_ = other.owned_positions_;
        mmap_handle_ = other.mmap_handle_;
        if (mmap_handle_) {
            offsets_view_ = other.offsets_view_;
            positions_view_ = other.positions_view_;
        } else {
            sync_views();
        }
    }
    return *this;
}

WordIndex::WordIndex(WordIndex&& other) noexcept
    : k_(other.k_),
      max_occ_(other.max_occ_),
      owned_offsets_(std::move(other.owned_offsets_)),
      owned_positions_(std::move(other.owned_positions_)),
      mmap_handle_(std::move(other.mmap_handle_)),
      offsets_view_(other.offsets_view_),
      positions_view_(other.positions_view_) {
    if (!mmap_handle_) {
        sync_views();
    }
}

WordIndex& WordIndex::operator=(WordIndex&& other) noexcept {
    if (this != &other) {
        k_ = other.k_;
        max_occ_ = other.max_occ_;
        owned_offsets_ = std::move(other.owned_offsets_);
        owned_positions_ = std::move(other.owned_positions_);
        mmap_handle_ = std::move(other.mmap_handle_);
        offsets_view_ = other.offsets_view_;
        positions_view_ = other.positions_view_;
        if (!mmap_handle_) {
            sync_views();
        }
    }
    return *this;
}

void WordIndex::set_owned(
    uint32_t k,
    uint32_t max_occ,
    std::vector<uint32_t> offsets,
    std::vector<uint32_t> positions
) {
    mmap_handle_.reset();
    k_ = k;
    max_occ_ = max_occ;
    owned_offsets_ = std::move(offsets);
    owned_positions_ = std::move(positions);
    sync_views();
}

void WordIndex::set_mmap_view(
    std::shared_ptr<const MmapHandle> handle,
    uint32_t k,
    uint32_t max_occ,
    std::span<const uint32_t> offsets_view,
    std::span<const uint32_t> positions_view
) {
    mmap_handle_ = std::move(handle);
    k_ = k;
    max_occ_ = max_occ;
    offsets_view_ = offsets_view;
    positions_view_ = positions_view;
    owned_offsets_.clear();
    owned_positions_.clear();
}

void WordIndex::build(const Database& db) {
    if (k_ < MIN_K || k_ > MAX_K) {
        throw std::invalid_argument(
            "Word size k=" + std::to_string(k_) +
            " is out of allowed range [" + std::to_string(MIN_K) + ", " +
            std::to_string(MAX_K) + "]."
        );
    }

    if (db.total_length() > 0xFFFFFFFFULL) {
        throw std::runtime_error("Database total sequence length exceeds 4 GB limit for uint32_t index positions.");
    }

    mmap_handle_.reset();

    const size_t num_seqs = db.num_sequences();

    // Direct-addressed CSR counting sort
    const uint64_t num_buckets = 1ULL << (2 * k_);
    owned_offsets_.assign(static_cast<size_t>(num_buckets + 1), 0);

    for (size_t s = 0; s < num_seqs; ++s) {
        std::span<const uint8_t> seq = db.sequence(s);
        for_each_kmer(seq, k_, [&](size_t /*pos*/, uint64_t kmer) {
            ++owned_offsets_[kmer + 1];
        });
    }

    if (max_occ_ > 0) {
        for (uint64_t b = 0; b < num_buckets; ++b) {
            if (owned_offsets_[b + 1] > max_occ_) {
                owned_offsets_[b + 1] = 0;
            }
        }
    }

    for (uint64_t b = 0; b < num_buckets; ++b) {
        owned_offsets_[b + 1] += owned_offsets_[b];
    }

    const uint32_t total_positions = owned_offsets_[num_buckets];
    owned_positions_.resize(total_positions);

    std::vector<uint32_t> write_heads(owned_offsets_.begin(), owned_offsets_.begin() + static_cast<size_t>(num_buckets));

    for (size_t s = 0; s < num_seqs; ++s) {
        const uint32_t start = db.seq_start(s);
        std::span<const uint8_t> seq = db.sequence(s);
        for_each_kmer(seq, k_, [&](size_t pos, uint64_t kmer) {
            if (owned_offsets_[kmer + 1] > owned_offsets_[kmer]) {
                const uint32_t global_pos = start + static_cast<uint32_t>(pos);
                owned_positions_[write_heads[kmer]++] = global_pos;
            }
        });
    }

    sync_views();
}

void WordIndex::build(std::span<const SeqRecord> records) {
    Database db(std::vector<SeqRecord>(records.begin(), records.end()));
    build(db);
}

std::span<const uint32_t> WordIndex::lookup(uint64_t packed_kmer) const noexcept {
    if (positions_view_.empty() || offsets_view_.empty()) {
        return {};
    }
    const uint64_t num_buckets = 1ULL << (2 * k_);
    if (packed_kmer >= num_buckets) {
        return {};
    }
    const uint32_t start_idx = offsets_view_[packed_kmer];
    const uint32_t end_idx = offsets_view_[packed_kmer + 1];
    return positions_view_.subspan(start_idx, end_idx - start_idx);
}

void WordIndex::clear() noexcept {
    owned_offsets_.clear();
    owned_positions_.clear();
    mmap_handle_.reset();
    sync_views();
}

bool WordIndex::operator==(const WordIndex& other) const noexcept {
    if (k_ != other.k_ || max_occ_ != other.max_occ_) {
        return false;
    }
    if (positions_view_.size() != other.positions_view_.size()) {
        return false;
    }
    if (offsets_view_.size() != other.offsets_view_.size()) {
        return false;
    }
    return std::equal(positions_view_.begin(), positions_view_.end(), other.positions_view_.begin()) &&
           std::equal(offsets_view_.begin(), offsets_view_.end(), other.offsets_view_.begin());
}

void WordIndex::save(std::ostream& os) const {
    os.write(MAGIC_IDX, 8);
    write_val(os, FORMAT_VERSION);
    write_val(os, k_);
    write_val(os, max_occ_);
    const uint64_t num_pos = static_cast<uint64_t>(positions_view_.size());
    write_val(os, num_pos);
    const uint64_t num_buckets = 1ULL << (2 * k_);
    write_val(os, num_buckets);
    write_span<uint32_t>(os, offsets_view_);
    write_span<uint32_t>(os, positions_view_);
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

    mmap_handle_.reset();

    const uint64_t expected_buckets = 1ULL << (2 * k_);
    if (num_buckets != expected_buckets) {
        throw std::runtime_error("Index bucket count mismatch in file");
    }

    owned_offsets_.resize(static_cast<size_t>(expected_buckets + 1));
    owned_positions_.resize(static_cast<size_t>(num_pos));

    read_span<uint32_t>(is, owned_offsets_);
    read_span<uint32_t>(is, owned_positions_);

    sync_views();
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
// DatabaseAlias implementation
// -----------------------------------------------------------------------------

std::optional<DatabaseAlias> read_database_alias(const std::filesystem::path& path_or_prefix) {
    std::filesystem::path alias_path;
    if (path_or_prefix.extension() == ".nal" && std::filesystem::exists(path_or_prefix)) {
        alias_path = path_or_prefix;
    } else {
        std::filesystem::path candidate = path_or_prefix;
        candidate += ".nal";
        if (std::filesystem::exists(candidate)) {
            alias_path = candidate;
        } else {
            return std::nullopt;
        }
    }

    std::ifstream in(alias_path);
    if (!in) {
        return std::nullopt;
    }

    DatabaseAlias alias;
    const std::filesystem::path dir = alias_path.parent_path();
    std::string line;

    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') {
            continue;
        }
        std::istringstream iss(line);
        std::string token;
        if (!(iss >> token)) continue;

        if (token == "TITLE") {
            std::string t;
            std::getline(iss, t);
            size_t start = t.find_first_not_of(" 	");
            alias.title = (start != std::string::npos) ? t.substr(start) : "";
        } else if (token == "DBLIST") {
            std::string vol_str;
            while (iss >> vol_str) {
                std::filesystem::path vp(vol_str);
                if (vp.is_relative()) {
                    vp = dir / vp;
                }
                alias.volume_paths.push_back(vp);
            }
        } else if (token == "NSEQ") {
            iss >> alias.num_sequences;
        } else if (token == "LENGTH") {
            iss >> alias.total_length;
        }
    }

    if (alias.volume_paths.empty()) {
        return std::nullopt;
    }

    return alias;
}

void write_database_alias(const std::filesystem::path& alias_path, const DatabaseAlias& alias) {
    std::ofstream out(alias_path);
    if (!out) {
        throw std::runtime_error("Failed to write database alias file: " + alias_path.string());
    }
    out << "# Alias file created by blastcpp makedb\n";
    out << "TITLE " << alias.title << "\n";
    out << "DBLIST";
    for (const auto& p : alias.volume_paths) {
        out << " " << p.filename().string();
    }
    out << "\n";
    out << "NSEQ " << alias.num_sequences << "\n";
    out << "LENGTH " << alias.total_length << "\n";
}

// -----------------------------------------------------------------------------
// DatabaseIndex implementation
// -----------------------------------------------------------------------------

DatabaseIndex::DatabaseIndex(Database db, WordIndex index)
    : db_(std::move(db)), index_(std::move(index)) {}

DatabaseIndex::DatabaseIndex(std::vector<DatabaseIndex> volumes, uint64_t total_len, size_t total_seqs)
    : volumes_(std::move(volumes)), multi_total_length_(total_len), multi_num_sequences_(total_seqs) {
    if (!volumes_.empty()) {
        db_ = Database(); // placeholder
        index_ = WordIndex(volumes_.front().index().k());
    }
}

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

DatabaseIndex DatabaseIndex::build_multi_volume_from_fasta(
    const std::filesystem::path& fasta_path,
    const std::filesystem::path& out_prefix,
    uint32_t k,
    uint64_t max_vol_bases,
    uint32_t max_occ
) {
    auto all_records = read_fasta_file(fasta_path);
    if (all_records.empty()) {
        throw std::runtime_error("Input FASTA file is empty: " + fasta_path.string());
    }

    uint64_t total_bases = 0;
    for (const auto& r : all_records) {
        total_bases += r.codes.size();
    }

    if (max_vol_bases == 0 || total_bases <= max_vol_bases) {
        DatabaseIndex single_idx = DatabaseIndex::build_from_records(std::move(all_records), k, max_occ);
        single_idx.save(out_prefix);
        return single_idx;
    }

    std::vector<std::vector<SeqRecord>> volume_records;
    std::vector<SeqRecord> current_vol;
    uint64_t current_vol_bases = 0;

    for (auto& rec : all_records) {
        const uint64_t rec_len = rec.codes.size();
        if (!current_vol.empty() && current_vol_bases + rec_len > max_vol_bases) {
            volume_records.push_back(std::move(current_vol));
            current_vol.clear();
            current_vol_bases = 0;
        }
        current_vol_bases += rec_len;
        current_vol.push_back(std::move(rec));
    }
    if (!current_vol.empty()) {
        volume_records.push_back(std::move(current_vol));
    }

    const size_t num_vols = volume_records.size();
    std::vector<DatabaseIndex> vols;
    vols.reserve(num_vols);
    std::vector<std::filesystem::path> vol_paths;
    vol_paths.reserve(num_vols);

    const std::string prefix_str = out_prefix.string();
    for (size_t v = 0; v < num_vols; ++v) {
        char buf[32];
        std::snprintf(buf, sizeof(buf), ".%02zu.bidx", v);
        std::filesystem::path vol_path = prefix_str + buf;
        DatabaseIndex vol_idx = DatabaseIndex::build_from_records(std::move(volume_records[v]), k, max_occ);
        vol_idx.save(vol_path);
        vols.push_back(std::move(vol_idx));
        vol_paths.push_back(vol_path);
    }

    DatabaseAlias alias;
    alias.title = out_prefix.filename().string();
    alias.volume_paths = std::move(vol_paths);
    alias.total_length = total_bases;
    alias.num_sequences = all_records.size();

    std::filesystem::path alias_path = prefix_str + ".nal";
    write_database_alias(alias_path, alias);

    return DatabaseIndex(std::move(vols), total_bases, alias.num_sequences);
}

void DatabaseIndex::save(std::ostream& os) const {
    if (is_multi_volume()) {
        throw std::runtime_error("Cannot save multi-volume database as single stream. Save individual volumes instead.");
    }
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

    if (k <= WordIndex::MAX_K) {
        const uint64_t num_buckets = 1ULL << (2 * k);
        write_val(os, num_buckets);
    } else {
        const uint64_t num_buckets = 0;
        write_val(os, num_buckets);
    }

    // Database section
    write_span<uint32_t>(os, db_.seq_starts());
    write_span<uint32_t>(os, db_.seq_lengths());

    for (size_t i = 0; i < num_seq; ++i) {
        write_str(os, db_.id(i));
        write_str(os, db_.description(i));
    }

    write_span<uint8_t>(os, db_.raw_data());

    // Pad stream to 4-byte boundary for direct mmap alignment
    const auto current_pos = os.tellp();
    if (current_pos != -1) {
        const size_t rem = static_cast<size_t>(current_pos) % 4;
        if (rem != 0) {
            const size_t pad = 4 - rem;
            char zero[4] = {0, 0, 0, 0};
            os.write(zero, static_cast<std::streamsize>(pad));
        }
    }

    // WordIndex section
    if (k <= WordIndex::MAX_K) {
        write_span<uint32_t>(os, index_.offsets());
        write_span<uint32_t>(os, index_.positions());
    } else {
        index_.save(os);
    }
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

    if (total_len > 0xFFFFFFFFULL) {
        throw std::runtime_error("Database total length in file exceeds 4 GB limit");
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

    std::vector<SeqRecord> records;
    records.reserve(num_seq);
    for (size_t i = 0; i < num_seq; ++i) {
        SeqRecord rec;
        rec.id = std::move(seq_ids[i]);
        rec.description = std::move(seq_descs[i]);
        rec.codes.assign(data.begin() + seq_start[i], data.begin() + seq_start[i] + seq_len[i]);
        records.push_back(std::move(rec));
    }

    db_ = Database(std::move(records));

    WordIndex idx;
    std::vector<uint32_t> offsets(static_cast<size_t>(num_buckets + 1));
    std::vector<uint32_t> positions(static_cast<size_t>(num_pos));
    read_span<uint32_t>(is, offsets);
    read_span<uint32_t>(is, positions);
    idx.set_owned(k, max_occ, std::move(offsets), std::move(positions));
    index_ = std::move(idx);
}

void DatabaseIndex::save(const std::filesystem::path& path_or_prefix) const {
    std::filesystem::path out = resolve_save_path(path_or_prefix);
    std::ofstream os(out, std::ios::binary);
    if (!os) {
        throw std::runtime_error("Failed to open file for writing: " + out.string());
    }
    save(os);
}

DatabaseIndex DatabaseIndex::load_mmap(const std::filesystem::path& path_or_prefix) {
    std::filesystem::path bidx_path = resolve_load_path(path_or_prefix);
    auto handle = std::make_shared<MmapHandle>(bidx_path);
    const uint8_t* ptr = handle->data();
    const size_t total_file_size = handle->size();

    if (total_file_size < 48) {
        throw std::runtime_error("Corrupted database index file: size too small");
    }

    if (std::memcmp(ptr, MAGIC_DB, 8) != 0) {
        throw std::runtime_error("Invalid database file format: magic number mismatch");
    }

    size_t offset = 8;
    uint32_t version = *reinterpret_cast<const uint32_t*>(ptr + offset); offset += 4;
    if (version != FORMAT_VERSION) {
        throw std::runtime_error("Unsupported database format version: " + std::to_string(version));
    }

    uint32_t k = *reinterpret_cast<const uint32_t*>(ptr + offset); offset += 4;
    uint32_t max_occ = *reinterpret_cast<const uint32_t*>(ptr + offset); offset += 4;
    uint32_t num_seq = *reinterpret_cast<const uint32_t*>(ptr + offset); offset += 4;
    uint64_t total_len = *reinterpret_cast<const uint64_t*>(ptr + offset); offset += 8;
    uint64_t num_pos = *reinterpret_cast<const uint64_t*>(ptr + offset); offset += 8;
    uint64_t num_buckets = *reinterpret_cast<const uint64_t*>(ptr + offset); offset += 8;

    if (offset != 48) {
        throw std::runtime_error("Internal header offset mismatch");
    }

    std::span<const uint32_t> seq_start_span(reinterpret_cast<const uint32_t*>(ptr + offset), num_seq);
    offset += num_seq * sizeof(uint32_t);

    std::span<const uint32_t> seq_len_span(reinterpret_cast<const uint32_t*>(ptr + offset), num_seq);
    offset += num_seq * sizeof(uint32_t);

    std::vector<std::string_view> id_views;
    id_views.reserve(num_seq);
    std::vector<std::string_view> desc_views;
    desc_views.reserve(num_seq);

    for (size_t i = 0; i < num_seq; ++i) {
        uint32_t id_len = 0;
        std::memcpy(&id_len, ptr + offset, sizeof(uint32_t));
        offset += sizeof(uint32_t);
        id_views.emplace_back(reinterpret_cast<const char*>(ptr + offset), id_len);
        offset += id_len;

        uint32_t desc_len = 0;
        std::memcpy(&desc_len, ptr + offset, sizeof(uint32_t));
        offset += sizeof(uint32_t);
        desc_views.emplace_back(reinterpret_cast<const char*>(ptr + offset), desc_len);
        offset += desc_len;
    }

    std::span<const uint8_t> data_span(ptr + offset, static_cast<size_t>(total_len));
    offset += static_cast<size_t>(total_len);

    Database db;
    db.set_mmap_view(handle, data_span, seq_start_span, seq_len_span, std::move(id_views), std::move(desc_views));

    WordIndex idx;
    const size_t offsets_bytes = static_cast<size_t>(num_buckets + 1) * sizeof(uint32_t);
    const size_t positions_bytes = static_cast<size_t>(num_pos) * sizeof(uint32_t);

    // Check if padded to 4-byte boundary
    if (offset % sizeof(uint32_t) != 0) {
        const size_t pad = sizeof(uint32_t) - (offset % sizeof(uint32_t));
        if (offset + pad + offsets_bytes + positions_bytes <= total_file_size) {
            offset += pad;
        }
    }

    if (offset % sizeof(uint32_t) == 0 && offset + offsets_bytes + positions_bytes <= total_file_size) {
        std::span<const uint32_t> offsets_span(reinterpret_cast<const uint32_t*>(ptr + offset), static_cast<size_t>(num_buckets + 1));
        offset += offsets_bytes;
        std::span<const uint32_t> positions_span(reinterpret_cast<const uint32_t*>(ptr + offset), static_cast<size_t>(num_pos));
        idx.set_mmap_view(handle, k, max_occ, offsets_span, positions_span);
    } else {
        std::ifstream is(bidx_path, std::ios::binary);
        is.seekg(static_cast<std::streamoff>(offset));
        std::vector<uint32_t> offsets(static_cast<size_t>(num_buckets + 1));
        std::vector<uint32_t> positions(static_cast<size_t>(num_pos));
        read_span<uint32_t>(is, offsets);
        read_span<uint32_t>(is, positions);
        idx.set_owned(k, max_occ, std::move(offsets), std::move(positions));
    }

    return DatabaseIndex(std::move(db), std::move(idx));
}

DatabaseIndex DatabaseIndex::load(const std::filesystem::path& path_or_prefix, bool use_mmap) {
    auto alias_opt = read_database_alias(path_or_prefix);
    if (alias_opt) {
        std::vector<DatabaseIndex> vols;
        vols.reserve(alias_opt->volume_paths.size());
        for (const auto& vp : alias_opt->volume_paths) {
            vols.push_back(DatabaseIndex::load(vp, use_mmap));
        }
        return DatabaseIndex(std::move(vols), alias_opt->total_length, alias_opt->num_sequences);
    }

    std::filesystem::path bidx_path = resolve_load_path(path_or_prefix);
    if (use_mmap) {
        try {
            return load_mmap(bidx_path);
        } catch (const std::exception&) {
            // fallback to standard loading
        }
    }

    std::ifstream in(bidx_path, std::ios::binary);
    if (!in) {
        throw std::runtime_error("Failed to open file for reading: " + bidx_path.string());
    }
    DatabaseIndex db_idx;
    db_idx.load(in);
    return db_idx;
}

bool DatabaseIndex::operator==(const DatabaseIndex& other) const noexcept {
    if (is_multi_volume() != other.is_multi_volume()) {
        return false;
    }
    if (is_multi_volume()) {
        return multi_total_length_ == other.multi_total_length_ &&
               multi_num_sequences_ == other.multi_num_sequences_ &&
               volumes_ == other.volumes_;
    }
    return db_ == other.db_ && index_ == other.index_;
}

} // namespace blastcpp
