#include "blastcpp/ziparchive.hpp"

#include <zlib.h>

#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>

namespace blastcpp {

namespace {

constexpr uint32_t kLocalHeaderSig = 0x04034b50;
constexpr uint32_t kCentralHeaderSig = 0x02014b50;
constexpr uint32_t kEndOfCentralDirSig = 0x06054b50;
constexpr size_t kEndOfCentralDirSize = 22;
constexpr size_t kCentralHeaderSize = 46;
constexpr size_t kLocalHeaderSize = 30;

[[noreturn]] void fail(const std::string& what) {
    throw std::runtime_error("Invalid ZIP archive: " + what);
}

uint16_t u16(std::string_view d, size_t off) {
    if (off + 2 > d.size()) fail("truncated");
    return static_cast<uint16_t>(static_cast<uint8_t>(d[off]) |
                                 (static_cast<uint8_t>(d[off + 1]) << 8));
}

uint32_t u32(std::string_view d, size_t off) {
    if (off + 4 > d.size()) fail("truncated");
    return static_cast<uint32_t>(u16(d, off)) | (static_cast<uint32_t>(u16(d, off + 2)) << 16);
}

std::string inflate_raw(std::string_view compressed, size_t expected_size) {
    std::string out(expected_size, '\0');
    z_stream zs{};
    if (inflateInit2(&zs, -MAX_WBITS) != Z_OK) {
        fail("cannot initialise decompressor");
    }
    zs.next_in = reinterpret_cast<Bytef*>(const_cast<char*>(compressed.data()));
    zs.avail_in = static_cast<uInt>(compressed.size());
    zs.next_out = reinterpret_cast<Bytef*>(out.data());
    zs.avail_out = static_cast<uInt>(out.size());
    const int rc = inflate(&zs, Z_FINISH);
    const size_t produced = zs.total_out;
    inflateEnd(&zs);
    // Z_STREAM_END with exactly the declared size; Z_BUF_ERROR or Z_OK here
    // means the stream holds more (or less) data than the header declares.
    if (rc != Z_STREAM_END || produced != expected_size) {
        fail("corrupt deflate stream or wrong uncompressed size");
    }
    return out;
}

} // anonymous namespace

bool is_zip_archive(std::string_view data) noexcept {
    return data.size() >= 4 && std::memcmp(data.data(), "PK\x03\x04", 4) == 0;
}

std::vector<ZipEntry> read_zip_archive(std::string_view data, size_t max_total_uncompressed) {
    if (data.size() < kEndOfCentralDirSize) {
        fail("too short");
    }

    // The end-of-central-directory record is followed by a comment of at
    // most 65535 bytes; search backwards for its signature.
    size_t eocd = std::string_view::npos;
    const size_t search_floor = data.size() > kEndOfCentralDirSize + 0xFFFF
                                    ? data.size() - kEndOfCentralDirSize - 0xFFFF
                                    : 0;
    for (size_t pos = data.size() - kEndOfCentralDirSize + 1; pos-- > search_floor;) {
        if (u32(data, pos) == kEndOfCentralDirSig) {
            eocd = pos;
            break;
        }
    }
    if (eocd == std::string_view::npos) {
        fail("end of central directory not found");
    }

    const uint16_t entry_count = u16(data, eocd + 10);
    const uint32_t cd_size = u32(data, eocd + 12);
    const uint32_t cd_offset = u32(data, eocd + 16);
    if (entry_count == 0xFFFF || cd_size == 0xFFFFFFFF || cd_offset == 0xFFFFFFFF) {
        fail("ZIP64 archives are not supported");
    }
    if (static_cast<uint64_t>(cd_offset) + cd_size > eocd) {
        fail("central directory out of bounds");
    }

    std::vector<ZipEntry> entries;
    size_t total = 0;
    size_t pos = cd_offset;
    for (uint16_t i = 0; i < entry_count; ++i) {
        if (pos + kCentralHeaderSize > eocd || u32(data, pos) != kCentralHeaderSig) {
            fail("bad central directory entry");
        }
        const uint16_t flags = u16(data, pos + 8);
        const uint16_t method = u16(data, pos + 10);
        const uint32_t crc = u32(data, pos + 16);
        const uint32_t comp_size = u32(data, pos + 20);
        const uint32_t uncomp_size = u32(data, pos + 24);
        const uint16_t name_len = u16(data, pos + 28);
        const uint16_t extra_len = u16(data, pos + 30);
        const uint16_t comment_len = u16(data, pos + 32);
        const uint32_t local_offset = u32(data, pos + 42);
        if (pos + kCentralHeaderSize + name_len > eocd) {
            fail("entry name out of bounds");
        }
        std::string name(data.substr(pos + kCentralHeaderSize, name_len));
        pos += kCentralHeaderSize + name_len + extra_len + comment_len;

        if (flags & 0x1) {
            fail("encrypted entries are not supported");
        }
        if (comp_size == 0xFFFFFFFF || uncomp_size == 0xFFFFFFFF || local_offset == 0xFFFFFFFF) {
            fail("ZIP64 entries are not supported");
        }
        if (!name.empty() && name.back() == '/') {
            continue; // directory
        }
        if (uncomp_size > max_total_uncompressed - total) {
            fail("uncompressed size exceeds the limit");
        }

        // The local header repeats the name and may carry a different extra
        // field length; the data starts after both.
        if (static_cast<uint64_t>(local_offset) + kLocalHeaderSize > cd_offset ||
            u32(data, local_offset) != kLocalHeaderSig) {
            fail("bad local header");
        }
        const size_t data_start = static_cast<size_t>(local_offset) + kLocalHeaderSize +
                                  u16(data, local_offset + 26) + u16(data, local_offset + 28);
        if (data_start > cd_offset || comp_size > cd_offset - data_start) {
            fail("entry data out of bounds");
        }
        const std::string_view compressed = data.substr(data_start, comp_size);

        std::string contents;
        if (method == 0) {
            if (comp_size != uncomp_size) fail("stored entry size mismatch");
            contents.assign(compressed);
        } else if (method == 8) {
            contents = inflate_raw(compressed, uncomp_size);
        } else {
            fail("unsupported compression method " + std::to_string(method));
        }

        const uLong actual_crc = crc32(crc32(0L, Z_NULL, 0),
                                       reinterpret_cast<const Bytef*>(contents.data()),
                                       static_cast<uInt>(contents.size()));
        if (static_cast<uint32_t>(actual_crc) != crc) {
            fail("CRC mismatch in " + name);
        }
        total += contents.size();
        entries.push_back(ZipEntry{std::move(name), std::move(contents)});
    }
    return entries;
}

} // namespace blastcpp
