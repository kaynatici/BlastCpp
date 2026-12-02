#include "blastcpp/fasta.hpp"
#include "blastcpp/encoding.hpp"
#include <fstream>
#include <sstream>
#include <cctype>
#include <optional>
#include <algorithm>

namespace blastcpp {

namespace {

[[nodiscard]] bool is_blank_line(std::string_view line) noexcept {
    for (char c : line) {
        if (!std::isspace(static_cast<unsigned char>(c))) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] std::string_view trim_whitespace(std::string_view sv) noexcept {
    while (!sv.empty() && std::isspace(static_cast<unsigned char>(sv.front()))) {
        sv.remove_prefix(1);
    }
    while (!sv.empty() && std::isspace(static_cast<unsigned char>(sv.back()))) {
        sv.remove_suffix(1);
    }
    return sv;
}

} // namespace

std::vector<SeqRecord> read_fasta(std::istream& input) {
    std::vector<SeqRecord> records;
    std::optional<SeqRecord> current;
    std::string line;
    bool seen_header = false;

    while (std::getline(input, line)) {
        // Strip trailing carriage return for CRLF compatibility
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }

        if (is_blank_line(line)) {
            continue;
        }

        if (line.front() == '>') {
            // New header line encountered
            seen_header = true;
            if (current.has_value()) {
                if (current->codes.empty()) {
                    throw FastaError("Sequence for record '" + current->id + "' is empty");
                }
                records.push_back(std::move(*current));
                current.reset();
            }

            std::string_view header = std::string_view(line).substr(1);
            header = trim_whitespace(header);
            if (header.empty()) {
                throw FastaError("FASTA header line is missing sequence identifier");
            }

            // Extract ID (first non-whitespace token) and description (rest of line)
            size_t ws_pos = 0;
            while (ws_pos < header.size() && !std::isspace(static_cast<unsigned char>(header[ws_pos]))) {
                ++ws_pos;
            }

            SeqRecord rec;
            rec.id = std::string(header.substr(0, ws_pos));
            if (ws_pos < header.size()) {
                std::string_view desc = header.substr(ws_pos);
                rec.description = std::string(trim_whitespace(desc));
            } else {
                rec.description.clear();
            }

            current = std::move(rec);
        } else {
            // Sequence line
            if (!seen_header || !current.has_value()) {
                throw FastaError("Invalid FASTA input: sequence content found before header line");
            }

            for (char c : line) {
                if (std::isspace(static_cast<unsigned char>(c))) {
                    continue;
                }
                // Strip gap symbols and stop codons
                if (c == '*' || c == '-') {
                    continue;
                }
                if (std::isalpha(static_cast<unsigned char>(c))) {
                    current->codes.push_back(encode_base(c));
                } else {
                    throw FastaError(std::string("Invalid non-alphabetic character in sequence: '") + c + "'");
                }
            }
        }
    }

    if (current.has_value()) {
        if (current->codes.empty()) {
            throw FastaError("Sequence for record '" + current->id + "' is empty");
        }
        records.push_back(std::move(*current));
    }

    if (records.empty()) {
        throw FastaError("FASTA input is empty");
    }

    return records;
}

std::vector<SeqRecord> read_fasta(std::string_view fasta_content) {
    std::istringstream stream{std::string(fasta_content)};
    return read_fasta(stream);
}

std::vector<SeqRecord> read_fasta_file(const std::filesystem::path& path) {
    std::ifstream file(path, std::ios::binary);
    if (!file.is_open()) {
        throw FastaError("Could not open FASTA file for reading: " + path.string());
    }
    return read_fasta(file);
}

void write_fasta(const std::vector<SeqRecord>& records, std::ostream& out, size_t line_width) {
    for (const auto& rec : records) {
        out << '>' << rec.id;
        if (!rec.description.empty()) {
            out << ' ' << rec.description;
        }
        out << '\n';

        const std::string seq_str = decode_sequence(rec.codes);
        if (line_width == 0 || seq_str.empty()) {
            out << seq_str << '\n';
        } else {
            for (size_t i = 0; i < seq_str.size(); i += line_width) {
                out << seq_str.substr(i, std::min(line_width, seq_str.size() - i)) << '\n';
            }
        }
    }
}

void write_fasta_file(const std::vector<SeqRecord>& records, const std::filesystem::path& path, size_t line_width) {
    std::ofstream file(path);
    if (!file.is_open()) {
        throw FastaError("Could not open FASTA file for writing: " + path.string());
    }
    write_fasta(records, file, line_width);
}

} // namespace blastcpp
