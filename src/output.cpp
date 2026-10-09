#include "blastcpp/output.hpp"
#include "blastcpp/backend.hpp"
#include <nlohmann/json.hpp>
#include <iomanip>
#include <sstream>
#include <cmath>
#include <cstdio>

namespace blastcpp {

OutputFormat parse_output_format(std::string_view fmt_str) {
    std::string s;
    s.reserve(fmt_str.size());
    for (char c : fmt_str) {
        s.push_back(static_cast<char>(std::tolower(static_cast<unsigned char>(c))));
    }

    if (s == "6" || s == "tsv" || s == "tabular") {
        return OutputFormat::Tsv;
    }
    if (s == "0" || s == "pairwise" || s == "text") {
        return OutputFormat::Pairwise;
    }
    if (s == "json") {
        return OutputFormat::Json;
    }

    throw std::invalid_argument("Unknown output format: '" + std::string(fmt_str) + "'. Expected '6' (TSV), '0' (pairwise), or 'json'.");
}

std::string format_evalue(double evalue) {
    if (evalue <= 0.0) {
        return "0.0";
    }

    if (evalue < 1e-4 || evalue >= 1e4) {
        char buf[32];
        std::snprintf(buf, sizeof(buf), "%.2e", evalue);
        std::string s(buf);

        // Normalize exponential formatting (e.g. 2.00e-045 -> 2e-45 or 1.50e-04 -> 1.5e-04)
        auto e_pos = s.find('e');
        if (e_pos != std::string::npos) {
            std::string mantissa = s.substr(0, e_pos);
            std::string exp = s.substr(e_pos);

            // Strip trailing zeros from mantissa
            if (mantissa.find('.') != std::string::npos) {
                while (mantissa.back() == '0') {
                    mantissa.pop_back();
                }
                if (mantissa.back() == '.') {
                    mantissa.pop_back();
                }
            }

            // Remove extra leading zero in exponent (e.g. e-05 -> e-5)
            if (exp.size() >= 3 && (exp[1] == '+' || exp[1] == '-') && exp[2] == '0') {
                exp.erase(2, 1);
            }

            return mantissa + exp;
        }
        return s;
    }

    // Decimal range [1e-4, 1e4)
    char buf[32];
    if (evalue < 1.0) {
        std::snprintf(buf, sizeof(buf), "%.3g", evalue);
    } else {
        std::snprintf(buf, sizeof(buf), "%.1f", evalue);
    }
    return std::string(buf);
}

std::string format_bitscore(double bit_score) {
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%.1f", bit_score);
    return std::string(buf);
}

std::string format_pident(double pident) {
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%.2f", pident);
    return std::string(buf);
}

void write_outfmt6(std::ostream& os, const QueryResult& result) {
    for (const auto& hit : result.hits) {
        for (const auto& hsp : hit.hsps) {
            const size_t align_len = hsp.query_align.has_value() ? hsp.query_align->size() : (hsp.query_end - hsp.query_start);
            const double pident = (align_len > 0) ? (static_cast<double>(hsp.identities) * 100.0 / static_cast<double>(align_len)) : 0.0;

            const size_t q_start = hsp.query_start + 1;
            const size_t q_end = hsp.query_end;

            size_t s_start = 0;
            size_t s_end = 0;
            if (hsp.strand == Strand::Plus) {
                s_start = hsp.subj_start + 1;
                s_end = hsp.subj_end;
            } else {
                s_start = hsp.subj_end;
                s_end = hsp.subj_start + 1;
            }

            os << result.query_id << '\t'
               << hit.subj_id << '\t'
               << format_pident(pident) << '\t'
               << align_len << '\t'
               << hsp.mismatches << '\t'
               << hsp.gap_opens << '\t'
               << q_start << '\t'
               << q_end << '\t'
               << s_start << '\t'
               << s_end << '\t'
               << format_evalue(hsp.evalue) << '\t'
               << format_bitscore(hsp.bit_score) << '\n';
        }
    }
}

void write_outfmt0(std::ostream& os, const QueryResult& result, size_t num_sequences, size_t total_length) {
    os << "BLASTN (blastcpp 0.1.0)\n\n";
    os << "Query= " << result.query_id;
    if (!result.query_description.empty()) {
        os << " " << result.query_description;
    }
    os << "\nLength=" << result.query_length << "\n\n";

    os << "Database: " << num_sequences << " sequences; " << total_length << " total letters\n\n";

    if (result.hits.empty()) {
        os << "***** No hits found *****\n\n";
        return;
    }

    for (const auto& hit : result.hits) {
        os << "> " << hit.subj_id;
        if (!hit.subj_description.empty()) {
            os << " " << hit.subj_description;
        }
        os << "\nLength=" << hit.subj_length << "\n\n";

        for (const auto& hsp : hit.hsps) {
            const size_t align_len = hsp.query_align.has_value() ? hsp.query_align->size() : (hsp.query_end - hsp.query_start);
            const double pident = (align_len > 0) ? (static_cast<double>(hsp.identities) * 100.0 / static_cast<double>(align_len)) : 0.0;
            const double gap_pct = (align_len > 0) ? (static_cast<double>(hsp.gaps) * 100.0 / static_cast<double>(align_len)) : 0.0;

            os << " Score = " << format_bitscore(hsp.bit_score) << " bits (" << hsp.score << "),  "
               << "Expect = " << format_evalue(hsp.evalue) << "\n";
            os << " Identities = " << hsp.identities << "/" << align_len << " (" << format_pident(pident) << "%), "
               << "Gaps = " << hsp.gaps << "/" << align_len << " (" << format_pident(gap_pct) << "%)\n";
            os << " Strand = Plus/" << (hsp.strand == Strand::Plus ? "Plus" : "Minus") << "\n\n";

            if (!hsp.query_align.has_value() || !hsp.subj_align.has_value() || !hsp.midline.has_value()) {
                continue;
            }

            const auto& q_str = *hsp.query_align;
            const auto& s_str = *hsp.subj_align;
            const auto& m_str = *hsp.midline;

            size_t q_curr = hsp.query_start + 1;
            size_t s_curr = (hsp.strand == Strand::Plus) ? (hsp.subj_start + 1) : hsp.subj_end;

            constexpr size_t kBlockSize = 60;
            for (size_t offset = 0; offset < align_len; offset += kBlockSize) {
                const size_t chunk_len = std::min(kBlockSize, align_len - offset);

                size_t q_block_bases = 0;
                size_t s_block_bases = 0;
                for (size_t idx = 0; idx < chunk_len; ++idx) {
                    if (q_str[offset + idx] != '-') ++q_block_bases;
                    if (s_str[offset + idx] != '-') ++s_block_bases;
                }

                const size_t q_block_start = q_curr;
                const size_t q_block_end = (q_block_bases > 0) ? (q_curr + q_block_bases - 1) : q_curr;

                size_t s_block_start = s_curr;
                size_t s_block_end = s_curr;
                if (hsp.strand == Strand::Plus) {
                    s_block_end = (s_block_bases > 0) ? (s_curr + s_block_bases - 1) : s_curr;
                    s_curr = (s_block_bases > 0) ? (s_block_end + 1) : s_curr;
                } else {
                    s_block_end = (s_block_bases > 0) ? (s_curr - s_block_bases + 1) : s_curr;
                    s_curr = (s_block_bases > 0) ? (s_block_end - 1) : s_curr;
                }
                q_curr = (q_block_bases > 0) ? (q_block_end + 1) : q_curr;

                std::ostringstream q_oss, s_oss;
                q_oss << std::setw(6) << std::left << "Query" << "  "
                      << std::setw(6) << std::right << q_block_start << "  "
                      << q_str.substr(offset, chunk_len) << "  "
                      << q_block_end;

                std::ostringstream m_oss;
                m_oss << std::string(16, ' ')
                      << m_str.substr(offset, chunk_len);

                s_oss << std::setw(6) << std::left << "Sbjct" << "  "
                      << std::setw(6) << std::right << s_block_start << "  "
                      << s_str.substr(offset, chunk_len) << "  "
                      << s_block_end;

                os << q_oss.str() << "\n"
                   << m_oss.str() << "\n"
                   << s_oss.str() << "\n\n";
            }
        }
    }
}

void write_json(std::ostream& os, const QueryResult& result) {
    nlohmann::json j;
    j["query_id"] = result.query_id;
    j["query_description"] = result.query_description;
    j["query_length"] = result.query_length;
    j["hits"] = nlohmann::json::array();

    for (const auto& hit : result.hits) {
        nlohmann::json j_hit;
        j_hit["subject_id"] = hit.subj_id;
        j_hit["subject_description"] = hit.subj_description;
        j_hit["subject_length"] = hit.subj_length;
        j_hit["max_score"] = hit.max_score;
        j_hit["total_score"] = hit.total_score;
        j_hit["best_bit_score"] = hit.best_bit_score;
        j_hit["lowest_evalue"] = hit.lowest_evalue;
        j_hit["percent_identity"] = hit.percent_identity;
        j_hit["query_coverage"] = hit.query_coverage;
        j_hit["hsps"] = nlohmann::json::array();

        for (const auto& hsp : hit.hsps) {
            const size_t align_len = hsp.query_align.has_value() ? hsp.query_align->size() : (hsp.query_end - hsp.query_start);
            const double pident = (align_len > 0) ? (static_cast<double>(hsp.identities) * 100.0 / static_cast<double>(align_len)) : 0.0;

            nlohmann::json j_hsp;
            j_hsp["score"] = hsp.score;
            j_hsp["bit_score"] = hsp.bit_score;
            j_hsp["evalue"] = hsp.evalue;
            j_hsp["identities"] = hsp.identities;
            j_hsp["mismatches"] = hsp.mismatches;
            j_hsp["gap_opens"] = hsp.gap_opens;
            j_hsp["gaps"] = hsp.gaps;
            j_hsp["percent_identity"] = pident;
            j_hsp["strand"] = (hsp.strand == Strand::Plus) ? "Plus/Plus" : "Plus/Minus";

            j_hsp["query_start"] = hsp.query_start + 1;
            j_hsp["query_end"] = hsp.query_end;

            if (hsp.strand == Strand::Plus) {
                j_hsp["subj_start"] = hsp.subj_start + 1;
                j_hsp["subj_end"] = hsp.subj_end;
            } else {
                j_hsp["subj_start"] = hsp.subj_end;
                j_hsp["subj_end"] = hsp.subj_start + 1;
            }

            if (hsp.cigar.has_value()) {
                j_hsp["cigar"] = *hsp.cigar;
            }
            if (hsp.query_align.has_value()) {
                j_hsp["query_seq"] = *hsp.query_align;
            }
            if (hsp.midline.has_value()) {
                j_hsp["midline"] = *hsp.midline;
            }
            if (hsp.subj_align.has_value()) {
                j_hsp["subj_seq"] = *hsp.subj_align;
            }

            j_hit["hsps"].push_back(std::move(j_hsp));
        }

        j["hits"].push_back(std::move(j_hit));
    }

    os << j.dump(2) << '\n';
}

void write_results(
    std::ostream& os,
    const std::vector<QueryResult>& results,
    const DatabaseIndex& db_index,
    OutputFormat format
) {
    if (!db_index.is_multi_volume()) {
        write_results(os, results, db_index.database(), format);
        return;
    }
    switch (format) {
        case OutputFormat::Tsv:
            for (const auto& res : results) {
                write_outfmt6(os, res);
            }
            break;
        case OutputFormat::Pairwise:
            for (const auto& res : results) {
                write_outfmt0(os, res, db_index.num_sequences(), db_index.total_length());
            }
            break;
        case OutputFormat::Json:
            for (const auto& res : results) {
                write_json(os, res);
            }
            break;
    }
}

void write_results(
    std::ostream& os,
    const std::vector<QueryResult>& results,
    const Database& db,
    OutputFormat format
) {
    if (format == OutputFormat::Json) {
        if (results.size() == 1) {
            write_json(os, results.front());
        } else {
            nlohmann::json all_j = nlohmann::json::array();
            for (const auto& res : results) {
                std::ostringstream ss;
                write_json(ss, res);
                all_j.push_back(nlohmann::json::parse(ss.str()));
            }
            os << all_j.dump(2) << '\n';
        }
        return;
    }

    for (const auto& res : results) {
        if (format == OutputFormat::Tsv) {
            write_outfmt6(os, res);
        } else {
            write_outfmt0(os, res, db);
        }
    }
}

std::string format_outfmt6(const std::vector<QueryResult>& results) {
    std::ostringstream ss;
    for (const auto& res : results) {
        write_outfmt6(ss, res);
    }
    return ss.str();
}

void write_outfmt0(std::ostream& os, const QueryResult& result, const Database& db) {
    write_outfmt0(os, result, db.num_sequences(), db.total_length());
}

std::string format_outfmt0(const std::vector<QueryResult>& results, const Database& db) {
    std::ostringstream ss;
    for (const auto& res : results) {
        write_outfmt0(ss, res, db);
    }
    return ss.str();
}

std::string format_outfmt0(const SearchResult& result) {
    std::ostringstream ss;
    for (const auto& res : result.results) {
        write_outfmt0(ss, res, result.db_num_sequences, result.db_total_length);
    }
    return ss.str();
}

std::string format_json(
    const std::vector<QueryResult>& results,
    const Database& db,
    const SearchParams& params
) {
    nlohmann::json root;
    root["database"] = {
        {"num_sequences", db.num_sequences()},
        {"total_length", db.total_length()}
    };
    root["params"] = {
        {"word_size", params.word_size},
        {"evalue_threshold", params.evalue_threshold},
        {"max_target_seqs", params.max_target_seqs},
        {"strand", to_string(params.strand)},
        {"dust", params.dust}
    };
    root["queries"] = nlohmann::json::array();

    for (const auto& res : results) {
        std::ostringstream ss;
        write_json(ss, res);
        root["queries"].push_back(nlohmann::json::parse(ss.str()));
    }

    return root.dump(2);
}

std::string format_json(const SearchResult& result) {
    nlohmann::json root;
    root["backend"] = result.backend;
    if (result.search_time_ms > 0.0) {
        root["search_time_ms"] = result.search_time_ms;
    }
    root["database"] = {
        {"name", result.db_name},
        {"num_sequences", result.db_num_sequences},
        {"total_length", result.db_total_length}
    };
    root["params"] = {
        {"word_size", result.params.word_size},
        {"evalue_threshold", result.params.evalue_threshold},
        {"max_target_seqs", result.params.max_target_seqs},
        {"strand", to_string(result.params.strand)},
        {"dust", result.params.dust}
    };
    root["queries"] = nlohmann::json::array();

    for (const auto& res : result.results) {
        std::ostringstream ss;
        write_json(ss, res);
        root["queries"].push_back(nlohmann::json::parse(ss.str()));
    }

    return root.dump(2);
}

} // namespace blastcpp


