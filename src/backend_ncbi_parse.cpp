// Parsing of NCBI Common URL API responses (CMD=Put / SearchInfo / JSON2).

#include "blastcpp/backend_ncbi.hpp"
#include "blastcpp/blast_json.hpp"
#include "blastcpp/ziparchive.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

namespace blastcpp {

// ---------------- Response Parsing Helpers ----------------

bool NcbiRemoteBackend::parse_put_response(
    const std::string& response_text,
    std::string& out_rid,
    int& out_rtoe,
    std::string& out_error
) {
    out_rid.clear();
    out_rtoe = 60;
    out_error.clear();

    std::istringstream iss(response_text);
    std::string line;
    while (std::getline(iss, line)) {
        auto rid_pos = line.find("RID = ");
        if (rid_pos != std::string::npos) {
            std::string rid = line.substr(rid_pos + 6);
            rid.erase(0, rid.find_first_not_of(" \t"));
            rid.erase(rid.find_last_not_of(" \t\r\n") + 1);
            out_rid = rid;
        }
        auto rtoe_pos = line.find("RTOE = ");
        if (rtoe_pos != std::string::npos) {
            std::string rtoe_str = line.substr(rtoe_pos + 7);
            try {
                out_rtoe = std::stoi(rtoe_str);
            } catch (...) {}
        }
        if (line.find("Error:") != std::string::npos || line.find("ERROR:") != std::string::npos) {
            out_error = line;
        }
    }

    return !out_rid.empty();
}

std::pair<std::string, int> NcbiRemoteBackend::parse_put_response(const std::string& response_text) {
    std::string rid, error;
    int rtoe = 60;
    parse_put_response(response_text, rid, rtoe, error);
    return {rid, rtoe};
}

bool NcbiRemoteBackend::parse_search_info(
    const std::string& response_text,
    std::string& out_status,
    bool& out_there_are_hits,
    std::string& out_error
) {
    // Empty until a Status= line is seen: a response without one (e.g. an
    // error page) is not the same as NCBI reporting Status=UNKNOWN.
    out_status.clear();
    out_there_are_hits = false;
    out_error.clear();

    std::istringstream iss(response_text);
    std::string line;
    while (std::getline(iss, line)) {
        auto st_pos = line.find("Status=");
        if (st_pos != std::string::npos) {
            std::string st = line.substr(st_pos + 7);
            st.erase(0, st.find_first_not_of(" \t"));
            st.erase(st.find_last_not_of(" \t\r\n") + 1);
            out_status = st;
        }
        auto hit_pos = line.find("ThereAreHits=");
        if (hit_pos != std::string::npos) {
            std::string hit = line.substr(hit_pos + 13);
            hit.erase(0, hit.find_first_not_of(" \t"));
            hit.erase(hit.find_last_not_of(" \t\r\n") + 1);
            std::string lower_hit = hit;
            for (char &c : lower_hit) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
            out_there_are_hits = (lower_hit == "yes" || lower_hit == "true" || lower_hit == "1");
        }
        if (line.find("Error:") != std::string::npos || line.find("ERROR:") != std::string::npos) {
            out_error = line;
        }
    }

    return (out_status == "READY" || out_status == "WAITING" || out_status == "FAILED" || out_status == "UNKNOWN");
}

std::pair<std::string, bool> NcbiRemoteBackend::parse_search_info(const std::string& response_text) {
    std::string status, error;
    bool hits = false;
    parse_search_info(response_text, status, hits, error);
    return {status, hits};
}

SearchResult NcbiRemoteBackend::parse_json2_results(
    const std::string& json_text,
    const std::string& db_name,
    const SearchParams& params
) {
    return parse_json2_response(json_text, {}, db_name, params);
}

namespace {

// Appends the per-query report objects of one BLAST JSON document. Single-file
// output holds an array of {"report": ...}; per-query files of a multi-file
// archive hold one such object.
void append_json2_reports(const nlohmann::json& doc, std::vector<nlohmann::json>& reports) {
    if (!doc.is_object() || !doc.contains("BlastOutput2")) {
        return;
    }
    const auto& output = doc["BlastOutput2"];
    if (output.is_array()) {
        for (const auto& report : output) {
            reports.push_back(report);
        }
    } else if (output.is_object()) {
        reports.push_back(output);
    }
}

// Number before ".json" in names like "RID_12.json" (for ordering files).
long json_file_index(const std::string& name) {
    const size_t dot = name.rfind(".json");
    size_t start = dot;
    while (start > 0 && std::isdigit(static_cast<unsigned char>(name[start - 1]))) {
        --start;
    }
    return (start < dot) ? std::stol(name.substr(start, dot - start)) : -1;
}

std::string base_name(const std::string& path) {
    const size_t slash = path.find_last_of("/\\");
    return slash == std::string::npos ? path : path.substr(slash + 1);
}

} // anonymous namespace

std::vector<nlohmann::json> NcbiRemoteBackend::collect_json2_reports(const std::string& response_body) {
    std::vector<nlohmann::json> reports;
    if (!is_zip_archive(response_body)) {
        append_json2_reports(nlohmann::json::parse(response_body), reports);
        return reports;
    }

    // FORMAT_TYPE=JSON2 returns a ZIP archive with one JSON file per query
    // and, usually, an index file {"BlastJSON": [{"File": "..."}, ...]}
    // listing them in query order.
    std::vector<std::pair<std::string, nlohmann::json>> documents;
    nlohmann::json index;
    for (const auto& entry : read_zip_archive(response_body)) {
        if (entry.name.size() < 5 || entry.name.compare(entry.name.size() - 5, 5, ".json") != 0) {
            continue;
        }
        nlohmann::json doc = nlohmann::json::parse(entry.data);
        if (doc.is_object() && doc.contains("BlastJSON")) {
            index = std::move(doc);
        } else {
            documents.emplace_back(base_name(entry.name), std::move(doc));
        }
    }

    if (index.is_object() && index["BlastJSON"].is_array()) {
        for (const auto& item : index["BlastJSON"]) {
            const std::string file = base_name(item.value("File", ""));
            for (const auto& [name, doc] : documents) {
                if (name == file) {
                    append_json2_reports(doc, reports);
                    break;
                }
            }
        }
        if (!reports.empty()) {
            return reports;
        }
    }

    std::stable_sort(documents.begin(), documents.end(), [](const auto& a, const auto& b) {
        const long ia = json_file_index(a.first);
        const long ib = json_file_index(b.first);
        return ia != ib ? ia < ib : a.first < b.first;
    });
    for (const auto& [name, doc] : documents) {
        append_json2_reports(doc, reports);
    }
    return reports;
}

SearchResult NcbiRemoteBackend::parse_json2_response(
    const std::string& json_text,
    const std::vector<SeqRecord>& query_records,
    const std::string& db_name,
    const SearchParams& params
) {
    SearchResult sr;
    sr.backend = "ncbi_remote";
    sr.db_name = db_name;
    sr.params = params;

    const std::vector<nlohmann::json> reports = collect_json2_reports(json_text);

    for (size_t q_idx = 0; q_idx < reports.size(); ++q_idx) {
        const auto& rep_wrapper = reports[q_idx];
        if (!rep_wrapper.contains("report")) continue;
        const auto& rep = rep_wrapper["report"];
        if (!rep.contains("results") || !rep["results"].contains("search")) continue;

        const auto& search = rep["results"]["search"];

        if (search.contains("stat")) {
            const auto& stat = search["stat"];
            if (stat.contains("db_num")) {
                sr.db_num_sequences = stat["db_num"].get<size_t>();
            }
            if (stat.contains("db_len")) {
                sr.db_total_length = stat["db_len"].get<size_t>();
            }
        }

        QueryResult qr;
        std::string raw_title = search.value("query_title", "");
        if (!raw_title.empty()) {
            size_t sp = raw_title.find_first_of(" \t");
            if (sp != std::string::npos) {
                qr.query_id = raw_title.substr(0, sp);
                qr.query_description = raw_title.substr(sp + 1);
            } else {
                qr.query_id = raw_title;
            }
        } else if (q_idx < query_records.size()) {
            qr.query_id = query_records[q_idx].id;
            qr.query_description = query_records[q_idx].description;
        } else {
            qr.query_id = search.value("query_id", "query_" + std::to_string(q_idx + 1));
        }

        qr.query_length = search.value("query_len", static_cast<size_t>(0));
        if (qr.query_length == 0 && q_idx < query_records.size()) {
            qr.query_length = query_records[q_idx].codes.size();
        }

        if (search.contains("hits") && search["hits"].is_array()) {
            for (const auto& hit_json : search["hits"]) {
                SubjectHit hit;
                hit.subj_idx = hit_json.value("num", 0);
                hit.subj_length = hit_json.value("len", static_cast<size_t>(0));

                if (hit_json.contains("description") && hit_json["description"].is_array() && !hit_json["description"].empty()) {
                    const auto& desc0 = hit_json["description"][0];
                    std::string d_accver = desc0.value("accver", "");
                    std::string d_id = desc0.value("id", "");
                    std::string d_accession = desc0.value("accession", "");
                    std::string d_title = desc0.value("title", "");

                    if (!d_accver.empty()) {
                        hit.subj_id = d_accver;
                    } else if (!d_id.empty()) {
                        hit.subj_id = d_id;
                    } else if (!d_accession.empty()) {
                        hit.subj_id = d_accession;
                    } else {
                        hit.subj_id = "subject_" + std::to_string(hit.subj_idx);
                    }

                    hit.subj_description = !d_title.empty() ? d_title : hit.subj_id;
                } else {
                    hit.subj_id = hit_json.value("id", hit_json.value("accession", "subject_" + std::to_string(hit.subj_idx)));
                    hit.subj_description = hit_json.value("title", hit.subj_id);
                }

                if (hit_json.contains("hsps") && hit_json["hsps"].is_array()) {
                    for (const auto& hsp_json : hit_json["hsps"]) {
                        hit.hsps.push_back(parse_blast_json_hsp(hsp_json));
                    }
                }

                if (!hit.hsps.empty()) {
                    hit.max_score = hit.hsps[0].score;
                    hit.best_bit_score = hit.hsps[0].bit_score;
                    hit.lowest_evalue = hit.hsps[0].evalue;
                    hit.total_score = 0;

                    for (const auto& h : hit.hsps) {
                        hit.total_score += h.score;
                        if (h.score > hit.max_score) hit.max_score = h.score;
                        if (h.bit_score > hit.best_bit_score) hit.best_bit_score = h.bit_score;
                        if (h.evalue < hit.lowest_evalue) hit.lowest_evalue = h.evalue;
                    }

                    const auto& best_hsp = hit.hsps[0];
                    size_t best_len = best_hsp.query_end - best_hsp.query_start;
                    hit.percent_identity = (best_len > 0) ? (static_cast<double>(best_hsp.identities) * 100.0 / static_cast<double>(best_len)) : 0.0;
                    hit.query_coverage = query_coverage_percent(qr.query_length, hit.hsps);

                    qr.hits.push_back(std::move(hit));
                }
            }
        }

        std::sort(qr.hits.begin(), qr.hits.end(), [](const SubjectHit& a, const SubjectHit& b) {
            if (a.lowest_evalue != b.lowest_evalue) return a.lowest_evalue < b.lowest_evalue;
            return a.best_bit_score > b.best_bit_score;
        });

        sr.results.push_back(std::move(qr));
    }

    return sr;
}

SearchResult NcbiRemoteBackend::parse_tabular_results(
    const std::string& tabular_text,
    const std::string& db_name,
    const SearchParams& params
) {
    SearchResult sr;
    sr.backend = "ncbi_remote";
    sr.db_name = db_name;
    sr.params = params;
    sr.raw_outfmt6 = tabular_text;

    std::unordered_map<std::string, QueryResult> qmap;
    std::unordered_map<std::string, std::vector<SubjectHit>> hmap;

    std::istringstream iss(tabular_text);
    std::string line;

    while (std::getline(iss, line)) {
        if (line.empty() || line[0] == '#') continue;

        std::istringstream cols(line);
        std::string qseqid, sseqid;
        double pident{0.0}, evalue{0.0}, bitscore{0.0};
        size_t length{0}, mismatch{0}, gapopen{0}, qstart{0}, qend{0}, sstart{0}, send{0};

        if (cols >> qseqid >> sseqid >> pident >> length >> mismatch >> gapopen >> qstart >> qend >> sstart >> send >> evalue >> bitscore) {
            auto& qr = qmap[qseqid];
            qr.query_id = qseqid;
            qr.query_description = qseqid;

            Hsp hsp;
            hsp.bit_score = bitscore;
            hsp.evalue = evalue;
            hsp.identities = static_cast<size_t>(std::round(pident * length / 100.0));
            hsp.mismatches = mismatch;
            hsp.gaps = gapopen;
            hsp.query_start = (qstart > 0) ? qstart - 1 : 0;
            hsp.query_end = qend;

            if (sstart <= send) {
                hsp.subj_start = (sstart > 0) ? sstart - 1 : 0;
                hsp.subj_end = send;
                hsp.strand = Strand::Plus;
            } else {
                hsp.subj_start = (send > 0) ? send - 1 : 0;
                hsp.subj_end = sstart;
                hsp.strand = Strand::Minus;
            }

            SubjectHit hit;
            hit.subj_id = sseqid;
            hit.subj_description = sseqid;
            hit.best_bit_score = bitscore;
            hit.lowest_evalue = evalue;
            hit.percent_identity = pident;
            hit.hsps.push_back(std::move(hsp));

            hmap[qseqid].push_back(std::move(hit));
        }
    }

    for (auto& [qid, qr] : qmap) {
        if (hmap.find(qid) != hmap.end()) {
            qr.hits = std::move(hmap[qid]);
        }
        sr.results.push_back(std::move(qr));
    }

    return sr;
}

} // namespace blastcpp
