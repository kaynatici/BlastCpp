#include "blastcpp/backend_ncbi.hpp"
#include "blastcpp/fileutil.hpp"
#include "blastcpp/fasta.hpp"
#include "blastcpp/ziparchive.hpp"
#include "blastcpp/encoding.hpp"
#include <httplib.h>
#include <fstream>
#include <sstream>
#include <iostream>
#include <algorithm>
#include <random>
#include <regex>
#include <iomanip>
#include <ctime>

namespace blastcpp {

namespace {


std::string get_current_date_iso() {
    auto now = std::chrono::system_clock::now();
    std::time_t tt = std::chrono::system_clock::to_time_t(now);
    std::tm tm{};
#ifndef _WIN32
    gmtime_r(&tt, &tm);
#else
    gmtime_s(&tm, &tt);
#endif
    char buf[16];
    std::strftime(buf, sizeof(buf), "%Y-%m-%d", &tm);
    return std::string(buf);
}

struct ParsedUrl {
    std::string scheme{"https"};
    std::string host{"blast.ncbi.nlm.nih.gov"};
    int port{443};
    std::string path{"/Blast.cgi"};
};

ParsedUrl parse_url(const std::string& url) {
    ParsedUrl res;
    std::string u = url;

    auto scheme_end = u.find("://");
    if (scheme_end != std::string::npos) {
        res.scheme = u.substr(0, scheme_end);
        u = u.substr(scheme_end + 3);
    }

    auto path_start = u.find('/');
    std::string host_port;
    if (path_start != std::string::npos) {
        host_port = u.substr(0, path_start);
        res.path = u.substr(path_start);
    } else {
        host_port = u;
        res.path = "/";
    }

    auto colon = host_port.find(':');
    if (colon != std::string::npos) {
        res.host = host_port.substr(0, colon);
        try {
            res.port = std::stoi(host_port.substr(colon + 1));
        } catch (...) {
            res.port = (res.scheme == "https") ? 443 : 80;
        }
    } else {
        res.host = host_port;
        res.port = (res.scheme == "https") ? 443 : 80;
    }

    return res;
}

std::string compute_cigar(const std::string& qseq, const std::string& hseq) {
    if (qseq.empty() || qseq.size() != hseq.size()) return "";
    std::string cigar;
    char current_op = 0;
    size_t count = 0;
    for (size_t i = 0; i < qseq.size(); ++i) {
        char op = 'M';
        if (qseq[i] == '-') op = 'D';
        else if (hseq[i] == '-') op = 'I';
        if (op == current_op) {
            ++count;
        } else {
            if (count > 0) {
                cigar += std::to_string(count) + current_op;
            }
            current_op = op;
            count = 1;
        }
    }
    if (count > 0) {
        cigar += std::to_string(count) + current_op;
    }
    return cigar;
}

double compute_query_coverage(const std::vector<Hsp>& hsps, size_t query_len) {
    if (query_len == 0 || hsps.empty()) return 0.0;
    std::vector<std::pair<size_t, size_t>> intervals;
    intervals.reserve(hsps.size());
    for (const auto& hsp : hsps) {
        intervals.emplace_back(hsp.query_start, hsp.query_end);
    }
    std::sort(intervals.begin(), intervals.end());
    size_t total_covered = 0;
    size_t cur_start = intervals[0].first;
    size_t cur_end = intervals[0].second;
    for (size_t i = 1; i < intervals.size(); ++i) {
        if (intervals[i].first <= cur_end) {
            cur_end = std::max(cur_end, intervals[i].second);
        } else {
            total_covered += (cur_end - cur_start);
            cur_start = intervals[i].first;
            cur_end = intervals[i].second;
        }
    }
    total_covered += (cur_end - cur_start);
    return (static_cast<double>(total_covered) * 100.0) / static_cast<double>(query_len);
}

} // anonymous namespace

// ---------------- Database Whitelist ----------------

const std::vector<DbInfo>& NcbiRemoteBackend::whitelisted_databases() {
    static const std::vector<DbInfo> dbs = {
        {"nt", "NCBI nt (Nucleotide Collection)", "ncbi_remote", "Kapsamlı GenBank/EMBL/DDBJ nükleotid koleksiyonu", 0, 0, 11},
        {"refseq_representative_genomes", "RefSeq Representative Genomes", "ncbi_remote", "Temsilci referans genom koleksiyonu", 0, 0, 11},
        {"ref_viruses_rep_genomes", "RefSeq Viruses Representative Genomes", "ncbi_remote", "Viral referans genomlar", 0, 0, 11},
        {"16S_ribosomal_RNA", "16S Ribosomal RNA (Bacteria & Archaea)", "ncbi_remote", "Bakteri ve Arke 16S rRNA dizileri", 0, 0, 11},
        {"refseq_rna", "NCBI RefSeq RNA", "ncbi_remote", "Referans RNA transkript dizileri", 0, 0, 11},
        {"refseq_select_rna", "RefSeq Select RNA", "ncbi_remote", "Seçilmiş transkript ve gen dizileri", 0, 0, 11},
        {"pdbnt", "PDB Nükleotid Dizileri (pdbnt)", "ncbi_remote", "Protein Data Bank nükleotid dizileri", 0, 0, 11},
        {"vector", "UniVec Vektör Dizileri", "ncbi_remote", "Vektör ve adaptör tarama veritabanı", 0, 0, 11}
    };
    return dbs;
}

bool NcbiRemoteBackend::is_whitelisted_db(const std::string& db_name) {
    const auto& dbs = whitelisted_databases();
    for (const auto& db : dbs) {
        if (db.name == db_name) return true;
    }
    return false;
}

// ---------------- Construction & Lifecycle ----------------

NcbiRemoteBackend::NcbiRemoteBackend(NcbiRemoteConfig config)
    : config_(std::move(config)) {
    
    if (config_.email.empty()) {
        availability_.available = false;
        availability_.reason = std::string(REASON_EMAIL_REQUIRED);
    } else {
#ifndef CPPHTTPLIB_OPENSSL_SUPPORT
        availability_.available = false;
        availability_.reason = std::string(REASON_NO_OPENSSL);
#else
        availability_.available = true;
        availability_.reason = "";
#endif
    }

    load_jobs_state();

    worker_thread_ = std::thread([this]() {
        worker_loop();
    });
}

NcbiRemoteBackend::~NcbiRemoteBackend() {
    running_.store(false);
    cv_.notify_all();
    if (worker_thread_.joinable()) {
        worker_thread_.join();
    }
}

BackendAvailability NcbiRemoteBackend::is_available() const {
    return availability_;
}

std::vector<DbInfo> NcbiRemoteBackend::list_databases() const {
    return whitelisted_databases();
}

// ---------------- Rate Limiting & Quota ----------------

std::chrono::steady_clock::duration NcbiRemoteBackend::calculate_rate_limit_wait(
    std::chrono::steady_clock::time_point now,
    const std::optional<std::chrono::steady_clock::time_point>& last_time,
    double min_interval_seconds
) {
    if (!last_time.has_value() || min_interval_seconds <= 0.0) {
        return std::chrono::steady_clock::duration::zero();
    }

    const auto min_dur = std::chrono::duration_cast<std::chrono::steady_clock::duration>(
        std::chrono::duration<double>(min_interval_seconds)
    );

    if (now <= *last_time) {
        // Clock jumped backwards or zero time: wait at most min_dur
        return min_dur;
    }

    // Guard against signed integer overflow if *last_time is near time_point::min()
    if (*last_time <= std::chrono::steady_clock::time_point::max() - min_dur) {
        if (now >= *last_time + min_dur) {
            return std::chrono::steady_clock::duration::zero();
        }
    }

    const auto elapsed = now - *last_time;
    if (elapsed >= min_dur) {
        return std::chrono::steady_clock::duration::zero();
    }

    // Clamp to [0, min_dur]
    return std::min(min_dur, std::max(std::chrono::steady_clock::duration::zero(), min_dur - elapsed));
}

void NcbiRemoteBackend::wait_global_rate_limit() {
    std::unique_lock<std::mutex> lock(mutex_);
    const auto now = std::chrono::steady_clock::now();
    const auto wait_dur = calculate_rate_limit_wait(now, last_request_time_, config_.min_request_interval_seconds);
    if (wait_dur > std::chrono::steady_clock::duration::zero()) {
        lock.unlock();
        std::this_thread::sleep_for(wait_dur);
        lock.lock();
    }
    last_request_time_ = std::chrono::steady_clock::now();
}



void NcbiRemoteBackend::record_request() {
    try {
        if (config_.counter_file.has_parent_path()) {
            std::filesystem::create_directories(config_.counter_file.parent_path());
        }

        std::string today = get_current_date_iso();
        uint32_t count = 0;

        if (std::filesystem::exists(config_.counter_file)) {
            std::ifstream ifs(config_.counter_file);
            nlohmann::json j;
            try {
                ifs >> j;
                if (j.value("date", "") == today) {
                    count = j.value("requests_count", 0U);
                }
            } catch (...) {}
        }

        count++;

        nlohmann::json out_j = {
            {"date", today},
            {"requests_count", count},
            {"last_request_timestamp", std::chrono::duration_cast<std::chrono::seconds>(std::chrono::system_clock::now().time_since_epoch()).count()}
        };

        write_file_atomically(config_.counter_file, out_j.dump(2));
    } catch (...) {}
}

bool NcbiRemoteBackend::check_daily_quota(std::string& out_reason) {
    try {
        if (!std::filesystem::exists(config_.counter_file)) return true;

        std::ifstream ifs(config_.counter_file);
        nlohmann::json j;
        ifs >> j;
        std::string today = get_current_date_iso();
        if (j.value("date", "") == today) {
            uint32_t count = j.value("requests_count", 0U);
            if (count >= config_.max_daily_requests) {
                out_reason = "Günlük NCBI istek kotası aşıldı (" + std::to_string(count) + "/" + std::to_string(config_.max_daily_requests) + ")";
                return false;
            }
        }
    } catch (...) {}
    return true;
}

bool NcbiRemoteBackend::check_and_increment_daily_counter() {
    std::string reason;
    if (!check_daily_quota(reason)) {
        return false;
    }
    record_request();
    return true;
}

// ---------------- Job Submission ----------------

JobHandle NcbiRemoteBackend::submit(
    std::string db_name,
    std::vector<SeqRecord> query_records,
    SearchParams params
) {
    if (!availability_.available) {
        throw std::runtime_error("NCBI uzaktan arama motoru kullanılamıyor: " + availability_.reason);
    }

    if (!is_whitelisted_db(db_name)) {
        throw std::invalid_argument("Geçersiz veya desteklenmeyen NCBI veritabanı: " + db_name);
    }

    if (query_records.empty()) {
        throw std::invalid_argument("Sorgu dizisi boş olamaz");
    }

    size_t total_bases = 0;
    for (const auto& rec : query_records) {
        total_bases += rec.codes.size();
    }

    if (total_bases < config_.min_query_length) {
        throw std::invalid_argument("Sorgu dizisi çok kısa (en az " + std::to_string(config_.min_query_length) + " baz olmalıdır, got: " + std::to_string(total_bases) + ")");
    }
    if (total_bases > config_.max_query_length) {
        throw std::invalid_argument("Sorgu dizisi çok uzun (en fazla " + std::to_string(config_.max_query_length) + " baz olabilir, got: " + std::to_string(total_bases) + ")");
    }

    std::string quota_reason;
    if (!check_daily_quota(quota_reason)) {
        throw std::runtime_error(quota_reason);
    }

    std::ostringstream fasta_ss;
    for (const auto& rec : query_records) {
        fasta_ss << ">" << rec.id;
        if (!rec.description.empty()) fasta_ss << " " << rec.description;
        fasta_ss << "\n";
        for (size_t i = 0; i < rec.codes.size(); ++i) {
            fasta_ss << decode_base(rec.codes[i]);
            if ((i + 1) % 70 == 0) fasta_ss << "\n";
        }
        fasta_ss << "\n";
    }

    auto record = std::make_shared<NcbiJobRecord>();
    record->handle = generate_job_id();
    record->db_name = std::move(db_name);
    record->query_fasta = fasta_ss.str();
    record->query_records = query_records;
    record->params = params;
    record->status = JobStatus::Queued;
    record->stage = "NCBI kuyruğunda bekliyor";
    record->progress = 5;
    record->submitted_at = std::chrono::system_clock::now();
    record->next_poll_time = std::chrono::system_clock::now();

    const std::string handle = record->handle;

    {
        // Count active jobs and insert the new one under the same lock, so
        // concurrent submissions cannot both pass the limit.
        std::lock_guard<std::mutex> lock(mutex_);
        size_t active_jobs = 0;
        for (const auto& [h, j] : jobs_) {
            if (j->status == JobStatus::Queued || j->status == JobStatus::Running) {
                active_jobs++;
            }
        }
        if (active_jobs >= config_.max_concurrent_jobs) {
            throw std::runtime_error("Maksimum eşzamanlı NCBI iş sınırına ulaşıldı (" + std::to_string(config_.max_concurrent_jobs) + ")");
        }
        jobs_[handle] = record;
        save_jobs_state_locked();
    }

    cv_.notify_one();
    return handle;
}

JobStatusInfo NcbiRemoteBackend::poll(const JobHandle& handle) {
    std::lock_guard<std::mutex> lock(mutex_);
    auto it = jobs_.find(handle);
    if (it == jobs_.end()) {
        throw std::runtime_error("İş bulunamadı: " + handle);
    }

    const auto& job = it->second;
    JobStatusInfo info;
    info.status = job->status;
    info.progress = job->progress;
    info.stage = job->stage;
    info.error_message = job->error_message;
    info.rid = job->rid;
    info.rtoe = job->rtoe;
    info.rtoe_warning = (job->rtoe > 600);
    if (!job->rid.empty()) {
        info.web_url = "https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&RID=" + job->rid;
    }
    return info;
}

SearchResult NcbiRemoteBackend::fetch(const JobHandle& handle) {
    std::lock_guard<std::mutex> lock(mutex_);
    auto it = jobs_.find(handle);
    if (it == jobs_.end()) {
        throw std::runtime_error("İş bulunamadı: " + handle);
    }

    const auto& job = it->second;
    if (job->status == JobStatus::Error) {
        throw std::runtime_error("İş hatayla sonuçlandı: " + job->error_message);
    }
    if (job->status != JobStatus::Done) {
        throw std::runtime_error("İş henüz tamamlanmadı");
    }

    return job->result;
}

void NcbiRemoteBackend::cancel(const JobHandle& handle) {
    std::lock_guard<std::mutex> lock(mutex_);
    auto it = jobs_.find(handle);
    if (it != jobs_.end()) {
        auto& job = it->second;
        if (job->status != JobStatus::Queued && job->status != JobStatus::Running) {
            return; // finished jobs keep their result
        }
        // worker_loop re-checks this flag under mutex_ before every state
        // change, so a request still in flight cannot overwrite the
        // cancellation with Running, Done or another error.
        job->cancelled = true;
        job->status = JobStatus::Error;
        job->stage = "İptal edildi";
        job->error_message = "İş kullanıcı tarafından iptal edildi";
        save_jobs_state_locked();
    }
}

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
                        Hsp hsp;
                        hsp.score = hsp_json.value("score", static_cast<int64_t>(0));
                        hsp.bit_score = hsp_json.value("bit_score", 0.0);
                        hsp.evalue = hsp_json.value("evalue", 0.0);
                        hsp.identities = hsp_json.value("identity", static_cast<size_t>(0));
                        hsp.gaps = hsp_json.value("gaps", static_cast<size_t>(0));

                        const size_t align_len = hsp_json.value("align_len", static_cast<size_t>(0));
                        hsp.mismatches = (align_len >= hsp.identities + hsp.gaps) ? (align_len - hsp.identities - hsp.gaps) : 0;

                        size_t q_from = hsp_json.value("query_from", static_cast<size_t>(1));
                        size_t q_to = hsp_json.value("query_to", static_cast<size_t>(1));
                        hsp.query_start = (q_from > 0) ? (q_from - 1) : 0;
                        hsp.query_end = q_to;

                        size_t h_from = hsp_json.value("hit_from", static_cast<size_t>(1));
                        size_t h_to = hsp_json.value("hit_to", static_cast<size_t>(1));
                        std::string h_strand = hsp_json.value("hit_strand", "Plus");

                        if (h_strand == "Minus" || h_strand == "minus" || h_from > h_to) {
                            hsp.strand = Strand::Minus;
                            hsp.subj_start = (std::min(h_from, h_to) > 0) ? (std::min(h_from, h_to) - 1) : 0;
                            hsp.subj_end = std::max(h_from, h_to);
                        } else {
                            hsp.strand = Strand::Plus;
                            hsp.subj_start = (h_from > 0) ? (h_from - 1) : 0;
                            hsp.subj_end = h_to;
                        }

                        if (hsp_json.contains("qseq") && hsp_json["qseq"].is_string()) {
                            hsp.query_align = hsp_json["qseq"].get<std::string>();
                        }
                        if (hsp_json.contains("hseq") && hsp_json["hseq"].is_string()) {
                            hsp.subj_align = hsp_json["hseq"].get<std::string>();
                        }
                        if (hsp_json.contains("midline") && hsp_json["midline"].is_string()) {
                            hsp.midline = hsp_json["midline"].get<std::string>();
                        }

                        if (hsp.query_align && hsp.subj_align) {
                            hsp.cigar = compute_cigar(*hsp.query_align, *hsp.subj_align);
                        }

                        hit.hsps.push_back(std::move(hsp));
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
                    hit.query_coverage = compute_query_coverage(hit.hsps, qr.query_length);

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

static std::string format_rtoe_turkish(int rtoe) {
    if (rtoe >= 3600) {
        double hrs = rtoe / 3600.0;
        char buf[32];
        std::snprintf(buf, sizeof(buf), "~%.1f saat", hrs);
        std::string s(buf);
        auto p = s.find('.');
        if (p != std::string::npos) s[p] = ',';
        return s + " (" + std::to_string(rtoe) + " sn)";
    } else if (rtoe >= 60) {
        return "~" + std::to_string(rtoe / 60) + " dk (" + std::to_string(rtoe) + " sn)";
    } else {
        return "~" + std::to_string(rtoe) + " sn";
    }
}

// ---------------- State Persistence ----------------

void NcbiRemoteBackend::save_jobs_state_locked() {
    try {
        if (config_.jobs_file.has_parent_path()) {
            std::filesystem::create_directories(config_.jobs_file.parent_path());
        }

        nlohmann::json arr = nlohmann::json::array();
        for (const auto& [h, j] : jobs_) {
            if (j->status == JobStatus::Queued || j->status == JobStatus::Running) {
                int64_t sub_sec = std::chrono::duration_cast<std::chrono::seconds>(
                    j->submitted_at.time_since_epoch()).count();
                arr.push_back({
                    {"handle", j->handle},
                    {"rid", j->rid},
                    {"rtoe", j->rtoe},
                    {"db_name", j->db_name},
                    {"query_fasta", j->query_fasta},
                    {"status", to_string(j->status)},
                    {"stage", j->stage},
                    {"progress", j->progress},
                    {"submitted_at", sub_sec}
                });
            }
        }

        write_file_atomically(config_.jobs_file, arr.dump(2));
    } catch (...) {}
}

void NcbiRemoteBackend::load_jobs_state() {
    try {
        if (!std::filesystem::exists(config_.jobs_file)) return;
        std::ifstream ifs(config_.jobs_file);
        nlohmann::json arr;
        ifs >> arr;
        if (!arr.is_array()) return;

        std::lock_guard<std::mutex> lock(mutex_);
        auto now_sys = std::chrono::system_clock::now();
        int64_t now_sec = std::chrono::duration_cast<std::chrono::seconds>(now_sys.time_since_epoch()).count();

        for (const auto& j : arr) {
            auto record = std::make_shared<NcbiJobRecord>();
            record->handle = j.value("handle", generate_job_id());
            record->rid = j.value("rid", "");
            record->rtoe = j.value("rtoe", 60);
            record->db_name = j.value("db_name", "nt");
            record->query_fasta = j.value("query_fasta", "");
            // Restore the parsed queries too; results use them for query
            // names and lengths (previously empty after a restart).
            if (!record->query_fasta.empty()) {
                try {
                    record->query_records = read_fasta(record->query_fasta);
                } catch (const std::exception&) {
                    record->query_records.clear();
                }
            }
            record->stage = j.value("stage", "NCBI'da çalışıyor (yeniden başlatıldı)");
            record->progress = j.value("progress", 20);
            std::string st_str = j.value("status", "running");
            record->status = (st_str == "queued") ? JobStatus::Queued : JobStatus::Running;

            // Fail-safe handling for submitted_at
            if (!j.contains("submitted_at") || !j["submitted_at"].is_number()) {
                record->status = JobStatus::Error;
                record->stage = "Hata";
                record->error_message = "NCBI zaman aşımı: Eski durum dosyasında gönderim zamanı eksik olduğundan iş sonlandırıldı.";
                jobs_[record->handle] = record;
                continue;
            }

            int64_t sub_sec = j["submitted_at"].get<int64_t>();
            if (sub_sec > now_sec + 60) {
                record->status = JobStatus::Error;
                record->stage = "Hata";
                record->error_message = "NCBI zaman aşımı: Gelecek tarihli geçersiz iş zaman damgası tespit edildi.";
                jobs_[record->handle] = record;
                continue;
            } else if (sub_sec < now_sec - 30 * 86400) {
                record->status = JobStatus::Error;
                record->stage = "Hata";
                record->error_message = "NCBI zaman aşımı: İş zaman damgası 30 günden eski olduğundan zaman aşımına uğradı.";
                jobs_[record->handle] = record;
                continue;
            }

            record->submitted_at = std::chrono::system_clock::time_point(std::chrono::seconds(sub_sec));
            if (now_sec - sub_sec > config_.timeout_seconds) {
                record->status = JobStatus::Error;
                record->stage = "Hata";
                record->error_message = "NCBI zaman aşımı: İş belirlenen süre (" + std::to_string(config_.timeout_seconds) + " sn) içinde tamamlanmadı.";
                jobs_[record->handle] = record;
                continue;
            }

            record->next_poll_time = std::chrono::system_clock::now();
            jobs_[record->handle] = record;
        }
    } catch (...) {}
}

// ---------------- Transient error handling ----------------

namespace {

constexpr int kMaxTransientRetries = 5;

// HTTP statuses that indicate a temporary condition worth retrying.
bool is_transient_http_status(int status) {
    return status == 408 || status == 429 || status >= 500;
}

std::string transient_failure_message(int http_status) {
    if (http_status == 429) {
        return "NCBI istek sınırı aşıldı (HTTP 429: Çok fazla istek), lütfen daha sonra tekrar deneyiniz";
    }
    if (http_status == 503) {
        return "NCBI sunucuları geçici olarak hizmet veremiyor (HTTP 503: Servis Kullanılamıyor), lütfen bekleyiniz";
    }
    if (http_status == 200) {
        return "NCBI'dan anlaşılamayan bir durum yanıtı alındı";
    }
    return "NCBI sunucuları geçici olarak yanıt veremiyor (HTTP " + std::to_string(http_status) + ")";
}

// Schedules the next attempt with exponential backoff and jitter. Returns
// false once the retry budget is exhausted. Call with the backend mutex held.
bool schedule_transient_retry(NcbiJobRecord& job, double min_poll_interval_seconds) {
    if (++job.retry_count > kMaxTransientRetries) {
        return false;
    }
    const double base_backoff = (min_poll_interval_seconds < 1.0) ? min_poll_interval_seconds : 10.0;
    const double raw_backoff = std::min(120.0, base_backoff * std::pow(2.0, job.retry_count));
    static thread_local std::mt19937 rng(std::random_device{}());
    std::uniform_real_distribution<double> jitter_dist(0.5, 1.0);
    const double backoff = raw_backoff * jitter_dist(rng);
    job.next_poll_time = std::chrono::system_clock::now() +
        std::chrono::duration_cast<std::chrono::system_clock::duration>(std::chrono::duration<double>(backoff));
    return true;
}

} // anonymous namespace

// ---------------- Background Worker Loop ----------------

void NcbiRemoteBackend::worker_loop() {
    while (running_.load()) {
        std::shared_ptr<NcbiJobRecord> job_to_process;
        {
            std::unique_lock<std::mutex> lock(mutex_);
            cv_.wait_for(lock, std::chrono::milliseconds(50), [this]() {
                return !running_.load();
            });

            if (!running_.load()) break;

            auto now = std::chrono::system_clock::now();
            for (auto& [h, j] : jobs_) {
                if (j->status == JobStatus::Queued || j->status == JobStatus::Running) {
                    if (now - j->submitted_at > std::chrono::seconds(config_.timeout_seconds)) {
                        j->status = JobStatus::Error;
                        j->stage = "Hata";
                        j->error_message = "NCBI zaman aşımı: İş belirlenen süre (" + std::to_string(config_.timeout_seconds) + " sn) içinde tamamlanmadı.";
                        save_jobs_state_locked();
                        continue;
                    }
                    if (now >= j->next_poll_time && !job_to_process) {
                        job_to_process = j;
                    }
                }
            }
        }

        if (!job_to_process) {
            std::this_thread::sleep_for(std::chrono::milliseconds(20));
            continue;
        }

        auto parsed = parse_url(config_.base_url);
        bool is_localhost = (parsed.host == "127.0.0.1" || parsed.host == "localhost");
        if (parsed.scheme != "https" && !is_localhost) {
            std::lock_guard<std::mutex> lock(mutex_);
            if (job_to_process->cancelled) {
                continue; // cancelled while the request was in flight
            }
            job_to_process->status = JobStatus::Error;
            job_to_process->stage = "Hata";
            job_to_process->error_message = "Üretim ortamında yalnızca HTTPS protokolü desteklenir: " + config_.base_url;
            save_jobs_state_locked();
            continue;
        }

        std::string scheme_host_port = parsed.scheme + "://" + parsed.host + ":" + std::to_string(parsed.port);
        httplib::Client cli(scheme_host_port);
#ifdef CPPHTTPLIB_OPENSSL_SUPPORT
        cli.enable_server_certificate_verification(!is_localhost && parsed.scheme == "https");
#endif
        cli.set_connection_timeout(10, 0);
        cli.set_read_timeout(30, 0);

        // 1. If RID is empty -> perform CMD=Put
        {
            std::lock_guard<std::mutex> lock(mutex_);
            if (job_to_process->cancelled) {
                continue;
            }
        }
        if (job_to_process->rid.empty()) {
            wait_global_rate_limit();
            record_request();

            httplib::Params form_params;
            form_params.emplace("CMD", "Put");
            form_params.emplace("PROGRAM", "blastn");
            form_params.emplace("DATABASE", job_to_process->db_name);
            form_params.emplace("QUERY", job_to_process->query_fasta);
            form_params.emplace("WORD_SIZE", std::to_string(job_to_process->params.word_size));
            form_params.emplace("EXPECT", format_numeric_arg(job_to_process->params.evalue_threshold));
            form_params.emplace("NUCL_REWARD", std::to_string(job_to_process->params.scoring.match));
            form_params.emplace("NUCL_PENALTY", std::to_string(job_to_process->params.scoring.mismatch));
            form_params.emplace("GAPCOSTS", std::to_string(job_to_process->params.scoring.gap_open) + " " + std::to_string(job_to_process->params.scoring.gap_extend));
            form_params.emplace("HITLIST_SIZE", std::to_string(job_to_process->params.max_target_seqs));
            form_params.emplace("STRAND", to_string(job_to_process->params.strand));
            form_params.emplace("FILTER", job_to_process->params.dust ? "L" : "F");
            form_params.emplace("TOOL", config_.tool);
            form_params.emplace("EMAIL", config_.email);
            if (!config_.api_key.empty()) {
                form_params.emplace("api_key", config_.api_key);
            }

            auto res = cli.Post(parsed.path, form_params);
            if (res && res->status == 200) {
                std::string rid, error;
                int rtoe = 60;
                if (parse_put_response(res->body, rid, rtoe, error)) {
                    std::lock_guard<std::mutex> lock(mutex_);
                    if (job_to_process->cancelled) {
                        continue; // cancelled while the request was in flight
                    }
                    job_to_process->rid = rid;
                    job_to_process->rtoe = rtoe;
                    job_to_process->status = JobStatus::Running;
                    job_to_process->stage = (rtoe > 0)
                        ? ("NCBI kuyruğunda (NCBI tahmini süre: " + format_rtoe_turkish(rtoe) + ")")
                        : "NCBI kuyruğunda";
                    job_to_process->progress = 15;
                    const double poll_wait = (config_.min_poll_interval_seconds < 1.0)
                        ? config_.min_poll_interval_seconds
                        : std::clamp(static_cast<double>(rtoe), config_.min_poll_interval_seconds, 120.0);
                    job_to_process->next_poll_time = std::chrono::system_clock::now() + std::chrono::duration_cast<std::chrono::system_clock::duration>(std::chrono::duration<double>(poll_wait));
                    job_to_process->retry_count = 0;
                    save_jobs_state_locked();
                } else {
                    std::lock_guard<std::mutex> lock(mutex_);
                    if (job_to_process->cancelled) {
                        continue; // cancelled while the request was in flight
                    }
                    job_to_process->status = JobStatus::Error;
                    job_to_process->stage = "Hata";
                    job_to_process->error_message = "NCBI iş gönderme yanıtı anlaşılamadı";
                    save_jobs_state_locked();
                }
            } else {
                                std::string err_detail = res ? ("HTTP " + std::to_string(res->status)) : httplib::to_string(res.error());
                std::lock_guard<std::mutex> lock(mutex_);
                if (job_to_process->cancelled) {
                    continue; // cancelled while the request was in flight
                }
                job_to_process->retry_count++;
                if (job_to_process->retry_count > 5) {
                    job_to_process->status = JobStatus::Error;
                    job_to_process->stage = "Hata";
                    job_to_process->error_message = "NCBI sunucusuna bağlanılamadı (" + err_detail + ")";
                } else {
                    double base_backoff = (config_.min_poll_interval_seconds < 1.0) ? config_.min_poll_interval_seconds : 5.0;
                    double raw_backoff = std::min(60.0, base_backoff * std::pow(2.0, job_to_process->retry_count));
                    static thread_local std::mt19937 rng(std::random_device{}());
                    std::uniform_real_distribution<double> jitter_dist(0.5, 1.0);
                    double backoff = raw_backoff * jitter_dist(rng);
                    job_to_process->next_poll_time = std::chrono::system_clock::now() + std::chrono::duration_cast<std::chrono::system_clock::duration>(std::chrono::duration<double>(backoff));
                }
                save_jobs_state_locked();
            }
            continue;
        }

        // 2. RID is known -> check SearchInfo status
        wait_global_rate_limit();
        record_request();

        httplib::Params info_params;
        info_params.emplace("CMD", "Get");
        info_params.emplace("FORMAT_OBJECT", "SearchInfo");
        info_params.emplace("RID", job_to_process->rid);
        if (!config_.api_key.empty()) {
            info_params.emplace("api_key", config_.api_key);
        }

        auto res = cli.Post(parsed.path, info_params);
        if (!res) {
            std::lock_guard<std::mutex> lock(mutex_);
            if (job_to_process->cancelled) {
                continue; // cancelled while the request was in flight
            }
            job_to_process->retry_count++;
            double base_backoff = (config_.min_poll_interval_seconds < 1.0) ? config_.min_poll_interval_seconds : 5.0;
            double raw_backoff = std::min(60.0, base_backoff * std::pow(2.0, job_to_process->retry_count));
            static thread_local std::mt19937 rng(std::random_device{}());
            std::uniform_real_distribution<double> jitter_dist(0.5, 1.0);
            double backoff = raw_backoff * jitter_dist(rng);
            job_to_process->next_poll_time = std::chrono::system_clock::now() + std::chrono::duration_cast<std::chrono::system_clock::duration>(std::chrono::duration<double>(backoff));
            continue;
        }

        std::string status_str, err_str;
        bool has_hits = true;
        const bool understood = res->status == 200 &&
                                parse_search_info(res->body, status_str, has_hits, err_str);
        if (!understood) {
            // Throttling (429), timeouts (408), server errors (5xx) and status
            // pages without a Status= line are transient: back off and poll
            // again instead of failing the job (previously anything but
            // 429/503 was reported as an expired RID).
            std::lock_guard<std::mutex> lock(mutex_);
            if (job_to_process->cancelled) {
                continue; // cancelled while the request was in flight
            }
            if (res->status != 200 && !is_transient_http_status(res->status)) {
                job_to_process->status = JobStatus::Error;
                job_to_process->stage = "Hata";
                job_to_process->error_message = "NCBI beklenmeyen bir yanıt verdi (HTTP " + std::to_string(res->status) + ")";
                save_jobs_state_locked();
                continue;
            }
            if (!schedule_transient_retry(*job_to_process, config_.min_poll_interval_seconds)) {
                job_to_process->status = JobStatus::Error;
                job_to_process->stage = "Hata";
                job_to_process->error_message = transient_failure_message(res->status);
                save_jobs_state_locked();
            }
            continue;
        }

        if (status_str == "WAITING") {
            std::lock_guard<std::mutex> lock(mutex_);
            if (job_to_process->cancelled) {
                continue; // cancelled while the request was in flight
            }
            job_to_process->status = JobStatus::Running;
            job_to_process->stage = "ncbi_running";
            job_to_process->progress = std::min(80, job_to_process->progress + 10);
            job_to_process->next_poll_time = std::chrono::system_clock::now() + std::chrono::duration_cast<std::chrono::system_clock::duration>(std::chrono::duration<double>(config_.min_poll_interval_seconds));
            job_to_process->retry_count = 0;
            save_jobs_state_locked();
        } else if (status_str == "READY") {
            // 3. Fetch final JSON2 results
            wait_global_rate_limit();
            record_request();

            httplib::Params get_params;
            get_params.emplace("CMD", "Get");
            get_params.emplace("FORMAT_TYPE", "JSON2");
            get_params.emplace("RID", job_to_process->rid);
            if (!config_.api_key.empty()) {
                get_params.emplace("api_key", config_.api_key);
            }

            {
                std::lock_guard<std::mutex> lock(mutex_);
                if (job_to_process->cancelled) {
                    continue; // cancelled while the request was in flight
                }
                job_to_process->stage = "ncbi_fetching";
                job_to_process->progress = 90;
            }

            auto json_res = cli.Post(parsed.path, get_params);
            if (json_res && json_res->status == 200) {
                try {
                    auto parsed_result = parse_json2_response(json_res->body, job_to_process->query_records, job_to_process->db_name, job_to_process->params);
                    std::lock_guard<std::mutex> lock(mutex_);
                    if (job_to_process->cancelled) {
                        continue; // cancelled while the request was in flight
                    }
                    job_to_process->result = std::move(parsed_result);
                    job_to_process->status = JobStatus::Done;
                    job_to_process->stage = "complete";
                    job_to_process->progress = 100;
                    save_jobs_state_locked();
                } catch (const std::exception& e) {
                    std::lock_guard<std::mutex> lock(mutex_);
                    if (job_to_process->cancelled) {
                        continue; // cancelled while the request was in flight
                    }
                    job_to_process->status = JobStatus::Error;
                    job_to_process->stage = "Hata";
                    job_to_process->error_message = "NCBI JSON sonuç ayrıştırma hatası: " + std::string(e.what());
                    save_jobs_state_locked();
                }
            } else {
                std::lock_guard<std::mutex> lock(mutex_);
                if (job_to_process->cancelled) {
                    continue; // cancelled while the request was in flight
                }
                // A transient failure while downloading is retried: the next
                // poll sees Status=READY again and repeats the download.
                const bool transient = !json_res || is_transient_http_status(json_res->status);
                if (transient && schedule_transient_retry(*job_to_process, config_.min_poll_interval_seconds)) {
                    job_to_process->stage = "ncbi_running";
                    continue;
                }
                job_to_process->status = JobStatus::Error;
                job_to_process->stage = "Hata";
                job_to_process->error_message = "NCBI sonuçları indirilemedi";
                save_jobs_state_locked();
            }
        } else if (status_str == "FAILED") {
            std::lock_guard<std::mutex> lock(mutex_);
            if (job_to_process->cancelled) {
                continue; // cancelled while the request was in flight
            }
            job_to_process->status = JobStatus::Error;
            job_to_process->stage = "Hata";
            job_to_process->error_message = "NCBI araması başarısız oldu (Status=FAILED): " + err_str;
            save_jobs_state_locked();
        } else if (status_str == "UNKNOWN") {
            std::lock_guard<std::mutex> lock(mutex_);
            if (job_to_process->cancelled) {
                continue; // cancelled while the request was in flight
            }
            job_to_process->status = JobStatus::Error;
            job_to_process->stage = "Hata";
            job_to_process->error_message = "NCBI RID bulunamadı veya süresi dolmuş (Status=UNKNOWN)";
            save_jobs_state_locked();
        }
    }
}

} // namespace blastcpp
