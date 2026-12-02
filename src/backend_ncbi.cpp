#include "blastcpp/backend_ncbi.hpp"
#include "blastcpp/fileutil.hpp"
#include "blastcpp/fasta.hpp"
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
        prune_jobs_locked();
        jobs_[handle] = record;
        save_jobs_state_locked();
    }

    cv_.notify_one();
    return handle;
}

void NcbiRemoteBackend::prune_jobs_locked() {
    // Finished jobs (and their results) used to be kept for the lifetime of
    // the server. Active jobs are never removed here.
    prune_finished_jobs(jobs_, std::chrono::steady_clock::now(), config_.retention, [](const NcbiJobRecord& job) {
        return job.status == JobStatus::Done || job.status == JobStatus::Error;
    });
}

JobStatusInfo NcbiRemoteBackend::poll(const JobHandle& handle) {
    std::lock_guard<std::mutex> lock(mutex_);
    prune_jobs_locked();
    auto it = jobs_.find(handle);
    if (it == jobs_.end()) {
        throw JobError(JobErrorCode::NotFound, "İş bulunamadı: " + handle);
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
    prune_jobs_locked();
    auto it = jobs_.find(handle);
    if (it == jobs_.end()) {
        throw JobError(JobErrorCode::NotFound, "İş bulunamadı: " + handle);
    }

    const auto& job = it->second;
    if (job->status == JobStatus::Error) {
        throw JobError(JobErrorCode::Failed, "İş hatayla sonuçlandı: " + job->error_message);
    }
    if (job->status != JobStatus::Done) {
        throw JobError(JobErrorCode::NotFinished, "İş henüz tamamlanmadı");
    }

    return job->result;
}

CancelOutcome NcbiRemoteBackend::cancel(const JobHandle& handle) {
    std::lock_guard<std::mutex> lock(mutex_);
    auto it = jobs_.find(handle);
    if (it == jobs_.end()) {
        return CancelOutcome::NotFound;
    }
    {
        auto& job = it->second;
        if (job->status != JobStatus::Queued && job->status != JobStatus::Running) {
            return CancelOutcome::AlreadyFinished; // finished jobs keep their result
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
    return CancelOutcome::Cancelled;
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

            prune_jobs_locked();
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
