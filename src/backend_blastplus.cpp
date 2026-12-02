#include "blastcpp/backend_blastplus.hpp"
#include "blastcpp/blast_json.hpp"
#include "blastcpp/fasta.hpp"
#include "blastcpp/job_manager.hpp"
#include "blastcpp/subprocess.hpp"

#include <algorithm>
#include <cerrno>
#include <chrono>
#include <cstring>
#include <filesystem>
#include <regex>
#include <sstream>
#include <unordered_set>

#ifndef _WIN32
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

namespace blastcpp {

namespace {

struct TempFileGuard {
    std::filesystem::path path;
    TempFileGuard(std::filesystem::path p) : path(std::move(p)) {}
    ~TempFileGuard() {
        if (!path.empty()) {
            std::error_code ec;
            std::filesystem::remove(path, ec);
        }
    }
};

} // anonymous namespace

// ---------------- BlastPlusBackend ----------------

BlastPlusBackend::BlastPlusBackend(BlastPlusConfig config)
    : config_(std::move(config)),
      // counting_semaphore<N> must not be constructed with more than N
      // permits; clamp so a large configured value cannot cause UB.
      semaphore_(std::make_unique<std::counting_semaphore<kMaxBlastnProcesses>>(static_cast<ptrdiff_t>(
          std::clamp<size_t>(config_.max_concurrent_processes > 0 ? config_.max_concurrent_processes : 2, 1, kMaxBlastnProcesses)))),
      pool_(std::make_unique<ThreadPool>(
          std::clamp<size_t>(config_.max_concurrent_processes > 0 ? config_.max_concurrent_processes : 2, 1, kMaxBlastnProcesses))) {
    check_availability();
}

BlastPlusBackend::~BlastPlusBackend() {
    pool_.reset();
}

void BlastPlusBackend::check_availability() {
    auto res = run_subprocess({config_.blastn_path, "-version"}, 5);
    if (res.exit_code == 0 && !res.stdout_str.empty()) {
        availability_.available = true;
        availability_.reason = "";
        std::istringstream iss(res.stdout_str);
        std::string line;
        if (std::getline(iss, line)) {
            blastn_version_ = line;
        }
    } else {
        availability_.available = false;
        availability_.reason = "blastn yürütülebilir dosyası bulunamadı veya çalıştırılamadı: " + config_.blastn_path;
        if (!res.stderr_str.empty()) {
            availability_.reason += " (" + res.stderr_str + ")";
        }
    }
}

BackendAvailability BlastPlusBackend::is_available() const {
    return availability_;
}

bool BlastPlusBackend::validate_db_name(const std::string& db_name) const {
    if (db_name.empty()) return false;
    static const std::regex valid_name_re("^[A-Za-z0-9_.-]+$");
    if (!std::regex_match(db_name, valid_name_re)) {
        return false;
    }
    if (db_name.find("..") != std::string::npos) {
        return false;
    }

    if (!std::filesystem::exists(config_.blastdb_dir)) {
        return false;
    }

    const auto p = config_.blastdb_dir / db_name;
    if (std::filesystem::exists(p)) return true;
    if (std::filesystem::exists(p.string() + ".nin")) return true;
    if (std::filesystem::exists(p.string() + ".nal")) return true;
    if (std::filesystem::exists(p.string() + ".nhr")) return true;
    if (std::filesystem::exists(p.string() + ".ndb")) return true;
    if (std::filesystem::exists(p.string() + ".nsq")) return true;

    return false;
}

void BlastPlusBackend::validate_parameters(const SearchParams& params, const std::string& task) {
    if (task != "blastn" && task != "megablast" && task != "dc-megablast") {
        throw std::invalid_argument("Geçersiz BLAST+ görevi: " + task + " (blastn, megablast, dc-megablast olmalıdır)");
    }
    if (params.word_size < 4 || params.word_size > 64) {
        throw std::invalid_argument("Geçersiz kelime boyutu (4 ile 64 arası olmalıdır, got: " + std::to_string(params.word_size) + ")");
    }
    if (params.evalue_threshold <= 0.0) {
        throw std::invalid_argument("E-değeri pozitif olmalıdır (got: " + std::to_string(params.evalue_threshold) + ")");
    }
    if (params.max_target_seqs == 0) {
        throw std::invalid_argument("max_target_seqs en az 1 olmalıdır");
    }
    if (params.scoring.match <= 0) {
        throw std::invalid_argument("Eşleşme ödülü pozitif olmalıdır");
    }
    if (params.scoring.mismatch >= 0) {
        throw std::invalid_argument("Uyuşmazlık cezası negatif olmalıdır");
    }
    if (params.scoring.gap_open < 0) {
        throw std::invalid_argument("Boşluk açma cezası negatif olamaz");
    }
    if (params.scoring.gap_extend <= 0) {
        throw std::invalid_argument("Boşluk uzatma cezası pozitif olmalıdır");
    }
}

std::vector<DbInfo> BlastPlusBackend::list_databases() const {
    std::vector<DbInfo> result;
    if (!std::filesystem::exists(config_.blastdb_dir) || !std::filesystem::is_directory(config_.blastdb_dir)) {
        return result;
    }

    struct DbAggregate {
        uintmax_t total_bytes{0};
        std::unordered_set<std::string> volume_stems;
    };

    std::unordered_map<std::string, DbAggregate> dbs;
    for (const auto& entry : std::filesystem::directory_iterator(config_.blastdb_dir)) {
        if (!entry.is_regular_file()) continue;
        const auto ext = entry.path().extension().string();
        if (ext == ".nin" || ext == ".nal" || ext == ".nhr" || ext == ".ndb" || ext == ".nsq" ||
            ext == ".not" || ext == ".ntf" || ext == ".nto" || ext == ".nos" || ext == ".nog" ||
            ext == ".nnd" || ext == ".nni") {
            std::string stem = entry.path().stem().string();
            std::string base_stem = stem;
            // In case of multi-volume databases like db.00.nin or db.01.nsq
            auto last_dot = stem.rfind('.');
            if (last_dot != std::string::npos) {
                std::string vol_suffix = stem.substr(last_dot + 1);
                bool is_numeric = !vol_suffix.empty() && std::all_of(vol_suffix.begin(), vol_suffix.end(), ::isdigit);
                if (is_numeric) {
                    base_stem = stem.substr(0, last_dot);
                }
            }
            dbs[base_stem].total_bytes += entry.file_size();
            dbs[base_stem].volume_stems.insert(stem);
        }
    }

    for (const auto& [name, agg] : dbs) {
        size_t vol_count = agg.volume_stems.size();
        std::string label = format_file_size(agg.total_bytes);
        if (vol_count > 1) {
            label += " (toplam disk boyutu, " + std::to_string(vol_count) + " dosya/hacim)";
        } else {
            label += " (toplam disk boyutu)";
        }

        result.push_back(DbInfo{
            .name = name,
            .description = name + " (NCBI BLAST+ Veritabanı)",
            .backend = "blastplus",
            .size_info = std::move(label)
        });
    }

    std::sort(result.begin(), result.end(), [](const DbInfo& a, const DbInfo& b) {
        return a.name < b.name;
    });

    return result;
}

JobHandle BlastPlusBackend::submit(
    std::string db_name,
    std::vector<SeqRecord> query_records,
    SearchParams params
) {
    if (!availability_.available) {
        throw std::runtime_error("BLAST+ arama motoru kullanılamıyor: " + availability_.reason);
    }

    if (!validate_db_name(db_name)) {
        throw std::invalid_argument("Belirtilen BLAST+ veritabanı bulunamadı veya adı geçersiz");
    }

    if (query_records.empty()) {
        throw std::invalid_argument("Sorgu dizisi boş olamaz");
    }

    validate_parameters(params, "blastn");

    auto job = std::make_shared<BlastPlusJob>();
    job->id = generate_job_id();
    job->created_at = std::chrono::system_clock::now();
    job->status.store(JobStatus::Queued);
    job->progress.store(0);
    job->stage = "queued";
    job->db_name = std::move(db_name);
    job->query_records = std::move(query_records);
    job->params = params;

    const std::string job_id = job->id;

    {
        std::lock_guard<std::mutex> lock(jobs_mutex_);
        prune_jobs_locked();
        jobs_[job_id] = job;
    }

    pool_->enqueue([this, job]() {
        process_job(job);
    });

    return job_id;
}

void BlastPlusBackend::process_job(std::shared_ptr<BlastPlusJob> job) {
    semaphore_->acquire();
    struct SemaphoreGuard {
        std::counting_semaphore<kMaxBlastnProcesses>& sem;
        ~SemaphoreGuard() { sem.release(); }
    } sem_guard{*semaphore_};

    {
        std::lock_guard<std::mutex> lk(job->job_mutex);
        if (job->cancelled.load()) {
            return; // cancelled while waiting for a free blastn slot
        }
        job->status.store(JobStatus::Running);
        job->progress.store(10);
        job->stage = "preparing_query";
    }

    // Write queries to temporary FASTA file
    const std::filesystem::path temp_dir = std::filesystem::temp_directory_path();
    const std::filesystem::path temp_query_path = temp_dir / ("blastcpp_query_" + job->id + ".fasta");
    TempFileGuard file_guard(temp_query_path);

    try {
#ifndef _WIN32
        // Create the file exclusively with owner-only permissions from the
        // start (it was previously created with default permissions and only
        // restricted after writing), and never follow a planted symlink.
        std::ostringstream fasta;
        write_fasta(job->query_records, fasta);
        const std::string content = fasta.str();
        const int fd = ::open(temp_query_path.c_str(), O_WRONLY | O_CREAT | O_EXCL | O_NOFOLLOW | O_CLOEXEC, S_IRUSR | S_IWUSR);
        if (fd < 0) {
            throw std::runtime_error(std::strerror(errno));
        }
        size_t written = 0;
        while (written < content.size()) {
            const ssize_t n = ::write(fd, content.data() + written, content.size() - written);
            if (n < 0) {
                if (errno == EINTR) continue;
                const int err = errno;
                ::close(fd);
                throw std::runtime_error(std::strerror(err));
            }
            written += static_cast<size_t>(n);
        }
        if (::close(fd) != 0) {
            throw std::runtime_error(std::strerror(errno));
        }
#else
        write_fasta_file(job->query_records, temp_query_path);
#endif
    } catch (const std::exception& e) {
        std::lock_guard<std::mutex> lk(job->job_mutex);
        if (job->cancelled.load()) {
            return; // cancel() already recorded the cancelled state
        }
        job->status.store(JobStatus::Error);
        job->stage = "error";
        job->error_message = "Geçici sorgu dosyası oluşturulamadı: " + std::string(e.what());
        return;
    }

    job->progress.store(30);
    {
        std::lock_guard<std::mutex> lk(job->job_mutex);
        if (job->cancelled.load()) {
            return; // cancel() already recorded the cancelled state
        }
        job->stage = "running_blastn";
    }

    const std::string db_arg = (config_.blastdb_dir / job->db_name).string();
    std::string strand_arg = "both";
    if (job->params.strand == StrandOption::Plus) strand_arg = "plus";
    else if (job->params.strand == StrandOption::Minus) strand_arg = "minus";

    std::vector<std::string> args = {
        config_.blastn_path,
        "-db", db_arg,
        "-query", temp_query_path.string(),
        "-outfmt", "15",
        "-evalue", format_numeric_arg(job->params.evalue_threshold),
        "-max_target_seqs", std::to_string(job->params.max_target_seqs),
        "-strand", strand_arg,
        "-dust", job->params.dust ? "yes" : "no",
        "-word_size", std::to_string(job->params.word_size),
        "-reward", std::to_string(job->params.scoring.match),
        "-penalty", std::to_string(job->params.scoring.mismatch),
        "-gapopen", std::to_string(job->params.scoring.gap_open),
        "-gapextend", std::to_string(job->params.scoring.gap_extend),
        "-num_threads", std::to_string(config_.num_threads > 0 ? config_.num_threads : 2)
    };

    const auto start_proc_time = std::chrono::steady_clock::now();
    auto res = run_subprocess(args, config_.timeout_seconds, &job->cancelled);
    const auto end_proc_time = std::chrono::steady_clock::now();
    const double search_time_ms = std::chrono::duration<double, std::milli>(end_proc_time - start_proc_time).count();

    if (res.timed_out) {
        std::lock_guard<std::mutex> lk(job->job_mutex);
        if (job->cancelled.load()) {
            return; // cancel() already recorded the cancelled state
        }
        job->status.store(JobStatus::Error);
        job->stage = "error";
        job->error_message = "BLAST+ işlemi zaman aşımına uğradı (maksimum süre: " + std::to_string(config_.timeout_seconds) + " saniye)";
        return;
    }

    if (res.exit_code != 0) {
        std::string err_msg = "BLAST+ işlemi hata ile sonlandı (kod: " + std::to_string(res.exit_code) + ")";
        if (!res.stderr_str.empty()) {
            if (res.stderr_str.find("Database") != std::string::npos && res.stderr_str.find("not found") != std::string::npos) {
                err_msg = "BLAST+ veritabanı bulunamadı: " + job->db_name;
            } else if (res.stderr_str.find("FASTA-Reader") != std::string::npos) {
                err_msg = "Geçersiz FASTA sorgu dizisi formatı";
            }
        }
        std::lock_guard<std::mutex> lk(job->job_mutex);
        if (job->cancelled.load()) {
            return; // cancel() already recorded the cancelled state
        }
        job->status.store(JobStatus::Error);
        job->stage = "Hata";
        job->error_message = err_msg;
        return;
    }

    job->progress.store(80);
    {
        std::lock_guard<std::mutex> lk(job->job_mutex);
        if (job->cancelled.load()) {
            return; // cancel() already recorded the cancelled state
        }
        job->stage = "parsing_results";
    }

    try {
        auto parsed_result = parse_outfmt15_json(res.stdout_str, job->db_name, job->params);
        parsed_result.search_time_ms = search_time_ms;
        std::lock_guard<std::mutex> lk(job->job_mutex);
        if (job->cancelled.load()) {
            return; // cancel() already recorded the cancelled state
        }
        job->result = std::move(parsed_result);
        job->search_time_ms = search_time_ms;
        job->progress.store(100);
        job->stage = "complete";
        job->status.store(JobStatus::Done);
    } catch (const std::exception& e) {
        std::lock_guard<std::mutex> lk(job->job_mutex);
        if (job->cancelled.load()) {
            return; // cancel() already recorded the cancelled state
        }
        job->status.store(JobStatus::Error);
        job->stage = "error";
        job->error_message = "BLAST+ JSON sonuç ayrıştırma hatası: " + std::string(e.what());
    }
}

SearchResult BlastPlusBackend::parse_outfmt15_json(
    const std::string& json_str,
    const std::string& db_name,
    const SearchParams& params
) {
    nlohmann::json root = nlohmann::json::parse(json_str);
    SearchResult sr;
    sr.backend = "blastplus";
    sr.db_name = db_name;
    sr.params = params;

    if (!root.contains("BlastOutput2")) {
        return sr;
    }

    const auto& reports = root["BlastOutput2"];
    if (!reports.is_array()) {
        return sr;
    }

    for (const auto& rep_wrapper : reports) {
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
        } else {
            qr.query_id = search.value("query_id", "query");
        }
        qr.query_length = search.value("query_len", static_cast<size_t>(0));

        if (search.contains("hits") && search["hits"].is_array()) {
            for (const auto& hit_json : search["hits"]) {
                SubjectHit hit;
                hit.subj_idx = hit_json.value("num", 0);
                hit.subj_length = hit_json.value("len", static_cast<size_t>(0));

                if (hit_json.contains("description") && hit_json["description"].is_array() && !hit_json["description"].empty()) {
                    const auto& desc0 = hit_json["description"][0];
                    std::string d_id = desc0.value("id", "");
                    std::string d_title = desc0.value("title", "");
                    if (!d_title.empty()) {
                        size_t sp = d_title.find_first_of(" \t");
                        if (sp != std::string::npos) {
                            hit.subj_id = d_title.substr(0, sp);
                            hit.subj_description = d_title.substr(sp + 1);
                        } else {
                            hit.subj_id = d_title;
                        }
                    } else {
                        hit.subj_id = d_id;
                    }
                } else {
                    hit.subj_id = "subject_" + std::to_string(hit.subj_idx);
                }

                if (hit_json.contains("hsps") && hit_json["hsps"].is_array()) {
                    for (const auto& hsp_json : hit_json["hsps"]) {
                        hit.hsps.push_back(parse_blast_json_hsp(hsp_json));
                    }
                }

                if (!hit.hsps.empty()) {
                    hit.max_score = hit.hsps.front().score;
                    hit.total_score = 0;
                    hit.best_bit_score = hit.hsps.front().bit_score;
                    hit.lowest_evalue = hit.hsps.front().evalue;

                    const auto& best_hsp = hit.hsps.front();
                    const size_t best_len = best_hsp.query_align ? best_hsp.query_align->size() : (best_hsp.query_end - best_hsp.query_start);
                    hit.percent_identity = (best_len > 0) ? (static_cast<double>(best_hsp.identities) * 100.0 / static_cast<double>(best_len)) : 0.0;

                    for (const auto& hsp : hit.hsps) {
                        hit.total_score += hsp.score;
                        if (hsp.score > hit.max_score) hit.max_score = hsp.score;
                        if (hsp.bit_score > hit.best_bit_score) hit.best_bit_score = hsp.bit_score;
                        if (hsp.evalue < hit.lowest_evalue) hit.lowest_evalue = hsp.evalue;
                    }

                    hit.query_coverage = query_coverage_percent(qr.query_length, hit.hsps);
                    qr.hits.push_back(std::move(hit));
                }
            }
        }

        sr.results.push_back(std::move(qr));
    }

    return sr;
}

void BlastPlusBackend::prune_jobs_locked() {
    // Finished jobs used to be kept forever, so the map grew with every
    // submission for the lifetime of the server.
    prune_finished_jobs(jobs_, std::chrono::steady_clock::now(), config_.retention, [](const BlastPlusJob& job) {
        const JobStatus st = job.status.load();
        return st == JobStatus::Done || st == JobStatus::Error;
    });
}

JobStatusInfo BlastPlusBackend::poll(const JobHandle& handle) {
    std::lock_guard<std::mutex> lock(jobs_mutex_);
    prune_jobs_locked();
    auto it = jobs_.find(handle);
    if (it == jobs_.end()) {
        throw JobError(JobErrorCode::NotFound, "İş bulunamadı");
    }
    const auto& job = it->second;
    JobStatusInfo info;
    info.status = job->status.load();
    info.progress = job->progress.load();
    {
        std::lock_guard<std::mutex> lk(job->job_mutex);
        info.stage = job->stage;
        info.error_message = job->error_message;
        info.search_time_ms = job->search_time_ms;
    }
    return info;
}

SearchResult BlastPlusBackend::fetch(const JobHandle& handle) {
    std::shared_ptr<BlastPlusJob> job;
    {
        std::lock_guard<std::mutex> lock(jobs_mutex_);
        prune_jobs_locked();
        auto it = jobs_.find(handle);
        if (it == jobs_.end()) {
            throw JobError(JobErrorCode::NotFound, "İş bulunamadı");
        }
        job = it->second;
    }

    auto st = job->status.load();
    if (st == JobStatus::Error) {
        std::string err;
        {
            std::lock_guard<std::mutex> lk(job->job_mutex);
            err = job->error_message;
        }
        throw JobError(JobErrorCode::Failed, "İş hatayla sonuçlandı: " + err);
    }
    if (st != JobStatus::Done) {
        throw JobError(JobErrorCode::NotFinished, "İş henüz tamamlanmadı");
    }

    std::lock_guard<std::mutex> lk(job->job_mutex);
    return job->result;
}

CancelOutcome BlastPlusBackend::cancel(const JobHandle& handle) {
    std::lock_guard<std::mutex> lock(jobs_mutex_);
    auto it = jobs_.find(handle);
    if (it == jobs_.end()) {
        return CancelOutcome::NotFound;
    }
    auto& job = *it->second;
    // Set under job_mutex: process_job re-checks it under the same mutex
    // before every state change, and run_subprocess kills blastn once it
    // observes the flag.
    std::lock_guard<std::mutex> lk(job.job_mutex);
    if (job.status.load() != JobStatus::Queued && job.status.load() != JobStatus::Running) {
        return CancelOutcome::AlreadyFinished;
    }
    job.cancelled.store(true);
    job.status.store(JobStatus::Error);
    job.stage = "İptal edildi";
    job.error_message = "İş kullanıcı tarafından iptal edildi";
    return CancelOutcome::Cancelled;
}

} // namespace blastcpp
