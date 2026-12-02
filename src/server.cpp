#include <unordered_set>
#include "blastcpp/server.hpp"
#include "blastcpp/fasta.hpp"
#include "blastcpp/encoding.hpp"
#include <httplib.h>
#include <random>
#include <sstream>
#include <iomanip>
#include <iostream>
#include <cctype>
#include <algorithm>

namespace blastcpp {

namespace {


bool is_valid_nucleotide_char(char c) {
    const unsigned char uc = static_cast<unsigned char>(c);
    switch (std::toupper(uc)) {
        case 'A': case 'C': case 'G': case 'T': case 'U':
        case 'R': case 'Y': case 'S': case 'W': case 'K':
        case 'M': case 'B': case 'D': case 'H': case 'V':
        case 'N':
            return true;
        default:
            return false;
    }
}


bool is_valid_db_name(const std::string& name) {
    if (name.empty() || name.size() > 64) return false;
    if (name.find('/') != std::string::npos || name.find('\\') != std::string::npos ||
        name.find("..") != std::string::npos) return false;
    for (char c : name) {
        if (!std::isalnum(static_cast<unsigned char>(c)) && c != '-' && c != '_' && c != '.') {
            return false;
        }
    }
    return true;
}

bool is_valid_job_id(const std::string& id) {
    if (id.empty() || id.size() > 64) return false;
    if (id.find('/') != std::string::npos || id.find('\\') != std::string::npos ||
        id.find("..") != std::string::npos) return false;
    for (char c : id) {
        if (!std::isalnum(static_cast<unsigned char>(c)) && c != '-' && c != '_') {
            return false;
        }
    }
    return true;
}

bool check_json_depth(const nlohmann::json& j, int max_depth = 10, int current_depth = 0) {
    if (current_depth > max_depth) return false;
    if (j.is_structured()) {
        for (const auto& item : j) {
            if (!check_json_depth(item, max_depth, current_depth + 1)) return false;
        }
    }
    return true;
}

} // anonymous namespace

std::string resolve_client_ip(
    const std::string& remote_addr,
    const std::string& forwarded_for,
    const std::vector<std::string>& trusted_proxies
) {
    auto is_trusted = [&](std::string_view addr) {
        return std::find(trusted_proxies.begin(), trusted_proxies.end(), addr) != trusted_proxies.end();
    };
    if (forwarded_for.empty() || !is_trusted(remote_addr)) {
        return remote_addr;
    }

    std::string_view rest(forwarded_for);
    while (!rest.empty()) {
        const size_t comma = rest.rfind(',');
        std::string_view entry = (comma == std::string_view::npos) ? rest : rest.substr(comma + 1);
        rest = (comma == std::string_view::npos) ? std::string_view{} : rest.substr(0, comma);

        while (!entry.empty() && std::isspace(static_cast<unsigned char>(entry.front()))) entry.remove_prefix(1);
        while (!entry.empty() && std::isspace(static_cast<unsigned char>(entry.back()))) entry.remove_suffix(1);
        if (entry.empty() || is_trusted(entry)) {
            continue;
        }
        return std::string(entry);
    }
    return remote_addr;
}

// ---------------- DatabaseRegistry ----------------

void DatabaseRegistry::load_directory(const std::filesystem::path& dir_path) {
    if (!std::filesystem::exists(dir_path) || !std::filesystem::is_directory(dir_path)) {
        return;
    }

    std::unordered_set<std::string> volume_files;

    // 1. Scan for .nal multi-volume alias files
    for (const auto& entry : std::filesystem::directory_iterator(dir_path)) {
        if (entry.is_regular_file() && entry.path().extension() == ".nal") {
            try {
                auto alias_opt = read_database_alias(entry.path());
                if (alias_opt) {
                    uint64_t total_disk = entry.file_size();
                    for (const auto& vp : alias_opt->volume_paths) {
                        volume_files.insert(vp.filename().string());
                        std::error_code ec;
                        if (std::filesystem::exists(vp, ec)) {
                            total_disk += std::filesystem::file_size(vp, ec);
                        }
                    }
                    auto db_idx = std::make_shared<DatabaseIndex>(DatabaseIndex::load(entry.path()));
                    std::string name = entry.path().stem().string();
                    add(name, std::move(db_idx), total_disk);
                }
            } catch (const std::exception& e) {
                std::cerr << "Warning: Failed to load database alias '" << entry.path() << "': " << e.what() << '\n';
            }
        }
    }

    // 2. Scan for standalone .bidx files
    for (const auto& entry : std::filesystem::directory_iterator(dir_path)) {
        if (entry.is_regular_file() && entry.path().extension() == ".bidx") {
            if (volume_files.find(entry.path().filename().string()) != volume_files.end()) {
                continue; // Part of multi-volume database, skip standalone registration
            }
            try {
                uint64_t total_disk = entry.file_size();
                auto db_idx = std::make_shared<DatabaseIndex>(DatabaseIndex::load(entry.path()));
                std::string name = entry.path().stem().string();
                add(name, std::move(db_idx), total_disk);
            } catch (const std::exception& e) {
                std::cerr << "Warning: Failed to load database index '" << entry.path() << "': " << e.what() << '\n';
            }
        }
    }
}

void DatabaseRegistry::add(std::string name, std::shared_ptr<DatabaseIndex> db_idx, uint64_t disk_bytes) {
    std::lock_guard<std::mutex> lock(mutex_);
    databases_[std::move(name)] = Entry{std::move(db_idx), disk_bytes};
}

std::shared_ptr<const DatabaseIndex> DatabaseRegistry::get(const std::string& name) const {
    std::lock_guard<std::mutex> lock(mutex_);
    auto it = databases_.find(name);
    if (it != databases_.end()) {
        return it->second.index;
    }
    return nullptr;
}

std::vector<DatabaseInfo> DatabaseRegistry::list() const {
    std::lock_guard<std::mutex> lock(mutex_);
    std::vector<DatabaseInfo> infos;
    infos.reserve(databases_.size());
    for (const auto& [name, ent] : databases_) {
        if (ent.index) {
            infos.push_back(DatabaseInfo{
                .name = name,
                .sequences = ent.index->num_sequences(),
                .total_length = ent.index->total_length(),
                .word_size = ent.index->is_multi_volume() ? (ent.index->volumes().empty() ? 11 : ent.index->volumes().front().index().k()) : ent.index->index().k(),
                .disk_bytes = ent.disk_bytes,
                .num_volumes = ent.index->num_volumes()
            });
        }
    }
    return infos;
}

bool DatabaseRegistry::contains(const std::string& name) const {
    std::lock_guard<std::mutex> lock(mutex_);
    return databases_.find(name) != databases_.end();
}

size_t DatabaseRegistry::size() const {
    std::lock_guard<std::mutex> lock(mutex_);
    return databases_.size();
}

// ---------------- ThreadPool ----------------

ThreadPool::ThreadPool(size_t num_threads) {
    if (num_threads == 0) {
        num_threads = 1;
    }
    workers_.reserve(num_threads);
    for (size_t i = 0; i < num_threads; ++i) {
        workers_.emplace_back([this]() {
            while (true) {
                std::function<void()> task;
                {
                    std::unique_lock<std::mutex> lock(this->queue_mutex_);
                    this->cv_.wait(lock, [this]() {
                        return this->stopping_.load() || !this->tasks_.empty();
                    });
                    if (this->stopping_.load() && this->tasks_.empty()) {
                        return;
                    }
                    task = std::move(this->tasks_.front());
                    this->tasks_.pop();
                }
                if (task) {
                    // An exception escaping a std::thread terminates the whole
                    // process; contain it so one failing task cannot take the
                    // server down.
                    try {
                        task();
                    } catch (const std::exception& e) {
                        std::cerr << "ThreadPool: task failed: " << e.what() << '\n';
                    } catch (...) {
                        std::cerr << "ThreadPool: task failed with unknown exception\n";
                    }
                }
            }
        });
    }
}

ThreadPool::~ThreadPool() {
    stop();
}

void ThreadPool::enqueue(std::function<void()> task) {
    {
        std::lock_guard<std::mutex> lock(queue_mutex_);
        if (stopping_.load()) {
            throw std::runtime_error("Cannot enqueue task on stopped ThreadPool");
        }
        tasks_.push(std::move(task));
    }
    cv_.notify_one();
}

void ThreadPool::stop() {
    {
        // Set the flag under queue_mutex_: a worker that has just evaluated
        // the wait predicate but not yet blocked would otherwise miss the
        // notification and sleep forever, hanging the join below.
        std::lock_guard<std::mutex> lock(queue_mutex_);
        stopping_.store(true);
    }
    cv_.notify_all();
    for (auto& worker : workers_) {
        if (worker.joinable()) {
            worker.join();
        }
    }
    workers_.clear();
}

// ---------------- JobManager ----------------

JobManager::JobManager(size_t num_threads)
    : pool_(num_threads) {}

JobManager::~JobManager() = default;

std::string JobManager::submit_job(
    std::string db_name,
    std::vector<SeqRecord> query_records,
    SearchParams params,
    std::shared_ptr<const DatabaseIndex> db_idx
) {
    auto job = std::make_shared<Job>();
    job->id = generate_job_id();
    job->created_at = std::chrono::system_clock::now();
    job->status.store(JobStatus::Queued);
    job->progress.store(0);
    job->stage = "queued";
    job->db_name = std::move(db_name);
    job->query_records = std::move(query_records);
    job->params = params;
    job->db_idx = std::move(db_idx);

    const std::string job_id = job->id;

    {
        std::lock_guard<std::mutex> lock(mutex_);
        cleanup_expired();
        jobs_[job_id] = job;
    }

    pool_.enqueue([job]() {
        // cancel() requests the stop while holding job_mutex, and every state
        // change below re-checks it under job_mutex, so a cancelled job is
        // never moved back to Running, Done or a different error.
        const std::stop_token stop = job->stop_source.get_token();
        try {
            {
                std::lock_guard<std::mutex> lk(job->job_mutex);
                if (stop.stop_requested()) {
                    return; // cancelled while still queued
                }
                job->status.store(JobStatus::Running);
                job->stage = "seeding";
            }

            auto progress_cb = [job](double fraction, std::string_view stage) {
                int p = static_cast<int>(std::round(fraction * 100.0));
                if (p > 100) p = 100;
                if (p < 0) p = 0;
                std::lock_guard<std::mutex> lk(job->job_mutex);
                if (job->stop_source.stop_requested()) {
                    return; // keep the cancelled stage visible
                }
                job->progress.store(p);
                job->stage = std::string(stage);
            };

            const auto t0 = std::chrono::steady_clock::now();
            auto results = search_all(
                *job->db_idx,
                job->query_records,
                job->params,
                progress_cb,
                stop
            );
            const auto t1 = std::chrono::steady_clock::now();
            const double search_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

            {
                std::lock_guard<std::mutex> lk(job->job_mutex);
                if (stop.stop_requested()) {
                    return;
                }
                job->results = std::move(results);
                job->search_time_ms = search_ms;
                job->progress.store(100);
                job->stage = "complete";
                job->status.store(JobStatus::Done);
            }
        } catch (const SearchCancelled&) {
            // cancel() already recorded the cancelled state.
        } catch (const std::exception& e) {
            std::lock_guard<std::mutex> lk(job->job_mutex);
            if (stop.stop_requested()) {
                return;
            }
            job->error_message = e.what();
            job->stage = "error";
            job->status.store(JobStatus::Error);
        }
    });

    return job_id;
}

std::shared_ptr<Job> JobManager::get_job(const std::string& id) {
    std::lock_guard<std::mutex> lock(mutex_);
    cleanup_expired();
    auto it = jobs_.find(id);
    if (it != jobs_.end()) {
        return it->second;
    }
    return nullptr;
}

void JobManager::cleanup_expired(std::chrono::seconds max_age) {
    const auto now = std::chrono::system_clock::now();
    for (auto it = jobs_.begin(); it != jobs_.end();) {
        if (now - it->second->created_at > max_age) {
            it = jobs_.erase(it);
        } else {
            ++it;
        }
    }
}

// ---------------- BlastServer ----------------

void BlastServer::set_rate_limiter_clock(RateLimiter::ClockFn fn) {
    if (rate_limiter_) rate_limiter_->set_clock(std::move(fn));
}

void BlastServer::set_rate_limits(size_t max_req, std::chrono::seconds window) {
    if (rate_limiter_) rate_limiter_->set_limits(max_req, window);
}

BlastServer::BlastServer(ServerConfig config)
    : config_(std::move(config)),
      db_registry_(std::make_shared<DatabaseRegistry>()),
      svr_(std::make_unique<httplib::Server>()) {
    
    // Load config.json if available
    try {
        app_config_ = AppConfig::load_from_file(config_.config_file);
    } catch (const std::exception& e) {
        std::cerr << "Warning: Could not load " << config_.config_file << ": " << e.what() << '\n';
    }

    if (!config_.data_dir.empty()) {
        db_registry_->load_directory(config_.data_dir);
    }

    // Register LocalEngineBackend
    local_backend_ = std::make_shared<LocalEngineBackend>(db_registry_, config_.num_threads);
    backend_registry_.register_backend(local_backend_);

    // Register BlastPlusBackend
    BlastPlusConfig bp_cfg;
    bp_cfg.blastn_path = !config_.blastn_path.empty() ? config_.blastn_path : app_config_.blastn_path;
    bp_cfg.blastdb_dir = !config_.blastdb_dir.empty() ? config_.blastdb_dir : app_config_.blastdb_dir;
    bp_cfg.timeout_seconds = app_config_.limits.timeout_seconds;
    bp_cfg.max_concurrent_processes = app_config_.limits.max_blastn_processes;
    bp_cfg.num_threads = 2;

    blastplus_backend_ = std::make_shared<BlastPlusBackend>(bp_cfg);
    backend_registry_.register_backend(blastplus_backend_);

    // Register NcbiRemoteBackend
    NcbiRemoteConfig ncbi_cfg;
    ncbi_cfg.email = app_config_.ncbi.email;
    ncbi_cfg.tool = app_config_.ncbi.tool;
    ncbi_cfg.api_key = app_config_.ncbi.api_key;
    ncbi_cfg.base_url = app_config_.ncbi.base_url;
    ncbi_cfg.min_request_interval_seconds = app_config_.ncbi.min_request_interval_seconds;
    ncbi_cfg.min_poll_interval_seconds = app_config_.ncbi.min_poll_interval_seconds;
    ncbi_cfg.max_concurrent_jobs = app_config_.ncbi.max_concurrent_jobs;
    ncbi_cfg.timeout_seconds = app_config_.ncbi.timeout_seconds;
    ncbi_cfg.max_daily_requests = app_config_.ncbi.max_daily_requests;
    ncbi_cfg.counter_file = app_config_.ncbi.counter_file;
    ncbi_cfg.jobs_file = app_config_.ncbi.jobs_file;
    ncbi_cfg.min_query_length = app_config_.ncbi.min_query_length;
    ncbi_cfg.max_query_length = app_config_.ncbi.max_query_length;

    ncbi_backend_ = std::make_shared<NcbiRemoteBackend>(ncbi_cfg);
    backend_registry_.register_backend(ncbi_backend_);

    // Configure logger
    LoggerConfig lcfg;
    lcfg.log_path = app_config_.logging.path;
    lcfg.max_bytes = app_config_.logging.max_size_mb * 1024 * 1024;
    lcfg.max_files = app_config_.logging.max_backups;
    lcfg.enabled = app_config_.logging.enabled;
    JsonLogger::instance().reconfigure(lcfg);

    size_t rpm = (app_config_.server.rate_limit_per_minute > 0) ? app_config_.server.rate_limit_per_minute : 60;
    rate_limiter_ = std::make_unique<RateLimiter>(rpm, std::chrono::seconds(60));

    setup_routes();
}

BlastServer::~BlastServer() {
    stop();
}

void BlastServer::setup_routes() {
    // Reject oversized requests from their Content-Length before httplib
    // reads the body into memory (its default limit is unbounded).
    svr_->set_payload_max_length(kMaxRequestBodyBytes);
    // httplib answers oversized requests itself with an empty body; give them
    // the same JSON error as the handler-level check. Responses that already
    // carry a body (all handler errors) are left untouched.
    const httplib::Server::HandlerWithResponse error_handler =
        [](const httplib::Request&, httplib::Response& res) {
            if (res.status == 413 && res.body.empty()) {
                res.set_content(nlohmann::json{{"error", "İstek boyutu çok büyük (maksimum 5 MB)"}}.dump(),
                                "application/json; charset=utf-8");
                return httplib::Server::HandlerResponse::Handled;
            }
            return httplib::Server::HandlerResponse::Unhandled;
        };
    svr_->set_error_handler(error_handler);

    // 1. Static file mount if web directory exists
    if (!config_.web_dir.empty() && std::filesystem::exists(config_.web_dir)) {
        svr_->set_mount_point("/", config_.web_dir.string());
    }

    // Security headers and CORS handler
    svr_->set_post_routing_handler([this](const httplib::Request& req, httplib::Response& res) {
        res.set_header("X-Content-Type-Options", "nosniff");
        res.set_header("X-Frame-Options", "DENY");
        res.set_header("Content-Security-Policy", "default-src 'self'; script-src 'self'; style-src 'self'; img-src 'self' data:;");
        if (!app_config_.server.cors_allowed_origins.empty()) {
            std::string origin = req.get_header_value("Origin");
            for (const auto& allowed : app_config_.server.cors_allowed_origins) {
                if (origin == allowed) {
                    res.set_header("Access-Control-Allow-Origin", origin);
                    res.set_header("Access-Control-Allow-Methods", "GET, POST, OPTIONS");
                    res.set_header("Access-Control-Allow-Headers", "Content-Type");
                    break;
                }
            }
        }
    });

    svr_->set_pre_routing_handler([this](const httplib::Request& req, httplib::Response& res) {
        if (req.method == "OPTIONS") {
            if (!app_config_.server.cors_allowed_origins.empty()) {
                std::string origin = req.get_header_value("Origin");
                for (const auto& allowed : app_config_.server.cors_allowed_origins) {
                    if (origin == allowed) {
                        res.set_header("Access-Control-Allow-Origin", origin);
                        res.set_header("Access-Control-Allow-Methods", "GET, POST, OPTIONS");
                        res.set_header("Access-Control-Allow-Headers", "Content-Type");
                        res.status = 204;
                        return httplib::Server::HandlerResponse::Handled;
                    }
                }
            }
            res.status = 403;
            return httplib::Server::HandlerResponse::Handled;
        }
        return httplib::Server::HandlerResponse::Unhandled;
    });

    // 2. GET /api/backends
    svr_->Get("/api/backends", [this](const httplib::Request&, httplib::Response& res) {
        auto backends = backend_registry_.list_all();
        nlohmann::json arr = nlohmann::json::array();
        for (const auto& backend : backends) {
            auto avail = backend->is_available();
            auto dbs = backend->list_databases();
            nlohmann::json dbs_arr = nlohmann::json::array();
            for (const auto& db : dbs) {
                nlohmann::json db_j = {
                    {"name", db.name},
                    {"description", db.description},
                    {"backend", db.backend},
                    {"size_info", db.size_info}
                };
                if (db.sequences > 0) db_j["sequences"] = db.sequences;
                if (db.total_length > 0) db_j["total_length"] = db.total_length;
                if (db.word_size > 0) db_j["word_size"] = db.word_size;
                dbs_arr.push_back(std::move(db_j));
            }
            arr.push_back({
                {"name", backend->name()},
                {"display_name", backend->display_name()},
                {"available", avail.available},
                {"reason", avail.reason},
                {"databases", std::move(dbs_arr)}
            });
        }
        res.set_content(arr.dump(2), "application/json; charset=utf-8");
    });

    // 3. GET /api/databases (backward compatible)
    svr_->Get("/api/databases", [this](const httplib::Request& req, httplib::Response& res) {
        std::string backend_name = "local_engine";
        if (req.has_param("backend")) {
            backend_name = req.get_param_value("backend");
        }

        auto backend = backend_registry_.get(backend_name);
        if (!backend) {
            backend = local_backend_;
        }

        auto dbs = backend->list_databases();
        nlohmann::json arr = nlohmann::json::array();
        for (const auto& db_info : dbs) {
            nlohmann::json db_j = {
                {"name", db_info.name},
                {"description", db_info.description},
                {"backend", db_info.backend},
                {"size_info", db_info.size_info},
                {"sequences", db_info.sequences},
                {"total_length", db_info.total_length},
                {"word_size", db_info.word_size}
            };
            arr.push_back(std::move(db_j));
        }
        res.set_content(arr.dump(2), "application/json; charset=utf-8");
    });

    // 4. POST /api/blast
    svr_->Post("/api/blast", [this](const httplib::Request& req, httplib::Response& res,
                                    const httplib::ContentReader& content_reader) {
        // Read the body incrementally and stop at the limit. A Content-Length
        // above the limit is already rejected by set_payload_max_length
        // without buffering; this also bounds chunked requests and requests
        // without Content-Length, which httplib would otherwise buffer whole.
        std::string body;
        bool too_large = false;
        const bool read_ok = content_reader([&](const char* data, size_t len) {
            if (body.size() + len > kMaxRequestBodyBytes) {
                too_large = true;
                return false;
            }
            body.append(data, len);
            return true;
        });
        // httplib sets 413 itself when Content-Length exceeds the limit.
        if (too_large || res.status == 413) {
            res.status = 413;
            res.set_content(nlohmann::json{{"error", "İstek boyutu çok büyük (maksimum 5 MB)"}}.dump(), "application/json; charset=utf-8");
            return;
        }
        if (!read_ok) {
            res.status = 400;
            res.set_content(nlohmann::json{{"error", "İstek gövdesi okunamadı"}}.dump(), "application/json; charset=utf-8");
            return;
        }

        // Per-client-IP rate limiting
        const std::string client_ip = resolve_client_ip(
            req.remote_addr,
            req.get_header_value("X-Forwarded-For"),
            app_config_.server.trusted_proxies
        );
        auto rate_res = rate_limiter_->check_and_record(client_ip);
        if (!rate_res.allowed) {
            res.status = 429;
            res.set_header("Retry-After", std::to_string(rate_res.retry_after_seconds));
            res.set_content(nlohmann::json{{"error", "Çok fazla istek gönderildi. Lütfen " + std::to_string(rate_res.retry_after_seconds) + " saniye sonra tekrar deneyiniz."}}.dump(), "application/json; charset=utf-8");
            return;
        }

        nlohmann::json req_json;
        try {
            req_json = nlohmann::json::parse(body);
        } catch (...) {
            res.status = 400;
            res.set_content(nlohmann::json{{"error", "Geçersiz JSON formatı"}}.dump(), "application/json; charset=utf-8");
            return;
        }

        if (!check_json_depth(req_json, 10)) {
            res.status = 400;
            res.set_content(nlohmann::json{{"error", "JSON yapısı çok derin (maksimum 10 seviye)"}}.dump(), "application/json; charset=utf-8");
            return;
        }

        if (!req_json.contains("query") || !req_json["query"].is_string() ||
            !req_json.contains("db") || !req_json["db"].is_string()) {
            res.status = 400;
            res.set_content(nlohmann::json{{"error", "Zorunlu alanlar eksik (query, db)"}}.dump(), "application/json; charset=utf-8");
            return;
        }

        std::string backend_name = "local_engine";
        if (req_json.contains("backend") && req_json["backend"].is_string()) {
            backend_name = req_json["backend"].get<std::string>();
        }

        auto backend = backend_registry_.get(backend_name);
        if (!backend) {
            res.status = 400;
            res.set_content(nlohmann::json{{"error", "Bilinmeyen arama motoru"}}.dump(), "application/json; charset=utf-8");
            return;
        }

        auto avail = backend->is_available();
        if (!avail.available) {
            res.status = 400;
            res.set_content(nlohmann::json{{"error", "Seçilen arama motoru kullanılamıyor"}}.dump(), "application/json; charset=utf-8");
            return;
        }

        std::string query_str = req_json["query"].get<std::string>();
        std::string db_name = req_json["db"].get<std::string>();

        if (!is_valid_db_name(db_name)) {
            res.status = 400;
            res.set_content(nlohmann::json{{"error", "Geçersiz veritabanı adı formatı"}}.dump(), "application/json; charset=utf-8");
            return;
        }

        // Trim whitespace
        size_t first = query_str.find_first_not_of(" \t\n\r");
        if (first == std::string::npos) {
            res.status = 400;
            res.set_content(nlohmann::json{{"error", "Sorgu dizisi boş olamaz"}}.dump(), "application/json; charset=utf-8");
            return;
        }

        // Parse FASTA or raw sequence
        std::vector<SeqRecord> records;
        try {
            if (query_str[first] == '>') {
                // Apply the same nucleotide check to FASTA sequence lines as
                // to raw sequences; letters such as protein residues used to
                // be accepted silently and encoded as N.
                std::istringstream lines(query_str);
                for (std::string line; std::getline(lines, line);) {
                    const size_t start = line.find_first_not_of(" \t\r");
                    if (start == std::string::npos || line[start] == '>') continue;
                    for (char c : line) {
                        if (std::isspace(static_cast<unsigned char>(c)) || c == '-' || c == '*') continue;
                        if (!is_valid_nucleotide_char(c)) {
                            res.status = 400;
                            res.set_content(nlohmann::json{{"error", "Geçersiz karakter bulundu"}}.dump(), "application/json; charset=utf-8");
                            return;
                        }
                    }
                }
                records = read_fasta(query_str);
            } else {
                for (char c : query_str) {
                    if (std::isspace(static_cast<unsigned char>(c))) continue;
                    if (!is_valid_nucleotide_char(c)) {
                        res.status = 400;
                        res.set_content(nlohmann::json{{"error", "Geçersiz karakter bulundu"}}.dump(), "application/json; charset=utf-8");
                        return;
                    }
                }
                records = read_fasta(">query\n" + query_str);
            }
        } catch (const FastaError&) {
            res.status = 400;
            res.set_content(nlohmann::json{{"error", "Geçersiz karakter bulundu"}}.dump(), "application/json; charset=utf-8");
            return;
        } catch (const std::exception&) {
            res.status = 400;
            res.set_content(nlohmann::json{{"error", "Geçersiz dizi formatı"}}.dump(), "application/json; charset=utf-8");
            return;
        }

        if (records.empty()) {
            res.status = 400;
            res.set_content(nlohmann::json{{"error", "Sorgu dizisi boş olamaz"}}.dump(), "application/json; charset=utf-8");
            return;
        }

        for (const auto& rec : records) {
            if (rec.codes.empty()) {
                res.status = 400;
                res.set_content(nlohmann::json{{"error", "Sorgu dizisi boş olamaz"}}.dump(), "application/json; charset=utf-8");
                return;
            }
        }

        size_t total_query_len = 0;
        for (const auto& rec : records) {
            total_query_len += rec.codes.size();
        }
        if (total_query_len > config_.max_query_length) {
            res.status = 400;
            res.set_content(nlohmann::json{{"error", "Sorgu dizisi çok uzun (maksimum " + std::to_string(config_.max_query_length) + " baz)"}}.dump(), "application/json; charset=utf-8");
            return;
        }

        // Validate backend specific database existence
        if (backend_name == "local_engine") {
            auto db_idx = db_registry_->get(db_name);
            if (!db_idx) {
                res.status = 400;
                res.set_content(nlohmann::json{{"error", "Belirtilen veritabanı bulunamadı"}}.dump(), "application/json; charset=utf-8");
                return;
            }
        } else if (backend_name == "blastplus") {
            if (!blastplus_backend_->validate_db_name(db_name)) {
                res.status = 400;
                res.set_content(nlohmann::json{{"error", "Belirtilen BLAST+ veritabanı bulunamadı"}}.dump(), "application/json; charset=utf-8");
                return;
            }
        }

        SearchParams params;
        params.max_query_length = config_.max_query_length;
        if (backend_name == "local_engine") {
            auto db_idx = db_registry_->get(db_name);
            if (db_idx) params.word_size = db_idx->index().k();
        }

        if (req_json.contains("word_size")) {
            int k = req_json["word_size"].get<int>();
            if (backend_name == "local_engine" && (k < 7 || k > 13)) {
                res.status = 400;
                res.set_content(nlohmann::json{{"error", "Geçersiz kelime boyutu (word size 7 ile 13 arasında olmalıdır)"}}.dump(), "application/json; charset=utf-8");
                return;
            }
            if (k < 4 || k > 64) {
                res.status = 400;
                res.set_content(nlohmann::json{{"error", "Geçersiz kelime boyutu (word size 4 ile 64 arasında olmalıdır)"}}.dump(), "application/json; charset=utf-8");
                return;
            }
            params.word_size = static_cast<uint32_t>(k);
            if (backend_name == "local_engine") {
                // Seeds come from the database index, so a word size below the
                // index's k cannot be honoured (it used to be ignored silently).
                auto db_idx = db_registry_->get(db_name);
                const uint32_t db_k = !db_idx ? 0
                    : (db_idx->is_multi_volume() && !db_idx->volumes().empty()
                           ? db_idx->volumes().front().index().k()
                           : db_idx->index().k());
                if (params.word_size < db_k) {
                    res.status = 400;
                    res.set_content(nlohmann::json{{"error",
                        "Kelime boyutu (" + std::to_string(params.word_size) +
                        ") veritabanının kelime boyutundan (" + std::to_string(db_k) +
                        ") küçük olamaz"}}.dump(), "application/json; charset=utf-8");
                    return;
                }
            }
        }

        if (req_json.contains("evalue")) {
            double ev = req_json["evalue"].get<double>();
            if (ev <= 0.0) {
                res.status = 400;
                res.set_content(nlohmann::json{{"error", "Geçersiz E-değeri parametresi (pozitif olmalıdır)"}}.dump(), "application/json; charset=utf-8");
                return;
            }
            params.evalue_threshold = ev;
        }

        if (req_json.contains("max_target_seqs")) {
            int mts = req_json["max_target_seqs"].get<int>();
            if (mts <= 0) {
                res.status = 400;
                res.set_content(nlohmann::json{{"error", "Geçersiz maksimum hedef dizi sayısı (en az 1 olmalıdır)"}}.dump(), "application/json; charset=utf-8");
                return;
            }
            params.max_target_seqs = static_cast<size_t>(mts);
        }

        if (req_json.contains("strand")) {
            std::string st = req_json["strand"].get<std::string>();
            try {
                params.strand = parse_strand_option(st);
            } catch (...) {
                res.status = 400;
                res.set_content(nlohmann::json{{"error", "Geçersiz iplikçik seçeneği (both, plus, minus olmalıdır)"}}.dump(), "application/json; charset=utf-8");
                return;
            }
        }

        if (req_json.contains("dust")) {
            params.dust = req_json["dust"].get<bool>();
        }

        if (req_json.contains("xdrop")) {
            int x = req_json["xdrop"].get<int>();
            if (x <= 0) {
                res.status = 400;
                res.set_content(nlohmann::json{{"error", "Geçersiz X-dropoff parametresi (pozitif olmalıdır)"}}.dump(), "application/json; charset=utf-8");
                return;
            }
            params.x_drop_ungapped = x;
        }

        if (req_json.contains("band_width")) {
            int bw = req_json["band_width"].get<int>();
            if (bw <= 0) {
                res.status = 400;
                res.set_content(nlohmann::json{{"error", "Geçersiz bant genişliği parametresi (pozitif olmalıdır)"}}.dump(), "application/json; charset=utf-8");
                return;
            }
            params.band_width = bw;
        }

        if (req_json.contains("flank")) {
            int fl = req_json["flank"].get<int>();
            if (fl < 0) {
                res.status = 400;
                res.set_content(nlohmann::json{{"error", "Geçersiz flank parametresi (negatif olamaz)"}}.dump(), "application/json; charset=utf-8");
                return;
            }
            params.flank = fl;
        }

        if (req_json.contains("gap_trigger")) {
            const double gt = req_json["gap_trigger"].get<double>();
            if (!(gt >= 0.0) || gt > 1000.0) {
                res.status = 400;
                res.set_content(nlohmann::json{{"error", "Geçersiz gap trigger parametresi (0 ile 1000 bit arasında olmalıdır)"}}.dump(), "application/json; charset=utf-8");
                return;
            }
            params.gap_trigger_bits = gt;
        }

        if (req_json.contains("scoring") && req_json["scoring"].is_object()) {
            const auto& sc = req_json["scoring"];
            if (sc.contains("match")) params.scoring.match = sc["match"].get<int32_t>();
            if (sc.contains("reward")) params.scoring.match = sc["reward"].get<int32_t>();
            if (sc.contains("mismatch")) {
                int32_t mm = sc["mismatch"].get<int32_t>();
                params.scoring.mismatch = (mm > 0) ? -mm : mm;
            }
            if (sc.contains("penalty")) {
                int32_t p = sc["penalty"].get<int32_t>();
                params.scoring.mismatch = (p > 0) ? -p : p;
            }
            if (sc.contains("gap_open")) params.scoring.gap_open = sc["gap_open"].get<int32_t>();
            if (sc.contains("gapopen")) params.scoring.gap_open = sc["gapopen"].get<int32_t>();
            if (sc.contains("gap_extend")) params.scoring.gap_extend = sc["gap_extend"].get<int32_t>();
            if (sc.contains("gapextend")) params.scoring.gap_extend = sc["gapextend"].get<int32_t>();
        }
        if (req_json.contains("match")) params.scoring.match = req_json["match"].get<int32_t>();
        if (req_json.contains("reward")) params.scoring.match = req_json["reward"].get<int32_t>();
        if (req_json.contains("mismatch")) {
            int32_t mm = req_json["mismatch"].get<int32_t>();
            params.scoring.mismatch = (mm > 0) ? -mm : mm;
        }
        if (req_json.contains("penalty")) {
            int32_t p = req_json["penalty"].get<int32_t>();
            params.scoring.mismatch = (p > 0) ? -p : p;
        }
        if (req_json.contains("gap_open")) params.scoring.gap_open = req_json["gap_open"].get<int32_t>();
        if (req_json.contains("gapopen")) params.scoring.gap_open = req_json["gapopen"].get<int32_t>();
        if (req_json.contains("gap_extend")) params.scoring.gap_extend = req_json["gap_extend"].get<int32_t>();
        if (req_json.contains("gapextend")) params.scoring.gap_extend = req_json["gapextend"].get<int32_t>();

        if (backend_name == "local_engine") {
            try {
                params.validate();
            } catch (const std::exception& e) {
                res.status = 400;
                res.set_content(nlohmann::json{{"error", std::string("Desteklenmeyen veya geçersiz parametre: ") + e.what()}}.dump(), "application/json; charset=utf-8");
                return;
            }
        }

        try {
            std::string job_id = backend->submit(db_name, std::move(records), params);
            {
                std::lock_guard<std::mutex> lock(jobs_map_mutex_);
                job_to_backend_[job_id] = backend_name;
            }
            JsonLogger::instance().log("INFO", backend_name, job_id, db_name, total_query_len, 0.0, "submitted");
            res.status = 200;
            res.set_content(nlohmann::json{{"job_id", job_id}}.dump(), "application/json; charset=utf-8");
        } catch (const std::exception& e) {
            res.status = 400;
            res.set_content(nlohmann::json{{"error", e.what()}}.dump(), "application/json; charset=utf-8");
        }
    });

    // 5. GET /api/jobs/:id
    svr_->Get(R"(/api/jobs/([^/]+))", [this](const httplib::Request& req, httplib::Response& res) {
        std::string job_id = req.matches[1].str();
        if (!is_valid_job_id(job_id)) {
            res.status = 400;
            res.set_content(nlohmann::json{{"error", "Geçersiz iş kimliği formatı"}}.dump(), "application/json; charset=utf-8");
            return;
        }
        std::string backend_name;
        {
            std::lock_guard<std::mutex> lock(jobs_map_mutex_);
            auto it = job_to_backend_.find(job_id);
            if (it != job_to_backend_.end()) {
                backend_name = it->second;
            }
        }

        std::shared_ptr<SearchBackend> backend;
        if (!backend_name.empty()) {
            backend = backend_registry_.get(backend_name);
        }

        if (!backend) {
            // Check all backends
            for (const auto& b : backend_registry_.list_all()) {
                try {
                    auto info = b->poll(job_id);
                    backend = b;
                    break;
                } catch (...) {}
            }
        }

        if (!backend) {
            res.status = 404;
            res.set_content(nlohmann::json{{"error", "İş bulunamadı"}}.dump(), "application/json; charset=utf-8");
            return;
        }

        try {
            auto info = backend->poll(job_id);
            nlohmann::json resp;
            resp["id"] = job_id;
            resp["backend"] = backend->name();
            resp["status"] = to_string(info.status);
            resp["progress"] = info.progress;
            resp["stage"] = info.stage;
            if (!info.rid.empty()) {
                resp["rid"] = info.rid;
            }
            if (info.rtoe > 0) {
                resp["rtoe"] = info.rtoe;
                resp["rtoe_warning"] = info.rtoe_warning;
            }
            if (!info.web_url.empty()) {
                resp["web_url"] = info.web_url;
            }
            if (info.search_time_ms > 0.0) {
                resp["search_time_ms"] = info.search_time_ms;
            }
            if (info.status == JobStatus::Error) {
                resp["error"] = info.error_message;
            }
            res.status = 200;
            res.set_content(resp.dump(), "application/json; charset=utf-8");
        } catch (const std::exception& e) {
            res.status = 404;
            res.set_content(nlohmann::json{{"error", e.what()}}.dump(), "application/json; charset=utf-8");
        }
    });


    // 5b. POST /api/jobs/:id/cancel
    svr_->Post(R"(/api/jobs/([^/]+)/cancel)", [this](const httplib::Request& req, httplib::Response& res) {
        std::string job_id = req.matches[1].str();
        if (!is_valid_job_id(job_id)) {
            res.status = 400;
            res.set_content(nlohmann::json{{"error", "Geçersiz iş kimliği formatı"}}.dump(), "application/json; charset=utf-8");
            return;
        }

        std::shared_ptr<SearchBackend> backend;
        {
            std::lock_guard<std::mutex> lock(jobs_map_mutex_);
            auto it = job_to_backend_.find(job_id);
            if (it != job_to_backend_.end()) {
                backend = backend_registry_.get(it->second);
            }
        }

        if (!backend) {
            for (const auto& b : backend_registry_.list_all()) {
                try {
                    auto info = b->poll(job_id);
                    backend = b;
                    break;
                } catch (...) {}
            }
        }

        if (!backend) {
            res.status = 404;
            res.set_content(nlohmann::json{{"error", "İş bulunamadı"}}.dump(), "application/json; charset=utf-8");
            return;
        }

        backend->cancel(job_id);
        JsonLogger::instance().log("INFO", backend->name(), job_id, "", 0, 0.0, "cancelled", "", "İş kullanıcı tarafından iptal edildi");

        res.status = 200;
        res.set_content(nlohmann::json{
            {"job_id", job_id},
            {"status", "error"},
            {"stage", "İptal edildi"},
            {"message", "İş kullanıcı tarafından iptal edildi"}
        }.dump(2), "application/json; charset=utf-8");
    });

    // 6. GET /api/jobs/:id/result?format=json|tsv|txt
    svr_->Get(R"(/api/jobs/([^/]+)/result)", [this](const httplib::Request& req, httplib::Response& res) {
        std::string job_id = req.matches[1].str();
        if (!is_valid_job_id(job_id)) {
            res.status = 400;
            res.set_content(nlohmann::json{{"error", "Geçersiz iş kimliği formatı"}}.dump(), "application/json; charset=utf-8");
            return;
        }
        std::string backend_name;
        {
            std::lock_guard<std::mutex> lock(jobs_map_mutex_);
            auto it = job_to_backend_.find(job_id);
            if (it != job_to_backend_.end()) {
                backend_name = it->second;
            }
        }

        std::shared_ptr<SearchBackend> backend;
        if (!backend_name.empty()) {
            backend = backend_registry_.get(backend_name);
        }

        if (!backend) {
            for (const auto& b : backend_registry_.list_all()) {
                try {
                    // Probe only: poll() throws if this backend does not own job_id.
                    static_cast<void>(b->poll(job_id));
                    backend = b;
                    break;
                } catch (...) {}
            }
        }

        if (!backend) {
            res.status = 404;
            res.set_content(nlohmann::json{{"error", "İş bulunamadı"}}.dump(), "application/json; charset=utf-8");
            return;
        }

        SearchResult result;
        try {
            result = backend->fetch(job_id);
        } catch (const std::exception& e) {
            std::string msg = e.what();
            if (msg.find("tamamlanmadı") != std::string::npos) {
                res.status = 400;
            } else if (msg.find("bulunamadı") != std::string::npos) {
                res.status = 404;
            } else {
                res.status = 500;
            }
            res.set_content(nlohmann::json{{"error", msg}}.dump(), "application/json; charset=utf-8");
            return;
        }

        std::string format = "json";
        if (req.has_param("format")) {
            format = req.get_param_value("format");
        }

        if (format == "tsv" || format == "6") {
            std::string tsv = format_outfmt6(result.results);
            res.status = 200;
            res.set_content(tsv, "text/tab-separated-values; charset=utf-8");
        } else if (format == "txt" || format == "0") {
            std::string txt = format_outfmt0(result);
            res.status = 200;
            res.set_content(txt, "text/plain; charset=utf-8");
        } else {
            std::string json_str = format_json(result);
            res.status = 200;
            res.set_content(json_str, "application/json; charset=utf-8");
        }
    });
}

bool BlastServer::start(bool async) {
    if (running_.load()) {
        return true;
    }

    if (config_.port == 0) {
        bound_port_ = svr_->bind_to_any_port(config_.host.c_str());
    } else {
        if (svr_->bind_to_port(config_.host.c_str(), config_.port)) {
            bound_port_ = config_.port;
        } else {
            bound_port_ = -1;
            return false;
        }
    }

    if (bound_port_ <= 0) {
        return false;
    }

    running_.store(true);

    if (async) {
        server_thread_ = std::thread([this]() {
            svr_->listen_after_bind();
            running_.store(false);
        });
        std::this_thread::sleep_for(std::chrono::milliseconds(50));
        return true;
    } else {
        bool ok = svr_->listen_after_bind();
        running_.store(false);
        return ok;
    }
}

void BlastServer::stop() {
    if (running_.load()) {
        svr_->stop();
    }
    // Join even if the listener already returned on its own and cleared
    // running_: destroying a joinable std::thread calls std::terminate.
    if (server_thread_.joinable()) {
        server_thread_.join();
    }
    running_.store(false);
}

} // namespace blastcpp
