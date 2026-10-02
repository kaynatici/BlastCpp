#include "blastcpp/server.hpp"
#include "blastcpp/fasta.hpp"
#include "blastcpp/encoding.hpp"
#include <httplib.h>
#include <random>
#include <sstream>
#include <iomanip>
#include <iostream>
#include <cctype>

namespace blastcpp {

namespace {

std::string generate_uuid_v4() {
    static thread_local std::random_device rd;
    static thread_local std::mt19937_64 gen(rd());
    static thread_local std::uniform_int_distribution<uint64_t> dis;

    uint64_t part1 = dis(gen);
    uint64_t part2 = dis(gen);

    // Set UUID v4 version (4) and variant (10xx)
    part1 = (part1 & 0xFFFFFFFFFFFF0FFFULL) | 0x0000000000004000ULL;
    part2 = (part2 & 0x3FFFFFFFFFFFFFFFULL) | 0x8000000000000000ULL;

    std::ostringstream oss;
    oss << std::hex << std::setfill('0')
        << std::setw(8) << static_cast<uint32_t>(part1 >> 32) << "-"
        << std::setw(4) << static_cast<uint16_t>((part1 >> 16) & 0xFFFF) << "-"
        << std::setw(4) << static_cast<uint16_t>(part1 & 0xFFFF) << "-"
        << std::setw(4) << static_cast<uint16_t>(part2 >> 48) << "-"
        << std::setw(12) << (part2 & 0xFFFFFFFFFFFFULL);
    return oss.str();
}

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

} // anonymous namespace

std::string to_string(JobStatus status) {
    switch (status) {
        case JobStatus::Queued:  return "queued";
        case JobStatus::Running: return "running";
        case JobStatus::Done:    return "done";
        case JobStatus::Error:   return "error";
    }
    return "queued";
}

// ---------------- DatabaseRegistry ----------------

void DatabaseRegistry::load_directory(const std::filesystem::path& dir_path) {
    if (!std::filesystem::exists(dir_path) || !std::filesystem::is_directory(dir_path)) {
        return;
    }

    for (const auto& entry : std::filesystem::directory_iterator(dir_path)) {
        if (entry.is_regular_file() && entry.path().extension() == ".bidx") {
            try {
                auto db_idx = std::make_shared<DatabaseIndex>(DatabaseIndex::load(entry.path()));
                std::string name = entry.path().stem().string();
                add(name, std::move(db_idx));
            } catch (const std::exception& e) {
                std::cerr << "Warning: Failed to load database index '" << entry.path() << "': " << e.what() << '\n';
            }
        }
    }
}

void DatabaseRegistry::add(std::string name, std::shared_ptr<DatabaseIndex> db_idx) {
    std::lock_guard<std::mutex> lock(mutex_);
    databases_[std::move(name)] = std::move(db_idx);
}

std::shared_ptr<const DatabaseIndex> DatabaseRegistry::get(const std::string& name) const {
    std::lock_guard<std::mutex> lock(mutex_);
    auto it = databases_.find(name);
    if (it != databases_.end()) {
        return it->second;
    }
    return nullptr;
}

std::vector<DatabaseInfo> DatabaseRegistry::list() const {
    std::lock_guard<std::mutex> lock(mutex_);
    std::vector<DatabaseInfo> infos;
    infos.reserve(databases_.size());
    for (const auto& [name, db_idx] : databases_) {
        if (db_idx) {
            infos.push_back(DatabaseInfo{
                .name = name,
                .sequences = db_idx->database().num_sequences(),
                .total_length = db_idx->database().total_length(),
                .word_size = db_idx->index().k()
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
                    task();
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
    stopping_.store(true);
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
    job->id = generate_uuid_v4();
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
        try {
            job->status.store(JobStatus::Running);
            {
                std::lock_guard<std::mutex> lk(job->job_mutex);
                job->stage = "seeding";
            }

            auto progress_cb = [job](double fraction, std::string_view stage) {
                int p = static_cast<int>(std::round(fraction * 100.0));
                if (p > 100) p = 100;
                if (p < 0) p = 0;
                job->progress.store(p);
                std::lock_guard<std::mutex> lk(job->job_mutex);
                job->stage = std::string(stage);
            };

            auto results = search_all(
                job->db_idx->database(),
                job->db_idx->index(),
                job->query_records,
                job->params,
                progress_cb
            );


            {
                std::lock_guard<std::mutex> lk(job->job_mutex);
                job->results = std::move(results);
                job->progress.store(100);
                job->stage = "complete";
                job->status.store(JobStatus::Done);
            }
        } catch (const std::exception& e) {
            std::lock_guard<std::mutex> lk(job->job_mutex);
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

BlastServer::BlastServer(ServerConfig config)
    : config_(std::move(config)),
      job_manager_(std::make_unique<JobManager>(config_.num_threads)),
      svr_(std::make_unique<httplib::Server>()) {
    if (!config_.data_dir.empty()) {
        registry_.load_directory(config_.data_dir);
    }
    setup_routes();
}

BlastServer::~BlastServer() {
    stop();
}

void BlastServer::setup_routes() {
    // 1. Static file mount if web directory exists
    if (!config_.web_dir.empty() && std::filesystem::exists(config_.web_dir)) {
        svr_->set_mount_point("/", config_.web_dir.string());
    }

    // CORS & Common Headers filter
    svr_->set_pre_routing_handler([](const httplib::Request& req, httplib::Response& res) {
        res.set_header("Access-Control-Allow-Origin", "*");
        res.set_header("Access-Control-Allow-Methods", "GET, POST, OPTIONS");
        res.set_header("Access-Control-Allow-Headers", "Content-Type, Authorization");
        if (req.method == "OPTIONS") {
            res.status = 204;
            return httplib::Server::HandlerResponse::Handled;
        }
        return httplib::Server::HandlerResponse::Unhandled;
    });

    // 2. GET /api/databases
    svr_->Get("/api/databases", [this](const httplib::Request&, httplib::Response& res) {
        auto dbs = registry_.list();
        nlohmann::json arr = nlohmann::json::array();
        for (const auto& db_info : dbs) {
            arr.push_back({
                {"name", db_info.name},
                {"sequences", db_info.sequences},
                {"total_length", db_info.total_length},
                {"word_size", db_info.word_size}
            });
        }
        res.set_content(arr.dump(2), "application/json; charset=utf-8");
    });

    // 3. POST /api/blast
    svr_->Post("/api/blast", [this](const httplib::Request& req, httplib::Response& res) {
        nlohmann::json req_json;
        try {
            req_json = nlohmann::json::parse(req.body);
        } catch (...) {
            res.status = 400;
            res.set_content(nlohmann::json{{"error", "Geçersiz JSON formatı"}}.dump(), "application/json; charset=utf-8");
            return;
        }

        if (!req_json.contains("query") || !req_json["query"].is_string() ||
            !req_json.contains("db") || !req_json["db"].is_string()) {
            res.status = 400;
            res.set_content(nlohmann::json{{"error", "Zorunlu alanlar eksik (query, db)"}}.dump(), "application/json; charset=utf-8");
            return;
        }

        std::string query_str = req_json["query"].get<std::string>();
        std::string db_name = req_json["db"].get<std::string>();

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
                records = read_fasta(query_str);
            } else {
                // Raw sequence string: validate characters first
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
        } catch (const std::exception& e) {
            res.status = 400;
            res.set_content(nlohmann::json{{"error", std::string("Geçersiz dizi: ") + e.what()}}.dump(), "application/json; charset=utf-8");
            return;
        }

        if (records.empty()) {
            res.status = 400;
            res.set_content(nlohmann::json{{"error", "Sorgu dizisi boş olamaz"}}.dump(), "application/json; charset=utf-8");
            return;
        }

        // Validate characters across parsed records
        for (const auto& rec : records) {
            if (rec.codes.empty()) {
                res.status = 400;
                res.set_content(nlohmann::json{{"error", "Sorgu dizisi boş olamaz"}}.dump(), "application/json; charset=utf-8");
                return;
            }
        }

        // Check query length
        size_t total_query_len = 0;
        for (const auto& rec : records) {
            total_query_len += rec.codes.size();
        }
        if (total_query_len > config_.max_query_length) {
            res.status = 400;
            res.set_content(nlohmann::json{{"error", "Sorgu dizisi çok uzun (maksimum " + std::to_string(config_.max_query_length) + " baz)"}}.dump(), "application/json; charset=utf-8");
            return;
        }

        // Check database existence
        auto db_idx = registry_.get(db_name);
        if (!db_idx) {
            res.status = 400;
            res.set_content(nlohmann::json{{"error", "Belirtilen veritabanı bulunamadı: " + db_name}}.dump(), "application/json; charset=utf-8");
            return;
        }

        // Validate optional parameters
        SearchParams params;
        params.word_size = db_idx->index().k();
        params.max_query_length = config_.max_query_length;


        if (req_json.contains("word_size")) {
            int k = req_json["word_size"].get<int>();
            if (k < 7 || k > 16) {
                res.status = 400;
                res.set_content(nlohmann::json{{"error", "Geçersiz kelime boyutu (word size 7 ile 16 arasında olmalıdır)"}}.dump(), "application/json; charset=utf-8");
                return;
            }
            params.word_size = static_cast<uint32_t>(k);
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

        // Submit job
        std::string job_id = job_manager_->submit_job(db_name, std::move(records), params, db_idx);
        res.status = 200;
        res.set_content(nlohmann::json{{"job_id", job_id}}.dump(), "application/json; charset=utf-8");
    });

    // 4. GET /api/jobs/:id
    svr_->Get(R"(/api/jobs/([^/]+))", [this](const httplib::Request& req, httplib::Response& res) {
        std::string job_id = req.matches[1].str();
        auto job = job_manager_->get_job(job_id);
        if (!job) {
            res.status = 404;
            res.set_content(nlohmann::json{{"error", "İş bulunamadı"}}.dump(), "application/json; charset=utf-8");
            return;
        }

        nlohmann::json resp;
        resp["id"] = job->id;
        resp["status"] = to_string(job->status.load());
        resp["progress"] = job->progress.load();

        {
            std::lock_guard<std::mutex> lk(job->job_mutex);
            resp["stage"] = job->stage;
            if (job->status.load() == JobStatus::Error) {
                resp["error"] = job->error_message;
            }
        }

        res.status = 200;
        res.set_content(resp.dump(), "application/json; charset=utf-8");
    });

    // 5. GET /api/jobs/:id/result?format=json|tsv|txt
    svr_->Get(R"(/api/jobs/([^/]+)/result)", [this](const httplib::Request& req, httplib::Response& res) {
        std::string job_id = req.matches[1].str();
        auto job = job_manager_->get_job(job_id);
        if (!job) {
            res.status = 404;
            res.set_content(nlohmann::json{{"error", "İş bulunamadı"}}.dump(), "application/json; charset=utf-8");
            return;
        }

        auto status = job->status.load();
        if (status == JobStatus::Error) {
            res.status = 500;
            std::string err;
            {
                std::lock_guard<std::mutex> lk(job->job_mutex);
                err = job->error_message;
            }
            res.set_content(nlohmann::json{{"error", "İş hatayla sonuçlandı: " + err}}.dump(), "application/json; charset=utf-8");
            return;
        }

        if (status != JobStatus::Done) {
            res.status = 400;
            res.set_content(nlohmann::json{{"error", "İş henüz tamamlanmadı"}}.dump(), "application/json; charset=utf-8");
            return;
        }

        std::string format = "json";
        if (req.has_param("format")) {
            format = req.get_param_value("format");
        }

        std::vector<QueryResult> results;
        SearchParams params;
        std::shared_ptr<const DatabaseIndex> db_idx;
        {
            std::lock_guard<std::mutex> lk(job->job_mutex);
            results = job->results;
            params = job->params;
            db_idx = job->db_idx;
        }

        if (format == "tsv" || format == "6") {
            std::string tsv = format_outfmt6(results);
            res.status = 200;
            res.set_content(tsv, "text/tab-separated-values; charset=utf-8");
        } else if (format == "txt" || format == "0") {
            std::string txt = format_outfmt0(results, db_idx->database());
            res.status = 200;
            res.set_content(txt, "text/plain; charset=utf-8");
        } else {
            std::string json_str = format_json(results, db_idx->database(), params);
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
        // Give event loop a brief moment to initialize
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
        if (server_thread_.joinable()) {
            server_thread_.join();
        }
        running_.store(false);
    }
}

} // namespace blastcpp
