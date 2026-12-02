// REST API endpoint handlers of BlastServer.

#include "blastcpp/server.hpp"
#include "blastcpp/fasta.hpp"
#include "blastcpp/encoding.hpp"

#include <httplib.h>

#include <cctype>
#include <sstream>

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

std::shared_ptr<SearchBackend> BlastServer::find_backend_for_job(const std::string& job_id) {
    std::string backend_name;
    {
        std::lock_guard<std::mutex> lock(jobs_map_mutex_);
        auto it = job_to_backend_.find(job_id);
        if (it != job_to_backend_.end()) {
            backend_name = it->second;
        }
    }
    if (!backend_name.empty()) {
        if (auto backend = backend_registry_.get(backend_name)) {
            return backend;
        }
    }
    // Unknown mapping (e.g. jobs restored after a restart): ask each backend.
    for (const auto& b : backend_registry_.list_all()) {
        try {
            // Probe only: poll() throws if this backend does not own job_id.
            static_cast<void>(b->poll(job_id));
            return b;
        } catch (...) {
        }
    }
    return nullptr;
}

void BlastServer::handle_list_backends(const httplib::Request&, httplib::Response& res) {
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
}

void BlastServer::handle_list_databases(const httplib::Request& req, httplib::Response& res) {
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
}

void BlastServer::handle_submit(const httplib::Request& req, httplib::Response& res, const httplib::ContentReader& content_reader) {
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
}

void BlastServer::handle_job_status(const httplib::Request& req, httplib::Response& res) {
    std::string job_id = req.matches[1].str();
    if (!is_valid_job_id(job_id)) {
        res.status = 400;
        res.set_content(nlohmann::json{{"error", "Geçersiz iş kimliği formatı"}}.dump(), "application/json; charset=utf-8");
        return;
    }
    std::shared_ptr<SearchBackend> backend = find_backend_for_job(job_id);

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
}

void BlastServer::handle_cancel(const httplib::Request& req, httplib::Response& res) {
    std::string job_id = req.matches[1].str();
    if (!is_valid_job_id(job_id)) {
        res.status = 400;
        res.set_content(nlohmann::json{{"error", "Geçersiz iş kimliği formatı"}}.dump(), "application/json; charset=utf-8");
        return;
    }

    std::shared_ptr<SearchBackend> backend = find_backend_for_job(job_id);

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
}

void BlastServer::handle_result(const httplib::Request& req, httplib::Response& res) {
    std::string job_id = req.matches[1].str();
    if (!is_valid_job_id(job_id)) {
        res.status = 400;
        res.set_content(nlohmann::json{{"error", "Geçersiz iş kimliği formatı"}}.dump(), "application/json; charset=utf-8");
        return;
    }
    std::shared_ptr<SearchBackend> backend = find_backend_for_job(job_id);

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
}

} // namespace blastcpp
