#include "blastcpp/server.hpp"

#include <httplib.h>

#include <algorithm>
#include <cctype>
#include <iostream>

namespace blastcpp {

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
    const JobRetention retention{
        std::chrono::seconds(app_config_.limits.job_retention_seconds),
        app_config_.limits.max_stored_jobs
    };
    local_backend_ = std::make_shared<LocalEngineBackend>(db_registry_, config_.num_threads, retention);
    backend_registry_.register_backend(local_backend_);

    // Register BlastPlusBackend
    BlastPlusConfig bp_cfg;
    bp_cfg.blastn_path = !config_.blastn_path.empty() ? config_.blastn_path : app_config_.blastn_path;
    bp_cfg.blastdb_dir = !config_.blastdb_dir.empty() ? config_.blastdb_dir : app_config_.blastdb_dir;
    bp_cfg.timeout_seconds = app_config_.limits.timeout_seconds;
    bp_cfg.max_concurrent_processes = app_config_.limits.max_blastn_processes;
    bp_cfg.num_threads = 2;
    bp_cfg.retention = retention;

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
    ncbi_cfg.retention = retention;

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
    svr_->Get("/api/backends", [this](const httplib::Request& req, httplib::Response& res) {
        handle_list_backends(req, res);
    });

    // 3. GET /api/databases (backward compatible)
    svr_->Get("/api/databases", [this](const httplib::Request& req, httplib::Response& res) {
        handle_list_databases(req, res);
    });

    // 4. POST /api/blast
    svr_->Post("/api/blast", [this](const httplib::Request& req, httplib::Response& res, const httplib::ContentReader& content_reader) {
        handle_submit(req, res, content_reader);
    });

    // 5. GET /api/jobs/:id
    svr_->Get(R"(/api/jobs/([^/]+))", [this](const httplib::Request& req, httplib::Response& res) {
        handle_job_status(req, res);
    });


    // 5b. POST /api/jobs/:id/cancel
    svr_->Post(R"(/api/jobs/([^/]+)/cancel)", [this](const httplib::Request& req, httplib::Response& res) {
        handle_cancel(req, res);
    });

    // 6. GET /api/jobs/:id/result?format=json|tsv|txt
    svr_->Get(R"(/api/jobs/([^/]+)/result)", [this](const httplib::Request& req, httplib::Response& res) {
        handle_result(req, res);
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
