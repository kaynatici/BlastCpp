#include "blastcpp/backend.hpp"
#include "blastcpp/backend_blastplus.hpp"

#include <fstream>
#include <stdexcept>
#include <string>

namespace blastcpp {

// ---------------- AppConfig ----------------

AppConfig AppConfig::from_json(const nlohmann::json& j) {
    AppConfig cfg;
    for (auto it = j.begin(); it != j.end(); ++it) {
        const std::string& key = it.key();
        if (key == "blastn_path") {
            cfg.blastn_path = it.value().get<std::string>();
        } else if (key == "blastdb_dir") {
            cfg.blastdb_dir = it.value().get<std::string>();
        } else if (key == "enabled_backends") {
            cfg.enabled_backends = it.value().get<std::vector<std::string>>();
        } else if (key == "limits") {
            const auto& lim = it.value();
            for (auto lit = lim.begin(); lit != lim.end(); ++lit) {
                const std::string& lkey = lit.key();
                if (lkey == "max_query_length") {
                    cfg.limits.max_query_length = lit.value().get<size_t>();
                } else if (lkey == "max_concurrent_jobs") {
                    cfg.limits.max_concurrent_jobs = lit.value().get<size_t>();
                } else if (lkey == "timeout_seconds") {
                    cfg.limits.timeout_seconds = lit.value().get<int>();
                } else if (lkey == "job_retention_seconds") {
                    cfg.limits.job_retention_seconds = lit.value().get<size_t>();
                } else if (lkey == "max_stored_jobs") {
                    cfg.limits.max_stored_jobs = lit.value().get<size_t>();
                } else if (lkey == "max_blastn_processes") {
                    cfg.limits.max_blastn_processes = lit.value().get<size_t>();
                } else {
                    throw std::runtime_error("Bilinmeyen yapılandırma anahtarı (limits): " + lkey);
                }
            }
        } else if (key == "ncbi") {
            const auto& ncbi_obj = it.value();
            for (auto nit = ncbi_obj.begin(); nit != ncbi_obj.end(); ++nit) {
                const std::string& nkey = nit.key();
                if (nkey == "email") {
                    cfg.ncbi.email = nit.value().get<std::string>();
                } else if (nkey == "tool") {
                    cfg.ncbi.tool = nit.value().get<std::string>();
                } else if (nkey == "api_key") {
                    cfg.ncbi.api_key = nit.value().get<std::string>();
                } else if (nkey == "base_url") {
                    cfg.ncbi.base_url = nit.value().get<std::string>();
                } else if (nkey == "min_request_interval_seconds") {
                    cfg.ncbi.min_request_interval_seconds = nit.value().get<double>();
                } else if (nkey == "min_poll_interval_seconds") {
                    cfg.ncbi.min_poll_interval_seconds = nit.value().get<double>();
                } else if (nkey == "max_concurrent_jobs") {
                    cfg.ncbi.max_concurrent_jobs = nit.value().get<size_t>();
                } else if (nkey == "timeout_seconds") {
                    cfg.ncbi.timeout_seconds = nit.value().get<int>();
                } else if (nkey == "max_daily_requests") {
                    cfg.ncbi.max_daily_requests = nit.value().get<uint32_t>();
                } else if (nkey == "counter_file") {
                    cfg.ncbi.counter_file = nit.value().get<std::string>();
                } else if (nkey == "jobs_file") {
                    cfg.ncbi.jobs_file = nit.value().get<std::string>();
                } else if (nkey == "min_query_length") {
                    cfg.ncbi.min_query_length = nit.value().get<size_t>();
                } else if (nkey == "max_query_length") {
                    cfg.ncbi.max_query_length = nit.value().get<size_t>();
                } else {
                    throw std::runtime_error("Bilinmeyen yapılandırma anahtarı (ncbi): " + nkey);
                }
            }
        } else if (key == "server") {
            const auto& s_obj = it.value();
            for (auto sit = s_obj.begin(); sit != s_obj.end(); ++sit) {
                const std::string& skey = sit.key();
                if (skey == "cors_allowed_origins") {
                    cfg.server.cors_allowed_origins = sit.value().get<std::vector<std::string>>();
                } else if (skey == "trusted_proxies") {
                    cfg.server.trusted_proxies = sit.value().get<std::vector<std::string>>();
                } else if (skey == "rate_limit_per_minute") {
                    cfg.server.rate_limit_per_minute = sit.value().get<size_t>();
                } else {
                    throw std::runtime_error("Bilinmeyen yapılandırma anahtarı (server): " + skey);
                }
            }
        } else if (key == "logging") {
            const auto& l_obj = it.value();
            for (auto lit = l_obj.begin(); lit != l_obj.end(); ++lit) {
                const std::string& lkey = lit.key();
                if (lkey == "path") {
                    cfg.logging.path = lit.value().get<std::string>();
                } else if (lkey == "max_size_mb") {
                    cfg.logging.max_size_mb = lit.value().get<size_t>();
                } else if (lkey == "max_backups") {
                    cfg.logging.max_backups = lit.value().get<size_t>();
                } else if (lkey == "enabled") {
                    cfg.logging.enabled = lit.value().get<bool>();
                } else {
                    throw std::runtime_error("Bilinmeyen yapılandırma anahtarı (logging): " + lkey);
                }
            }
        } else {
            throw std::runtime_error("Bilinmeyen yapılandırma anahtarı: " + key);
        }
    }

    if (cfg.limits.timeout_seconds <= 0) {
        throw std::runtime_error("timeout_seconds pozitif bir değer olmalıdır");
    }
    if (cfg.limits.max_query_length == 0) {
        throw std::runtime_error("max_query_length sıfırdan büyük olmalıdır");
    }
    if (cfg.limits.max_concurrent_jobs == 0) {
        throw std::runtime_error("max_concurrent_jobs en az 1 olmalıdır");
    }
    if (cfg.limits.max_stored_jobs == 0) {
        throw std::runtime_error("max_stored_jobs en az 1 olmalıdır");
    }
    if (cfg.limits.max_blastn_processes == 0) {
        throw std::runtime_error("max_blastn_processes en az 1 olmalıdır");
    }
    if (cfg.limits.max_blastn_processes > kMaxBlastnProcesses) {
        throw std::runtime_error("max_blastn_processes en fazla " + std::to_string(kMaxBlastnProcesses) + " olabilir");
    }

    return cfg;
}

AppConfig AppConfig::load_from_file(const std::filesystem::path& config_path) {
    if (!std::filesystem::exists(config_path)) {
        return AppConfig{};
    }

    std::ifstream ifs(config_path);
    if (!ifs.is_open()) {
        throw std::runtime_error("Yapılandırma dosyası açılamadı: " + config_path.string());
    }

    nlohmann::json j;
    try {
        ifs >> j;
    } catch (const std::exception& e) {
        throw std::runtime_error("Yapılandırma dosyası JSON ayrıştırma hatası: " + std::string(e.what()));
    }

    return from_json(j);
}

} // namespace blastcpp
