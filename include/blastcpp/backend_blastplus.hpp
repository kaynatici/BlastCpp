#pragma once

#include "blastcpp/backend.hpp"
#include "blastcpp/job_store.hpp"
#include <string>
#include <filesystem>
#include <memory>
#include <mutex>
#include <optional>
#include <semaphore>
#include <unordered_map>

namespace blastcpp {

class ThreadPool;

/// Upper bound on concurrent blastn processes (capacity of the semaphore).
inline constexpr size_t kMaxBlastnProcesses = 16;

struct BlastPlusConfig {
    std::string blastn_path{"blastn"};
    std::filesystem::path blastdb_dir{"data"};
    int timeout_seconds{600};
    size_t max_concurrent_processes{2};
    size_t num_threads{2};
    JobRetention retention{};   ///< How long finished jobs stay available
};

/**
 * @brief SearchBackend implementation wrapping NCBI BLAST+ (blastn subprocess).
 */
class BlastPlusBackend : public SearchBackend {
public:
    explicit BlastPlusBackend(BlastPlusConfig config);
    ~BlastPlusBackend() override;

    [[nodiscard]] std::string name() const override { return "blastplus"; }
    [[nodiscard]] std::string display_name() const override { return "Yerel BLAST+ (blastn)"; }

    [[nodiscard]] BackendAvailability is_available() const override;

    [[nodiscard]] std::vector<DbInfo> list_databases() const override;

    JobHandle submit(
        std::string db_name,
        std::vector<SeqRecord> query_records,
        SearchParams params
    ) override;

    [[nodiscard]] JobStatusInfo poll(const JobHandle& handle) override;

    [[nodiscard]] SearchResult fetch(const JobHandle& handle) override;

    CancelOutcome cancel(const JobHandle& handle) override;

    /**
     * @brief Parses BLAST+ -outfmt 15 JSON string into SearchResult.
     */
    static SearchResult parse_outfmt15_json(
        const std::string& json_str,
        const std::string& db_name,
        const SearchParams& params
    );

    /**
     * @brief Validates if database name matches strict pattern and exists in blastdb_dir.
     */
    [[nodiscard]] bool validate_db_name(const std::string& db_name) const;

    /**
     * @brief Validates search parameters for compatibility with BLAST+.
     */
    static void validate_parameters(const SearchParams& params, const std::string& task = "blastn");

    [[nodiscard]] const BlastPlusConfig& config() const { return config_; }

private:
    struct BlastPlusJob {
        std::string id;
        std::chrono::system_clock::time_point created_at;
        std::atomic<JobStatus> status{JobStatus::Queued};
        std::atomic<int> progress{0};
        std::string stage{"queued"};
        std::string error_message;
        std::atomic<bool> cancelled{false};
        double search_time_ms{0.0};

        std::string db_name;
        std::vector<SeqRecord> query_records;
        SearchParams params;
        SearchResult result;

        mutable std::mutex job_mutex;
        std::optional<std::chrono::steady_clock::time_point> finished_seen_at; ///< Guarded by jobs_mutex_
    };

    void check_availability();
    void process_job(std::shared_ptr<BlastPlusJob> job);
    void prune_jobs_locked();

    BlastPlusConfig config_;
    BackendAvailability availability_{false, "Henüz başlatılmadı"};
    std::string blastn_version_;

    mutable std::mutex jobs_mutex_;
    std::unordered_map<std::string, std::shared_ptr<BlastPlusJob>> jobs_;
    std::unique_ptr<std::counting_semaphore<kMaxBlastnProcesses>> semaphore_;
    std::unique_ptr<ThreadPool> pool_;
};

} // namespace blastcpp
