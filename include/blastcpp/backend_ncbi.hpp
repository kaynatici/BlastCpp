#pragma once

#include "blastcpp/backend.hpp"
#include "blastcpp/job_store.hpp"
#include <string>
#include <vector>
#include <memory>
#include <mutex>
#include <optional>
#include <unordered_map>
#include <chrono>
#include <filesystem>
#include <atomic>
#include <thread>
#include <condition_variable>
#include <utility>

namespace blastcpp {

inline constexpr std::string_view REASON_EMAIL_REQUIRED = "NCBI API politikası gereği geçerli bir e-posta (email) adresi yapılandırılmalıdır (config.json)";
inline constexpr std::string_view REASON_NO_OPENSSL = "OpenSSL desteği derlenmemiş (HTTPS istekleri yapılamaz)";

/**
 * @brief Configuration settings for the NCBI Remote BLAST backend.
 */
struct NcbiRemoteConfig {
    std::string email;                                      ///< User email address (mandatory for NCBI usage)
    std::string tool{"blastcpp"};                          ///< Tool identifier sent to NCBI
    std::string api_key;                                    ///< Optional NCBI API key for higher rate limits
    std::string base_url{"https://blast.ncbi.nlm.nih.gov/Blast.cgi"}; ///< NCBI Blast.cgi endpoint
    double min_request_interval_seconds{10.0};              ///< Global rate limiter floor (NCBI specifies >= 10s)
    double min_poll_interval_seconds{60.0};                 ///< Minimum interval between polling a single RID
    size_t max_concurrent_jobs{2};                          ///< Max simultaneous active NCBI jobs
    int timeout_seconds{1800};                              ///< Hard timeout per job (default 30 min)
    uint32_t max_daily_requests{100};                       ///< Maximum allowed HTTP requests per calendar day
    std::filesystem::path counter_file{"data/ncbi_requests_counter.json"}; ///< Persisted daily request counter
    std::filesystem::path jobs_file{"data/ncbi_remote_jobs.json"};         ///< Persisted active jobs for restart-resume
    size_t min_query_length{20};                            ///< Minimum query length allowed
    size_t max_query_length{10000};                         ///< Maximum query length allowed for remote submission
    JobRetention retention{};                               ///< How long finished jobs stay available
};

/**
 * @brief Metadata for a persistent remote NCBI BLAST job.
 */
struct NcbiJobRecord {
    JobHandle handle;
    std::string rid;
    int rtoe{60};
    std::string db_name;
    std::string query_fasta;
    std::vector<SeqRecord> query_records;
    SearchParams params;
    JobStatus status{JobStatus::Queued};
    int progress{0};
    std::string stage{"queued"};
    std::string error_message;
    std::chrono::system_clock::time_point submitted_at;
    std::chrono::system_clock::time_point next_poll_time;
    int retry_count{0};
    bool cancelled{false};          ///< Set by cancel(); guarded by NcbiRemoteBackend::mutex_
    SearchResult result;
    std::optional<std::chrono::steady_clock::time_point> finished_seen_at; ///< Guarded by the backend mutex
};

/**
 * @brief SearchBackend implementation connecting to NCBI Remote BLAST via HTTPS Common URL API.
 */
class NcbiRemoteBackend : public SearchBackend {
public:
    explicit NcbiRemoteBackend(NcbiRemoteConfig config);
    ~NcbiRemoteBackend() override;

    [[nodiscard]] std::string name() const override { return "ncbi_remote"; }
    [[nodiscard]] std::string display_name() const override { return "NCBI (Uzaktan / Remote BLAST)"; }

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

    [[nodiscard]] bool validate_db_name(const std::string& db_name) const {
        return is_whitelisted_db(db_name);
    }

    /**
     * @brief Whitelisted NCBI databases supported for nucleotide search.
     */
    static const std::vector<DbInfo>& whitelisted_databases();

    /**
     * @brief Checks whether a database name is in the NCBI whitelist.
     */
    static bool is_whitelisted_db(const std::string& db_name);

    /**
     * @brief Parses RID and RTOE from NCBI Put response text.
     */
    static bool parse_put_response(
        const std::string& response_text,
        std::string& out_rid,
        int& out_rtoe,
        std::string& out_error
    );

    static std::pair<std::string, int> parse_put_response(const std::string& response_text);

    /**
     * @brief Parses status from NCBI SearchInfo response text.
     */
    static bool parse_search_info(
        const std::string& response_text,
        std::string& out_status,
        bool& out_there_are_hits,
        std::string& out_error
    );

    static std::pair<std::string, bool> parse_search_info(const std::string& response_text);

    /**
     * @brief Converts NCBI JSON2 response text into standard SearchResult.
     */
    static SearchResult parse_json2_results(
        const std::string& json_text,
        const std::string& db_name,
        const SearchParams& params
    );

    static SearchResult parse_json2_response(
        const std::string& json_text,
        const std::vector<SeqRecord>& query_records,
        const std::string& db_name,
        const SearchParams& params
    );

    /**
     * @brief Converts NCBI Tabular (outfmt 6) response text into standard SearchResult.
     */
    /**
     * @brief Extracts the per-query report objects from a JSON2 response.
     *
     * NCBI's URL API returns FORMAT_TYPE=JSON2 as a ZIP archive of JSON
     * files; a plain JSON document (BlastOutput2 as an array or a single
     * object) is accepted as well.
     */
    static std::vector<nlohmann::json> collect_json2_reports(const std::string& response_body);

    static SearchResult parse_tabular_results(
        const std::string& tabular_text,
        const std::string& db_name,
        const SearchParams& params
    );

    // Rate limiting & persistence helpers
    void record_request();
    bool check_daily_quota(std::string& out_reason);
    bool check_and_increment_daily_counter();
    void wait_global_rate_limit();

    /**
     * @brief Computes rate limit wait duration with strict clamping against overflow and clock jumps.
     */
    static std::chrono::steady_clock::duration calculate_rate_limit_wait(
        std::chrono::steady_clock::time_point now,
        const std::optional<std::chrono::steady_clock::time_point>& last_time,
        double min_interval_seconds
    );

private:
    void worker_loop();
    void prune_jobs_locked();
    void save_jobs_state_locked();
    void load_jobs_state();

    NcbiRemoteConfig config_;
    BackendAvailability availability_;

    mutable std::mutex mutex_;
    std::unordered_map<JobHandle, std::shared_ptr<NcbiJobRecord>> jobs_;
    std::optional<std::chrono::steady_clock::time_point> last_request_time_{std::nullopt};

    std::atomic<bool> running_{true};
    std::thread worker_thread_;
    std::condition_variable cv_;
};

} // namespace blastcpp
