#pragma once

#include "blastcpp/index.hpp"
#include "blastcpp/search.hpp"
#include "blastcpp/types.hpp"
#include "blastcpp/job_store.hpp"

#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstddef>
#include <functional>
#include <memory>
#include <mutex>
#include <optional>
#include <queue>
#include <stop_token>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

namespace blastcpp {

/**
 * @brief Background search job descriptor.
 */
struct Job {
    std::string id;
    std::chrono::system_clock::time_point created_at;
    std::atomic<JobStatus> status{JobStatus::Queued};
    std::atomic<int> progress{0}; // 0 - 100
    std::string stage{"queued"};
    std::string error_message;
    double search_time_ms{0.0};

    std::string db_name;
    std::vector<SeqRecord> query_records;
    SearchParams params;
    std::shared_ptr<const DatabaseIndex> db_idx;
    std::vector<QueryResult> results;
    std::stop_source stop_source;   ///< Requested by cancel(); observed by the running search
    std::optional<std::chrono::steady_clock::time_point> finished_seen_at; ///< For retention; guarded by JobManager's mutex

    mutable std::mutex job_mutex;
};

/**
 * @brief Fixed-size worker thread pool for asynchronous job execution.
 */
class ThreadPool {
public:
    explicit ThreadPool(size_t num_threads = std::thread::hardware_concurrency());
    ~ThreadPool();

    ThreadPool(const ThreadPool&) = delete;
    ThreadPool& operator=(const ThreadPool&) = delete;

    /**
     * @brief Enqueues a callable task.
     */
    void enqueue(std::function<void()> task);

    /**
     * @brief Gracefully shuts down workers and finishes pending tasks.
     */
    void stop();

    [[nodiscard]] size_t num_threads() const { return workers_.size(); }

private:
    std::vector<std::thread> workers_;
    std::queue<std::function<void()>> tasks_;
    std::mutex queue_mutex_;
    std::condition_variable cv_;
    std::atomic<bool> stopping_{false};
};

/**
 * @brief Thread-safe in-memory job store and background dispatcher.
 */
class JobManager {
public:
    explicit JobManager(size_t num_threads = std::thread::hardware_concurrency(), JobRetention retention = {});
    ~JobManager();

    /**
     * @brief Submits a new search job to the thread pool.
     * @return Generated unique job ID.
     */
    std::string submit_job(
        std::string db_name,
        std::vector<SeqRecord> query_records,
        SearchParams params,
        std::shared_ptr<const DatabaseIndex> db_idx
    );

    /**
     * @brief Looks up a job by ID. Automatically purges expired jobs.
     */
    [[nodiscard]] std::shared_ptr<Job> get_job(const std::string& id);

    /**
     * @brief Removes jobs that were created longer than max_age ago.
     */
    /// Applies the retention policy now (also done on every submit and lookup).
    void prune();

private:
    void prune_locked();

    JobRetention retention_;
    std::mutex mutex_;
    std::unordered_map<std::string, std::shared_ptr<Job>> jobs_;
    ThreadPool pool_;
};

} // namespace blastcpp
