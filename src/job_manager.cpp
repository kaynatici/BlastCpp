#include "blastcpp/job_manager.hpp"
#include "blastcpp/backend.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace blastcpp {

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

JobManager::JobManager(size_t num_threads, JobRetention retention)
    : retention_(retention), pool_(num_threads) {}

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
        prune_locked();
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
    prune_locked();
    auto it = jobs_.find(id);
    if (it != jobs_.end()) {
        return it->second;
    }
    return nullptr;
}

void JobManager::prune() {
    std::lock_guard<std::mutex> lock(mutex_);
    prune_locked();
}

void JobManager::prune_locked() {
    // Only finished jobs are removed; jobs used to be dropped one hour after
    // creation even while still running, so a long search could no longer
    // be polled or fetched.
    prune_finished_jobs(jobs_, std::chrono::steady_clock::now(), retention_, [](const Job& job) {
        const JobStatus st = job.status.load();
        return st == JobStatus::Done || st == JobStatus::Error;
    });
}

} // namespace blastcpp
