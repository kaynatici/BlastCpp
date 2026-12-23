#pragma once

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <iterator>
#include <optional>
#include <vector>

namespace blastcpp {

/**
 * @brief How long finished jobs (done, failed or cancelled) are kept so that
 * their status and results can still be fetched. Queued and running jobs
 * are never removed.
 */
struct JobRetention {
    std::chrono::seconds retention{3600};  ///< Keep a finished job this long after it is first seen finished
    size_t max_finished{1000};             ///< Keep at most this many finished jobs (oldest removed first)
};

/**
 * @brief Removes finished jobs according to @p policy. Call with the lock
 * that protects @p jobs held.
 *
 * @p jobs maps an id to a std::shared_ptr<Job> where Job has a member
 * `std::optional<std::chrono::steady_clock::time_point> finished_seen_at`.
 * @p is_finished(const Job&) tells whether a job has reached a final state.
 * The first time a job is seen finished it is stamped with @p now; it is
 * removed once it has been finished for longer than the retention period,
 * or earlier if more than max_finished finished jobs are stored.
 */
template <typename Map, typename IsFinished>
void prune_finished_jobs(Map& jobs, std::chrono::steady_clock::time_point now,
                         const JobRetention& policy, IsFinished&& is_finished) {
    using It = typename Map::iterator;
    std::vector<It> finished;
    for (auto it = jobs.begin(); it != jobs.end();) {
        auto& job = *it->second;
        if (!is_finished(job)) {
            ++it;
            continue;
        }
        if (!job.finished_seen_at) {
            job.finished_seen_at = now;
        }
        if (now - *job.finished_seen_at > policy.retention) {
            it = jobs.erase(it);
            continue;
        }
        finished.push_back(it);
        ++it;
    }
    if (finished.size() > policy.max_finished) {
        std::sort(finished.begin(), finished.end(), [](const It& a, const It& b) {
            return *a->second->finished_seen_at < *b->second->finished_seen_at;
        });
        const size_t excess = finished.size() - policy.max_finished;
        for (size_t i = 0; i < excess; ++i) {
            jobs.erase(finished[i]);
        }
    }
}

} // namespace blastcpp
