#include "blastcpp/backend_local.hpp"
#include "blastcpp/database_registry.hpp"
#include "blastcpp/job_manager.hpp"

#include <stdexcept>
#include <string>

namespace blastcpp {

// ---------------- LocalEngineBackend ----------------

LocalEngineBackend::LocalEngineBackend(
    std::shared_ptr<DatabaseRegistry> registry,
    size_t num_threads,
    JobRetention retention
) : registry_(std::move(registry)),
    job_manager_(std::make_unique<JobManager>(num_threads, retention)) {
    if (!registry_) {
        registry_ = std::make_shared<DatabaseRegistry>();
    }
}

LocalEngineBackend::~LocalEngineBackend() = default;

std::vector<DbInfo> LocalEngineBackend::list_databases() const {
    auto dbs = registry_->list();
    std::vector<DbInfo> res;
    res.reserve(dbs.size());
    for (const auto& db : dbs) {
        std::string size_str = std::to_string(db.total_length) + " bp (" + std::to_string(db.sequences) + " dizi";
        if (db.disk_bytes > 0) {
            size_str += ", " + format_file_size(db.disk_bytes) + " disk";
            if (db.num_volumes > 1) {
                size_str += ", " + std::to_string(db.num_volumes) + " hacim";
            }
        }
        size_str += ")";

        res.push_back(DbInfo{
            .name = db.name,
            .description = db.name + " (" + std::to_string(db.sequences) + " dizi)",
            .backend = "local_engine",
            .size_info = std::move(size_str),
            .sequences = db.sequences,
            .total_length = db.total_length,
            .word_size = db.word_size
        });
    }
    return res;
}

JobHandle LocalEngineBackend::submit(
    std::string db_name,
    std::vector<SeqRecord> query_records,
    SearchParams params
) {
    params.validate();
    auto db_idx = registry_->get(db_name);
    if (!db_idx) {
        throw std::invalid_argument("Belirtilen veritabanı bulunamadı");
    }
    return job_manager_->submit_job(std::move(db_name), std::move(query_records), params, db_idx);
}

JobStatusInfo LocalEngineBackend::poll(const JobHandle& handle) {
    auto job = job_manager_->get_job(handle);
    if (!job) {
        throw JobError(JobErrorCode::NotFound, "İş bulunamadı");
    }

    JobStatusInfo info;
    info.status = job->status.load();
    info.progress = job->progress.load();
    {
        std::lock_guard<std::mutex> lk(job->job_mutex);
        info.stage = job->stage;
        info.error_message = job->error_message;
        info.search_time_ms = job->search_time_ms;
    }
    return info;
}

SearchResult LocalEngineBackend::fetch(const JobHandle& handle) {
    auto job = job_manager_->get_job(handle);
    if (!job) {
        throw JobError(JobErrorCode::NotFound, "İş bulunamadı");
    }

    auto st = job->status.load();
    if (st == JobStatus::Error) {
        std::string err;
        {
            std::lock_guard<std::mutex> lk(job->job_mutex);
            err = job->error_message;
        }
        throw JobError(JobErrorCode::Failed, "İş hatayla sonuçlandı: " + err);
    }
    if (st != JobStatus::Done) {
        throw JobError(JobErrorCode::NotFinished, "İş henüz tamamlanmadı");
    }

    SearchResult res;
    res.backend = "local_engine";
    std::lock_guard<std::mutex> lk(job->job_mutex);
    res.results = job->results;
    res.db_name = job->db_name;
    res.params = job->params;
    res.search_time_ms = job->search_time_ms;
    if (job->db_idx) {
        // DatabaseIndex reports the totals across all volumes; database() is
        // an empty placeholder for multi-volume databases.
        res.db_num_sequences = job->db_idx->num_sequences();
        res.db_total_length = job->db_idx->total_length();
    }
    return res;
}

CancelOutcome LocalEngineBackend::cancel(const JobHandle& handle) {
    auto job = job_manager_->get_job(handle);
    if (!job) {
        return CancelOutcome::NotFound;
    }
    {
        std::lock_guard<std::mutex> lk(job->job_mutex);
        if (job->status.load() == JobStatus::Queued || job->status.load() == JobStatus::Running) {
            // Requested under job_mutex; the worker re-checks it under the
            // same mutex before publishing any state, and the running search
            // observes it and stops early.
            job->stop_source.request_stop();
            job->status.store(JobStatus::Error);
            job->stage = "İptal edildi";
            job->error_message = "İş kullanıcı tarafından iptal edildi";
            return CancelOutcome::Cancelled;
        }
    }
    return CancelOutcome::AlreadyFinished;
}

} // namespace blastcpp
