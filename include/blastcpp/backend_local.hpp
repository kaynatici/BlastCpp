#pragma once

#include "blastcpp/backend.hpp"
#include "blastcpp/job_store.hpp"
#include <memory>
#include <string>
#include <vector>

namespace blastcpp {

class DatabaseRegistry;
class JobManager;

/**
 * @brief SearchBackend implementation wrapping blastcpp's clean-room C++20 alignment engine.
 */
class LocalEngineBackend : public SearchBackend {
public:
    explicit LocalEngineBackend(
        std::shared_ptr<DatabaseRegistry> registry,
        size_t num_threads = 2,
        JobRetention retention = {}
    );
    ~LocalEngineBackend() override;

    [[nodiscard]] std::string name() const override { return "local_engine"; }
    [[nodiscard]] std::string display_name() const override { return "Kendi Motorum (blastcpp)"; }

    [[nodiscard]] BackendAvailability is_available() const override {
        return BackendAvailability{true, ""};
    }

    [[nodiscard]] std::vector<DbInfo> list_databases() const override;

    JobHandle submit(
        std::string db_name,
        std::vector<SeqRecord> query_records,
        SearchParams params
    ) override;

    [[nodiscard]] JobStatusInfo poll(const JobHandle& handle) override;

    [[nodiscard]] SearchResult fetch(const JobHandle& handle) override;

    CancelOutcome cancel(const JobHandle& handle) override;

    [[nodiscard]] std::shared_ptr<DatabaseRegistry> database_registry() const { return registry_; }

private:
    std::shared_ptr<DatabaseRegistry> registry_;
    std::unique_ptr<JobManager> job_manager_;
};

} // namespace blastcpp
