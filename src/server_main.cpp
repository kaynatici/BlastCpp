#include "blastcpp/server.hpp"
#include <iostream>
#include <string>
#include <string_view>
#include <vector>
#include <csignal>
#include <atomic>
#include <condition_variable>
#include <mutex>

namespace {

std::atomic<bool> g_shutdown_requested{false};
std::mutex g_shutdown_mutex;
std::condition_variable g_shutdown_cv;

void signal_handler(int) {
    g_shutdown_requested.store(true);
    g_shutdown_cv.notify_all();
}

void print_server_usage(const char* prog_name) {
    std::cout << "Usage: " << prog_name << " [options]\n\n"
              << "Options:\n"
              << "  --data-dir <dir>    Directory containing pre-indexed .bidx databases (default: 'data')\n"
              << "  --port <port>       Port to listen on (default: 8080)\n"
              << "  --host <host>       Host address to bind (default: '0.0.0.0')\n"
              << "  --web-dir <dir>     Directory containing web frontend static assets (default: 'web')\n"
              << "  --threads <n>       Number of background worker threads (default: hardware concurrency)\n"
              << "  --max-query <n>     Maximum allowed query length in bases (default: 100000)\n"
              << "  --config <file>     Path to config.json (default: 'config.json')\n"
              << "  --blastn-path <p>   Path to blastn binary (default: 'blastn')\n"
              << "  --blastdb-dir <dir> Directory containing BLAST+ databases (default: 'data')\n"
              << "  -h, --help          Show this help message\n";
}

} // anonymous namespace

int main(int argc, char* argv[]) {
    blastcpp::ServerConfig config;
    config.host = "0.0.0.0";
    config.port = 8080;
    config.data_dir = "data";
    config.web_dir = "web";
    config.config_file = "config.json";
    config.blastn_path = "blastn";
    config.blastdb_dir = "data";
    config.num_threads = std::thread::hardware_concurrency() > 0 ? std::thread::hardware_concurrency() : 4;
    config.max_query_length = 100'000;

    for (int i = 1; i < argc; ++i) {
        std::string_view arg = argv[i];
        if (arg == "-h" || arg == "--help") {
            print_server_usage(argv[0]);
            return 0;
        } else if (arg == "--data-dir" && i + 1 < argc) {
            config.data_dir = argv[++i];
        } else if (arg == "--config" && i + 1 < argc) {
            config.config_file = argv[++i];
        } else if (arg == "--blastn-path" && i + 1 < argc) {
            config.blastn_path = argv[++i];
        } else if (arg == "--blastdb-dir" && i + 1 < argc) {
            config.blastdb_dir = argv[++i];
        } else if (arg == "--port" && i + 1 < argc) {
            config.port = std::stoi(argv[++i]);
        } else if (arg == "--host" && i + 1 < argc) {
            config.host = argv[++i];
        } else if (arg == "--web-dir" && i + 1 < argc) {
            config.web_dir = argv[++i];
        } else if (arg == "--threads" && i + 1 < argc) {
            config.num_threads = static_cast<size_t>(std::stoul(argv[++i]));
        } else if (arg == "--max-query" && i + 1 < argc) {
            config.max_query_length = static_cast<size_t>(std::stoull(argv[++i]));
        } else {
            std::cerr << "Error: Unknown argument '" << arg << "'\n\n";
            print_server_usage(argv[0]);
            return 1;
        }
    }

    std::signal(SIGINT, signal_handler);
    std::signal(SIGTERM, signal_handler);

    std::cout << "========================================================\n"
              << "  blastcpp REST API & Job Server\n"
              << "========================================================\n"
              << "Data directory: " << config.data_dir << '\n'
              << "Web directory:  " << config.web_dir << '\n'
              << "Worker threads: " << config.num_threads << '\n'
              << "Max query len:  " << config.max_query_length << " bp\n";

    blastcpp::BlastServer server(config);

    const auto dbs = server.registry().list();
    std::cout << "Loaded " << dbs.size() << " database(s):\n";
    for (const auto& db_info : dbs) {
        std::cout << "  - [" << db_info.name << "] "
                  << db_info.sequences << " seqs, "
                  << db_info.total_length << " bp, k="
                  << db_info.word_size << '\n';
    }

    if (!server.start(true)) {
        std::cerr << "Error: Failed to bind server to " << config.host << ":" << config.port << '\n';
        return 1;
    }

    std::cout << "\nServer successfully listening on http://" << config.host << ":" << server.bound_port() << "/\n"
              << "Press Ctrl+C to terminate.\n";

    {
        std::unique_lock<std::mutex> lock(g_shutdown_mutex);
        g_shutdown_cv.wait(lock, []() { return g_shutdown_requested.load(); });
    }

    std::cout << "\nShutting down server gracefully...\n";
    server.stop();
    std::cout << "Server stopped.\n";

    return 0;
}
