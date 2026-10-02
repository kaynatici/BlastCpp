#include "blastcpp/types.hpp"
#include "blastcpp/encoding.hpp"
#include "blastcpp/fasta.hpp"
#include "blastcpp/index.hpp"
#include <iostream>
#include <string>
#include <string_view>
#include <vector>
#include <filesystem>
#include <chrono>

namespace {

void print_global_help() {
    std::cout << "blastcpp v0.1.0 - Nucleotide BLAST Search Suite in Modern C++20\n\n"
              << "Usage: blastcpp <subcommand> [options]\n\n"
              << "Available subcommands:\n"
              << "  makedb     Build and format a binary BLAST database index from FASTA\n"
              << "  help       Show this help message\n\n"
              << "Run 'blastcpp <subcommand> --help' for options specific to a subcommand.\n";
}

void print_makedb_help() {
    std::cout << "Usage: blastcpp makedb --in <db.fasta> --out <db_prefix> [options]\n\n"
              << "Options:\n"
              << "  --in, -i <path>         Input FASTA sequence file (required)\n"
              << "  --out, -o <prefix>      Output database prefix / path (required)\n"
              << "  --word-size, -w, -k <N> Word size k for seed indexing (7..16, default: 11)\n"
              << "  --max-occ <N>           Max occurrence cap; drop k-mers with count > N (default: 0 = disabled)\n"
              << "  --help, -h              Show this help message\n";
}

int handle_makedb(int argc, char* argv[]) {
    std::string in_path;
    std::string out_prefix;
    uint32_t word_size = 11;
    uint32_t max_occ = 0;

    for (int i = 2; i < argc; ++i) {
        std::string_view arg = argv[i];
        if (arg == "--help" || arg == "-h" || arg == "-help") {
            print_makedb_help();
            return 0;
        } else if (arg == "--in" || arg == "-in" || arg == "-i") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires a file path argument.\n";
                return 1;
            }
            in_path = argv[++i];
        } else if (arg == "--out" || arg == "-out" || arg == "-o") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires an output path/prefix argument.\n";
                return 1;
            }
            out_prefix = argv[++i];
        } else if (arg == "--word-size" || arg == "-word-size" || arg == "-word_size" || arg == "-w" || arg == "-k") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires an integer word size argument.\n";
                return 1;
            }
            try {
                int val = std::stoi(argv[++i]);
                if (val < 7 || val > 16) {
                    std::cerr << "Error: word size must be between 7 and 16 inclusive (got " << val << ").\n";
                    return 1;
                }
                word_size = static_cast<uint32_t>(val);
            } catch (const std::exception&) {
                std::cerr << "Error: invalid integer for word size: " << argv[i] << "\n";
                return 1;
            }
        } else if (arg == "--max-occ" || arg == "-max-occ" || arg == "-max_occ") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires an integer threshold argument.\n";
                return 1;
            }
            try {
                int val = std::stoi(argv[++i]);
                if (val < 0) {
                    std::cerr << "Error: max-occ must be non-negative (got " << val << ").\n";
                    return 1;
                }
                max_occ = static_cast<uint32_t>(val);
            } catch (const std::exception&) {
                std::cerr << "Error: invalid integer for max-occ: " << argv[i] << "\n";
                return 1;
            }
        } else {
            std::cerr << "Error: unrecognized option '" << arg << "'. Run 'blastcpp makedb --help' for usage.\n";
            return 1;
        }
    }

    if (in_path.empty()) {
        std::cerr << "Error: missing required input FASTA file (--in <db.fasta>).\n";
        return 1;
    }
    if (out_prefix.empty()) {
        std::cerr << "Error: missing required output database prefix (--out <db_prefix>).\n";
        return 1;
    }

    if (!std::filesystem::exists(in_path)) {
        std::cerr << "Error: input file does not exist: " << in_path << "\n";
        return 1;
    }

    std::cout << "[blastcpp makedb] Building BLAST database index...\n"
              << "  Input FASTA:        " << in_path << "\n"
              << "  Output Prefix:      " << out_prefix << "\n"
              << "  Word Size (k):      " << word_size << "\n"
              << "  Max Occurrence Cap: " << (max_occ > 0 ? std::to_string(max_occ) : "disabled") << "\n";

    try {
        const auto start_time = std::chrono::high_resolution_clock::now();

        blastcpp::DatabaseIndex db_idx = blastcpp::DatabaseIndex::build_from_fasta(
            in_path,
            word_size,
            max_occ
        );

        db_idx.save(out_prefix);

        const auto end_time = std::chrono::high_resolution_clock::now();
        const std::chrono::duration<double, std::milli> elapsed = end_time - start_time;

        std::filesystem::path final_path = out_prefix;
        if (final_path.extension() != ".bidx") {
            final_path += ".bidx";
        }

        std::cout << "[blastcpp makedb] Completed successfully in " << elapsed.count() << " ms.\n"
                  << "  Sequences Indexed:  " << db_idx.database().num_sequences() << "\n"
                  << "  Total Sequence:     " << db_idx.database().total_length() << " bp\n"
                  << "  Indexed K-mers:     " << db_idx.index().num_positions() << "\n"
                  << "  Saved File:         " << final_path.string() << "\n";

        return 0;
    } catch (const std::exception& ex) {
        std::cerr << "Error during makedb: " << ex.what() << "\n";
        return 1;
    }
}

} // anonymous namespace

int main(int argc, char* argv[]) {
    if (argc < 2) {
        print_global_help();
        return 0;
    }

    std::string_view subcommand = argv[1];
    if (subcommand == "makedb") {
        return handle_makedb(argc, argv);
    } else if (subcommand == "--help" || subcommand == "-h" || subcommand == "help") {
        print_global_help();
        return 0;
    } else {
        std::cerr << "Error: unknown subcommand '" << subcommand << "'.\n";
        print_global_help();
        return 1;
    }
}
