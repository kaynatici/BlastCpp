#include "blastcpp/types.hpp"
#include "blastcpp/encoding.hpp"
#include "blastcpp/fasta.hpp"
#include "blastcpp/index.hpp"
#include "blastcpp/search.hpp"
#include "blastcpp/output.hpp"
#include <iostream>
#include <fstream>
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
              << "  search     Perform local nucleotide sequence alignment search\n"
              << "  help       Show this help message\n\n"
              << "Run 'blastcpp <subcommand> --help' for options specific to a subcommand.\n";
}

void print_makedb_help() {
    std::cout << "Usage: blastcpp makedb --in <db.fasta> --out <db_prefix> [options]\n\n"
              << "Options:\n"
              << "  --in, -i <path>         Input FASTA sequence file (required)\n"
              << "  --out, -o <prefix>      Output database prefix / path (required)\n"
              << "  --word-size, -w, -k <N> Word size k for seed indexing (7..13, default: 11)\n"
              << "  --max-occ <N>           Max occurrence cap; drop k-mers with count > N (default: 0 = disabled)\n"
              << "  --help, -h              Show this help message\n";
}

void print_search_help() {
    std::cout << "Usage: blastcpp search --db <db_prefix> --query <q.fasta> [options]\n\n"
              << "Options:\n"
              << "  --db, -d <prefix>         Target database index prefix / path (required)\n"
              << "  --query, -q, -i <path>    Query FASTA sequence file (required)\n"
              << "  --out, -o <path>          Output file (default: stdout)\n"
              << "  --outfmt, -f <format>     Output format: 6 (TSV), 0 (pairwise), json (default: 6)\n"
              << "  --evalue, -e <val>        Expectation value (E-value) threshold (default: 10.0)\n"
              << "  --max-target-seqs <N>     Maximum number of aligned sequences to keep (default: 100)\n"
              << "  --strand <strand>         Search strand: both, plus, minus (default: both)\n"
              << "  --word-size, -w, -k <N>   Seed word size k (7..13, default: from db index)\n"
              << "  --dust <yes|no>           Enable/disable DUST low-complexity masking for seeding (default: yes)\n"
              << "  --xdrop <N>               Ungapped X-dropoff threshold (default: 20)\n"
              << "  --bandwidth, -W <N>       Gapped alignment band half-width W (default: 32)\n"
              << "  --reward, --match <N>     Match reward (default: 2)\n"
              << "  --penalty, --mismatch <N> Mismatch penalty (default: -3)\n"
              << "  --gapopen, --gap-open <N> Gap open penalty (default: 5)\n"
              << "  --gapextend, --gap-extend <N> Gap extension penalty (default: 2)\n"
              << "  --flank <N>               Initial window flanking bases (default: 100)\n"
              << "  --max-flank <N>           Maximum flank for dynamic expansion (default: 1000)\n"
              << "  --max-expansions <N>      Max window expansion attempts (default: 3, 0=fixed flank)\n"
              << "  --gap-trigger <bits>      Min. ungapped bit score for gapped extension (default: 27, 0=off)\n"
              << "  --help, -h                Show this help message\n";
}

int handle_makedb(int argc, char* argv[]) {
    std::string in_path;
    std::string out_prefix;
    uint32_t word_size = 11;
    uint32_t max_occ = 0;
    uint64_t max_vol_bases = 0;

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
                if (val < 7 || val > 13) {
                    std::cerr << "Error: word size must be between 7 and 13 inclusive (got " << val << ").\n";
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
        } else if (arg == "--max-vol-length" || arg == "--max-volume-length" || arg == "--max-vol-size") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires an integer base count.\n";
                return 1;
            }
            try {
                max_vol_bases = std::stoull(argv[++i]);
            } catch (const std::exception&) {
                std::cerr << "Error: invalid integer for max-vol-length: " << argv[i] << "\n";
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

        blastcpp::DatabaseIndex db_idx;
        if (max_vol_bases > 0) {
            db_idx = blastcpp::DatabaseIndex::build_multi_volume_from_fasta(
                in_path,
                out_prefix,
                word_size,
                max_vol_bases,
                max_occ
            );
        } else {
            db_idx = blastcpp::DatabaseIndex::build_from_fasta(
                in_path,
                word_size,
                max_occ
            );
            db_idx.save(out_prefix);
        }

        const auto end_time = std::chrono::high_resolution_clock::now();
        const std::chrono::duration<double, std::milli> elapsed = end_time - start_time;

        if (db_idx.is_multi_volume()) {
            std::cout << "[blastcpp makedb] Completed successfully in " << elapsed.count() << " ms.\n"
                      << "  Volumes Created:    " << db_idx.num_volumes() << "\n"
                      << "  Sequences Indexed:  " << db_idx.num_sequences() << "\n"
                      << "  Total Sequence:     " << db_idx.total_length() << " bp\n"
                      << "  Alias File:         " << (out_prefix + ".nal") << "\n";
        } else {
            std::filesystem::path final_path = out_prefix;
            if (final_path.extension() != ".bidx") {
                final_path += ".bidx";
            }

            std::cout << "[blastcpp makedb] Completed successfully in " << elapsed.count() << " ms.\n"
                      << "  Sequences Indexed:  " << db_idx.database().num_sequences() << "\n"
                      << "  Total Sequence:     " << db_idx.database().total_length() << " bp\n"
                      << "  Indexed K-mers:     " << db_idx.index().num_positions() << "\n"
                      << "  Saved File:         " << final_path.string() << "\n";
        }

        return 0;
    } catch (const std::exception& ex) {
        std::cerr << "Error during makedb: " << ex.what() << "\n";
        return 1;
    }
}

int handle_search(int argc, char* argv[]) {
    std::string db_path;
    std::string query_path;
    std::string out_path;
    blastcpp::OutputFormat out_fmt = blastcpp::OutputFormat::Tsv;
    blastcpp::SearchParams params;
    bool word_size_given = false;

    for (int i = 2; i < argc; ++i) {
        std::string_view arg = argv[i];
        if (arg == "--help" || arg == "-h" || arg == "-help") {
            print_search_help();
            return 0;
        } else if (arg == "--db" || arg == "-db" || arg == "-d") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires a database prefix argument.\n";
                return 1;
            }
            db_path = argv[++i];
        } else if (arg == "--query" || arg == "-query" || arg == "-q" || arg == "-i") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires a query FASTA file path.\n";
                return 1;
            }
            query_path = argv[++i];
        } else if (arg == "--out" || arg == "-out" || arg == "-o") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires an output file path.\n";
                return 1;
            }
            out_path = argv[++i];
        } else if (arg == "--outfmt" || arg == "-outfmt" || arg == "-f") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires a format argument (6, 0, or json).\n";
                return 1;
            }
            try {
                out_fmt = blastcpp::parse_output_format(argv[++i]);
            } catch (const std::exception& e) {
                std::cerr << "Error: " << e.what() << "\n";
                return 1;
            }
        } else if (arg == "--evalue" || arg == "-evalue" || arg == "-e") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires a numeric E-value threshold.\n";
                return 1;
            }
            try {
                params.evalue_threshold = std::stod(argv[++i]);
            } catch (const std::exception&) {
                std::cerr << "Error: invalid number for E-value: " << argv[i] << "\n";
                return 1;
            }
        } else if (arg == "--max-target-seqs" || arg == "-max-target-seqs" || arg == "-max_target_seqs") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires an integer count argument.\n";
                return 1;
            }
            try {
                params.max_target_seqs = static_cast<size_t>(std::stoul(argv[++i]));
            } catch (const std::exception&) {
                std::cerr << "Error: invalid integer for max-target-seqs: " << argv[i] << "\n";
                return 1;
            }
        } else if (arg == "--strand" || arg == "-strand") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires a strand argument (both, plus, or minus).\n";
                return 1;
            }
            try {
                params.strand = blastcpp::parse_strand_option(argv[++i]);
            } catch (const std::exception& e) {
                std::cerr << "Error: " << e.what() << "\n";
                return 1;
            }
        } else if (arg == "--dust" || arg == "-dust") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires a boolean argument (yes/no).\n";
                return 1;
            }
            std::string val = argv[++i];
            if (val == "yes" || val == "true" || val == "1" || val == "on") {
                params.dust = true;
            } else if (val == "no" || val == "false" || val == "0" || val == "off") {
                params.dust = false;
            } else {
                std::cerr << "Error: invalid value for --dust: " << val << " (expected yes or no).\n";
                return 1;
            }
        } else if (arg == "--xdrop" || arg == "-xdrop") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires an integer X-dropoff value.\n";
                return 1;
            }
            try {
                params.x_drop_ungapped = std::stoi(argv[++i]);
            } catch (const std::exception&) {
                std::cerr << "Error: invalid integer for xdrop: " << argv[i] << "\n";
                return 1;
            }
        } else if (arg == "--word-size" || arg == "-word-size" || arg == "-word_size" || arg == "-w" || arg == "-k") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires an integer word size argument.\n";
                return 1;
            }
            try {
                int val = std::stoi(argv[++i]);
                if (val < 7 || val > 13) {
                    std::cerr << "Error: word size must be between 7 and 13 inclusive (got " << val << ").\n";
                    return 1;
                }
                params.word_size = static_cast<uint32_t>(val);
                word_size_given = true;
            } catch (const std::exception&) {
                std::cerr << "Error: invalid integer for word size: " << argv[i] << "\n";
                return 1;
            }
        } else if (arg == "--bandwidth" || arg == "-bandwidth" || arg == "-W") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires an integer band width.\n";
                return 1;
            }
            try {
                params.band_width = std::stoi(argv[++i]);
            } catch (const std::exception&) {
                std::cerr << "Error: invalid integer for bandwidth: " << argv[i] << "\n";
                return 1;
            }
        } else if (arg == "--reward" || arg == "-reward" || arg == "--match") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires an integer match reward.\n";
                return 1;
            }
            try {
                params.scoring.match = std::stoi(argv[++i]);
            } catch (const std::exception&) {
                std::cerr << "Error: invalid integer for match reward: " << argv[i] << "\n";
                return 1;
            }
        } else if (arg == "--penalty" || arg == "-penalty" || arg == "--mismatch") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires an integer mismatch penalty.\n";
                return 1;
            }
            try {
                int p = std::stoi(argv[++i]);
                params.scoring.mismatch = (p > 0) ? -p : p;
            } catch (const std::exception&) {
                std::cerr << "Error: invalid integer for mismatch penalty: " << argv[i] << "\n";
                return 1;
            }
        } else if (arg == "--gapopen" || arg == "-gapopen" || arg == "--gap-open") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires an integer gap open penalty.\n";
                return 1;
            }
            try {
                params.scoring.gap_open = std::stoi(argv[++i]);
            } catch (const std::exception&) {
                std::cerr << "Error: invalid integer for gap open penalty: " << argv[i] << "\n";
                return 1;
            }
        } else if (arg == "--gapextend" || arg == "-gapextend" || arg == "--gap-extend") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires an integer gap extension penalty.\n";
                return 1;
            }
            try {
                params.scoring.gap_extend = std::stoi(argv[++i]);
            } catch (const std::exception&) {
                std::cerr << "Error: invalid integer for gap extension penalty: " << argv[i] << "\n";
                return 1;
            }
        } else if (arg == "--flank") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires an integer flank size.\n";
                return 1;
            }
            try {
                params.flank = std::stoi(argv[++i]);
            } catch (const std::exception&) {
                std::cerr << "Error: invalid integer for flank: " << argv[i] << "\n";
                return 1;
            }
        } else if (arg == "--max-flank") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires an integer max flank size.\n";
                return 1;
            }
            try {
                params.max_flank = std::stoi(argv[++i]);
            } catch (const std::exception&) {
                std::cerr << "Error: invalid integer for max flank: " << argv[i] << "\n";
                return 1;
            }
        } else if (arg == "--gap-trigger" || arg == "-gap_trigger") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires a bit score.\n";
                return 1;
            }
            try {
                params.gap_trigger_bits = std::stod(argv[++i]);
            } catch (const std::exception&) {
                std::cerr << "Error: invalid number for gap trigger: " << argv[i] << "\n";
                return 1;
            }
        } else if (arg == "--max-expansions") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires an integer count.\n";
                return 1;
            }
            try {
                params.max_expansions = std::stoi(argv[++i]);
            } catch (const std::exception&) {
                std::cerr << "Error: invalid integer for max expansions: " << argv[i] << "\n";
                return 1;
            }
        } else if (arg == "--threads" || arg == "-threads" || arg == "-num_threads" || arg == "--num-threads") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires an integer thread count.\n";
                return 1;
            }
            try {
                params.num_threads = std::stoul(argv[++i]);
            } catch (const std::exception&) {
                std::cerr << "Error: invalid integer for threads: " << argv[i] << "\n";
                return 1;
            }
        } else if (arg == "--fast" || arg == "-fast") {
            params.word_size = 28;
            word_size_given = true;
        } else if (arg == "--task" || arg == "-task") {
            if (i + 1 >= argc) {
                std::cerr << "Error: " << arg << " requires a task name.\n";
                return 1;
            }
            std::string t = argv[++i];
            if (t == "megablast" || t == "fast") {
                params.word_size = 28;
                word_size_given = true;
            } else if (t == "blastn") {
                // standard blastn
            } else {
                std::cerr << "Error: unsupported task '" << t << "' (supported: blastn, megablast).\n";
                return 1;
            }
        } else {
            std::cerr << "Error: unrecognized option '" << arg << "'. Run 'blastcpp search --help' for usage.\n";
            return 1;
        }
    }

    if (db_path.empty()) {
        std::cerr << "Error: missing required database prefix (--db <db_prefix>).\n";
        return 1;
    }
    if (query_path.empty()) {
        std::cerr << "Error: missing required query file (--query <q.fasta>).\n";
        return 1;
    }

    try {
        params.validate();
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    try {
        blastcpp::DatabaseIndex db_idx = blastcpp::DatabaseIndex::load(db_path);
        if (!word_size_given) {
            // Default to the word size the database was indexed with, as the
            // help text documents (previously always 11).
            params.word_size = db_idx.is_multi_volume() && !db_idx.volumes().empty()
                ? db_idx.volumes().front().index().k()
                : db_idx.index().k();
        }
        std::vector<blastcpp::SeqRecord> query_records = blastcpp::read_fasta_file(query_path);

        std::vector<blastcpp::QueryResult> results = blastcpp::search_all(
            db_idx,
            query_records,
            params
        );

        if (!out_path.empty()) {
            std::ofstream ofs(out_path);
            if (!ofs.is_open()) {
                std::cerr << "Error: cannot open output file for writing: " << out_path << "\n";
                return 1;
            }
            blastcpp::write_results(ofs, results, db_idx, out_fmt);
        } else {
            blastcpp::write_results(std::cout, results, db_idx, out_fmt);
        }

        return 0;
    } catch (const std::exception& ex) {
        std::cerr << "Error during search: " << ex.what() << "\n";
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
    } else if (subcommand == "search") {
        return handle_search(argc, argv);
    } else if (subcommand == "--help" || subcommand == "-h" || subcommand == "help") {
        print_global_help();
        return 0;
    } else {
        std::cerr << "Error: unknown subcommand '" << subcommand << "'.\n";
        print_global_help();
        return 1;
    }
}
