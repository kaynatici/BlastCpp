#include "blastcpp/search_params_schema.hpp"

#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <sstream>

namespace blastcpp {

namespace {

using json = nlohmann::json;

std::string type_name_tr(ParamType type) {
    switch (type) {
        case ParamType::Integer: return "tam sayı";
        case ParamType::Number:  return "sayı";
        case ParamType::Boolean: return "true/false";
        case ParamType::String:  return "metin";
    }
    return "değer";
}

std::string type_name_en(ParamType type) {
    switch (type) {
        case ParamType::Integer: return "an integer";
        case ParamType::Number:  return "a number";
        case ParamType::Boolean: return "yes or no";
        case ParamType::String:  return "a string";
    }
    return "a value";
}

bool has_type(const json& value, ParamType type) {
    switch (type) {
        case ParamType::Integer: return value.is_number_integer();
        case ParamType::Number:  return value.is_number();
        case ParamType::Boolean: return value.is_boolean();
        case ParamType::String:  return value.is_string();
    }
    return false;
}

// Integer value of a JSON integer as int64, or a ParamError if it does not
// fit (previously large values were silently narrowed to int).
int64_t as_int64(const json& value, std::string_view key) {
    if (value.is_number_unsigned() && value.get<uint64_t>() > static_cast<uint64_t>(std::numeric_limits<int64_t>::max())) {
        throw ParamError(std::string(key), "Geçersiz parametre değeri: " + std::string(key) + " çok büyük",
                         std::string(key) + " is too large");
    }
    return value.get<int64_t>();
}

// Integer in [lo, hi], or ParamError with the given messages.
int64_t int_in_range(const json& value, std::string_view key, int64_t lo, int64_t hi,
                     const std::string& tr, const std::string& en) {
    const int64_t v = as_int64(value, key);
    if (v < lo || v > hi) {
        throw ParamError(std::string(key), tr, en);
    }
    return v;
}

constexpr int64_t kInt32Max = std::numeric_limits<int32_t>::max();
constexpr int64_t kInt32Min = std::numeric_limits<int32_t>::min();

std::vector<SearchParamSpec> build_specs() {
    std::vector<SearchParamSpec> specs;

    specs.push_back({"evalue", {}, {"--evalue", "-evalue", "-e"}, "<val>", ParamType::Number, true, false,
        "Expectation value (E-value) threshold (default: 10.0)",
        [](SearchParams& p, const json& v, ParamContext) {
            const double ev = v.get<double>();
            if (!(ev > 0.0) || !std::isfinite(ev)) {
                throw ParamError("evalue", "Geçersiz E-değeri parametresi (pozitif olmalıdır)",
                                 "E-value must be a positive number");
            }
            p.evalue_threshold = ev;
        }});

    specs.push_back({"max_target_seqs", {}, {"--max-target-seqs", "-max-target-seqs", "-max_target_seqs"}, "<N>",
        ParamType::Integer, true, false, "Maximum number of aligned sequences to keep (default: 100)",
        [](SearchParams& p, const json& v, ParamContext) {
            p.max_target_seqs = static_cast<size_t>(int_in_range(v, "max_target_seqs", 1, kInt32Max,
                "Geçersiz maksimum hedef dizi sayısı (en az 1 olmalıdır)",
                "max-target-seqs must be at least 1"));
        }});

    specs.push_back({"strand", {}, {"--strand", "-strand"}, "<strand>", ParamType::String, true, false,
        "Search strand: both, plus, minus (default: both)",
        [](SearchParams& p, const json& v, ParamContext) {
            try {
                p.strand = parse_strand_option(v.get<std::string>());
            } catch (const std::invalid_argument&) {
                throw ParamError("strand", "Geçersiz iplikçik seçeneği (both, plus, minus olmalıdır)",
                                 "strand must be both, plus or minus");
            }
        }});

    specs.push_back({"word_size", {}, {"--word-size", "-word-size", "-word_size", "-w", "-k"}, "<N>",
        ParamType::Integer, true, false, "Seed word size k (7..13, default: from db index)",
        [](SearchParams& p, const json& v, ParamContext ctx) {
            if (ctx == ParamContext::LocalEngine) {
                p.word_size = static_cast<uint32_t>(int_in_range(v, "word_size", 7, 13,
                    "Geçersiz kelime boyutu (word size 7 ile 13 arasında olmalıdır)",
                    "word size must be between 7 and 13"));
            } else {
                p.word_size = static_cast<uint32_t>(int_in_range(v, "word_size", 4, 64,
                    "Geçersiz kelime boyutu (word size 4 ile 64 arasında olmalıdır)",
                    "word size must be between 4 and 64"));
            }
        }});

    specs.push_back({"dust", {}, {"--dust", "-dust"}, "<yes|no>", ParamType::Boolean, true, false,
        "Enable/disable DUST low-complexity masking for seeding (default: yes)",
        [](SearchParams& p, const json& v, ParamContext) { p.dust = v.get<bool>(); }});

    specs.push_back({"xdrop", {}, {"--xdrop", "-xdrop", "--x-drop"}, "<N>", ParamType::Integer, true, false,
        "Ungapped X-dropoff threshold (default: 20)",
        [](SearchParams& p, const json& v, ParamContext) {
            p.x_drop_ungapped = static_cast<int32_t>(int_in_range(v, "xdrop", 1, kInt32Max,
                "Geçersiz X-dropoff parametresi (pozitif olmalıdır)", "x-drop must be positive"));
        }});

    specs.push_back({"band_width", {}, {"--bandwidth", "-bandwidth", "-W", "--band-width"}, "<N>",
        ParamType::Integer, true, false, "Gapped alignment band half-width W (default: 32)",
        [](SearchParams& p, const json& v, ParamContext) {
            p.band_width = static_cast<int32_t>(int_in_range(v, "band_width", 1, kInt32Max,
                "Geçersiz bant genişliği parametresi (pozitif olmalıdır)", "band width must be positive"));
        }});

    specs.push_back({"match", {"reward"}, {"--reward", "-reward", "--match"}, "<N>", ParamType::Integer, true, true,
        "Match reward (default: 2)",
        [](SearchParams& p, const json& v, ParamContext) {
            p.scoring.match = static_cast<int32_t>(int_in_range(v, "match", kInt32Min, kInt32Max,
                "Geçersiz eşleşme ödülü", "match reward is out of range"));
        }});

    specs.push_back({"mismatch", {"penalty"}, {"--penalty", "-penalty", "--mismatch"}, "<N>", ParamType::Integer,
        true, true, "Mismatch penalty (default: -3; a positive value is negated)",
        [](SearchParams& p, const json& v, ParamContext) {
            const int64_t mm = int_in_range(v, "mismatch", -kInt32Max, kInt32Max,
                "Geçersiz uyuşmazlık cezası", "mismatch penalty is out of range");
            p.scoring.mismatch = static_cast<int32_t>(mm > 0 ? -mm : mm);
        }});

    specs.push_back({"gap_open", {"gapopen"}, {"--gapopen", "-gapopen", "--gap-open"}, "<N>", ParamType::Integer,
        true, true, "Gap open penalty (default: 5)",
        [](SearchParams& p, const json& v, ParamContext) {
            p.scoring.gap_open = static_cast<int32_t>(int_in_range(v, "gap_open", kInt32Min, kInt32Max,
                "Geçersiz boşluk açma cezası", "gap open penalty is out of range"));
        }});

    specs.push_back({"gap_extend", {"gapextend"}, {"--gapextend", "-gapextend", "--gap-extend"}, "<N>",
        ParamType::Integer, true, true, "Gap extension penalty (default: 2)",
        [](SearchParams& p, const json& v, ParamContext) {
            p.scoring.gap_extend = static_cast<int32_t>(int_in_range(v, "gap_extend", kInt32Min, kInt32Max,
                "Geçersiz boşluk uzatma cezası", "gap extension penalty is out of range"));
        }});

    specs.push_back({"flank", {}, {"--flank"}, "<N>", ParamType::Integer, true, false,
        "Initial window flanking bases (default: 100)",
        [](SearchParams& p, const json& v, ParamContext) {
            p.flank = static_cast<int32_t>(int_in_range(v, "flank", 0, kInt32Max,
                "Geçersiz flank parametresi (negatif olamaz)", "flank cannot be negative"));
        }});

    specs.push_back({"max_flank", {}, {"--max-flank"}, "<N>", ParamType::Integer, false, false,
        "Maximum flank for dynamic expansion (default: 1000)",
        [](SearchParams& p, const json& v, ParamContext) {
            p.max_flank = static_cast<int32_t>(int_in_range(v, "max_flank", 0, kInt32Max,
                "Geçersiz max_flank parametresi (negatif olamaz)", "max flank cannot be negative"));
        }});

    specs.push_back({"max_expansions", {}, {"--max-expansions"}, "<N>", ParamType::Integer, false, false,
        "Max window expansion attempts (default: 3, 0=fixed flank)",
        [](SearchParams& p, const json& v, ParamContext) {
            p.max_expansions = static_cast<int32_t>(int_in_range(v, "max_expansions", 0, kInt32Max,
                "Geçersiz max_expansions parametresi (negatif olamaz)", "max expansions cannot be negative"));
        }});

    specs.push_back({"gap_trigger", {}, {"--gap-trigger", "-gap_trigger"}, "<bits>", ParamType::Number, true, false,
        "Min. ungapped bit score for gapped extension (default: 27, 0=off)",
        [](SearchParams& p, const json& v, ParamContext) {
            const double gt = v.get<double>();
            if (!(gt >= 0.0) || gt > 1000.0) {
                throw ParamError("gap_trigger", "Geçersiz gap trigger parametresi (0 ile 1000 bit arasında olmalıdır)",
                                 "gap trigger must be between 0 and 1000 bits");
            }
            p.gap_trigger_bits = gt;
        }});

    specs.push_back({"threads", {}, {"--threads", "-threads", "-num_threads", "--num-threads"}, "<N>",
        ParamType::Integer, false, false, "Worker threads (default: hardware concurrency)",
        [](SearchParams& p, const json& v, ParamContext) {
            p.num_threads = static_cast<size_t>(int_in_range(v, "threads", 0, 4096,
                "Geçersiz iş parçacığı sayısı", "threads must be between 0 and 4096"));
        }});

    return specs;
}

void apply_value(const SearchParamSpec& spec, std::string_view given_name, const json& value,
                 SearchParams& params, ParamContext context) {
    if (!has_type(value, spec.type)) {
        throw ParamError(std::string(spec.key),
                         "Geçersiz parametre türü: " + std::string(given_name) + " (" + type_name_tr(spec.type) + " bekleniyor)",
                         std::string(given_name) + " must be " + type_name_en(spec.type));
    }
    spec.apply(params, value, context);
}

// Applies every spec found in obj (by key or alias), in table order.
void apply_object(const json& obj, SearchParams& params, ParamContext context, bool scoring_only) {
    for (const auto& spec : search_param_specs()) {
        if (!spec.in_api || (scoring_only && !spec.in_scoring_object)) {
            continue;
        }
        if (obj.contains(spec.key)) {
            apply_value(spec, spec.key, obj.at(std::string(spec.key)), params, context);
        }
        for (const auto alias : spec.api_aliases) {
            if (obj.contains(alias)) {
                apply_value(spec, alias, obj.at(std::string(alias)), params, context);
            }
        }
    }
}

} // anonymous namespace

const std::vector<SearchParamSpec>& search_param_specs() {
    static const std::vector<SearchParamSpec> specs = build_specs();
    return specs;
}

const SearchParamSpec* find_search_param_by_flag(std::string_view flag) {
    for (const auto& spec : search_param_specs()) {
        for (const auto f : spec.cli_flags) {
            if (f == flag) {
                return &spec;
            }
        }
    }
    return nullptr;
}

void apply_search_params_json(const json& request, SearchParams& params, ParamContext context) {
    if (!request.is_object()) {
        return;
    }
    if (request.contains("scoring") && request["scoring"].is_object()) {
        apply_object(request["scoring"], params, context, true);
    }
    apply_object(request, params, context, false);
}

void apply_search_param_cli(const SearchParamSpec& spec, std::string_view flag, std::string_view value,
                            SearchParams& params) {
    const std::string text(value);
    auto bad = [&]() {
        return ParamError(std::string(spec.key),
                          "Geçersiz değer: " + std::string(flag) + " " + text,
                          "invalid value for " + std::string(flag) + ": '" + text + "' (expected " +
                              type_name_en(spec.type) + ")");
    };

    json converted;
    switch (spec.type) {
        case ParamType::Integer: {
            int64_t v = 0;
            const auto res = std::from_chars(text.data(), text.data() + text.size(), v);
            if (text.empty() || res.ec != std::errc{} || res.ptr != text.data() + text.size()) {
                throw bad();
            }
            converted = v;
            break;
        }
        case ParamType::Number: {
            char* end = nullptr;
            const double v = std::strtod(text.c_str(), &end);
            if (text.empty() || end != text.c_str() + text.size() || !std::isfinite(v)) {
                throw bad();
            }
            converted = v;
            break;
        }
        case ParamType::Boolean: {
            if (text == "yes" || text == "true" || text == "1" || text == "on") {
                converted = true;
            } else if (text == "no" || text == "false" || text == "0" || text == "off") {
                converted = false;
            } else {
                throw bad();
            }
            break;
        }
        case ParamType::String:
            converted = text;
            break;
    }
    try {
        spec.apply(params, converted, ParamContext::LocalEngine);
    } catch (const ParamError& e) {
        throw ParamError(e.key(), e.message_tr(), std::string(flag) + ": " + e.message_en());
    }
}

std::string search_params_cli_help() {
    constexpr size_t kHelpColumn = 36;
    std::ostringstream os;
    for (const auto& spec : search_param_specs()) {
        std::string flags;
        for (const auto f : spec.cli_flags) {
            // Show the double-dash spellings and single-letter shortcuts;
            // single-dash long forms are accepted for BLAST+ compatibility.
            if (f.rfind("--", 0) != 0 && f.size() != 2) continue;
            if (!flags.empty()) flags += ", ";
            flags += f;
        }
        flags += " ";
        flags += spec.cli_value;
        os << "  " << flags;
        for (size_t pad = flags.size() + 2; pad < kHelpColumn; ++pad) os << ' ';
        os << spec.help << '\n';
    }
    return os.str();
}

} // namespace blastcpp
