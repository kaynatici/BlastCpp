#pragma once

#include "blastcpp/search.hpp"

#include <nlohmann/json.hpp>

#include <functional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace blastcpp {

/**
 * @brief An invalid search parameter value, with messages for both front
 * ends: Turkish for the REST API and web UI, English for the CLI.
 */
class ParamError : public std::invalid_argument {
public:
    ParamError(std::string key, std::string message_tr, std::string message_en)
        : std::invalid_argument(message_en),
          key_(std::move(key)),
          message_tr_(std::move(message_tr)),
          message_en_(std::move(message_en)) {}

    [[nodiscard]] const std::string& key() const noexcept { return key_; }
    [[nodiscard]] const std::string& message_tr() const noexcept { return message_tr_; }
    [[nodiscard]] const std::string& message_en() const noexcept { return message_en_; }

private:
    std::string key_;
    std::string message_tr_;
    std::string message_en_;
};

/// JSON type a parameter value must have.
enum class ParamType { Integer, Number, Boolean, String };

/// Which engine the parameters are for; some ranges depend on it.
enum class ParamContext {
    LocalEngine,  ///< blastcpp's own engine (word size 7..13)
    External,     ///< BLAST+ or NCBI (word size 4..64)
};

/**
 * @brief One search parameter as accepted by the REST API and the CLI.
 *
 * This table is the single definition of parameter names, types and ranges
 * for both front ends; the CLI help text is generated from it.
 */
struct SearchParamSpec {
    std::string_view key;                         ///< REST API field name
    std::vector<std::string_view> api_aliases;    ///< Alternative REST names
    std::vector<std::string_view> cli_flags;      ///< CLI spellings (first is canonical)
    std::string_view cli_value;                   ///< Value placeholder in CLI help, e.g. "<N>"
    ParamType type;
    bool in_api;                                  ///< Accepted by the REST API
    bool in_scoring_object;                       ///< Also accepted inside the API "scoring" object
    std::string_view help;                        ///< CLI help text (English)
    /// Validates a value of the right JSON type and stores it in params.
    std::function<void(SearchParams&, const nlohmann::json&, ParamContext)> apply;
};

/// All search parameters, in CLI help order.
[[nodiscard]] const std::vector<SearchParamSpec>& search_param_specs();

/// Spec for a CLI flag (any spelling), or nullptr.
[[nodiscard]] const SearchParamSpec* find_search_param_by_flag(std::string_view flag);

/**
 * @brief Applies the search parameters present in a REST request body.
 *
 * Fields inside a "scoring" object are applied first and top-level fields
 * override them. Unknown fields are ignored.
 *
 * @throws ParamError if a known field has the wrong JSON type or an invalid value.
 */
void apply_search_params_json(const nlohmann::json& request, SearchParams& params, ParamContext context);

/**
 * @brief Applies one CLI flag value, converting the text strictly ("12abc"
 * is not an integer, "-1" is not a count).
 *
 * @throws ParamError if the text cannot be converted or the value is invalid.
 */
void apply_search_param_cli(const SearchParamSpec& spec, std::string_view flag, std::string_view value,
                            SearchParams& params);

/// CLI help lines for all search parameters ("  --flag, -f <N>   help").
[[nodiscard]] std::string search_params_cli_help();

} // namespace blastcpp
