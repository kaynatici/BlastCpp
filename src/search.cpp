#include "blastcpp/search.hpp"
#include "blastcpp/encoding.hpp"
#include <algorithm>
#include <map>
#include <cmath>
#include <thread>
#include <atomic>
#include <mutex>
#include <exception>

namespace blastcpp {

StrandOption parse_strand_option(std::string_view strand_str) {
    std::string s;
    s.reserve(strand_str.size());
    for (char c : strand_str) {
        s.push_back(static_cast<char>(std::tolower(static_cast<unsigned char>(c))));
    }

    if (s == "both" || s == "0") {
        return StrandOption::Both;
    }
    if (s == "plus" || s == "1" || s == "+") {
        return StrandOption::Plus;
    }
    if (s == "minus" || s == "2" || s == "-") {
        return StrandOption::Minus;
    }

    throw std::invalid_argument("Unknown strand option: '" + std::string(strand_str) + "'. Expected 'both', 'plus', or 'minus'.");
}

std::string to_string(StrandOption strand_opt) {
    switch (strand_opt) {
        case StrandOption::Both:  return "both";
        case StrandOption::Plus:  return "plus";
        case StrandOption::Minus: return "minus";
    }
    return "both";
}

double query_coverage_percent(size_t query_len, const std::vector<Hsp>& hsps) {
    if (query_len == 0 || hsps.empty()) {
        return 0.0;
    }

    std::vector<std::pair<size_t, size_t>> intervals;
    intervals.reserve(hsps.size());
    for (const auto& h : hsps) {
        intervals.emplace_back(h.query_start, h.query_end);
    }

    std::sort(intervals.begin(), intervals.end());

    size_t covered_bases = 0;
    size_t cur_start = intervals[0].first;
    size_t cur_end = intervals[0].second;

    for (size_t i = 1; i < intervals.size(); ++i) {
        if (intervals[i].first <= cur_end) {
            cur_end = std::max(cur_end, intervals[i].second);
        } else {
            covered_bases += (cur_end - cur_start);
            cur_start = intervals[i].first;
            cur_end = intervals[i].second;
        }
    }
    covered_bases += (cur_end - cur_start);

    return (static_cast<double>(covered_bases) * 100.0) / static_cast<double>(query_len);
}

namespace {

// Runs body(i) for i in [0, n_items) on up to n_workers threads.
//
// An exception escaping a std::jthread calls std::terminate, so each worker
// catches it, the remaining workers stop picking up new items, and the first
// exception is rethrown on the calling thread after all workers have joined.
template <typename Body>
void run_parallel(size_t n_items, size_t n_workers, Body&& body) {
    std::atomic<size_t> next{0};
    std::atomic<bool> failed{false};
    std::exception_ptr first_error;
    std::mutex error_mutex;

    {
        std::vector<std::jthread> workers;
        workers.reserve(n_workers);
        for (size_t t = 0; t < n_workers; ++t) {
            workers.emplace_back([&]() {
                while (!failed.load(std::memory_order_relaxed)) {
                    const size_t i = next.fetch_add(1, std::memory_order_relaxed);
                    if (i >= n_items) break;
                    try {
                        body(i);
                    } catch (...) {
                        std::lock_guard<std::mutex> lock(error_mutex);
                        if (!first_error) {
                            first_error = std::current_exception();
                        }
                        failed.store(true, std::memory_order_relaxed);
                        break;
                    }
                }
            });
        }
    } // all jthreads join here

    if (first_error) {
        std::rethrow_exception(first_error);
    }
}

// Raw ungapped score corresponding to params.gap_trigger_bits, computed as in
// NCBI BLAST+ (BlastInitialWordParametersUpdate): (bits * ln 2 + ln K) / lambda
// with the ungapped parameters, truncated to an integer.
int64_t gap_trigger_raw_score(const SearchParams& params) {
    const KarlinParams ungapped = get_karlin_params(params.scoring, AlignmentType::Ungapped);
    constexpr double ln2 = 0.693147180559945309417;
    return static_cast<int64_t>((params.gap_trigger_bits * ln2 + std::log(ungapped.K)) / ungapped.lambda);
}

// Single-strand gapped search given seed query and original query
std::vector<Hsp> run_strand_search(
    std::span<const uint8_t> seed_query,
    std::span<const uint8_t> orig_query,
    const Database& db,
    const WordIndex& index,
    const SearchParams& params,
    Strand strand,
    std::stop_token stop
) {
    ExtensionOptions ungapped_opts;
    ungapped_opts.scoring = params.scoring;
    ungapped_opts.x_dropoff = params.x_drop_ungapped;
    ungapped_opts.seeding.hit_rule = params.hit_rule;
    ungapped_opts.seeding.window_a = params.window_a;
    ungapped_opts.min_score = 0;

    GappedOptions gapped_opts;
    gapped_opts.scoring = params.scoring;
    gapped_opts.band_width = params.band_width;
    gapped_opts.flank = params.flank;
    gapped_opts.max_flank = params.max_flank;
    gapped_opts.max_expansions = params.max_expansions;
    gapped_opts.min_score = 0;
    gapped_opts.max_overlap_fraction = params.max_overlap_fraction;
    gapped_opts.max_dp_cells = params.max_dp_cells;

    const uint32_t k = index.k();
    const uint32_t eff_w = std::max(params.word_size, k);
    std::vector<Hsp> ungapped_hsps;

    // 2. Ungapped extension of one sorted batch of seed hits, using the
    // unmasked orig_query. Batches cover consecutive subject ranges, so
    // processing them in order is identical to processing all hits at once.
    auto extend_hits = [&](const std::vector<SeedHit>& hits) {
        const size_t num_hits = hits.size();
        size_t i = 0;
        while (i < num_hits) {
            throw_if_cancelled(stop);
            const uint32_t current_subj = hits[i].subj_idx;
            const int32_t current_diag = hits[i].diagonal;
            size_t j = i + 1;
            while (j < num_hits &&
                   hits[j].subj_idx == current_subj &&
                   hits[j].diagonal == current_diag) {
                ++j;
            }

            const size_t diag_end = j;
            std::span<const uint8_t> subject = db.sequence(current_subj);
            uint32_t furthest_q_end = 0;

            if (params.hit_rule == HitRule::SingleHit) {
                for (size_t idx = i; idx < diag_end; ++idx) {
                    const auto& hit = hits[idx];
                    if (hit.q_pos < furthest_q_end) {
                        continue;
                    }

                    if (eff_w > k) {
                        if (hit.q_pos + eff_w > orig_query.size() ||
                            hit.s_pos + eff_w > subject.size()) {
                            continue;
                        }
                        if (!std::equal(orig_query.data() + hit.q_pos,
                                        orig_query.data() + hit.q_pos + eff_w,
                                        subject.data() + hit.s_pos)) {
                            continue;
                        }
                    }

                    auto hsp_opt = extend_seed_ungapped(
                        orig_query,
                        subject,
                        hit.q_pos,
                        hit.s_pos,
                        eff_w,
                        params.scoring,
                        params.x_drop_ungapped,
                        strand
                    );

                    if (hsp_opt.has_value()) {
                        hsp_opt->subj_idx = current_subj;
                        furthest_q_end = std::max(furthest_q_end, static_cast<uint32_t>(hsp_opt->query_end));
                        ungapped_hsps.push_back(std::move(*hsp_opt));
                    }
                }
            } else { // HitRule::TwoHit
                for (size_t idx = i; idx < diag_end; ++idx) {
                    const auto& h1 = hits[idx];
                    if (h1.q_pos < furthest_q_end) {
                        continue;
                    }

                    if (eff_w > k) {
                        if (h1.q_pos + eff_w > orig_query.size() ||
                            h1.s_pos + eff_w > subject.size()) {
                            continue;
                        }
                        if (!std::equal(orig_query.data() + h1.q_pos,
                                        orig_query.data() + h1.q_pos + eff_w,
                                        subject.data() + h1.s_pos)) {
                            continue;
                        }
                    }

                    bool triggered = false;
                    for (size_t k_idx = idx + 1; k_idx < diag_end; ++k_idx) {
                        const auto& h2 = hits[k_idx];
                        if (h2.q_pos - h1.q_pos > params.window_a) {
                            break;
                        }
                        if (h2.q_pos >= h1.q_pos + eff_w) {
                            triggered = true;
                            break;
                        }
                    }

                    if (triggered) {
                        auto hsp_opt = extend_seed_ungapped(
                            orig_query,
                            subject,
                            h1.q_pos,
                            h1.s_pos,
                            eff_w,
                            params.scoring,
                            params.x_drop_ungapped,
                            strand
                        );

                        if (hsp_opt.has_value()) {
                            hsp_opt->subj_idx = current_subj;
                            furthest_q_end = std::max(furthest_q_end, static_cast<uint32_t>(hsp_opt->query_end));
                            ungapped_hsps.push_back(std::move(*hsp_opt));
                        }
                    }
                }
            }

            i = diag_end;
        }
    };

    // 1. Seed lookup using seed_query (possibly DUST-masked). The hit list is
    // materialised (16 bytes per hit) only up to params.max_seed_hits at a
    // time; larger hit sets are processed in batches of whole subjects.
    const uint64_t total_hits = count_seed_hits(seed_query, index);
    if (total_hits == 0) {
        return {};
    }
    if (params.max_seed_hits == 0 || total_hits <= params.max_seed_hits) {
        extend_hits(find_seed_hits(seed_query, db, index));
    } else {
        const std::vector<uint64_t> per_subject = count_seed_hits_per_subject(seed_query, db, index);
        uint32_t batch_begin = 0;
        uint64_t batch_hits = 0;
        auto flush = [&](uint32_t batch_end) {
            if (batch_hits > 0) {
                throw_if_cancelled(stop);
                extend_hits(find_seed_hits_in_subjects(seed_query, db, index, batch_begin, batch_end));
            }
            batch_begin = batch_end;
            batch_hits = 0;
        };
        for (uint32_t s = 0; s < per_subject.size(); ++s) {
            if (per_subject[s] > params.max_seed_hits) {
                throw std::runtime_error(
                    "Too many seed hits (" + std::to_string(per_subject[s]) + ") on subject '" +
                    std::string(db.id(s)) + "' (limit " + std::to_string(params.max_seed_hits) +
                    "). The query is likely low-complexity or repetitive: enable DUST masking or "
                    "rebuild the database with a max-occurrence limit (makedb --max-occ).");
            }
            if (batch_hits + per_subject[s] > params.max_seed_hits) {
                flush(s);
            }
            batch_hits += per_subject[s];
        }
        flush(static_cast<uint32_t>(per_subject.size()));
    }


    // 3. Gap trigger: as in NCBI BLAST+, only ungapped HSPs scoring at least
    // gap_trigger_bits (converted to a raw score with the ungapped
    // Karlin-Altschul parameters) are passed to gapped extension. The others
    // are not discarded: like BLAST+, they are reported as ungapped
    // alignments if they can pass the E-value threshold.
    std::vector<Hsp> below_trigger;
    if (params.gap_trigger_bits > 0.0) {
        const int64_t cutoff = gap_trigger_raw_score(params);
        const auto first_below = std::stable_partition(ungapped_hsps.begin(), ungapped_hsps.end(),
                                                       [cutoff](const Hsp& h) { return h.score >= cutoff; });

        // Most of these are chance word hits; only those that can reach the
        // E-value threshold are kept (scored as in step 5 of search()).
        const auto karlin = get_karlin_params(params.scoring, AlignmentType::Gapped);
        const uint64_t db_len = params.db_total_length_override.value_or(db.total_length());
        const size_t db_seqs = params.db_num_sequences_override.value_or(db.num_sequences());
        const auto eff = compute_effective_lengths(orig_query.size(), db_len, db_seqs, karlin);
        for (auto it = first_below; it != ungapped_hsps.end(); ++it) {
            if (compute_evalue(it->score, eff.m_eff, eff.n_eff, karlin) <= params.evalue_threshold) {
                below_trigger.push_back(std::move(*it));
            }
        }
        ungapped_hsps.erase(first_below, ungapped_hsps.end());
    }

    // 4. Gapped extension on unmasked orig_query
    auto hsps = extend_hsps_gapped(orig_query, db, ungapped_hsps, gapped_opts, stop);

    // 5. Ungapped HSPs below the trigger, unless they lie inside a gapped
    // alignment on the same subject, strand and diagonal band.
    const size_t num_gapped = hsps.size();
    for (const auto& u : below_trigger) {
        throw_if_cancelled(stop);
        const int64_t d_u = static_cast<int64_t>(u.subj_start) - static_cast<int64_t>(u.query_start);
        const bool contained = std::any_of(hsps.begin(), hsps.begin() + static_cast<std::ptrdiff_t>(num_gapped),
            [&](const Hsp& g) {
                const int64_t d_g = static_cast<int64_t>(g.subj_start) - static_cast<int64_t>(g.query_start);
                return g.subj_idx == u.subj_idx && g.strand == u.strand &&
                       u.query_start >= g.query_start && u.query_end <= g.query_end &&
                       u.subj_start >= g.subj_start && u.subj_end <= g.subj_end &&
                       std::abs(d_u - d_g) <= params.band_width;
            });
        if (contained) {
            continue;
        }
        Hsp h = gapless_alignment(orig_query, db.sequence(u.subj_idx), u, params.scoring);
        h.subj_idx = u.subj_idx;
        if (h.score > 0) {
            hsps.push_back(std::move(h));
        }
    }
    return hsps;
}

} // anonymous namespace

QueryResult search(
    const Database& db,
    const WordIndex& index,
    const SeqRecord& query_record,
    const SearchParams& params,
    ProgressCallback progress_cb,
    std::stop_token stop
) {
    params.validate();
    throw_if_cancelled(stop);
    if (params.word_size != 28 && params.word_size < index.k()) {
        // Seeds come from the index, so a smaller word size cannot be honoured;
        // it used to be raised to k silently.
        throw std::invalid_argument(
            "Word size " + std::to_string(params.word_size) + " is smaller than the database word size " +
            std::to_string(index.k()) + "; rebuild the database with makedb --word-size " +
            std::to_string(params.word_size) + " or use a word size >= " + std::to_string(index.k()));
    }

    if (progress_cb) {
        progress_cb(0.05, "encoding");
    }

    QueryResult result;
    result.query_id = query_record.id;
    result.query_description = query_record.description;
    result.query_length = query_record.codes.size();

    if (query_record.codes.size() < index.k() || db.empty() || index.empty()) {
        if (progress_cb) {
            progress_cb(1.00, "complete");
        }
        return result;
    }

    if (query_record.codes.size() > params.max_query_length) {
        throw std::invalid_argument("Query sequence length (" + std::to_string(query_record.codes.size()) +
                                   ") exceeds maximum allowed length (" + std::to_string(params.max_query_length) + ")");
    }

    // 1. Prepare query representations (with optional DUST complexity masking for seeding)
    std::vector<uint8_t> seed_query_plus;
    if (params.dust) {
        seed_query_plus = dust_mask(query_record.codes);
    } else {
        seed_query_plus = query_record.codes;
    }

    std::vector<Hsp> collected_hsps;
    const size_t q_len = query_record.codes.size();

    if (progress_cb) {
        progress_cb(0.15, "seeding");
    }

    // 2. Plus strand search
    if (params.strand == StrandOption::Both || params.strand == StrandOption::Plus) {
        auto plus_hsps = run_strand_search(seed_query_plus, query_record.codes, db, index, params, Strand::Plus, stop);
        collected_hsps.insert(collected_hsps.end(),
                             std::make_move_iterator(plus_hsps.begin()),
                             std::make_move_iterator(plus_hsps.end()));
    }

    if (progress_cb) {
        progress_cb(0.50, "gapped");
    }

    // 3. Minus strand search
    if (params.strand == StrandOption::Both || params.strand == StrandOption::Minus) {
        const auto seed_query_rc = reverse_complement(seed_query_plus);
        const auto orig_query_rc = reverse_complement(query_record.codes);

        auto minus_hsps = run_strand_search(seed_query_rc, orig_query_rc, db, index, params, Strand::Minus, stop);

        // Convert minus-strand HSP coordinates to standard original query coordinates
        for (auto& h : minus_hsps) {
            h.strand = Strand::Minus;
            const size_t rc_start = h.query_start;
            const size_t rc_end = h.query_end;
            h.query_start = q_len - rc_end;
            h.query_end = q_len - rc_start;
            orient_minus_strand_alignment(h);
            collected_hsps.push_back(std::move(h));
        }
    }

    if (progress_cb) {
        progress_cb(0.80, "stats");
    }

    // 4. Overlap removal across all candidate HSPs
    remove_overlapping_hsps(collected_hsps, params.max_overlap_fraction);

    // 5. Statistical scoring (bit score and E-value)
    const auto karlin_params = get_karlin_params(params.scoring, AlignmentType::Gapped);
    const uint64_t total_db_len = params.db_total_length_override.value_or(db.total_length());
    const size_t total_db_seqs = params.db_num_sequences_override.value_or(db.num_sequences());
    const auto eff = compute_effective_lengths(q_len, total_db_len, total_db_seqs, karlin_params);

    std::vector<Hsp> filtered_hsps;
    filtered_hsps.reserve(collected_hsps.size());

    for (auto& h : collected_hsps) {
        h.bit_score = compute_bit_score(h.score, karlin_params);
        h.evalue = compute_evalue(h.score, eff.m_eff, eff.n_eff, karlin_params);

        if (h.evalue <= params.evalue_threshold) {
            filtered_hsps.push_back(std::move(h));
        }
    }

    if (filtered_hsps.empty()) {
        if (progress_cb) {
            progress_cb(1.00, "complete");
        }
        return result;
    }

    // 6. Wide-window re-extension for qualifying HSPs
    // To bridge high-divergence valleys (e.g. 20% divergence indels/mutations) matching BLAST+
    // two-stage gapped extension (-xdrop_gap preliminary -> -xdrop_gap_final wide), re-extend
    // qualifying HSPs that do not span the full query in a wide window.
    //
    // HSPs are re-extended best first. An HSP lying inside an alignment that
    // was already re-extended on the same subject, strand and diagonal band is
    // skipped: its window would cover the same region and the result would be
    // removed as an overlap. Without this, a long alignment split into many
    // pieces by the first stage re-aligned every piece over a query-length
    // window, which made long queries quadratic.
    bool any_reextended = false;
    const auto orig_query_rc = reverse_complement(query_record.codes);

    // Coordinates on the strand's own query (reverse complement for Minus),
    // as used for the alignment.
    struct Region {
        size_t subj_idx;
        Strand strand;
        size_t qs, qe, ss, se;
        // Re-extended alignments only: diagonal (subject - query position) of
        // the alignment path at each query position qs..qe-1. Indels shift the
        // diagonal along a long alignment, so coverage is tested against the
        // path at the HSP's own position, not at the alignment start.
        std::vector<int32_t> path_diag;
    };
    const auto strand_region = [q_len](const Hsp& h) {
        Region r{h.subj_idx, h.strand, h.query_start, h.query_end, h.subj_start, h.subj_end, {}};
        if (h.strand == Strand::Minus) {
            r.qs = q_len - h.query_end;
            r.qe = q_len - h.query_start;
        }
        return r;
    };
    const auto aligned_region = [](const Hsp& h) {
        Region r{h.subj_idx, h.strand, h.query_start, h.query_end, h.subj_start, h.subj_end, {}};
        r.path_diag.reserve(h.query_end - h.query_start);
        int64_t q = static_cast<int64_t>(h.query_start);
        int64_t s = static_cast<int64_t>(h.subj_start);
        const std::string& qa = h.query_align.value_or(std::string{});
        const std::string& sa = h.subj_align.value_or(std::string{});
        for (size_t c = 0; c < qa.size() && c < sa.size(); ++c) {
            if (qa[c] != '-') {
                r.path_diag.push_back(static_cast<int32_t>(s - q));
                ++q;
            }
            if (sa[c] != '-') {
                ++s;
            }
        }
        return r;
    };
    std::vector<Region> reextended_regions;

    std::vector<size_t> order(filtered_hsps.size());
    for (size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return filtered_hsps[a].score > filtered_hsps[b].score;
    });

    for (const size_t idx : order) {
        auto& h = filtered_hsps[idx];
        throw_if_cancelled(stop);
        if (h.query_end - h.query_start < q_len) {
            const Region region = strand_region(h);
            const bool covered = std::any_of(reextended_regions.begin(), reextended_regions.end(),
                [&](const Region& acc) {
                    return acc.subj_idx == region.subj_idx && acc.strand == region.strand &&
                           region.qs >= acc.qs && region.qe <= acc.qe &&
                           region.ss >= acc.ss && region.se <= acc.se &&
                           region.qs - acc.qs < acc.path_diag.size() &&
                           std::abs((static_cast<int64_t>(region.ss) - static_cast<int64_t>(region.qs)) -
                                    acc.path_diag[region.qs - acc.qs]) <= params.band_width;
                });
            if (covered) {
                continue;
            }

            std::span<const uint8_t> q_span = (h.strand == Strand::Plus)
                ? std::span<const uint8_t>(query_record.codes)
                : std::span<const uint8_t>(orig_query_rc);
            std::span<const uint8_t> s_span = db.sequence(h.subj_idx);

            Hsp seed = h;
            seed.query_start = region.qs;
            seed.query_end = region.qe;

            GappedOptions wide_opts;
            wide_opts.scoring = params.scoring;
            wide_opts.band_width = params.band_width;
            wide_opts.flank = std::max(params.max_flank, static_cast<int32_t>(q_len));
            wide_opts.max_flank = wide_opts.flank;
            wide_opts.max_expansions = 0;
            wide_opts.max_dp_cells = params.max_dp_cells;
            wide_opts.adaptive_band = true;

            auto reext = align_gapped_banded(q_span, s_span, seed, wide_opts);
            if (reext.has_value() && reext->score > h.score) {
                const auto saved_subj_idx = h.subj_idx;
                h = std::move(*reext);
                h.subj_idx = saved_subj_idx;
                reextended_regions.push_back(aligned_region(h));
                if (h.strand == Strand::Minus) {
                    const size_t rc_start = h.query_start;
                    const size_t rc_end = h.query_end;
                    h.query_start = q_len - rc_end;
                    h.query_end = q_len - rc_start;
                    orient_minus_strand_alignment(h);
                }
                h.bit_score = compute_bit_score(h.score, karlin_params);
                h.evalue = compute_evalue(h.score, eff.m_eff, eff.n_eff, karlin_params);
                any_reextended = true;
            }
        }
    }

    if (any_reextended) {
        remove_overlapping_hsps(filtered_hsps, params.max_overlap_fraction);
    }

    // 6. Group HSPs by subject sequence index
    std::map<size_t, std::vector<Hsp>> subject_groups;
    for (auto& h : filtered_hsps) {
        subject_groups[h.subj_idx].push_back(std::move(h));
    }

    // 7. Build SubjectHit summaries
    result.hits.reserve(subject_groups.size());
    for (auto& [s_idx, s_hsps] : subject_groups) {
        // Sort HSPs within subject by score descending, then coordinates for deterministic tie-breaking
        std::sort(s_hsps.begin(), s_hsps.end(), [](const Hsp& a, const Hsp& b) {
            if (a.score != b.score) {
                return a.score > b.score;
            }
            if (a.query_start != b.query_start) {
                return a.query_start < b.query_start;
            }
            if (a.query_end != b.query_end) {
                return a.query_end < b.query_end;
            }
            if (a.subj_start != b.subj_start) {
                return a.subj_start < b.subj_start;
            }
            return a.subj_end < b.subj_end;
        });

        SubjectHit hit;
        hit.subj_idx = s_idx;
        hit.subj_id = std::string(db.id(s_idx));
        hit.subj_description = std::string(db.description(s_idx));
        hit.subj_length = db.seq_len(s_idx);
        hit.max_score = s_hsps.front().score;
        hit.best_bit_score = s_hsps.front().bit_score;
        hit.lowest_evalue = s_hsps.front().evalue;

        int64_t sum_score = 0;
        for (const auto& h : s_hsps) {
            sum_score += h.score;
            if (h.evalue < hit.lowest_evalue) {
                hit.lowest_evalue = h.evalue;
            }
            if (h.bit_score > hit.best_bit_score) {
                hit.best_bit_score = h.bit_score;
            }
        }
        hit.total_score = sum_score;

        const auto& best_hsp = s_hsps.front();
        const size_t align_len = best_hsp.query_align.has_value() ? best_hsp.query_align->size() : (best_hsp.query_end - best_hsp.query_start);
        hit.percent_identity = (align_len > 0) ? (static_cast<double>(best_hsp.identities) * 100.0 / static_cast<double>(align_len)) : 0.0;
        hit.query_coverage = query_coverage_percent(q_len, s_hsps);
        hit.hsps = std::move(s_hsps);

        result.hits.push_back(std::move(hit));
    }

    // 8. Sort subject hits by lowest E-value ascending, then best bit score descending, total score, and subject id
    std::sort(result.hits.begin(), result.hits.end(), [](const SubjectHit& a, const SubjectHit& b) {
        if (a.lowest_evalue != b.lowest_evalue) {
            return a.lowest_evalue < b.lowest_evalue;
        }
        if (a.best_bit_score != b.best_bit_score) {
            return a.best_bit_score > b.best_bit_score;
        }
        if (a.total_score != b.total_score) {
            return a.total_score > b.total_score;
        }
        return a.subj_id < b.subj_id;
    });

    // 9. Keep at most max_target_seqs
    if (result.hits.size() > params.max_target_seqs) {
        result.hits.resize(params.max_target_seqs);
    }

    if (progress_cb) {
        progress_cb(1.00, "complete");
    }

    return result;
}

QueryResult search(
    const DatabaseIndex& db_index,
    const SeqRecord& query_record,
    const SearchParams& params,
    ProgressCallback progress_cb,
    std::stop_token stop
) {
    if (!db_index.is_multi_volume()) {
        return search(db_index.database(), db_index.index(), query_record, params, progress_cb, stop);
    }

    const size_t V = db_index.num_volumes();
    if (V == 0) {
        return {};
    }

    SearchParams vol_params = params;
    vol_params.db_total_length_override = db_index.total_length();
    vol_params.db_num_sequences_override = db_index.num_sequences();

    const unsigned int hw = std::thread::hardware_concurrency();
    const size_t default_threads = (hw > 0 ? hw : 4);
    const size_t req_threads = (params.num_threads > 0 ? params.num_threads : default_threads);
    const size_t num_threads = std::clamp<size_t>(req_threads, 1, params.max_threads);

    std::vector<QueryResult> vol_results(V);

    if (num_threads == 1 || V == 1) {
        for (size_t v = 0; v < V; ++v) {
            vol_results[v] = search(db_index.volumes()[v].database(), db_index.volumes()[v].index(), query_record, vol_params, nullptr, stop);
            if (progress_cb) {
                progress_cb(static_cast<double>(v + 1) / static_cast<double>(V), "volume_search");
            }
        }
    } else {
        std::atomic<size_t> completed_vols{0};
        std::mutex progress_mutex;
        run_parallel(V, std::min(num_threads, V), [&](size_t v) {
            vol_results[v] = search(db_index.volumes()[v].database(), db_index.volumes()[v].index(), query_record, vol_params, nullptr, stop);
            const size_t done = completed_vols.fetch_add(1, std::memory_order_relaxed) + 1;
            if (progress_cb) {
                std::lock_guard<std::mutex> lock(progress_mutex);
                progress_cb(static_cast<double>(done) / static_cast<double>(V), "volume_search");
            }
        });
    }

    QueryResult merged;
    merged.query_id = query_record.id;
    merged.query_description = query_record.description;
    merged.query_length = query_record.codes.size();

    for (auto& vr : vol_results) {
        for (auto& hit : vr.hits) {
            merged.hits.push_back(std::move(hit));
        }
    }

    std::sort(merged.hits.begin(), merged.hits.end(), [](const SubjectHit& a, const SubjectHit& b) {
        if (a.lowest_evalue != b.lowest_evalue) {
            return a.lowest_evalue < b.lowest_evalue;
        }
        if (a.best_bit_score != b.best_bit_score) {
            return a.best_bit_score > b.best_bit_score;
        }
        if (a.total_score != b.total_score) {
            return a.total_score > b.total_score;
        }
        return a.subj_id < b.subj_id;
    });

    if (merged.hits.size() > params.max_target_seqs) {
        merged.hits.resize(params.max_target_seqs);
    }

    if (progress_cb) {
        progress_cb(1.00, "complete");
    }

    return merged;
}

namespace {

// Runs search_one(query, progress_cb) for every query, in parallel when more
// than one thread is configured. Shared by both search_all() overloads so that
// neither needs to copy the database.
template <typename SearchOne>
std::vector<QueryResult> search_all_impl(
    const std::vector<SeqRecord>& query_records,
    const SearchParams& params,
    const ProgressCallback& progress_cb,
    SearchOne&& search_one
) {
    const size_t n = query_records.size();
    if (n == 0) return {};
    if (n == 1) return {search_one(query_records[0], progress_cb)};

    const unsigned int hw = std::thread::hardware_concurrency();
    const size_t default_threads = (hw > 0 ? hw : 4);
    const size_t req_threads = (params.num_threads > 0 ? params.num_threads : default_threads);
    const size_t num_threads = std::clamp<size_t>(req_threads, 1, params.max_threads);

    std::vector<QueryResult> results(n);

    if (num_threads == 1) {
        for (size_t i = 0; i < n; ++i) {
            results[i] = search_one(query_records[i], nullptr);
            if (progress_cb) {
                progress_cb(static_cast<double>(i + 1) / static_cast<double>(n), "batch_search");
            }
        }
        if (progress_cb) {
            progress_cb(1.00, "complete");
        }
        return results;
    }

    std::atomic<size_t> completed_queries{0};
    std::mutex progress_mutex;

    run_parallel(n, std::min(num_threads, n), [&](size_t q_idx) {
        results[q_idx] = search_one(query_records[q_idx], nullptr);
        const size_t done = completed_queries.fetch_add(1, std::memory_order_relaxed) + 1;
        if (progress_cb) {
            std::lock_guard<std::mutex> lock(progress_mutex);
            progress_cb(static_cast<double>(done) / static_cast<double>(n), "batch_search");
        }
    });

    if (progress_cb) {
        progress_cb(1.0, "complete");
    }

    return results;
}

} // anonymous namespace

std::vector<QueryResult> search_all(
    const DatabaseIndex& db_index,
    const std::vector<SeqRecord>& query_records,
    const SearchParams& params,
    ProgressCallback progress_cb,
    std::stop_token stop
) {
    return search_all_impl(query_records, params, progress_cb,
        [&](const SeqRecord& query, ProgressCallback cb) {
            return search(db_index, query, params, std::move(cb), stop);
        });
}

std::vector<QueryResult> search_all(
    const Database& db,
    const WordIndex& index,
    const std::vector<SeqRecord>& query_records,
    const SearchParams& params,
    ProgressCallback progress_cb,
    std::stop_token stop
) {
    // Searches db/index in place; this overload used to copy both into a
    // temporary DatabaseIndex on every call.
    return search_all_impl(query_records, params, progress_cb,
        [&](const SeqRecord& query, ProgressCallback cb) {
            return search(db, index, query, params, std::move(cb), stop);
        });
}

} // namespace blastcpp

