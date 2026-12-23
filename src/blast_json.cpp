#include "blastcpp/blast_json.hpp"
#include "blastcpp/gapped.hpp"

#include <algorithm>
#include <string>

namespace blastcpp {

size_t count_gap_opens(std::string_view qseq, std::string_view hseq) {
    size_t opens = 0;
    bool in_q_gap = false;
    bool in_h_gap = false;
    for (size_t i = 0; i < qseq.size(); ++i) {
        if (qseq[i] == '-') {
            if (!in_q_gap) { ++opens; in_q_gap = true; }
        } else {
            in_q_gap = false;
        }
        if (hseq[i] == '-') {
            if (!in_h_gap) { ++opens; in_h_gap = true; }
        } else {
            in_h_gap = false;
        }
    }
    return opens;
}

Hsp parse_blast_json_hsp(const nlohmann::json& hsp_json) {
    Hsp hsp;
    hsp.score = hsp_json.value("score", static_cast<int64_t>(0));
    hsp.bit_score = hsp_json.value("bit_score", 0.0);
    hsp.evalue = hsp_json.value("evalue", 0.0);
    hsp.identities = hsp_json.value("identity", static_cast<size_t>(0));
    hsp.gaps = hsp_json.value("gaps", static_cast<size_t>(0));

    const size_t align_len = hsp_json.value("align_len", static_cast<size_t>(0));
    hsp.mismatches = (align_len >= hsp.identities + hsp.gaps) ? (align_len - hsp.identities - hsp.gaps) : 0;

    const size_t q_from = hsp_json.value("query_from", static_cast<size_t>(1));
    const size_t q_to = hsp_json.value("query_to", static_cast<size_t>(1));
    hsp.query_start = (q_from > 0) ? (q_from - 1) : 0;
    hsp.query_end = q_to;

    const size_t h_from = hsp_json.value("hit_from", static_cast<size_t>(1));
    const size_t h_to = hsp_json.value("hit_to", static_cast<size_t>(1));
    const std::string h_strand = hsp_json.value("hit_strand", "Plus");
    hsp.strand = (h_strand == "Minus" || h_strand == "minus" || h_from > h_to) ? Strand::Minus : Strand::Plus;
    const size_t s_lo = std::min(h_from, h_to);
    hsp.subj_start = (s_lo > 0) ? (s_lo - 1) : 0;
    hsp.subj_end = std::max(h_from, h_to);

    if (hsp_json.contains("qseq") && hsp_json["qseq"].is_string()) {
        hsp.query_align = hsp_json["qseq"].get<std::string>();
    }
    if (hsp_json.contains("hseq") && hsp_json["hseq"].is_string()) {
        hsp.subj_align = hsp_json["hseq"].get<std::string>();
    }
    if (hsp_json.contains("midline") && hsp_json["midline"].is_string()) {
        hsp.midline = hsp_json["midline"].get<std::string>();
    }

    if (hsp.query_align && hsp.subj_align && hsp.query_align->size() == hsp.subj_align->size()) {
        hsp.gap_opens = count_gap_opens(*hsp.query_align, *hsp.subj_align);
        hsp.cigar = build_cigar(*hsp.query_align, *hsp.subj_align);
    }
    return hsp;
}

} // namespace blastcpp
