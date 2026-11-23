#include "index.hpp"

#include "lift_fold.hpp"
#include <sdsl/simple_sds.hpp>
#include <gbwt/gbwt.h>
#include <gbwtgraph/gbwtgraph.h>
#include <gbwtgraph/gbz.h>
#include <handlegraph/util.hpp>
#include <algorithm>
#include <cctype>
#include <chrono>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <sys/mman.h>

// Translation and anchor building. Both are header-style translation units in
// their own namespaces, included so the command-line tools can use them alone.
#include "sequence_translation.cpp"
#include "sri_anchor_builder.cpp"

namespace {

using prof_clock = std::chrono::steady_clock;
inline double ms_since(const prof_clock::time_point& t0) {
    return std::chrono::duration<double, std::milli>(prof_clock::now() - t0).count();
}

/// One node of a GAF alignment and the part of the read aligned to it.
struct GafMapping {
    /// Graph node id.
    int64_t node_id = 0;
    /// True if the alignment visits the node on its reverse strand.
    bool is_reverse = false;
    /// Read offsets where the mapping begins and ends (end exclusive), on the
    /// forward strand of the read.
    size_t read_begin_offset = 0;
    size_t read_end_offset = 0;
    /// Offset within the node where the mapping starts.
    size_t node_offset_in_node = 0;
    /// Read bases that matched the node's sequence, from the cs:Z: string.
    /// Zero when the GAF has no cs tag; then the match count is unknown.
    size_t matched_bases = 0;
    /// Read bases aligned to the node, as a match or a mismatch. Inserted and
    /// soft-clipped bases are not counted.
    size_t aligned_bases = 0;
    /// Bases the mapping consumes on the node.
    size_t mapping_from_length = 0;
};

} // anonymous namespace

static constexpr int64_t MAX_INTERVAL_LENGTH = 10'000'000;

void Index::load(const std::string& gbz_path, const std::string& sri_path) {
    // Pinning pages in RAM (mlockall) avoids page-fault stalls during queries,
    // but mlockall(MCL_CURRENT | MCL_FUTURE) makes every later allocation fail
    // when RLIMIT_MEMLOCK (`ulimit -l`) is too small to lock the working set.
    // So pinning is opt-in: set PANINDEX_MLOCK=1 only after raising `ulimit -l`.
    // PANINDEX_NO_MLOCK turns it off again.
    if (std::getenv("PANINDEX_MLOCK") != nullptr &&
        std::getenv("PANINDEX_NO_MLOCK") == nullptr) {
        if (mlockall(MCL_CURRENT | MCL_FUTURE) != 0) {
            std::perror("[Index::load] mlockall failed; continuing without pinning");
        }
    }

    // Per-step progress logs so a bad_alloc identifies which file failed.
    // Silence by setting PANINDEX_QUIET_LOAD=1.
    const bool verbose = (std::getenv("PANINDEX_QUIET_LOAD") == nullptr);
    auto log_step = [&](const char* msg) {
        if (verbose) std::cerr << "[Index::load] " << msg << std::endl;
    };

    if (sri_path.empty()) {
        throw std::runtime_error("Index::load needs a SequenceLocate index (.sri)");
    }

    // 1. GBZ (GBWT + GBWTGraph)
    log_step(("[1/3] GBZ: " + gbz_path).c_str());
    gbz_ = std::make_unique<gbwtgraph::GBZ>();
    sdsl::simple_sds::load_from(*gbz_, gbz_path);
    log_step("[1/3]   loaded");

    // 2. SequenceLocate. setGBWT() is required after load.
    {
        log_step(("[2/3] SequenceLocate: " + sri_path).c_str());
        std::ifstream sin(sri_path, std::ios::binary);
        if (!sin) throw std::runtime_error("Cannot open SequenceLocate: " + sri_path);
        sri_ = std::make_unique<gbwt::SequenceLocate>();
        sri_->load(sin);
        const gbwtgraph::GBWTGraph* graph = &gbz_->graph;
        sri_->setGBWT(gbz_->index,
            [graph](gbwt::node_type node) -> gbwt::size_type {
                return graph->get_length(gbwtgraph::GBWTGraph::node_to_handle(node));
            });
        // The .sri carries no checksum, and a mismatched pair would silently
        // give plausible-looking wrong coordinates.
        if (sri_->sequence_length.size() != gbz_->index.sequences() || sri_->size() == 0) {
            throw std::runtime_error(
                "SequenceLocate does not match this GBZ (" +
                std::to_string(sri_->sequence_length.size()) + " vs " +
                std::to_string(gbz_->index.sequences()) + " sequences)");
        }
        path_catalog_ = std::make_shared<const seqtrans::PathCatalog>(gbz_->index.metadata);
        log_step("[2/3]   loaded");
    }

    // 3. Haplotype names. Deriving them walks every GBWT path, which is far
    //    too slow to repeat per query.
    log_step("[3/3] caching haplotype names ...");
    {
        const gbwt::GBWT& gi = gbz_->index;
        if (gi.hasMetadata() && gi.metadata.hasPathNames() &&
            gi.metadata.hasSampleNames()) {
            const gbwt::Metadata& meta = gi.metadata;
            std::unordered_set<std::string> seen;
            for (size_t p = 0; p < meta.paths(); ++p) {
                gbwt::PathName pn = meta.path(p);
                std::string h = meta.sample(pn.sample) + "#" + std::to_string(pn.phase);
                if (seen.insert(h).second) haplotype_names_.push_back(std::move(h));
            }
            std::sort(haplotype_names_.begin(), haplotype_names_.end());
        }
    }
    log_step(("[3/3]   " + std::to_string(haplotype_names_.size()) +
              " haplotypes cached").c_str());

    loaded_ = true;
    log_step("[done] all indexes loaded");
}

// ── GAF parsing helpers ──────────────────────────────────────────────────

namespace {

/// Tab-split helper that preserves empty fields.
std::vector<std::string> split_tabs_strict(const std::string& s) {
    std::vector<std::string> out;
    size_t start = 0;
    for (size_t i = 0; i <= s.size(); ++i) {
        if (i == s.size() || s[i] == '\t') {
            out.push_back(s.substr(start, i - start));
            start = i + 1;
        }
    }
    return out;
}

/// Parse the GAF path field (e.g. ">1>2<3>4") into (node_id, is_reverse) pairs.
/// Throws on malformed input. Returns empty vector for "*" (missing path).
std::vector<std::pair<int64_t, bool>>
parse_gaf_path_field(const std::string& path_str) {
    std::vector<std::pair<int64_t, bool>> result;
    if (path_str == "*" || path_str.empty()) return result;
    size_t i = 0;
    while (i < path_str.size()) {
        char c = path_str[i];
        if (c != '>' && c != '<') {
            // Stable-path form ("chr1:100-200" etc.) — not what giraffe emits.
            // Return empty so caller falls back to "no nodes" handling.
            return {};
        }
        bool is_rev = (c == '<');
        ++i;
        size_t j = i;
        while (j < path_str.size() &&
               path_str[j] != '>' && path_str[j] != '<') {
            ++j;
        }
        if (j == i) {
            throw std::runtime_error("Empty node id in GAF path: " + path_str);
        }
        std::string token = path_str.substr(i, j - i);
        // Reject stable-path step format ("name:start-end") — we only handle
        // segment IDs (positive integers) at this layer.
        if (token.find(':') != std::string::npos) return {};
        int64_t nid = std::stoll(token);
        result.emplace_back(nid, is_rev);
        i = j;
    }
    return result;
}

/// Parse a cg:Z: CIGAR string ("5M2D3I4M") into (op, len) pairs.
std::vector<std::pair<char, size_t>> parse_cg_cigar(const std::string& cg) {
    std::vector<std::pair<char, size_t>> ops;
    size_t i = 0;
    while (i < cg.size()) {
        size_t j = i;
        while (j < cg.size() && std::isdigit(static_cast<unsigned char>(cg[j]))) ++j;
        if (j == i || j >= cg.size()) break;
        size_t len = std::stoull(cg.substr(i, j - i));
        char op = cg[j];
        ops.emplace_back(op, len);
        i = j + 1;
    }
    return ops;
}

/// Parse a cs:Z: difference string into (op, len) pairs in CIGAR form, using
/// '=' for matches and 'X' for mismatches, so one walk reads both cs and cg.
/// cs is what vg emits (alignment_to_gaf defaults cs_cigar=true).
///
///   :42     42 matching bases        -> ('=', 42)
///   *ac     mismatch, ref a, query c -> ('X', 1)
///   +ACGT   inserted in the query    -> ('I', 4)
///   -ACGT   deleted from the query   -> ('D', 4)
std::vector<std::pair<char, size_t>> parse_cs_cigar(const std::string& cs) {
    std::vector<std::pair<char, size_t>> ops;
    size_t i = 0;
    while (i < cs.size()) {
        const char tok = cs[i++];
        if (tok == ':') {
            size_t j = i;
            while (j < cs.size() && std::isdigit(static_cast<unsigned char>(cs[j]))) ++j;
            if (j == i) break;
            ops.emplace_back('=', std::stoull(cs.substr(i, j - i)));
            i = j;
        } else if (tok == '*') {
            // Exactly two bases: reference then query.
            if (i + 2 > cs.size()) break;
            ops.emplace_back('X', 1);
            i += 2;
        } else if (tok == '+' || tok == '-') {
            size_t j = i;
            while (j < cs.size() && std::isalpha(static_cast<unsigned char>(cs[j]))) ++j;
            if (j == i) break;
            ops.emplace_back(tok == '+' ? 'I' : 'D', j - i);
            i = j;
        } else {
            break;   // unrecognised: stop rather than misattribute
        }
    }
    return ops;
}

/// Convert a GAF line into per-node GafMappings using the path field
/// and (preferred) the cg:Z: CIGAR. Falls back to proportional distribution
/// of the query interval across node lengths when CIGAR is missing.
///
/// On any parse failure returns an empty vector; caller can detect this and
/// return status="parse_error".
std::vector<GafMapping>
gaf_to_source_mappings(const std::string& gaf_str,
                       const gbwtgraph::GBWTGraph& graph) {
    auto fields = split_tabs_strict(gaf_str);
    if (fields.size() < 12) return {};

    // Required numeric fields (return empty on malformed input).
    size_t query_start, query_end, path_start, path_end_field;
    try {
        query_start     = std::stoull(fields[2]);
        query_end       = std::stoull(fields[3]);
        path_start      = std::stoull(fields[7]);
        path_end_field  = std::stoull(fields[8]);
    } catch (const std::exception&) {
        return {};
    }
    (void) query_end;
    (void) path_end_field;

    const std::string& path_str = fields[5];
    std::vector<std::pair<int64_t, bool>> path_nodes;
    try {
        path_nodes = parse_gaf_path_field(path_str);
    } catch (const std::exception&) {
        return {};
    }
    if (path_nodes.empty()) return {};

    // Look up node lengths in the graph (returns 0 if node is missing).
    std::vector<size_t> node_lengths;
    node_lengths.reserve(path_nodes.size());
    for (const auto& [nid, is_rev] : path_nodes) {
        if (!graph.has_node(static_cast<handlegraph::nid_t>(nid))) {
            return {};
        }
        auto handle = graph.get_handle(
            static_cast<handlegraph::nid_t>(nid), is_rev);
        node_lengths.push_back(graph.get_length(handle));
    }

    // Find the alignment string among the optional fields. vg emits cs:Z:, so
    // that is checked first.
    std::string cg_str, cs_str;
    for (size_t k = 12; k < fields.size(); ++k) {
        if (cs_str.empty() && fields[k].size() > 5 &&
            fields[k].compare(0, 5, "cs:Z:") == 0) {
            cs_str = fields[k].substr(5);
        } else if (cg_str.empty() && fields[k].size() > 5 &&
                   fields[k].compare(0, 5, "cg:Z:") == 0) {
            cg_str = fields[k].substr(5);
        }
    }

    std::vector<GafMapping> result;
    result.reserve(path_nodes.size());

    if (!cs_str.empty() || !cg_str.empty()) {
        // ── CIGAR-driven walk ─────────────────────────────────────────────
        // cs carries '=' / 'X' so matches are countable; cg's 'M' is not.
        const bool have_matches = !cs_str.empty();
        auto cigar_ops = have_matches ? parse_cs_cigar(cs_str)
                                      : parse_cg_cigar(cg_str);

        size_t query_pos = query_start;
        size_t path_pos  = path_start;            // absolute path position
        size_t cigar_i   = 0;
        size_t cigar_rem = cigar_ops.empty() ? 0 : cigar_ops[0].second;
        size_t path_node_start = 0;               // path offset at start of current node

        for (size_t ni = 0; ni < path_nodes.size(); ++ni) {
            const auto& [nid, is_rev] = path_nodes[ni];
            size_t nlen = node_lengths[ni];
            size_t path_node_end = path_node_start + nlen;

            // Skip nodes the alignment hasn't reached yet (rare with proper GAF).
            if (path_node_end <= path_pos) {
                path_node_start = path_node_end;
                continue;
            }

            size_t node_offset = (path_pos >= path_node_start)
                                 ? (path_pos - path_node_start) : 0;
            size_t read_begin = query_pos;
            size_t path_at_node_start = path_pos;
            size_t node_matched = 0;
            size_t node_aligned = 0;

            // Walk CIGAR until we exhaust this node or run out of ops.
            while (path_pos < path_node_end && cigar_i < cigar_ops.size()) {
                char op = cigar_ops[cigar_i].first;
                bool consumes_path  = (op == 'M' || op == '=' || op == 'X'
                                       || op == 'D' || op == 'N');
                bool consumes_query = (op == 'M' || op == '=' || op == 'X'
                                       || op == 'I' || op == 'S');

                size_t steps;
                if (consumes_path) {
                    size_t path_left_in_node = path_node_end - path_pos;
                    steps = std::min(cigar_rem, path_left_in_node);
                } else {
                    // I / S / H / P — consume the rest of the op without
                    // advancing path. Attribute to this node.
                    steps = cigar_rem;
                }

                if (op == '=') node_matched += steps;
                if (consumes_path && consumes_query) node_aligned += steps;
                if (consumes_path)  path_pos  += steps;
                if (consumes_query) query_pos += steps;

                cigar_rem -= steps;
                if (cigar_rem == 0) {
                    ++cigar_i;
                    if (cigar_i < cigar_ops.size()) {
                        cigar_rem = cigar_ops[cigar_i].second;
                    }
                }
            }

            GafMapping sm;
            sm.node_id = nid;
            sm.is_reverse = is_rev;
            sm.read_begin_offset = read_begin;
            sm.read_end_offset = query_pos;
            sm.node_offset_in_node = node_offset;
            sm.mapping_from_length = path_pos - path_at_node_start;
            sm.matched_bases = have_matches ? node_matched : 0;
            sm.aligned_bases = node_aligned;
            result.push_back(sm);

            path_node_start = path_node_end;
        }
    } else {
        // ── No CIGAR: distribute the query range proportionally to path coverage.
        size_t path_node_start = 0;
        size_t total_path_len = 0;
        for (size_t l : node_lengths) total_path_len += l;
        if (path_end_field == 0) path_end_field = total_path_len;
        size_t covered_total = (path_end_field > path_start)
                               ? (path_end_field - path_start) : 0;
        size_t query_total = (query_end > query_start)
                             ? (query_end - query_start) : 0;

        for (size_t ni = 0; ni < path_nodes.size(); ++ni) {
            const auto& [nid, is_rev] = path_nodes[ni];
            size_t nlen = node_lengths[ni];
            size_t node_end = path_node_start + nlen;

            if (node_end <= path_start || path_node_start >= path_end_field) {
                path_node_start = node_end;
                continue;
            }
            size_t cov_start = std::max(path_node_start, path_start);
            size_t cov_end   = std::min(node_end, path_end_field);
            size_t cov_len   = cov_end - cov_start;

            size_t read_b, read_e;
            if (covered_total > 0) {
                read_b = query_start + (cov_start - path_start) * query_total / covered_total;
                read_e = query_start + (cov_end   - path_start) * query_total / covered_total;
            } else {
                read_b = query_start;
                read_e = query_start;
            }

            GafMapping sm;
            sm.node_id = nid;
            sm.is_reverse = is_rev;
            sm.read_begin_offset = read_b;
            sm.read_end_offset = read_e;
            sm.node_offset_in_node = cov_start - path_node_start;
            sm.mapping_from_length = cov_len;
            sm.aligned_bases = read_e - read_b;
            result.push_back(sm);

            path_node_start = node_end;
        }
    }

    return result;
}

} // anonymous namespace

std::vector<HaplotypeCoverage>
Index::translatable_haplotypes_scored(const std::string& src_haplotype,
                                      int64_t start, int64_t end,
                                      double min_coverage,
                                      size_t max_nodes) const {
    if (!loaded_)
        throw std::runtime_error("Index::translatable_haplotypes_scored called before load()");
    std::vector<HaplotypeCoverage> out;
    if (start < 0 || end < 0 || start > end) {
        throw std::invalid_argument("Invalid interval [" +
            std::to_string(start) + ", " + std::to_string(end) + "]");
    }
    if (end - start > MAX_INTERVAL_LENGTH) {
        throw std::invalid_argument(
            "Interval length " + std::to_string(end - start) +
            " exceeds maximum of " + std::to_string(MAX_INTERVAL_LENGTH) + " bases");
    }

    seqtrans::Translator tr(*gbz_, *sri_, path_catalog_.get());
    seqtrans::Stats st;
    std::vector<gbwt::node_type> nodes = tr.source_nodes(
        src_haplotype, static_cast<size_t>(start), static_cast<size_t>(end), st);
    if (nodes.empty()) {
        // Throw only when the name is unknown. A valid contig whose path has no
        // fragment over this interval (a centromere gap, say) returns an empty
        // list.
        if (tr.resolve(src_haplotype).empty()) {
            throw std::invalid_argument(
                "No paths found for source haplotype: " + src_haplotype);
        }
        return out;
    }

    // Subsampling trades precision for speed on wide intervals; a sampled node
    // stands for its whole stride.
    size_t stride = 1;
    if (max_nodes > 0 && nodes.size() > max_nodes) {
        stride = (nodes.size() + max_nodes - 1) / max_nodes;
    }

    const gbwt::GBWT& gbwt_index = gbz_->index;
    const gbwtgraph::GBWTGraph& graph = gbz_->graph;
    const bool have_meta = gbwt_index.hasMetadata() &&
                           gbwt_index.metadata.hasPathNames() &&
                           gbwt_index.metadata.hasSampleNames();

    std::unordered_map<size_t, std::string> pid_to_hap;
    std::unordered_map<std::string, uint64_t> covered;
    std::unordered_set<std::string> here;
    uint64_t total_bp = 0;

    for (size_t i = 0; i < nodes.size(); i += stride) {
        const gbwt::node_type node = nodes[i];
        const uint64_t node_bp = static_cast<uint64_t>(
            graph.get_length(gbwtgraph::GBWTGraph::node_to_handle(node)));
        if (node_bp == 0) continue;
        const uint64_t bp = node_bp * stride;
        total_bp += bp;

        here.clear();
        for (gbwt::size_type v : sri_->decompressSA(node)) {
            const size_t pid = static_cast<size_t>(sri_->seqId(v)) / 2;
            auto it = pid_to_hap.find(pid);
            if (it == pid_to_hap.end()) {
                std::string hn;
                if (have_meta && pid < gbwt_index.metadata.paths()) {
                    gbwt::PathName pn = gbwt_index.metadata.path(pid);
                    hn = gbwt_index.metadata.sample(pn.sample) + "#" +
                         std::to_string(pn.phase);
                } else {
                    hn = "path_" + std::to_string(pid);
                }
                it = pid_to_hap.emplace(pid, std::move(hn)).first;
            }
            here.insert(it->second);
        }
        for (const std::string& h : here) covered[h] += bp;
    }

    if (total_bp == 0) return out;
    out.reserve(covered.size());
    for (const auto& kv : covered) {
        double pct = 100.0 * static_cast<double>(kv.second) /
                             static_cast<double>(total_bp);
        if (pct > 100.0) pct = 100.0;        // stride rounding
        if (pct < min_coverage) continue;
        HaplotypeCoverage hc;
        hc.haplotype = kv.first;
        hc.covered_bp = kv.second;
        hc.coverage = pct;
        out.push_back(std::move(hc));
    }
    std::sort(out.begin(), out.end(),
              [](const HaplotypeCoverage& a, const HaplotypeCoverage& b) {
                  if (a.covered_bp != b.covered_bp) return a.covered_bp > b.covered_bp;
                  return a.haplotype < b.haplotype;
              });
    return out;
}

TranslationRun
Index::translate_checked(const std::string& src_haplotype,
                         int64_t start, int64_t end,
                         const std::string& tgt_haplotype,
                         double /*timeout_ms*/) const {
    TranslationRun run;
    const auto t0 = std::chrono::steady_clock::now();
    run.intervals = translate(src_haplotype, start, end, tgt_haplotype);
    run.elapsed_ms = std::chrono::duration<double, std::milli>(
        std::chrono::steady_clock::now() - t0).count();
    return run;
}

/// Emits one record per covered base: .start = source offset,
/// .end = target offset.
std::vector<TranslatedInterval>
Index::translate(const std::string& src_haplotype,
                 int64_t start, int64_t end,
                 const std::string& tgt_haplotype) const {
    if (!loaded_)
        throw std::runtime_error("Index::translate called before load()");
    std::vector<TranslatedInterval> out;
    if (start < 0 || end <= start) return out;

    seqtrans::Translator tr(*gbz_, *sri_, path_catalog_.get());
    std::vector<gbwt::size_type> tgt_ids = tr.resolve(tgt_haplotype);
    if (tgt_ids.empty()) return out;

    seqtrans::Stats st;
    std::vector<seqtrans::Block> blocks = tr.translate(
        src_haplotype, static_cast<size_t>(start), static_cast<size_t>(end),
        tgt_ids, st, seqtrans::Mode::WALK);

    for (const seqtrans::Block& b : blocks) {
        const size_t span = b.src_end - b.src_start;
        for (size_t i = 0; i < span; i++) {
            TranslatedInterval ti;
            ti.haplotype      = b.target_contig;
            ti.target_path_id = static_cast<int64_t>(b.tgt_path_id);
            ti.start = static_cast<int64_t>(b.src_start + i);
            ti.end   = (b.strand == '+')
                     ? static_cast<int64_t>(b.tgt_start + i)
                     : static_cast<int64_t>(b.tgt_end - 1 - i);
            ti.strand = b.strand;
            out.push_back(ti);
        }
    }
    return out;
}

std::vector<HaplotypeCoverage>
Index::haplotype_coverage(const std::string& gaf_str, double min_coverage,
                          bool include_zero) const {
    if (!loaded_) {
        throw std::runtime_error("Index::haplotype_coverage called before load()");
    }

    std::vector<HaplotypeCoverage> out;
    auto mappings = gaf_to_source_mappings(gaf_str, gbz_->graph);
    if (mappings.empty()) return out;

    // The scores are shares of the whole read. Its length is the second GAF
    // column.
    uint64_t read_length = 0;
    try {
        read_length = std::stoull(split_tabs_strict(gaf_str)[1]);
    } catch (const std::exception&) {
        return out;
    }
    if (read_length == 0) return out;

    const gbwt::GBWT& gbwt_index = gbz_->index;
    const bool have_names = gbwt_index.hasMetadata() &&
                            gbwt_index.metadata.hasPathNames() &&
                            gbwt_index.metadata.hasSampleNames();

    // GBWT path id -> two-field haplotype name, resolved lazily: an alignment
    // touches only a small number of paths, so this avoids walking all of them.
    std::unordered_map<size_t, std::string> pid_to_hap;
    std::unordered_map<std::string, uint64_t> covered;
    std::unordered_map<std::string, uint64_t> matched;
    // Matches are knowable only when the GAF carried cs:Z:. One mapping with a
    // non-zero count proves the string was there; without it, identity is
    // unknown rather than zero.
    bool any_matches = false;
    std::unordered_set<std::string> here;
    uint64_t aligned_bp = 0;

    // The GBWT paths that visit a node.
    std::vector<size_t> node_pids;
    auto pids_at_node = [&](gbwt::node_type node) {
        node_pids.clear();
        for (gbwt::size_type v : sri_->decompressSA(node))
            node_pids.push_back(static_cast<size_t>(sri_->seqId(v)) / 2);
    };

    for (const GafMapping& m : mappings) {
        // Only bases aligned to the node count. Inserted and soft-clipped
        // bases are on no haplotype.
        const uint64_t bp = m.aligned_bases;
        if (bp == 0) continue;
        aligned_bp += bp;
        if (m.matched_bases > 0) any_matches = true;

        // Which haplotypes visit this node? Count a haplotype once per node even
        // if it visits repeatedly, and accept either orientation so that
        // reverse-strand alignments (and inversions) still score.
        here.clear();
        for (int flip = 0; flip < 2; ++flip) {
            const bool is_rev = (flip == 0) ? m.is_reverse : !m.is_reverse;
            gbwt::node_type node = gbwt::Node::encode(m.node_id, is_rev);
            pids_at_node(node);
            for (const size_t pid : node_pids) {
                auto it = pid_to_hap.find(pid);
                if (it == pid_to_hap.end()) {
                    std::string name;
                    if (have_names && pid < gbwt_index.metadata.paths()) {
                        gbwt::PathName pn = gbwt_index.metadata.path(pid);
                        name = gbwt_index.metadata.sample(pn.sample) + "#" +
                               std::to_string(pn.phase);
                    } else {
                        name = "path_" + std::to_string(pid);
                    }
                    it = pid_to_hap.emplace(pid, std::move(name)).first;
                }
                here.insert(it->second);
            }
        }
        for (const std::string& h : here) {
            covered[h] += bp;
            // Same loop, same decompressSA result: identity for every haplotype
            // costs nothing beyond the coverage pass already being made.
            matched[h] += m.matched_bases;
        }
    }

    if (aligned_bp == 0) return out;

    // Optionally round the list out to every haplotype in the graph, so callers
    // that want a complete ranked table see non-overlapping ones as an explicit
    // 0 rather than as a silent absence.
    if (include_zero && min_coverage <= 0.0) {
        for (const std::string& name : get_haplotype_names()) {
            covered.emplace(name, 0);   // no-op where already scored
        }
    }

    out.reserve(covered.size());
    for (const auto& kv : covered) {
        const double pct = 100.0 * static_cast<double>(kv.second) /
                                   static_cast<double>(read_length);
        if (pct < min_coverage) continue;
        HaplotypeCoverage hc;
        hc.haplotype = kv.first;
        hc.covered_bp = kv.second;
        hc.coverage = pct;
        if (any_matches) {
            auto mit = matched.find(kv.first);
            hc.matched_bp = (mit == matched.end()) ? 0 : mit->second;
            hc.identity = 100.0 * static_cast<double>(hc.matched_bp) /
                                  static_cast<double>(read_length);
            hc.has_identity = true;
        }
        out.push_back(std::move(hc));
    }
    // Rank by identity when it is available: it is the number that answers
    // "how well does this haplotype match", where coverage only answers
    // "how much of the read is present at all".
    std::sort(out.begin(), out.end(),
              [](const HaplotypeCoverage& a, const HaplotypeCoverage& b) {
                  if (a.has_identity && b.has_identity && a.matched_bp != b.matched_bp)
                      return a.matched_bp > b.matched_bp;
                  if (a.covered_bp != b.covered_bp) return a.covered_bp > b.covered_bp;
                  return a.haplotype < b.haplotype;   // stable, deterministic order
              });
    return out;
}

struct Index::LiftGroup {
    std::string contig;
    std::vector<liftfold::Run> runs;
};

namespace {

/// A block's correspondences as a run, the way translate() expands them.
liftfold::Run block_run(size_t s0, size_t s1, size_t t0, size_t t1, char strand) {
    liftfold::Run r;
    r.s0 = static_cast<int64_t>(s0);
    r.n = static_cast<int64_t>(s1 - s0);
    r.d = strand == '-' ? -1 : 1;
    r.t0 = strand == '-' ? static_cast<int64_t>(t1) - 1 : static_cast<int64_t>(t0);
    return r;
}

/// From this many targets, one SCAN pass beats a WALK per target.
constexpr size_t LIFT_SCAN_MIN_TARGETS = 8;

/// Fold each group and sort the pieces the way the API always has.
std::vector<LiftPiece> fold_groups(std::vector<Index::LiftGroup>& groups, bool blocks) {
    std::vector<LiftPiece> out;
    for (auto& g : groups) {
        for (const liftfold::Piece& p : liftfold::fold(std::move(g.runs),
                 blocks ? liftfold::Kind::BLOCKS : liftfold::Kind::INTERVALS)) {
            out.push_back({g.contig, p.source_start, p.source_end,
                           p.target_start, p.target_end, p.strand});
        }
    }
    std::stable_sort(out.begin(), out.end(), [blocks](const LiftPiece& a, const LiftPiece& b) {
        if (a.haplotype != b.haplotype) return a.haplotype < b.haplotype;
        if (blocks) return a.source_start < b.source_start;
        return a.target_start != b.target_start ? a.target_start < b.target_start
                                                : a.target_end < b.target_end;
    });
    return out;
}

}  // namespace

std::vector<std::vector<Index::LiftGroup>>
Index::lift_groups(const std::string& src_haplotype, int64_t start, int64_t end,
                   const std::vector<std::string>& targets, double timeout_ms,
                   std::vector<std::string>& timed_out) const {
    if (!loaded_) throw std::runtime_error("Index::lift called before load()");
    if (start < 0 || end < start) {
        throw std::invalid_argument("Invalid interval [" + std::to_string(start) +
                                    ", " + std::to_string(end) + "]");
    }
    if (end - start > MAX_INTERVAL_LENGTH) {
        throw std::invalid_argument("Interval length " + std::to_string(end - start) +
            " exceeds maximum of " + std::to_string(MAX_INTERVAL_LENGTH) + " bases");
    }
    std::vector<std::vector<LiftGroup>> out(targets.size());

    seqtrans::Translator tr(*gbz_, *sri_, path_catalog_.get());
    seqtrans::Stats st;
    if (targets.size() < LIFT_SCAN_MIN_TARGETS) {
        for (size_t i = 0; i < targets.size(); i++) {
            std::vector<gbwt::size_type> ids = tr.resolve(targets[i]);
            if (ids.empty()) continue;
            std::unordered_map<size_t, size_t> slot;
            for (const seqtrans::Block& b : tr.translate(src_haplotype,
                     static_cast<size_t>(start), static_cast<size_t>(end), ids, st,
                     seqtrans::Mode::WALK)) {
                auto it = slot.emplace(b.tgt_path_id, out[i].size()).first;
                if (it->second == out[i].size()) out[i].push_back({b.target_contig, {}});
                out[i][it->second].runs.push_back(
                    block_run(b.src_start, b.src_end, b.tgt_start, b.tgt_end, b.strand));
            }
        }
        return out;
    }

    // One pass for every target: which targets want each path.
    const size_t npaths = gbz_->index.metadata.paths();
    std::vector<char> want(npaths, 0);
    std::vector<int32_t> owner(npaths, -1);
    std::unordered_map<gbwt::size_type, std::vector<size_t>> more_owners;
    for (size_t i = 0; i < targets.size(); i++) {
        for (gbwt::size_type pid : tr.resolve(targets[i])) {
            want[pid] = 1;
            if (owner[pid] < 0) owner[pid] = static_cast<int32_t>(i);
            else if (static_cast<size_t>(owner[pid]) != i) more_owners[pid].push_back(i);
        }
    }
    std::chrono::steady_clock::time_point deadline{};
    if (timeout_ms > 0) {
        deadline = std::chrono::steady_clock::now() + std::chrono::microseconds(
            static_cast<int64_t>(timeout_ms * 1000.0 * targets.size()));
    }
    bool expired = false;
    auto groups = tr.scan(src_haplotype, static_cast<size_t>(start),
                          static_cast<size_t>(end), want, st, deadline, &expired);
    if (expired) timed_out = targets;
    for (const auto& g : groups) {
        const gbwt::size_type pid = g.front().pid;
        LiftGroup lg{path_catalog_->contigs[path_catalog_->contig[pid]], {}};
        lg.runs.reserve(g.size());
        for (const seqtrans::PathBlock& b : g) {
            lg.runs.push_back(block_run(b.src_start, b.src_end, b.tgt_start, b.tgt_end, b.strand));
        }
        auto extra = more_owners.find(pid);
        if (extra != more_owners.end()) {
            for (size_t i : extra->second) out[i].push_back(lg);
        }
        out[static_cast<size_t>(owner[pid])].push_back(std::move(lg));
    }
    return out;
}

LiftRun Index::lift(const std::string& src_haplotype, int64_t start, int64_t end,
                    const std::vector<std::string>& targets, bool blocks,
                    double timeout_ms) const {
    LiftRun run;
    for (auto& groups : lift_groups(src_haplotype, start, end, targets, timeout_ms, run.timed_out)) {
        std::vector<LiftPiece> pieces = fold_groups(groups, blocks);
        run.pieces.insert(run.pieces.end(), pieces.begin(), pieces.end());
    }
    return run;
}

std::vector<LiftSummary>
Index::lift_summary(const std::string& src_haplotype, int64_t start, int64_t end,
                    const std::vector<std::string>& targets, double timeout_ms,
                    bool* timed_out) const {
    std::vector<std::string> expired;
    auto per_target = lift_groups(src_haplotype, start, end, targets, timeout_ms, expired);
    if (timed_out) *timed_out = !expired.empty();
    std::vector<LiftSummary> out(targets.size());
    for (size_t i = 0; i < targets.size(); i++) {
        LiftSummary& s = out[i];
        s.haplotype = targets[i];
        // Source bases covered: the union of every correspondence's source range.
        std::vector<std::pair<int64_t, int64_t>> ranges;
        for (const auto& g : per_target[i]) {
            for (const auto& r : g.runs) ranges.emplace_back(r.s0, r.s0 + r.n);
        }
        std::sort(ranges.begin(), ranges.end());
        int64_t covered_to = INT64_MIN;
        for (const auto& r : ranges) {
            if (r.first >= covered_to) s.mapped_bp += r.second - r.first;
            else if (r.second > covered_to) s.mapped_bp += r.second - covered_to;
            covered_to = std::max(covered_to, r.second);
        }
        if (!ranges.empty()) { s.source_start = ranges.front().first; s.source_end = covered_to; }
        s.pieces = fold_groups(per_target[i], false);
    }
    return out;
}

namespace {

/// Gaf mappings -> the subset the anchor builder reads.
std::vector<srianchor::SourceMapping>
to_sri_mappings(const std::vector<GafMapping>& src) {
    std::vector<srianchor::SourceMapping> out;
    out.reserve(src.size());
    for (const auto& m : src) {
        srianchor::SourceMapping sm;
        sm.node_id = m.node_id;
        sm.is_reverse = m.is_reverse;
        sm.read_begin_offset = m.read_begin_offset;
        sm.read_end_offset = m.read_end_offset;
        out.push_back(sm);
    }
    return out;
}

/// One target's anchors -> the Python-facing record. Shared by the single- and
/// multi-target paths so their output cannot drift apart.
void fill_anchor_result(const std::vector<srianchor::Anchor>& anchors, size_t best_pid,
                        const gbwt::SequenceLocate& sri, AnchorBuildPyResult& out) {
    if (anchors.empty()) { out.status = "no_common_nodes"; return; }
    out.anchors.reserve(anchors.size());
    for (const srianchor::Anchor& a : anchors) {
        AnchorRecord r;
        r.source_mapping_begin = a.source_mapping;
        r.source_mapping_end   = a.source_mapping + 1;
        r.read_begin_offset = a.read_begin;
        r.read_end_offset   = a.read_end;
        r.path_offset_step_begin = a.path_offset;
        r.path_offset_step_end   = a.path_offset;
        r.gbwt_edge_begin_node   = a.edge_node;
        r.gbwt_edge_begin_offset = a.edge_offset;
        r.gbwt_edge_end_node     = a.edge_node;
        r.gbwt_edge_end_offset   = a.edge_offset;
        out.anchors.push_back(r);
    }
    out.target_path_length = sri.sequenceLength(gbwt::Path::encode(best_pid, false));
    out.status = "ok";
}

}  // namespace

AnchorBuildPyResult
Index::build_surject_anchors(const std::string& gaf_str,
                             const std::string& target_haplotype) const {
    if (!loaded_) {
        throw std::runtime_error("Index::build_surject_anchors called before load()");
    }
    AnchorBuildPyResult out;
    const auto t_parse = prof_clock::now();
    auto src = gaf_to_source_mappings(gaf_str, gbz_->graph);
    out.parse_ms = ms_since(t_parse);
    if (src.empty()) { out.status = "parse_error"; return out; }
    out.n_source_mappings = src.size();

    std::vector<srianchor::SourceMapping> mappings = to_sri_mappings(src);

    srianchor::Builder builder(*gbz_, *sri_);
    const auto t_resolve = prof_clock::now();
    std::vector<size_t> pids = builder.resolve(target_haplotype);
    out.resolve_ms = ms_since(t_resolve);
    out.n_target_subpaths = pids.size();
    if (pids.empty()) { out.status = "unknown_path"; return out; }

    const auto t_build = prof_clock::now();
    srianchor::Stats st;
    size_t best_pid = 0;
    std::vector<srianchor::Anchor> anchors = builder.build(mappings, pids, st, &best_pid);
    out.build_ms = ms_since(t_build);
    out.n_touched_subpaths = st.touched_paths;
    out.decompress_sa_calls = st.sa_calls;
    out.decompress_sa_entries = st.sa_entries;
    out.target_rev_strand = st.reverse_strand;
    fill_anchor_result(anchors, best_pid, *sri_, out);
    return out;
}

/// build_surject_anchors() for many targets in one pass: one decompressSA per
/// distinct read node serves every target. Result i is what
/// build_surject_anchors(gaf, targets[i]) returns.
std::vector<AnchorBuildPyResult>
Index::build_surject_anchors_multi(const std::string& gaf_str,
                                   const std::vector<std::string>& targets) const {
    if (!loaded_) {
        throw std::runtime_error("Index::build_surject_anchors_multi called before load()");
    }
    std::vector<AnchorBuildPyResult> out(targets.size());
    const auto t_parse = prof_clock::now();
    auto src = gaf_to_source_mappings(gaf_str, gbz_->graph);
    const double parse_ms = ms_since(t_parse);
    if (src.empty()) {
        for (auto& r : out) { r.status = "parse_error"; r.parse_ms = parse_ms; }
        return out;
    }
    std::vector<srianchor::SourceMapping> mappings = to_sri_mappings(src);

    srianchor::Builder builder(*gbz_, *sri_);
    const auto t_resolve = prof_clock::now();
    std::vector<std::vector<size_t>> pids = builder.resolve_many(targets);
    const double resolve_ms = ms_since(t_resolve);

    const auto t_build = prof_clock::now();
    srianchor::Stats st;
    std::vector<srianchor::TargetResult> res = builder.build_multi(mappings, pids, st);
    const double build_ms = ms_since(t_build);

    for (size_t i = 0; i < targets.size(); i++) {
        AnchorBuildPyResult& r = out[i];
        // Timings and index work are for the whole shared pass, not per target.
        r.parse_ms = parse_ms;
        r.resolve_ms = resolve_ms;
        r.build_ms = build_ms;
        r.decompress_sa_calls = st.sa_calls;
        r.decompress_sa_entries = st.sa_entries;
        r.n_source_mappings = src.size();
        r.n_target_subpaths = pids[i].size();
        if (pids[i].empty()) { r.status = "unknown_path"; continue; }
        r.n_touched_subpaths = res[i].touched_paths;
        r.target_rev_strand = res[i].reverse_strand;
        fill_anchor_result(res[i].anchors, res[i].best_pid, *sri_, r);
    }
    return out;
}

/// Export a GAF's parsed source mappings so an out-of-process builder gets the
/// identical input.
std::vector<std::tuple<int64_t, bool, size_t, size_t>>
Index::source_mappings_for_gaf(const std::string& gaf_str) const {
    if (!loaded_) {
        throw std::runtime_error("Index::source_mappings_for_gaf called before load()");
    }
    std::vector<std::tuple<int64_t, bool, size_t, size_t>> out;
    for (const auto& m : gaf_to_source_mappings(gaf_str, gbz_->graph)) {
        out.emplace_back(m.node_id, m.is_reverse,
                         m.read_begin_offset, m.read_end_offset);
    }
    return out;
}

std::vector<std::string> Index::get_haplotype_names() const {
    if (!loaded_)
        throw std::runtime_error("Index::get_haplotype_names called before load()");

    // Built once during load(); recomputing means walking every GBWT path.
    if (!haplotype_names_.empty()) return haplotype_names_;

    const gbwt::GBWT& gbwt_index = gbz_->index;
    if (!gbwt_index.hasMetadata())
        return {};

    const gbwt::Metadata& metadata = gbwt_index.metadata;
    std::unordered_set<std::string> seen;
    std::vector<std::string> result;

    for (size_t path_id = 0; path_id < metadata.paths(); ++path_id) {
        gbwt::PathName pn = metadata.path(path_id);
        std::string sample_name = metadata.sample(pn.sample);
        std::string hap_name = sample_name + "#" + std::to_string(pn.phase);
        if (seen.insert(hap_name).second) {
            result.push_back(hap_name);
        }
    }

    std::sort(result.begin(), result.end());
    return result;
}
