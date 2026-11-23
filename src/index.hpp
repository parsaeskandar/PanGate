#ifndef PANGATE_INDEX_HPP
#define PANGATE_INDEX_HPP

#include <gbwt/sequence_locate.h>
#include <gbwtgraph/gbz.h>
#include <cstdint>
#include <memory>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace seqtrans { struct PathCatalog; }

/// How much of one alignment a single haplotype accounts for.
///
/// Unlike the engine's "carried by" list — which reports only haplotypes that
/// thread the read's EXACT allele path and therefore drops a haplotype that
/// differs at a single variant — this is a graded score, so a haplotype that
/// matches everywhere except one small site scores near 100 instead of being
/// omitted.
struct HaplotypeCoverage {
    std::string haplotype;    ///< two-field haplotype name, e.g. "HG00097#1"
    /// Read bases aligned to nodes this haplotype visits. Inserted and
    /// soft-clipped bases are not counted.
    uint64_t covered_bp = 0;
    double coverage = 0.0;    ///< covered_bp as a percentage of the read length, 0..100
    /// Aligned read bases that BOTH lie on a node this haplotype visits AND
    /// matched there, per the GAF cs:Z: string.
    uint64_t matched_bp = 0;
    /// matched_bp as a percentage of the read length, 0..100. Always <= coverage,
    /// since it counts a subset of the same bases; the difference is the read's
    /// mismatch burden on this haplotype's nodes.
    ///
    /// NOT a surjected-alignment identity: it never checks that the shared
    /// nodes occur on the haplotype in order, so a rearranged region can score
    /// higher here than a colinear alignment would achieve. And it is
    /// read-centric -- bases the read is missing consume no read positions and
    /// so are invisible to both numerator and denominator.
    double identity = 0.0;
    /// False when the GAF carried no cs:Z: string, in which case matches could
    /// not be counted and identity is 0 for want of data, not for want of
    /// matches. Check this before showing the number.
    bool has_identity = false;
};

/// One base of a translation: source offset in `start`, target offset in `end`.
struct TranslatedInterval {
    std::string haplotype;
    int64_t start;
    int64_t end;
    char strand;  // '+' or '-'
    /// GBWT path id of the target subpath this correspondence came from.
    ///
    /// The contig NAME is not enough to separate alignments: two subpaths of
    /// the SAME contig are distinct alignments, and a source range homologous
    /// to two copies on one contig yields one correspondence per copy. Folding
    /// those together as though they were one chain makes target-source flip at
    /// nearly every point, shredding a clean result into tens of thousands of
    /// one-base blocks (measured on chr8:7.53-7.65Mb: 1 path -> 1 interval,
    /// 2 paths -> 70,614). Callers MUST group by this before folding.
    ///
    /// -1 when unset.
    int64_t target_path_id = -1;
};

/// One folded piece of a translation: a target interval, or a chain block.
/// Both sides half-open; target_start < target_end whatever the strand.
struct LiftPiece {
    std::string haplotype;      ///< target contig, "sample#hap#contig"
    int64_t source_start = 0, source_end = 0;
    int64_t target_start = 0, target_end = 0;
    char strand = '+';
};

/// lift()'s result: the pieces for every target, target by target, and the
/// targets abandoned at the deadline (their pieces may be incomplete).
struct LiftRun {
    std::vector<LiftPiece> pieces;
    std::vector<std::string> timed_out;
};

/// Where a source interval lands on one target haplotype, in brief.
struct LiftSummary {
    std::string haplotype;              ///< the target as requested, e.g. "HG00097#1"
    std::vector<LiftPiece> pieces;      ///< folded intervals, as lift() returns them
    uint64_t mapped_bp = 0;             ///< source bases with a correspondence here
    int64_t source_start = -1;          ///< covered source range; -1 when none
    int64_t source_end = -1;
};

/// translate_checked()'s result.
struct TranslationRun {
    std::vector<TranslatedInterval> intervals;
    /// Always false: translate() does not check a deadline.
    bool timed_out = false;
    double elapsed_ms = 0.0;
};

/// One surjection anchor, as plain data for the Python bindings.
struct AnchorRecord {
    /// Source-mapping range covered by this anchor (read order).
    uint64_t source_mapping_begin = 0;
    uint64_t source_mapping_end = 0;
    /// Read range covered.
    uint64_t read_begin_offset = 0;
    uint64_t read_end_offset = 0;
    /// Base positions on the target path.
    uint64_t path_offset_step_begin = 0;
    uint64_t path_offset_step_end = 0;
    /// GBWT search states (= gbwt::edge_type). Pairs of (node, offset_in_record).
    /// step_handle reconstruction: as_integers(step)[0]=node, [1]=offset.
    uint64_t gbwt_edge_begin_node = 0;
    uint64_t gbwt_edge_begin_offset = 0;
    uint64_t gbwt_edge_end_node = 0;
    uint64_t gbwt_edge_end_offset = 0;
};

struct AnchorBuildPyResult {
    /// One of: "ok", "unknown_path", "no_common_nodes", "parse_error".
    std::string status;
    std::vector<AnchorRecord> anchors;
    uint64_t target_path_length = 0;
    bool target_rev_strand = false;

    /// decompressSA calls made, and the entries they returned.
    uint64_t decompress_sa_calls = 0;
    uint64_t decompress_sa_entries = 0;

    /// How many target subpaths the name resolved to, how many of them the
    /// read touches, and how many source mappings the GAF produced.
    uint64_t n_target_subpaths = 0;
    uint64_t n_touched_subpaths = 0;
    uint64_t n_source_mappings = 0;

    /// Stage timings in ms.
    double parse_ms = 0.0;         ///< GAF -> source mappings
    double resolve_ms = 0.0;       ///< target name -> GBWT path ids
    double build_ms = 0.0;         ///< the anchor build itself
};

/// A GBZ and its SequenceLocate index (.sri), with the queries the browser
/// backend runs on them: coordinate translation, liftover, haplotype scoring
/// and surjection anchors.
class Index {
public:
    Index() = default;

    /// Load the GBZ and the SequenceLocate index built from it.
    void load(const std::string& gbz_path, const std::string& sri_path);

    /// Translate a source haplotype interval to a target haplotype, one record
    /// per covered base. Returns nothing for an empty interval or an unknown
    /// target.
    std::vector<TranslatedInterval>
    translate(const std::string& src_haplotype,
              int64_t start, int64_t end,
              const std::string& tgt_haplotype) const;

    /// translate() with its elapsed time. The timeout is not used.
    TranslationRun
    translate_checked(const std::string& src_haplotype,
                      int64_t start, int64_t end,
                      const std::string& tgt_haplotype,
                      double timeout_ms) const;

    /// One alignment to fold: a target contig and its correspondences.
    struct LiftGroup;

    /// Translate to each of `targets` and fold the result into target intervals
    /// (or chain blocks when `blocks`), as the API returns them. Pieces come
    /// target by target, each target's sorted by contig and position. With
    /// many targets this is one pass over the source nodes for all of them.
    /// `timeout_ms` is per target; the single pass gets the sum.
    /// Throws std::invalid_argument if (end - start) > 10 000 000.
    LiftRun lift(const std::string& src_haplotype, int64_t start, int64_t end,
                 const std::vector<std::string>& targets, bool blocks,
                 double timeout_ms = 0.0) const;

    /// lift() reduced to a summary per target: its intervals, how many source
    /// bases it covers, and the covered source range. One entry per target,
    /// in order, including targets the interval does not reach.
    std::vector<LiftSummary> lift_summary(const std::string& src_haplotype,
                                          int64_t start, int64_t end,
                                          const std::vector<std::string>& targets,
                                          double timeout_ms = 0.0,
                                          bool* timed_out = nullptr) const;

    /// Score every haplotype by how much of a graph alignment it accounts for.
    ///
    /// For each node the alignment visits, the index reports which haplotypes
    /// also visit that node; a haplotype is credited with the read bases
    /// aligned there. The score is those bases as a percentage of the read
    /// length. Both node orientations count, so reverse-strand alignments and
    /// inverted haplotypes are scored correctly.
    ///
    /// Results are sorted by descending identity, then coverage.
    /// `min_coverage` (0..100) drops haplotypes below the threshold; pass 0
    /// (the default) to report every haplotype that shares any node, however
    /// partial the match.
    ///
    /// `include_zero` additionally lists haplotypes that share NO node with the
    /// alignment, scored 0, so the result covers every haplotype in the graph
    /// rather than only those with some overlap.
    std::vector<HaplotypeCoverage>
    haplotype_coverage(const std::string& gaf_str, double min_coverage = 0.0,
                       bool include_zero = false) const;

    /// Which haplotypes a source interval can reach, each with a coverage score.
    ///
    /// Walks the nodes the source visits in the interval and asks the index
    /// which haplotypes also visit them, crediting each haplotype the source
    /// bases on the nodes it shares. `coverage` is those bases as a percentage
    /// of the interval, so 100 means the haplotype covers the whole region and
    /// a small value means it shares only a fragment (often a repeat).
    ///
    /// `min_coverage` (0..100) filters the result; `max_nodes` caps how many
    /// nodes are probed (0 = all), trading precision for speed on wide
    /// intervals. Sorted by descending coverage.
    /// Throws std::invalid_argument on a bad or oversized interval or an
    /// unknown source.
    std::vector<HaplotypeCoverage>
    translatable_haplotypes_scored(const std::string& src_haplotype,
                                   int64_t start, int64_t end,
                                   double min_coverage = 0.0,
                                   size_t max_nodes = 0) const;

    /// Return all valid haplotype names present in the loaded index.
    std::vector<std::string> get_haplotype_names() const;

    /// Build surjection anchors from a graph GAF alignment against the named
    /// target haplotype. If the haplotype maps to multiple subpaths, the
    /// subpath the read touches most wins.
    AnchorBuildPyResult build_surject_anchors(const std::string& gaf_str,
                                              const std::string& target_haplotype) const;

    /// build_surject_anchors() for many targets in ONE pass over the read's
    /// nodes. Result i is what build_surject_anchors(gaf, targets[i]) returns;
    /// timings and decompressSA counts describe the shared pass.
    std::vector<AnchorBuildPyResult>
    build_surject_anchors_multi(const std::string& gaf_str,
                                const std::vector<std::string>& targets) const;

    /// Export a GAF's parsed source mappings as (node_id, is_reverse,
    /// read_begin, read_end), so an out-of-process builder can be fed the
    /// identical input this Index would use.
    std::vector<std::tuple<int64_t, bool, size_t, size_t>>
    source_mappings_for_gaf(const std::string& gaf_str) const;

private:
    bool loaded_ = false;

    std::unique_ptr<gbwtgraph::GBZ> gbz_;
    std::unique_ptr<gbwt::SequenceLocate> sri_;
    /// Path names indexed for the translator; built at load.
    std::shared_ptr<const seqtrans::PathCatalog> path_catalog_;

    /// Each target's alignments, in first-seen order (shared by lift and lift_summary).
    std::vector<std::vector<LiftGroup>> lift_groups(const std::string& src_haplotype,
                                                    int64_t start, int64_t end,
                                                    const std::vector<std::string>& targets,
                                                    double timeout_ms,
                                                    std::vector<std::string>& timed_out) const;
    /// Haplotype names, cached at load(): deriving them walks every GBWT path.
    std::vector<std::string> haplotype_names_;
};

#endif // PANGATE_INDEX_HPP
