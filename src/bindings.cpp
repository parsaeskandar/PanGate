#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include "index.hpp"

#include <iomanip>
#include <sstream>

namespace py = pybind11;

PYBIND11_MODULE(liftover_ext, m) {
    m.doc() = "PanGate native index: liftover, haplotype scoring and surjection anchors";

    py::class_<TranslatedInterval>(m, "TranslatedInterval")
        .def(py::init<>())
        .def_readwrite("haplotype", &TranslatedInterval::haplotype)
        .def_readwrite("start",     &TranslatedInterval::start)
        .def_readwrite("end",       &TranslatedInterval::end)
        .def_readwrite("strand",    &TranslatedInterval::strand)
        .def_readwrite("target_path_id", &TranslatedInterval::target_path_id)
        .def("__repr__", [](const TranslatedInterval& ti) {
            return "<TranslatedInterval haplotype='" + ti.haplotype +
                   "' start=" + std::to_string(ti.start) +
                   " end=" + std::to_string(ti.end) +
                   " strand=" + std::string(1, ti.strand) + ">";
        });

    py::class_<LiftPiece>(m, "LiftPiece")
        .def(py::init<>())
        .def_readwrite("haplotype",    &LiftPiece::haplotype)
        .def_readwrite("source_start", &LiftPiece::source_start)
        .def_readwrite("source_end",   &LiftPiece::source_end)
        .def_readwrite("target_start", &LiftPiece::target_start)
        .def_readwrite("target_end",   &LiftPiece::target_end)
        .def_readwrite("strand",       &LiftPiece::strand)
        .def("__repr__", [](const LiftPiece& p) {
            return "<LiftPiece " + p.haplotype + ":" + std::to_string(p.target_start) + "-" +
                   std::to_string(p.target_end) + std::string(1, p.strand) + " from " +
                   std::to_string(p.source_start) + "-" + std::to_string(p.source_end) + ">";
        });

    py::class_<LiftRun>(m, "LiftRun")
        .def(py::init<>())
        .def_readwrite("pieces",    &LiftRun::pieces)
        .def_readwrite("timed_out", &LiftRun::timed_out);

    py::class_<LiftSummary>(m, "LiftSummary")
        .def(py::init<>())
        .def_readwrite("haplotype",    &LiftSummary::haplotype)
        .def_readwrite("pieces",       &LiftSummary::pieces)
        .def_readwrite("mapped_bp",    &LiftSummary::mapped_bp)
        .def_readwrite("source_start", &LiftSummary::source_start)
        .def_readwrite("source_end",   &LiftSummary::source_end);

    py::register_exception_translator([](std::exception_ptr p) {
        try {
            if (p) std::rethrow_exception(p);
        } catch (const std::invalid_argument& e) {
            PyErr_SetString(PyExc_ValueError, e.what());
        }
    });

    py::class_<AnchorRecord>(m, "AnchorRecord")
        .def(py::init<>())
        .def_readwrite("source_mapping_begin",   &AnchorRecord::source_mapping_begin)
        .def_readwrite("source_mapping_end",     &AnchorRecord::source_mapping_end)
        .def_readwrite("read_begin_offset",      &AnchorRecord::read_begin_offset)
        .def_readwrite("read_end_offset",        &AnchorRecord::read_end_offset)
        .def_readwrite("path_offset_step_begin", &AnchorRecord::path_offset_step_begin)
        .def_readwrite("path_offset_step_end",   &AnchorRecord::path_offset_step_end)
        .def_readwrite("gbwt_edge_begin_node",   &AnchorRecord::gbwt_edge_begin_node)
        .def_readwrite("gbwt_edge_begin_offset", &AnchorRecord::gbwt_edge_begin_offset)
        .def_readwrite("gbwt_edge_end_node",     &AnchorRecord::gbwt_edge_end_node)
        .def_readwrite("gbwt_edge_end_offset",   &AnchorRecord::gbwt_edge_end_offset)
        .def("__repr__", [](const AnchorRecord& a) {
            return "<AnchorRecord read=[" +
                   std::to_string(a.read_begin_offset) + "," +
                   std::to_string(a.read_end_offset) + ") path=[" +
                   std::to_string(a.path_offset_step_begin) + "," +
                   std::to_string(a.path_offset_step_end) + "] src=[" +
                   std::to_string(a.source_mapping_begin) + "," +
                   std::to_string(a.source_mapping_end) + ")>";
        });

    py::class_<AnchorBuildPyResult>(m, "AnchorBuildResult")
        .def(py::init<>())
        .def_readwrite("status",             &AnchorBuildPyResult::status)
        .def_readwrite("anchors",            &AnchorBuildPyResult::anchors)
        .def_readwrite("target_path_length", &AnchorBuildPyResult::target_path_length)
        .def_readwrite("target_rev_strand",  &AnchorBuildPyResult::target_rev_strand)
        .def_readwrite("decompress_sa_calls",   &AnchorBuildPyResult::decompress_sa_calls)
        .def_readwrite("decompress_sa_entries", &AnchorBuildPyResult::decompress_sa_entries)
        .def_readwrite("n_target_subpaths",  &AnchorBuildPyResult::n_target_subpaths)
        .def_readwrite("n_touched_subpaths", &AnchorBuildPyResult::n_touched_subpaths)
        .def_readwrite("n_source_mappings",  &AnchorBuildPyResult::n_source_mappings)
        .def_readwrite("parse_ms",        &AnchorBuildPyResult::parse_ms)
        .def_readwrite("resolve_ms",      &AnchorBuildPyResult::resolve_ms)
        .def_readwrite("build_ms",        &AnchorBuildPyResult::build_ms)
        .def("__repr__", [](const AnchorBuildPyResult& r) {
            return "<AnchorBuildResult status='" + r.status +
                   "' n_anchors=" + std::to_string(r.anchors.size()) +
                   " target_path_length=" + std::to_string(r.target_path_length) + ">";
        });

    py::class_<HaplotypeCoverage>(m, "HaplotypeCoverage")
        .def(py::init<>())
        .def_readwrite("haplotype",  &HaplotypeCoverage::haplotype)
        .def_readwrite("covered_bp", &HaplotypeCoverage::covered_bp)
        .def_readwrite("matched_bp",   &HaplotypeCoverage::matched_bp)
        .def_readwrite("identity",     &HaplotypeCoverage::identity)
        .def_readwrite("has_identity", &HaplotypeCoverage::has_identity)
        .def_readwrite("coverage",   &HaplotypeCoverage::coverage)
        .def("__repr__", [](const HaplotypeCoverage& h) {
            std::ostringstream ss;
            ss << "<HaplotypeCoverage " << h.haplotype << " "
               << std::fixed << std::setprecision(1) << h.coverage
               << "% (" << h.covered_bp << " bp)>";
            return ss.str();
        });


    py::class_<TranslationRun>(m, "TranslationRun")
        .def(py::init<>())
        .def_readwrite("intervals",  &TranslationRun::intervals)
        .def_readwrite("timed_out",  &TranslationRun::timed_out)
        .def_readwrite("elapsed_ms", &TranslationRun::elapsed_ms);


    py::class_<Index>(m, "Index")
        .def(py::init<>())
        .def("load", &Index::load,
             py::call_guard<py::gil_scoped_release>(),
             py::arg("gbz_path"), py::arg("sri_path"),
             "Load the GBZ and its SequenceLocate index (.sri). Call once at startup.")
        .def("translatable_haplotypes_scored", &Index::translatable_haplotypes_scored,
             py::call_guard<py::gil_scoped_release>(), py::arg("src_haplotype"), py::arg("start"), py::arg("end"),
             py::arg("min_coverage") = 0.0, py::arg("max_nodes") = 0,
             "Haplotypes a source interval can reach, each scored 0-100 by how "
             "much of the interval it shares.")
        .def("translate", &Index::translate,
             py::call_guard<py::gil_scoped_release>(), py::arg("src_haplotype"),
             py::arg("start"),
             py::arg("end"),
             py::arg("tgt_haplotype"),
             "Translate coordinates from source to target haplotype, one record "
             "per covered base.")
        .def("translate_checked", &Index::translate_checked,
             py::call_guard<py::gil_scoped_release>(), py::arg("src_haplotype"), py::arg("start"), py::arg("end"),
             py::arg("tgt_haplotype"), py::arg("timeout_ms"),
             "translate() with its elapsed time: TranslationRun(intervals, "
             "timed_out, elapsed_ms). The timeout is not used and timed_out is "
             "always False.")
        .def("lift", &Index::lift,
             py::call_guard<py::gil_scoped_release>(),
             py::arg("src_haplotype"), py::arg("start"), py::arg("end"),
             py::arg("targets"), py::arg("blocks") = false, py::arg("timeout_ms") = 0.0,
             "Translate to every target and fold into intervals (or chain blocks "
             "when blocks=True), as /api/v1/liftover returns them. Returns "
             "LiftRun(pieces, timed_out). Many targets share one pass over the "
             "source nodes.")
        .def("lift_summary",
             [](const Index& self, const std::string& src, int64_t start, int64_t end,
                const std::vector<std::string>& targets, double timeout_ms) {
                 bool timed_out = false;
                 std::vector<LiftSummary> rows;
                 {
                     py::gil_scoped_release release;
                     rows = self.lift_summary(src, start, end, targets, timeout_ms, &timed_out);
                 }
                 return std::make_pair(rows, timed_out);
             },
             py::arg("src_haplotype"), py::arg("start"), py::arg("end"),
             py::arg("targets"), py::arg("timeout_ms") = 0.0,
             "Per-target summary of a translation: (rows, timed_out), one "
             "LiftSummary(haplotype, pieces, mapped_bp, source_start, source_end) "
             "per target, in order.")
        .def("get_haplotype_names", &Index::get_haplotype_names,
             "Return list of valid haplotype names in the loaded index.")
        .def("haplotype_coverage", &Index::haplotype_coverage,
             py::call_guard<py::gil_scoped_release>(), py::arg("graph_alignment_gaf"),
             py::arg("min_coverage") = 0.0,
             py::arg("include_zero") = false,
             "Score every haplotype by the percentage of the alignment's aligned "
             "bases that lie on nodes it also visits. Returns HaplotypeCoverage "
             "records sorted by descending coverage. min_coverage=0 reports every "
             "haplotype sharing any node; include_zero also lists those sharing "
             "none, scored 0.")
        .def("build_surject_anchors",
             [](const Index& self, const std::string& gaf_str,
                const std::string& target_haplotype) {
                 // Return the list of AnchorRecord directly so the smoke test
                 // can call len()/iterate on it. Status + path_length are
                 // available via build_surject_anchors_full() below.
                 AnchorBuildPyResult result =
                     self.build_surject_anchors(gaf_str, target_haplotype);
                 return result.anchors;
             },
             py::arg("graph_alignment_gaf"),
             py::arg("target_haplotype"),
             "Build surjection anchors from a graph GAF and a target haplotype name. "
             "Returns a list of AnchorRecord (empty if no anchors could be built).")
        .def("build_surject_anchors_multi", &Index::build_surject_anchors_multi,
             py::call_guard<py::gil_scoped_release>(),
             py::arg("graph_alignment_gaf"), py::arg("targets"),
             "build_surject_anchors_full for many targets in one pass; returns "
             "one AnchorBuildResult per target, in order.")
        .def("source_mappings_for_gaf", &Index::source_mappings_for_gaf,
             py::call_guard<py::gil_scoped_release>(), py::arg("graph_alignment_gaf"),
             "Parsed source mappings as (node_id, is_reverse, read_begin, read_end).")
        .def("build_surject_anchors_full", &Index::build_surject_anchors,
             py::call_guard<py::gil_scoped_release>(), py::arg("graph_alignment_gaf"),
             py::arg("target_haplotype"),
             "Same as build_surject_anchors but returns the full "
             "AnchorBuildResult (status, anchors, target_path_length).");
}
