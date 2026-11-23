"""Tests of the calls that take a graph alignment (a GAF line): haplotype
coverage and surjection anchors.

The reads are simulated without errors from one reference path, so the truth is
known: that path's haplotype holds every base of every read.
"""
from __future__ import annotations

import subprocess

import pytest

pytestmark = pytest.mark.needs_vg

READ_LENGTH = 150


@pytest.fixture(scope="module")
def source_contig(coord_index, haplotype_names):
    """A full contig name to simulate reads from: sample#haplotype#contig."""
    hap = "CHM13#0" if "CHM13#0" in haplotype_names else haplotype_names[0]
    other = next(n for n in haplotype_names if n != hap)
    for start in range(0, 20000, 500):
        res = coord_index.translate(other, start, start + 200, hap)
        if res:
            return res[0].haplotype
    pytest.skip(f"could not find a contig of {hap}")


@pytest.fixture(scope="module")
def reads(vg, graph_gbz, source_contig, tmp_path_factory):
    """GAF lines of error-free reads from source_contig."""
    d = tmp_path_factory.mktemp("reads")
    gam = d / "reads.gam"
    with open(gam, "wb") as out:
        subprocess.run([vg, "sim", "-x", str(graph_gbz), "-P", source_contig, "-n", "12",
                        "-l", str(READ_LENGTH), "-s", "7", "-a"], stdout=out, check=True)
    proc = subprocess.run([vg, "convert", "-G", str(gam), str(graph_gbz)],
                          capture_output=True, text=True, check=True)
    lines = [l for l in proc.stdout.splitlines() if l and not l.startswith("@")]
    assert lines, "vg wrote no GAF lines"
    return lines


def _hap(contig: str) -> str:
    return "#".join(contig.split("#")[:2])


def test_source_mappings_tile_the_read(coord_index, reads):
    for gaf in reads:
        mappings = coord_index.source_mappings_for_gaf(gaf)
        assert mappings
        assert mappings[0][2] == 0
        assert mappings[-1][3] == READ_LENGTH
        for (_, _, _, end), (_, _, begin, _) in zip(mappings, mappings[1:]):
            assert end == begin


def test_coverage_of_the_source_haplotype_is_full(coord_index, reads, source_contig):
    for gaf in reads:
        rows = coord_index.haplotype_coverage(gaf)
        by_name = {r.haplotype: r for r in rows}
        mine = by_name[_hap(source_contig)]
        assert mine.coverage == pytest.approx(100.0)
        assert mine.has_identity
        assert mine.identity == pytest.approx(100.0)
        assert mine.covered_bp == READ_LENGTH
        assert all(r.identity <= r.coverage + 1e-9 for r in rows)
        assert rows[0].matched_bp == max(r.matched_bp for r in rows)


def test_coverage_filters(coord_index, reads, haplotype_names):
    gaf = reads[0]
    everything = coord_index.haplotype_coverage(gaf)
    kept = coord_index.haplotype_coverage(gaf, 99.9)
    assert {r.haplotype for r in kept} == {r.haplotype for r in everything if r.coverage >= 99.9}
    with_zero = coord_index.haplotype_coverage(gaf, 0.0, True)
    assert {r.haplotype for r in with_zero} == set(haplotype_names)


@pytest.mark.parametrize("gaf", ["", "not a gaf line", "r\t10\t0\t10\t+\t*\t0\t0\t0\t0\t0\t0"])
def test_bad_gaf(coord_index, haplotype_names, gaf):
    assert coord_index.haplotype_coverage(gaf) == []
    assert coord_index.source_mappings_for_gaf(gaf) == []
    res = coord_index.build_surject_anchors_full(gaf, haplotype_names[0])
    assert res.status == "parse_error"
    assert res.anchors == []


def test_anchors_onto_the_source_contig(coord_index, reads, source_contig):
    for gaf in reads:
        res = coord_index.build_surject_anchors_full(gaf, source_contig)
        assert res.status == "ok"
        assert res.anchors
        assert res.target_path_length > 0
        n_mappings = len(coord_index.source_mappings_for_gaf(gaf))
        assert res.n_source_mappings == n_mappings
        for a in res.anchors:
            assert 0 <= a.source_mapping_begin < a.source_mapping_end <= n_mappings
            assert 0 <= a.read_begin_offset <= a.read_end_offset <= READ_LENGTH
            assert a.path_offset_step_begin < res.target_path_length
        # Every node of an error-free read is on its own path.
        covered = {a.source_mapping_begin for a in res.anchors}
        assert covered == set(range(n_mappings))


def test_anchor_list_is_the_anchors_of_the_full_result(coord_index, reads, source_contig):
    gaf = reads[0]
    full = coord_index.build_surject_anchors_full(gaf, source_contig)
    short = coord_index.build_surject_anchors(gaf, source_contig)
    key = lambda a: (a.source_mapping_begin, a.read_begin_offset, a.path_offset_step_begin,
                     a.gbwt_edge_begin_node, a.gbwt_edge_begin_offset)
    assert [key(a) for a in short] == [key(a) for a in full.anchors]


def test_anchors_onto_unknown_target(coord_index, reads):
    res = coord_index.build_surject_anchors_full(reads[0], "__no_such_haplotype__")
    assert res.status == "unknown_path"
    assert res.anchors == []


def test_multi_matches_one_target_at_a_time(coord_index, reads, source_contig, haplotype_names):
    targets = [source_contig, "__no_such_haplotype__"] + haplotype_names[:6]
    key = lambda r: (r.status, r.target_path_length, r.target_rev_strand,
                     [(a.source_mapping_begin, a.source_mapping_end, a.read_begin_offset,
                       a.read_end_offset, a.path_offset_step_begin, a.path_offset_step_end,
                       a.gbwt_edge_begin_node, a.gbwt_edge_begin_offset) for a in r.anchors])
    for gaf in reads[:4]:
        multi = coord_index.build_surject_anchors_multi(gaf, targets)
        assert len(multi) == len(targets)
        for tgt, got in zip(targets, multi):
            assert key(got) == key(coord_index.build_surject_anchors_full(gaf, tgt)), tgt
