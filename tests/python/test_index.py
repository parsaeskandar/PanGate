"""Coordinate translation and liftover tests (liftover_ext.Index).

A record from translate() is one base: ``start`` is the offset on the source
and ``end`` is the offset it maps to on the target. It is not an interval, and
(start, end) must not be fed back to translate() as one.
"""
from __future__ import annotations

import pytest

SRC = "CHM13#0"
TGT = "GRCh38#0"


def _tuples(records):
    return [(r.haplotype, r.start, r.end, r.strand, r.target_path_id) for r in records]


def _pairs(records):
    """{source_offset: target_offset}"""
    return {r.start: r.end for r in records}


@pytest.fixture(scope="module")
def pair(coord_index, haplotype_names):
    """A source and a target haplotype with homology between them."""
    if SRC in haplotype_names and TGT in haplotype_names:
        return SRC, TGT
    for src in haplotype_names:
        for tgt in haplotype_names:
            if src != tgt and coord_index.translate(src, 0, 500, tgt):
                return src, tgt
    pytest.skip("no two haplotypes with homology in the first 500 bases")


# --------------------------------------------------------------------------- #
# Before load, and names
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("call", [
    lambda i: i.translate("a#0", 0, 10, "b#0"),
    lambda i: i.lift("a#0", 0, 10, ["b#0"], False, 0.0),
    lambda i: i.lift_summary("a#0", 0, 10, ["b#0"], 0.0),
    lambda i: i.translatable_haplotypes_scored("a#0", 0, 10),
    lambda i: i.get_haplotype_names(),
    lambda i: i.haplotype_coverage("x"),
    lambda i: i.build_surject_anchors_full("x", "b#0"),
    lambda i: i.build_surject_anchors_multi("x", ["b#0"]),
    lambda i: i.source_mappings_for_gaf("x"),
])
def test_calls_before_load_raise(liftover, call):
    with pytest.raises(RuntimeError):
        call(liftover.Index())


def test_haplotype_names(coord_index, haplotype_names):
    assert all(isinstance(n, str) and n.count("#") == 1 for n in haplotype_names)
    assert haplotype_names == sorted(set(haplotype_names))
    assert coord_index.get_haplotype_names() == haplotype_names


# --------------------------------------------------------------------------- #
# translate
# --------------------------------------------------------------------------- #

def test_translate_returns_one_record_per_base(coord_index, pair):
    src, tgt = pair
    res = coord_index.translate(src, 0, 500, tgt)
    assert res
    for rec in res:
        assert rec.haplotype.startswith(tgt + "#")
        assert 0 <= rec.start < 500
        assert rec.end >= 0
        assert rec.strand in ("+", "-")
        assert rec.target_path_id >= 0


def test_translate_is_deterministic(coord_index, pair):
    src, tgt = pair
    assert _tuples(coord_index.translate(src, 0, 500, tgt)) == \
           _tuples(coord_index.translate(src, 0, 500, tgt))


@pytest.mark.parametrize("start,end", [(0, 0), (100, 99), (-5, 10)])
def test_translate_of_no_bases_is_empty(coord_index, pair, start, end):
    src, tgt = pair
    assert coord_index.translate(src, start, end, tgt) == []


def test_translate_with_unknown_name_is_empty(coord_index, pair):
    src, tgt = pair
    assert coord_index.translate("__no_such_haplotype__", 0, 10, tgt) == []
    assert coord_index.translate(src, 0, 10, "__no_such_haplotype__") == []


def test_translation_round_trips(coord_index, pair):
    """A base translated to the target and back lands on itself."""
    src, tgt = pair
    forward = coord_index.translate(src, 0, 500, tgt)
    assert forward
    checked = 0
    for rec in forward[::25]:
        back = coord_index.translate(rec.haplotype, rec.end, rec.end + 1, src)
        hits = [b for b in back if b.start == rec.end and b.end == rec.start]
        assert hits, f"source {rec.start} -> target {rec.end} did not come back"
        assert all(b.strand == rec.strand for b in hits)
        checked += 1
    assert checked > 0


def test_translate_checked_matches_translate(coord_index, pair):
    src, tgt = pair
    run = coord_index.translate_checked(src, 0, 500, tgt, 1000.0)
    assert _tuples(run.intervals) == _tuples(coord_index.translate(src, 0, 500, tgt))
    assert run.timed_out is False
    assert run.elapsed_ms >= 0


# --------------------------------------------------------------------------- #
# lift, lift_summary
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("start,end", [(100, 99), (-5, 10), (0, 10_000_001)])
def test_lift_rejects_bad_interval(coord_index, pair, start, end):
    src, tgt = pair
    with pytest.raises(ValueError):
        coord_index.lift(src, start, end, [tgt], False, 0.0)


def test_lift_with_unknown_name_is_empty(coord_index, pair):
    src, tgt = pair
    assert coord_index.lift("__no_such_haplotype__", 0, 10, [tgt], False, 0.0).pieces == []
    assert coord_index.lift(src, 0, 10, ["__no_such_haplotype__"], False, 0.0).pieces == []


@pytest.mark.parametrize("blocks", [False, True])
def test_lift_pieces_cover_the_translation(coord_index, pair, blocks):
    """The folded pieces hold the same bases translate() returns."""
    src, tgt = pair
    pairs = _pairs(coord_index.translate(src, 0, 2000, tgt))
    run = coord_index.lift(src, 0, 2000, [tgt], blocks, 0.0)
    assert run.timed_out == []
    assert run.pieces
    for p in run.pieces:
        assert p.haplotype.startswith(tgt + "#")
        assert p.target_start < p.target_end
        assert p.strand in ("+", "-")
        if blocks:
            assert p.source_start < p.source_end
    targets = set(pairs.values())
    covered = set()
    for p in run.pieces:
        covered.update(range(p.target_start, p.target_end))
    if blocks:
        # A block spans the gaps inside it, so it holds every translated base
        # and maybe more.
        assert targets <= covered
        sources = set()
        for p in run.pieces:
            sources.update(range(p.source_start, p.source_end))
        assert set(pairs) <= sources
    else:
        assert covered == targets


def test_lift_summary_matches_translate(coord_index, pair, haplotype_names):
    src, tgt = pair
    targets = [tgt, "__no_such_haplotype__"]
    rows, timed_out = coord_index.lift_summary(src, 0, 2000, targets, 0.0)
    assert timed_out is False
    assert [r.haplotype for r in rows] == targets
    pairs = _pairs(coord_index.translate(src, 0, 2000, tgt))
    assert rows[0].mapped_bp == len(pairs)
    assert rows[0].source_start == min(pairs)
    assert rows[0].source_end == max(pairs) + 1
    assert rows[0].pieces
    assert rows[1].mapped_bp == 0
    assert rows[1].source_start == -1
    assert rows[1].pieces == []


# --------------------------------------------------------------------------- #
# translatable_haplotypes_scored
# --------------------------------------------------------------------------- #

def test_scored_lists_the_source_at_100(coord_index, pair):
    src, tgt = pair
    rows = coord_index.translatable_haplotypes_scored(src, 0, 2000)
    scores = {r.haplotype: r.coverage for r in rows}
    assert scores[src] == pytest.approx(100.0)
    assert tgt in scores
    assert all(0.0 < c <= 100.0 for c in scores.values())
    assert [r.covered_bp for r in rows] == sorted((r.covered_bp for r in rows), reverse=True)


def test_scored_min_coverage_filters(coord_index, pair):
    src, _ = pair
    everything = coord_index.translatable_haplotypes_scored(src, 0, 2000)
    kept = coord_index.translatable_haplotypes_scored(src, 0, 2000, 99.9)
    assert {r.haplotype for r in kept} == {r.haplotype for r in everything if r.coverage >= 99.9}


def test_scored_rejects_unknown_source_and_bad_interval(coord_index, pair):
    src, _ = pair
    with pytest.raises(ValueError):
        coord_index.translatable_haplotypes_scored("__no_such_haplotype__", 0, 10)
    with pytest.raises(ValueError):
        coord_index.translatable_haplotypes_scored(src, 10, 5)
    with pytest.raises(ValueError):
        coord_index.translatable_haplotypes_scored(src, 0, 10_000_001)
