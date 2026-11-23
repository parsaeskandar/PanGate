"""Coordinate translation across inverted blocks.

Two haplotypes can traverse shared sequence in opposite directions. A node
walked the other way round is the reverse strand of the same node, so the
translation reports those bases with strand '-' and target offsets that run
backward.

Two graphs, because they fail differently:

  contained   the query is inside the inverted block, so nothing matches on
              the forward strand.
  boundary    the query spans the inversion boundary: collinear flanks around
              an inverted core. A translation that only looks at one strand
              returns the flanks and silently drops the core.

A third graph has no rearrangement and is the control.

A record from translate() is one base: ``start`` is the source offset and
``end`` is the target offset.
"""
from __future__ import annotations

import subprocess

import pytest

from conftest import build_sri

pytestmark = pytest.mark.needs_vg

# --- Fixture A: query contained in the inverted block ------------------------
#   S1#1#chr1  >1>2>3>4    nodes 1,2,3,4 forward
#   S2#2#chr1  >5<3<2>6    nodes 3,2 REVERSED, flanked by private 5 and 6
# Lengths 1=16 2=12 3=16 4=13 5=12 6=12 give:
#   S1:  1 [0,16)  2 [16,28)  3 [28,44)  4 [44,57)     total 57
#   S2:  5 [0,12)  3 [12,28)  2 [28,40)  6 [40,52)     total 52
# Nodes 1 and 4 are private to S1, so NOTHING matches on the forward strand.
GFA_CONTAINED = """H\tVN:Z:1.1
S\t1\tAAAACCCCGGGGTTTT
S\t2\tACGTACGTACGT
S\t3\tTTTTGGGGCCCCAAAA
S\t4\tGATTACAGATTAC
S\t5\tCCCCCCCCCCCC
S\t6\tGGGGGGGGGGGG
W\tS1\t1\tchr1\t0\t57\t>1>2>3>4
W\tS2\t2\tchr1\t0\t52\t>5<3<2>6
L\t1\t+\t2\t+\t0M
L\t2\t+\t3\t+\t0M
L\t3\t+\t4\t+\t0M
L\t5\t+\t3\t-\t0M
L\t3\t-\t2\t-\t0M
L\t2\t-\t6\t+\t0M
"""

# --- Fixture B: query spans the inversion boundary ---------------------------
#   S1#1#chr1  >1>2>3>4    nodes 1,2,3,4 forward
#   S2#2#chr1  >1<3<2>4    SAME flanks 1 and 4, core 2,3 REVERSED
# Lengths 1=16 2=12 3=16 4=13 give (both haplotypes 57bp):
#   S1:  1 [0,16)  2 [16,28)  3 [28,44)  4 [44,57)
#   S2:  1 [0,16)  3 [16,32)  2 [32,44)  4 [44,57)
# So a query over the whole contig must produce THREE blocks: '+' flank,
# '-' core, '+' flank.
#
# Sequences are deliberately NOT reverse-complement palindromes here (several in
# fixture A are), so a spurious orientation match cannot pass for a real one.
GFA_BOUNDARY = """H\tVN:Z:1.1
S\t1\tACGTACGTTTGGCCAA
S\t2\tGGATTCCAGTAC
S\t3\tTTACCGGATCAGGTTA
S\t4\tGATTACAGATTAC
W\tS1\t1\tchr1\t0\t57\t>1>2>3>4
W\tS2\t2\tchr1\t0\t57\t>1<3<2>4
L\t1\t+\t2\t+\t0M
L\t2\t+\t3\t+\t0M
L\t3\t+\t4\t+\t0M
L\t1\t+\t3\t-\t0M
L\t3\t-\t2\t-\t0M
L\t2\t-\t4\t+\t0M
"""


# --- Control fixture: NO rearrangement at all --------------------------------
#   S1#1#chr1  >1>2>3>4
#   S2#2#chr1  >1>2>3>4    the SAME walk, as a second haplotype
# Every base is shared in the same orientation, so translation must be the
# identity: src == tgt everywhere, strand '+'. This exists to tell two very
# different failures apart. If the inversion tests fail but this passes, the
# orientation handling is at fault. If this fails too, the problem is below
# orientation entirely, and the inversion tests are not evidence of anything.
GFA_COLLINEAR = """H\tVN:Z:1.1
S\t1\tACGTACGTTTGGCCAA
S\t2\tGGATTCCAGTAC
S\t3\tTTACCGGATCAGGTTA
S\t4\tGATTACAGATTAC
W\tS1\t1\tchr1\t0\t57\t>1>2>3>4
W\tS2\t2\tchr1\t0\t57\t>1>2>3>4
L\t1\t+\t2\t+\t0M
L\t2\t+\t3\t+\t0M
L\t3\t+\t4\t+\t0M
"""

SRC_CONTIG = "S1#1#chr1"
TGT_HAP = "S2#2"

# Ground truth. On an inverted block the source and target offsets sum to a
# constant: target = (target_path_length - 1) - reverse_sequence_offset, and the
# two shared nodes are adjacent in both haplotypes. Derived, not guessed:
#   fixture A: S2 is 52bp, shared core is S1[16,44) -> src + tgt == 55
#   fixture B: S2 is 57bp, shared core is S1[16,44) -> src + tgt == 59
CORE_SRC_START, CORE_SRC_END = 16, 44
CONTAINED_SUM = 55
BOUNDARY_SUM = 59
BOUNDARY_LEN = 57


def _build_index(liftover, vg, directory, gfa_text: str):
    """Build the GBZ and .sri of one embedded graph, then load them."""
    gfa = directory / "graph.gfa"
    gfa.write_text(gfa_text)
    gbz = directory / "graph.gbz"
    proc = subprocess.run([vg, "gbwt", "--gbz-format", "-g", str(gbz), "-G", str(gfa)],
                          capture_output=True, text=True)
    if proc.returncode != 0 or not gbz.exists():
        pytest.fail(f"vg gbwt failed (rc={proc.returncode}): {proc.stderr[-600:]}")
    sri = directory / "graph.sri"
    build_sri(gbz, sri)
    idx = liftover.Index()
    idx.load(str(gbz), str(sri))
    return idx


@pytest.fixture(scope="module")
def collinear_index(liftover, vg, tmp_path_factory):
    return _build_index(liftover, vg, tmp_path_factory.mktemp("collinear"), GFA_COLLINEAR)


@pytest.fixture(scope="module")
def contained_index(liftover, vg, tmp_path_factory):
    return _build_index(liftover, vg, tmp_path_factory.mktemp("contained"), GFA_CONTAINED)


@pytest.fixture(scope="module")
def boundary_index(liftover, vg, tmp_path_factory):
    return _build_index(liftover, vg, tmp_path_factory.mktemp("boundary"), GFA_BOUNDARY)


def _pairs(recs, strand=None):
    """{source_offset: target_offset} for the records on one strand."""
    return {r.start: r.end for r in recs if strand is None or r.strand == strand}


def _describe(recs):
    return sorted((r.start, r.end, r.strand) for r in recs)



# ── Control: plain collinear homology, no rearrangement ─────────────────────

def test_control_collinear_translates_at_all(collinear_index):
    """Baseline. Two haplotypes over the identical node walk must translate.

    If this fails, the inversion tests below say nothing about orientation
    handling.
    """
    res = collinear_index.translate(SRC_CONTIG, 0, BOUNDARY_LEN, TGT_HAP)
    assert res, (
        "two haplotypes over the SAME node walk produced no translation at all; "
        "this is a failure below orientation handling"
    )


def test_control_collinear_is_the_identity(collinear_index):
    """Identical walks means every mapped base satisfies src == tgt, '+'."""
    res = collinear_index.translate(SRC_CONTIG, 0, BOUNDARY_LEN, TGT_HAP)
    assert res, "no intervals (see test_control_collinear_translates_at_all)"
    assert all(r.strand == "+" for r in res), (
        f"collinear graph reported a reverse strand: {_describe(res)[:10]}"
    )
    wrong = {s: t for s, t in _pairs(res).items() if t != s}
    assert not wrong, f"expected src == tgt everywhere, got {sorted(wrong.items())[:10]}"
    assert len(_pairs(res)) == BOUNDARY_LEN, (
        f"only {len(_pairs(res))} of 57 bases mapped: {_describe(res)[:10]}"
    )


# ── Fixture A: inversion fully contained in the query ────────────────────────

def test_contained_fixture_has_both_haplotypes(contained_index):
    """Guards the fixture itself: if the graph or its metadata changes, the
    orientation tests below would skip or pass for the wrong reason."""
    names = contained_index.get_haplotype_names()
    assert any(n.startswith("S1#1") for n in names), names
    assert any(n.startswith("S2#2") for n in names), names


def test_contained_inversion_is_translated_at_all(contained_index):
    """The inverted block must translate to SOMETHING on the other haplotype."""
    res = contained_index.translate(SRC_CONTIG, CORE_SRC_START, CORE_SRC_END,
                                    TGT_HAP)
    assert res, (
        f"{SRC_CONTIG}[{CORE_SRC_START},{CORE_SRC_END}) -> {TGT_HAP} produced no "
        "intervals; the block is shared, only its orientation differs"
    )


def test_contained_inversion_maps_to_the_right_bases(contained_index):
    """Every mapped base must satisfy src + tgt == 55, the exact relation for
    this fixture -- not merely land near the right span."""
    res = contained_index.translate(SRC_CONTIG, CORE_SRC_START, CORE_SRC_END,
                                    TGT_HAP)
    assert res, "no intervals (see test_contained_inversion_is_translated_at_all)"
    pairs = _pairs(res)
    wrong = {s: t for s, t in pairs.items() if s + t != CONTAINED_SUM}
    assert not wrong, (
        f"expected src + tgt == {CONTAINED_SUM} for every mapped base, "
        f"got {sorted(wrong.items())[:10]} (all: {_describe(res)[:10]})"
    )
    assert len(pairs) == CORE_SRC_END - CORE_SRC_START, f"only {len(pairs)} bases mapped: {_describe(res)}"


def test_contained_inversion_reports_minus_strand(contained_index):
    """The whole point: an inverted correspondence must be reported as '-'."""
    res = contained_index.translate(SRC_CONTIG, CORE_SRC_START, CORE_SRC_END,
                                    TGT_HAP)
    assert res, "no intervals (see test_contained_inversion_is_translated_at_all)"
    assert all(r.strand == "-" for r in res), (
        f"inverted block reported as forward: {_describe(res)}"
    )


def test_inverted_haplotype_is_still_discoverable(contained_index):
    """The inverted haplotype must be listed as reachable, since it also
    translates."""
    names = contained_index.get_haplotype_names()
    assert next((n for n in names if n.startswith("S2#2")), None), names
    reachable = [r.haplotype for r in contained_index.translatable_haplotypes_scored(
        SRC_CONTIG, CORE_SRC_START, CORE_SRC_END)]
    assert any(h.startswith("S2#2") for h in reachable), (
        f"inverted haplotype not discoverable at all: {reachable}"
    )


# ── Fixture B: query spans the inversion boundary ────────────────────────────

def test_boundary_fixture_has_both_haplotypes(boundary_index):
    names = boundary_index.get_haplotype_names()
    assert any(n.startswith("S1#1") for n in names), names
    assert any(n.startswith("S2#2") for n in names), names


def test_boundary_query_reports_both_strands(boundary_index):
    """The flanks translate on the forward strand and the core on the reverse
    strand. Both must be present."""
    res = boundary_index.translate(SRC_CONTIG, 0, BOUNDARY_LEN, TGT_HAP)
    assert res, "whole-contig query produced no intervals at all"
    strands = {r.strand for r in res}
    assert strands == {"+", "-"}, (
        f"expected collinear flanks ('+') AND an inverted core ('-'), got "
        f"strands={sorted(strands)}: {_describe(res)}"
    )


def test_boundary_flanks_map_collinearly(boundary_index):
    """The flanks are identical in both haplotypes, so src == tgt there."""
    res = boundary_index.translate(SRC_CONTIG, 0, BOUNDARY_LEN, TGT_HAP)
    assert res, "no intervals (see test_boundary_query_reports_both_strands)"
    fwd = _pairs(res, "+")
    assert fwd, f"no forward-strand bases at all: {_describe(res)}"
    wrong = {s: t for s, t in fwd.items() if t != s}
    assert not wrong, (
        f"flanks are identical in both haplotypes so src == tgt; "
        f"got {sorted(wrong.items())[:10]}"
    )
    # Both flanks, every base.
    assert set(fwd) == set(range(0, CORE_SRC_START)) | set(range(CORE_SRC_END, BOUNDARY_LEN)), (
        f"flank bases missing: {sorted(fwd)}")


def test_boundary_core_is_inverted_and_exact(boundary_index):
    """The core must be reported as '-' and map to exactly the right bases."""
    res = boundary_index.translate(SRC_CONTIG, 0, BOUNDARY_LEN, TGT_HAP)
    assert res, "no intervals (see test_boundary_query_reports_both_strands)"
    rev = _pairs(res, "-")
    assert rev, (
        f"the inverted core was dropped entirely -- this is the silent-hole "
        f"failure: {_describe(res)}"
    )
    off_core = {s: t for s, t in rev.items()
                if not (CORE_SRC_START <= s < CORE_SRC_END)}
    assert not off_core, (
        f"'-' strand reported outside the inverted core [16,44): "
        f"{sorted(off_core.items())[:10]}"
    )
    wrong = {s: t for s, t in rev.items() if s + t != BOUNDARY_SUM}
    assert not wrong, (
        f"expected src + tgt == {BOUNDARY_SUM} across the inverted core, "
        f"got {sorted(wrong.items())[:10]}"
    )
    assert len(rev) == CORE_SRC_END - CORE_SRC_START, (
        f"only {len(rev)} of 28 core bases mapped: {sorted(rev.items())}"
    )


def test_boundary_core_not_silently_claimed_as_forward(boundary_index):
    """The failure mode that is worse than returning nothing: reporting the
    inverted core as a forward match."""
    res = boundary_index.translate(SRC_CONTIG, 0, BOUNDARY_LEN, TGT_HAP)
    assert res, "no intervals (see test_boundary_query_reports_both_strands)"
    bogus = {s: t for s, t in _pairs(res, "+").items()
             if CORE_SRC_START <= s < CORE_SRC_END}
    assert not bogus, (
        f"inverted core reported on the forward strand: "
        f"{sorted(bogus.items())[:10]}"
    )

