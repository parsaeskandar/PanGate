# How it works

This page is for someone who will change the code. It says what the pieces
are, what each one computes, and where it is in the source.

## The pieces

```
client --HTTP--> pangate.pangenome_api
                    |
                    +-- liftover_ext (in the same process)
                    |      GBZ + .sri: liftover, haplotype scoring, anchors
                    |
                    +-- vg giraffe-server (one child process, over pipes)
                           GBZ + dist + min + zipcodes: mapping, surjection
```

There is one Python process. It holds PanGate's index in memory, and it keeps
one `vg giraffe-server` running and talks to it over its standard input and
output. The text protocol between the two is in
[giraffe_server_protocol.md](giraffe_server_protocol.md).

## The graph and the two indexes

A pangenome graph has nodes that hold sequence, and every genome in it is a
**path**: a walk over nodes, each taken forward or backward. The **GBZ** file
holds the graph and a **GBWT**, a compressed index of all the paths. For one
node, the GBWT can list every visit that any path makes to it.

What the GBWT does not know is where on its path a visit is, in bases. That
is what the **SequenceLocate index** (`.sri`) adds. It is part of the gbwt
library, and it answers two questions:

| Call | Question |
|---|---|
| `decompressSA(node)`, `locateForward(state)` | For every visit to this node: which path, and at which base offset? |
| `locateSequence(path, offset)` | Which node is at this base offset of this path, and where is that in the GBWT? |

Everything PanGate computes itself is built from these two calls and from
following a path through the GBWT one node at a time (an LF step).

## Translation

Translation turns a region of a source contig into the matching positions on
target paths. Two bases match when they are on the same node of the graph.
The code is `seqtrans::Translator` in `src/sequence_translation.cpp`.

1. Find the source path and enter it at the start of the region, with one
   `locateSequence` call.
2. Walk the source path node by node to the end of the region, adding up node
   lengths to know the source offset of each node.
3. For each node, find the visits of the target paths and their base offsets.
4. Write one record per node: a source range and the target range it matches,
   with the strand. The strand is forward when both paths take the node in
   the same direction.

Step 3 has two modes:

| Mode | How | When |
|---|---|---|
| SCAN | Asks the index at every source node and keeps the visits of the targets. One pass serves any number of targets. | Liftover to 8 or more targets. |
| WALK | Asks the index only until the target is found, then follows the target path through the GBWT and joins the two walks on the nodes they share. | Liftover to fewer targets, and single translations. |

A node on HPRC v2.0 has about 146 visits, so SCAN looks at many visits to
keep a few. WALK avoids that when the targets are few.

## Folding

One record per node is too fine for a client. Folding joins records into
pieces. The code is `src/lift_fold.hpp`, and its test is
`tests/test_lift_fold.cpp`.

| Output | A piece is |
|---|---|
| Intervals | The longest stretch on the target that goes in one direction. |
| Blocks | The longest stretch with no gap on either side, so an insertion or deletion ends a block. |

Records are grouped by target path before folding. Two paths of one contig
are folded apart, and so are two copies of a region on one path. If copies
were folded together, the target position would jump back and forth and one
clean piece would turn into thousands.

The summary form of liftover is the intervals of one target, plus how many
source bases they cover.

## Haplotype scoring

Given an alignment of a sequence to the graph (a GAF line), which haplotypes
carry that sequence? The code is `Index::haplotype_coverage` in
`src/index.cpp`.

For each node of the alignment, the index lists the haplotypes that visit it.
A haplotype is credited with the bases of the sequence that are aligned to
that node.

| Number | Meaning |
|---|---|
| `coverage` | Credited bases as a share of the sequence length. |
| `identity` | The credited bases that are also matches, as a share of the sequence length. It needs the `cs` tag of the GAF line. |

This is a score per node, not an alignment. It does not check that the shared
nodes come in the same order on the haplotype. The surjected alignment is the
exact answer; the score is the fast way to rank all haplotypes.

`translatable_haplotypes_scored` does the same for a region of a contig in
place of an alignment.

## Surjection anchors

**Surjection** places a graph alignment on one path, as a position and a
CIGAR string. vg does this for paths it has indexed in advance, which is not
practical for every haplotype of a large graph.

PanGate makes it work for any path by giving vg **anchors**: for each node of
the alignment that the target path also visits, the position of that visit on
the target path. With anchors, vg does not need its own index of the path.
The code is `srianchor::Builder` in `src/sri_anchor_builder.cpp`.

1. Read the nodes of the alignment from the GAF line.
2. Find the paths that the target name stands for.
3. Call `decompressSA` once for each distinct node. Entry `k` of the answer
   is one visit: it gives the path and the base offset, and `k` itself is the
   position of the visit in the GBWT record of the node. So one call gives
   both things an anchor needs, the base offset on the path and the exact
   step of the path.
4. Keep the visits that belong to the target, and choose the target path that
   covers the most nodes of the alignment.

The exact step matters because a path can visit one node many times, in
tandem repeats and duplications, and vg must know which visit is meant.

A sequence aligned to the reverse strand of the target is handled by flipping
its nodes first, so only the forward sequence of the path is ever matched.

### The round trip

For one surjection the middleware (`pangate/pangenome_middleware.py`) does
this:

1. Builds the anchors for the GAF line and the target.
2. Sends vg a `SURJECT_WITH_ANCHORS` block: the name, the target, the length
   of the target path, and the anchors, six numbers each.
3. Reads back one frame with the surjected alignment.

For many targets, `build_surject_anchors_multi` makes the anchors of all of
them in one pass over the nodes, and the blocks are sent together, so vg
works on them in parallel.

## The Python side

| File | Role |
|---|---|
| `pangate/giraffe_server_middleware.py` | Starts `vg giraffe-server`, writes requests, reads frames, and matches answers to requests by name. Several threads can use the one server at once. |
| `pangate/pangenome_middleware.py` | Combines that client with `liftover_ext`: map, score, build anchors, surject. |
| `pangate/pangenome_api.py` | The HTTP service: validation, the job queue, the cache of finished jobs, limits and the token. |

A mapping request becomes a job. A job is mapped, each alignment is scored,
and one surjection is made. The GAF lines of a finished job are kept for
`--job-ttl` seconds, which is what lets `/api/v1/surject` and
`/api/v1/surject_all` place the same alignment on other haplotypes without
mapping again.

Liftover does not use vg at all. It runs in the request's own thread, and the
C++ code releases Python's lock while it works, so liftover requests run in
parallel with each other and with mapping.

## Where to change what

| To change | Look in |
|---|---|
| What a translation returns | `src/sequence_translation.cpp` |
| How pieces are joined | `src/lift_fold.hpp` |
| Liftover over many targets, timeouts | `Index::lift` and `lift_groups` in `src/index.cpp` |
| Scoring | `Index::haplotype_coverage` in `src/index.cpp` |
| Anchors | `src/sri_anchor_builder.cpp` |
| What Python can call | `src/bindings.cpp` |
| What is sent to vg | `pangate/giraffe_server_middleware.py` |
| Endpoints, limits, the JSON shapes | `pangate/pangenome_api.py` |

After a change, run `make VG_DIR=/path/to/vg test`. For a change to the C++
index, also compare the answers before and after on a real graph: the same
queries through both builds must give the same output, apart from what the
change is meant to alter.
