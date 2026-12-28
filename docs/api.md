# The HTTP API

Every endpoint, with a request you can paste and the answer it gives. The
examples run against the chrM graph of the quick start in the
[README](../README.md), with the token `secret` on port 8791.

Two pages go deeper on single endpoints:
[liftover_api.md](liftover_api.md) and [surject_all_api.md](surject_all_api.md).

## Overview

| Method | Path | What it does |
|---|---|---|
| `GET` | `/healthz` | State of the service. No token. |
| `GET` | `/api/v1/haplotypes` | Names of all haplotypes in the graph. |
| `POST` | `/api/v1/map` | Maps sequences to the graph. Makes a job. |
| `GET` | `/api/v1/map/{job_id}` | State and results of a job. |
| `POST` | `/api/v1/surject` | Places one mapped sequence on one haplotype. |
| `POST` | `/api/v1/surject_all` | Places one mapped sequence on every haplotype that carries it. |
| `POST` | `/api/v1/liftover` | Lifts a region of one haplotype to others. |
| `POST` | `/api/v1/liftover/targets` | Says which haplotypes a region can be lifted to. |

Requests and answers are JSON. A `POST` body is one JSON object.

## Common rules

**Token.** Every endpoint but `/healthz` needs one of these headers:

```
X-Pangenome-Token: <token>
Authorization: Bearer <token>
```

**Names.** A graph path has three parts, `sample#haplotype#contig`, like
`CHM13#0#chr20`. A *haplotype* is the first two parts, `CHM13#0`. Where a
request takes a target, either form works: a haplotype means all of its
contigs, a full name means that one contig. A liftover source is always a full
contig name.

**Coordinates.** Zero-based and half-open, in bases of the named contig:
`start` 1000 and `end` 1200 are the 200 bases from 1000 to 1199. A path that
is a piece of a contig has the offset of the piece in its name, like
`GRCh38#0#chrM[576]`, and positions on it count from that offset.

**Errors.** A failed request gets an HTTP error code and this body:

```json
{"status": "error", "error": "sequence 0 has invalid bases: !X"}
```

| Code | Meaning |
|---|---|
| 400 | The request is wrong. The message says how. |
| 401 | The token is missing or wrong. |
| 404 | Unknown path, or a job that does not exist or has expired. |
| 429 | The queue is full. Try again later. |
| 500 | The request failed inside the service. |
| 503 | The indexes are still loading. |

## `GET /healthz`

```bash
curl -s http://127.0.0.1:8791/healthz
```

```json
{"status": "ok", "ready": true, "concurrency": 0, "max_concurrent": 1,
 "queue_depth": 0, "max_queued": 32, "jobs_retained": 0, "cached_gaf_bytes": 0,
 "counters": {"submitted": 0, "completed": 0, "errored": 0, "timed_out": 0,
              "rejected_429": 0, "rejected_400": 0, "rejected_401": 0, "rejected_503": 0},
 "jobs_per_min": 0, "latency_p50_s": null, "latency_p95_s": null}
```

While the indexes load, `status` is `starting` and `ready` is `false`.

## `GET /api/v1/haplotypes`

```bash
curl -s -H "X-Pangenome-Token: secret" http://127.0.0.1:8791/api/v1/haplotypes
```

```json
{"haplotypes": ["CHM13#0", "GRCh38#0", "HG00438#2", "HG00621#2", ...]}
```

## `POST /api/v1/map`

Maps one or more sequences. The answer comes in one of two ways:

- Without `?sync=1` the call returns at once with a `job_id`, and the client
  asks `GET /api/v1/map/{job_id}` until `status` is `done` or `error`.
- With `?sync=1` the call waits and returns the finished job.

```bash
curl -s -H "X-Pangenome-Token: secret" 'http://127.0.0.1:8791/api/v1/map?sync=1' \
    -d '{"sequences":[{"name":"q1","sequence":"ACGT..."}]}'
```

Request fields:

| Field | Meaning |
|---|---|
| `sequences` | A list of `{"name", "sequence"}`. The sequence may hold `A`, `C`, `G`, `T`, `N` in either case. A missing name becomes `seq_1`, `seq_2`, and so on. |
| `options` | Optional. See below. |

The number of sequences, the length of one, and the size of the body have
limits set when the service starts (50, 100,000 and 10 MB by default).

Options:

| Option | Default | Meaning |
|---|---|---|
| `max_multimaps` | `--default-multimaps` | How many alignments per sequence to work on. At most `--max-multimaps`. |
| `surject` | `true` | Place each alignment on one path and report it as `surjection`. |
| `surject_target` | | The haplotype or contig for that. Without it, the service picks one that carries the alignment, a reference when it can. |
| `haplotype_coverage` | `true` | Report the list of haplotypes with their coverage. |
| `min_haplotype_coverage` | 0 | Leave out haplotypes below this coverage, in percent. |
| `include_zero_coverage` | `false` | Also list haplotypes that share nothing with the alignment. |
| `alignments_for` | | A list of haplotypes. Each alignment gets one placed alignment per name, in `alignments`. |
| `alignments_top` | 0 | The same, for the best N haplotypes by coverage. |

The answer without `?sync=1`:

```json
{"job_id": "5d3a725d32fa", "status": "queued", "n_sequences": 1}
```

The finished job, here with `"options": {"alignments_top": 2}`:

```json
{
 "job_id": "adc1efe2c1a4",
 "status": "done",
 "progress": {"completed": 1, "total": 1},
 "error": null,
 "results": [
  {
   "name": "q1",
   "status": "mapped",
   "error": null,
   "query_length": 300,
   "alignments": [
    {
     "primary": true,
     "score": 300,
     "mapping_quality": 4,
     "strand": "+",
     "graph_path": ">91492605>91492606>91492608>...",
     "haplotypes": {
      "count": 4,
      "names": ["CHM13#0#chrM", "GRCh38#0#chrM", "HG01978#2#MT", "HG02486#2#MT"],
      "representative": "CHM13#0#chrM",
      "representative_is_reference": true,
      "fully_covered": true,
      "coverage_percent": 100,
      "num_segments": 1,
      "mosaic": []
     },
     "haplotype_coverage": [
      {"haplotype": "CHM13#0", "coverage": 100.0, "covered_bp": 300, "identity": 100.0, "matched_bp": 300},
      {"haplotype": "HG00438#2", "coverage": 99.67, "covered_bp": 299, "identity": 99.67, "matched_bp": 299},
      ...
     ],
     "alignments": [
      {"haplotype": "CHM13#0#chrM", "requested": "CHM13#0", "status": "ok", "strand": "+",
       "query_start": 0, "query_end": 300, "target_start": 2000, "target_end": 2300,
       "cigar": "300M", "matches": 300, "mismatches": 0, "inserted": 0, "deleted": 0,
       "aligned_bases": 300, "identity": 1.0, "score": 310, "mapping_quality": 4},
      ...
     ],
     "surjection": {
      "status": "ok", "target": "CHM13#0#chrM", "position": 2000, "strand": "+",
      "score": 310, "mapping_quality": 4, "cigar": "300M", "matches": 300,
      "mismatches": 0, "inserted": 0, "deleted": 0, "aligned_bases": 300, "identity": 1.0
     }
    }
   ]
  }
 ]
}
```

What the parts mean:

| Part | Meaning |
|---|---|
| Job `status` | `queued`, `running`, `done` or `error`. On `error`, the job's `error` says why. |
| Result `status` | `mapped`, `unmapped` or `error`, per sequence. |
| `graph_path` | The walk of the alignment through the graph. `*` means the sequence did not align, even when the result says `mapped`; then `haplotypes.count` is 0 and `surjection` is `null`. |
| `haplotypes` | The paths that follow exactly the walk of the alignment. |
| `haplotype_coverage` | Every haplotype that shares nodes with the alignment, best first. `coverage` is the share of the sequence, in percent, aligned to nodes that the haplotype has. `identity` is the share that is also a match there. `identity` is missing when it could not be measured. |
| `alignments` | One placed alignment per haplotype asked for. `status` is `ok`, or says why there is none. |
| `surjection` | The alignment placed on one path. `position` is the start on `target`. |

Note the two scales: `coverage` and `identity` in `haplotype_coverage` run
from 0 to 100, and `identity` of a placed alignment runs from 0 to 1.

## `GET /api/v1/map/{job_id}`

```bash
curl -s -H "X-Pangenome-Token: secret" http://127.0.0.1:8791/api/v1/map/adc1efe2c1a4
```

The answer is the job as shown above, with the results so far while it runs.
A finished job is kept for `--job-ttl` seconds (30 minutes by default); after
that the call returns 404.

## `POST /api/v1/surject`

Places an alignment the service already has on another haplotype. Nothing is
mapped again, so this is fast.

Name the alignment by its job:

```bash
curl -s -H "X-Pangenome-Token: secret" http://127.0.0.1:8791/api/v1/surject \
    -d '{"tgt":"GRCh38#0","job_id":"adc1efe2c1a4","name":"q1","index":0}'
```

| Field | Meaning |
|---|---|
| `tgt` | The haplotype or contig to place it on. |
| `job_id`, `name` | The job and the name of the sequence in it. |
| `index` | Which alignment of that sequence, from 0. Default 0. |
| `gaf` | In place of `job_id` and `name`: the alignment itself, as one GAF line. |

```json
{"haplotype": "GRCh38#0",
 "surjection": {"status": "ok", "target": "GRCh38#0#chrM[576]", "position": 2000,
                "strand": "+", "score": 310, "mapping_quality": 4, "cigar": "300M",
                "matches": 300, "mismatches": 0, "inserted": 0, "deleted": 0,
                "aligned_bases": 300, "identity": 1.0}}
```

When it cannot be placed, the call still returns 200 and `surjection` says why:

```json
{"haplotype": "nope#3",
 "surjection": {"status": "surjection_failed", "detail": "no_anchors (unknown_path)"}}
```

A job that has expired gives 404. Then map the sequence again.

## `POST /api/v1/surject_all`

Places one alignment on every haplotype that carries enough of it, in one
call.

```bash
curl -s -H "X-Pangenome-Token: secret" http://127.0.0.1:8791/api/v1/surject_all \
    -d '{"job_id":"adc1efe2c1a4","name":"q1","max_targets":3}'
```

| Field | Default | Meaning |
|---|---|---|
| `job_id`, `name`, `index` or `gaf` | | The alignment, as for `/api/v1/surject`. |
| `min_coverage` | 50 | Only haplotypes with at least this coverage, 0 to 100. |
| `max_targets` | 50 | At most this many haplotypes, best first. The cap is 500. |

```json
{"min_coverage": 50.0, "max_targets": 3, "candidates": 44, "truncated": true,
 "haplotypes": [
  {"haplotype": "CHM13#0#chrM", "requested": "CHM13#0", "status": "ok", "strand": "+",
   "query_start": 0, "query_end": 300, "target_start": 2000, "target_end": 2300,
   "cigar": "300M", "matches": 300, "mismatches": 0, "inserted": 0, "deleted": 0,
   "aligned_bases": 300, "identity": 1.0, "score": 310, "mapping_quality": 4,
   "coverage": 100.0, "graph_identity": 100.0},
  ...
 ]}
```

`candidates` is how many haplotypes passed `min_coverage`, and `truncated`
says that `max_targets` cut the list. The results are kept with the job, so a
later `/api/v1/surject` to one of these haplotypes answers at once.

## `POST /api/v1/liftover`

Lifts a region of one contig to one or more haplotypes.

```bash
curl -s -H "X-Pangenome-Token: secret" http://127.0.0.1:8791/api/v1/liftover \
    -d '{"src":"CHM13#0#chrM","start":1000,"end":1200,"tgt":["GRCh38#0","HG00438#2"]}'
```

| Field | Default | Meaning |
|---|---|---|
| `src` | | The source contig, as a full name. |
| `start`, `end` | | The region. At most 10,000,000 bases. |
| `tgt` | | A haplotype or contig, a list of them (at most 1024), or `"*"` for every haplotype. |
| `blocks` | `false` | Return `blocks` in place of `intervals`. |
| `summary` | `false` | Return `summary` in place of `intervals`. Not together with `blocks`. |
| `timeout_ms` | 5000 | Time allowed per target, at most 60000. |

The answer has one of three shapes.

**Intervals** (the default): where the region lands, one entry per unbroken
stretch in one direction.

```json
{"intervals": [{"haplotype": "GRCh38#0#chrM", "start": 1576, "end": 1776, "strand": "+"},
               {"haplotype": "HG00438#2#MT", "start": 1576, "end": 1776, "strand": "+"}],
 "warnings": []}
```

**Blocks** (`"blocks": true`): the alignment between source and target, one
entry per gap-free stretch, so insertions and deletions stay visible.

```json
{"blocks": [{"haplotype": "GRCh38#0#chrM", "source_start": 1000, "source_end": 1200,
             "target_start": 1576, "target_end": 1776, "strand": "+"}],
 "warnings": []}
```

**Summary** (`"summary": true`): one entry per target asked for, also for
targets the region does not reach.

```json
{"summary": [
  {"haplotype": "GRCh38#0",
   "pieces": [{"contig": "chrM", "start": 1576, "end": 1776, "strand": "+",
               "source_start": 1000, "source_end": 1200}],
   "mapped_bp": 200, "source_covered": [1000, 1200]},
  {"haplotype": "nope#9", "pieces": [], "mapped_bp": 0, "source_covered": null}],
 "warnings": []}
```

A target that ran out of time is listed in `warnings` with a `reason`, and
its part of the answer may be incomplete. An unknown source or target is not
an error: it gives an empty answer.

Many targets share one pass over the source region, so all haplotypes cost
about as much as a few.

## `POST /api/v1/liftover/targets`

Says which haplotypes share graph nodes with a region, which are the ones a
liftover can reach.

```bash
curl -s -H "X-Pangenome-Token: secret" http://127.0.0.1:8791/api/v1/liftover/targets \
    -d '{"src":"CHM13#0#chrM","start":1000,"end":1200}'
```

```json
{"haplotypes": ["CHM13#0", "GRCh38#0", "HG00438#2", ...]}
```

With `"scored": true` each one comes with how much of the region it shares,
best first:

```json
{"haplotypes": [{"haplotype": "CHM13#0", "coverage": 100.0, "covered_bp": 366},
                {"haplotype": "GRCh38#0", "coverage": 100.0, "covered_bp": 366}, ...]}
```

`covered_bp` counts whole nodes, so it can be larger than the region.

| Field | Default | Meaning |
|---|---|---|
| `src`, `start`, `end` | | As for liftover. |
| `scored` | `false` | Return scores with the names. |
| `min_coverage` | 0 | With `scored`: leave out haplotypes below this, in percent. |
| `max_nodes` | 0 | With `scored`: look at no more than this many nodes of the region. 0 means all. |

## A typical session

| Step | Call |
|---|---|
| 1. Map a sequence | `POST /api/v1/map`, then `GET /api/v1/map/{job_id}` until `done`. |
| 2. Show the haplotypes | The `haplotype_coverage` list of the result. |
| 3. Place it on all of them | `POST /api/v1/surject_all` with the `job_id`. |
| 4. Place it on one more | `POST /api/v1/surject` with the `job_id` and `tgt`. |
| 5. Lift a region | `POST /api/v1/liftover`, alone or after `liftover/targets`. |
