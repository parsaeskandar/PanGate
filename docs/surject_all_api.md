# Surjecting a mapped sequence onto every haplotype — browser integration

One call, after mapping, returns the read surjected onto **every haplotype that
carries it**. The server computes them all at once (a single anchor pass, then
all surjections in parallel), so 50 haplotypes cost about as much as one.

The coordinate rule, timings and cache behaviour below were verified against a
running server; field meanings come from the server code. Values shown in the
JSON examples are real output where given, and `…` elsewhere.

---

## The flow

```
1. POST /api/v1/map            submit sequence(s)            -> job_id
2. GET  /api/v1/map/{job_id}   poll until status == "done"   -> coverage list per haplotype
3. POST /api/v1/surject_all    once per sequence             -> surjection for every carrying haplotype
4. user clicks a haplotype:
     in step 3's results?  -> use that record. No request needed.
     not in them?          -> POST /api/v1/surject {tgt: ...}   (~1-1.5 s, then cached)
```

Step 2 already gives you the ranked haplotype list with **Coverage** and
**Identity**, so render that immediately and fire step 3 in the background.
Step 3 takes seconds; the user should not have to wait for it to see the list.

---

## Authentication

Same as every other endpoint: send `X-Pangenome-Token: <token>` or
`Authorization: Bearer <token>`.

---

## POST /api/v1/surject_all

### Request

```json
{
  "job_id": "3f2a…",
  "name": "my_sequence",
  "index": 0,
  "min_coverage": 50,
  "max_targets": 50
}
```

| field | type | default | meaning |
|---|---|---|---|
| `job_id` | string | — | the job from `/api/v1/map` |
| `name` | string | — | the sequence's `name`, exactly as you submitted it |
| `index` | int | `0` | which alignment of that sequence; `0` is the primary. Only matters if you asked for multiple mappings. |
| `gaf` | string | — | alternative to `job_id` + `name`: a raw graph-alignment GAF line |
| `min_coverage` | number, 0–100 | `50` | only haplotypes whose coverage of this alignment is at least this |
| `max_targets` | int ≥ 1 | `50` | at most this many, best coverage first. The server caps it at 500. |

Supply either `job_id` + `name`, or `gaf`.

### Response — 200

```json
{
  "min_coverage": 50.0,
  "max_targets": 50,
  "candidates": 222,
  "truncated": true,
  "haplotypes": [
    {
      "requested": "HG02698#1",
      "haplotype": "HG02698#1#CM086827.1#7805917",
      "status": "ok",
      "strand": "+",
      "query_start": …,
      "query_end": …,
      "target_start": 319010,
      "target_end": 369012,
      "cigar": "…",
      "matches": …, "mismatches": …, "inserted": …, "deleted": …,
      "aligned_bases": …,
      "identity": 0.988335,
      "score": …,
      "mapping_quality": …,
      "coverage": 99.91,
      "graph_identity": 98.87
    }
  ]
}
```

Top level:

| field | meaning |
|---|---|
| `candidates` | how many haplotypes met `min_coverage` |
| `truncated` | `true` when `candidates > max_targets`, i.e. some qualifying haplotypes were not surjected. Show a "show more" control, or raise `max_targets`. |
| `haplotypes` | one record per surjected haplotype, sorted by `coverage`, highest first |

### Per-haplotype record

| field | meaning |
|---|---|
| `requested` | the haplotype name, e.g. `HG02698#1`. **Present on every record.** Use this as the key. |
| `haplotype` | the exact path fragment the read landed on. **Use this for coordinates** (see below). On a failed record it is the requested name. |
| `status` | `"ok"`, or why there is no alignment — see *Statuses* |
| `strand` | `+` or `-`, relative to the target path's forward strand |
| `query_start`, `query_end` | 0-based, half-open, on the sequence **as you submitted it** |
| `target_start`, `target_end` | 0-based, half-open, on the target's forward strand, **local to the fragment** in `haplotype` |
| `cigar` | SAM convention: in the target's forward orientation. For `-` the query is reverse-complemented. |
| `matches`, `mismatches`, `inserted`, `deleted`, `aligned_bases` | exact edit counts of the surjected alignment |
| `identity` | **fraction 0–1**: `matches / aligned_bases` of the surjected alignment |
| `score` | alignment score of the surjected alignment |
| `mapping_quality` | the mapper's MAPQ for the read's **graph** placement — the **same value on every haplotype record**. Depends on read length; see *Showing MAPQ*. |
| `coverage` | **percent 0–100**: same number as **Coverage** in the map result's list |
| `graph_identity` | **percent 0–100**: same number as **Identity** in the map result's list. Absent if the aligner gave no match information. |

Units: `identity` is a fraction while `coverage` and `graph_identity` are
percents. That is how the existing fields have always been reported. If you
display them next to each other, multiply `identity` by 100.

Two "identities" — use the one that fits what the column shows:
- `graph_identity`: how well the read agrees with the haplotype's graph nodes.
  This is the number in the map result's list.
- `identity`: how well the actual surjected alignment to that haplotype agrees.
  Use this when you draw the alignment.

### Statuses

| `status` | meaning | show |
|---|---|---|
| `ok` | aligned | the alignment |
| `no_anchors` | the read shares no graph node with this haplotype; `detail` says more | "not present" |
| `surjection_failed` | anchors existed but no alignment could be built | "no alignment" |
| `error` | the batch call itself failed; `detail` has the reason | retry, or report |

Non-`ok` records carry only `requested`, `haplotype`, `status`, `coverage`
(and `detail` / `graph_identity` when present).

---

## Coordinates: fragment-local → contig

A haplotype's contig is stored as one or more **fragments**, and `target_start`
/ `target_end` are relative to the start of the fragment named in `haplotype`.
To place an alignment on the contig, add the fragment's offset. The offset is
written into the name, in one of three forms:

| `haplotype` looks like | contig | fragment offset |
|---|---|---|
| `GRCh38#0#chr8[12338152]` | `GRCh38#0#chr8` | `12338152` |
| `HG03471#1#CM087524.1#87681747` | `HG03471#1#CM087524.1` | `87681747` |
| `CHM13#0#chr8` | `CHM13#0#chr8` | `0` (not fragmented) |

**contig coordinate = offset + `target_start`** (and likewise for `target_end`).

```js
// Fragment-local surjection coordinates -> contig coordinates.
function toContig(name, start, end) {
  let m = name.match(/^(.*)\[(\d+)\]$/);           // reference paths: contig[offset]
  if (m) { const o = +m[2]; return { contig: m[1], start: o + start, end: o + end }; }
  const p = name.split('#');                       // haplotype paths: sample#hap#contig#offset
  if (p.length === 4) { const o = +p[3]; return { contig: p.slice(0, 3).join('#'), start: o + start, end: o + end }; }
  return { contig: name, start, end };             // unfragmented
}
```

Verified on reads cut at known positions, on both strands:
`GRCh38#0#chr8[12338152]` at local 1,000,000 → contig 13,338,152;
`HG03471#1#CM087524.1#87681747` at local 2,000,000 → contig 89,681,747;
`CHM13#0#chr8` at 20,000,000 → 20,000,000.

---

## Switching to a haplotype outside the set

For a haplotype that wasn't in `surject_all`'s results (below `min_coverage`,
or cut off by `max_targets`):

```json
POST /api/v1/surject
{ "tgt": "CHM13#0", "job_id": "3f2a…", "name": "my_sequence", "index": 0 }
```

```json
{ "haplotype": "CHM13#0",
  "surjection": { "status": "ok", "target": "CHM13#0#chr8", "position": 20000000,
                  "strand": "+", "cigar": "…", "identity": …, "matches": …, … } }
```

Note the different shape: here `target` is the fragment name and `position` is
the fragment-local start, so the same `toContig` rule applies. The first request
for a haplotype takes about 1–1.5 s. The result is cached, so asking again
takes about 2 ms, as does `/surject` for anything `surject_all` already did.

---

## Errors and lifecycle

| code | when | what to do |
|---|---|---|
| 400 | malformed request (missing `name`, `min_coverage` outside 0–100, …) | fix the request |
| 404 | unknown or expired `job_id`, unknown `name`, `index` out of range | **re-submit `/api/v1/map`** |
| 503 | server still loading its indexes | retry after a few seconds |
| 500 | internal failure; body has the reason | report it |

Error body: `{"status": "error", "error": "<reason>"}`.

**Jobs expire after 30 minutes** by default. The cached surjections go with
them, so after a 404 you re-map, and the first `surject_all` on the new job
recomputes.

---

## Timing to expect

Measured with 32 server threads:

| sequence | 20 haplotypes | 50 haplotypes |
|---|---|---|
| 10 kb | ~1.5 s | ~3 s |
| 50 kb | 1.3–2.6 s | 2–5 s |
| 100 kb | ~4.4 s | ~5.3 s |
| 50 kb in a segmental duplication | ~6 s | ~10 s |

- A record from `surject_all`: no request needed.
- `/surject` to an already-surjected haplotype: ~2 ms.
- `/surject` to a new haplotype: ~1–1.5 s.
- Calling `surject_all` again on the same sequence: ~0.6 s (surjections are
  cached, but coverage is recomputed). Keep the first response rather than
  re-asking.

`surject_all` is synchronous. Give the HTTP request a timeout of at least 60 s.

---

## Showing MAPQ

MAPQ is worth showing, but it means something narrower than it looks.

**What it measures.** How confident the mapper is that the read sits at *this
place in the graph* rather than somewhere else. It is computed once per read
alignment, before surjection, and surjection copies it unchanged. So every
haplotype record from `surject_all` carries **the same** `mapping_quality`. It
tells you nothing about one haplotype versus another. Show it **once per
alignment**, next to the read, not as a column in the haplotype table.

**It depends on read length.** MAPQ comes from the gap between the best
alignment's score and the runner-up's, and scores add up per base. Nothing in
the current settings corrects for length, so a longer read gets a higher MAPQ
from the same evidence. A perfectly unique short sequence cannot reach 60.
Measured on exact sequences from unique loci: 1 kb scores 4, 5 kb 22, 10 kb 47,
and only around 20 kb does a unique sequence reach the cap of 60.

So:

- **Never compare MAPQ across sequences of different lengths**, and never apply
  one fixed threshold to all of them. A low MAPQ on a short sequence is
  expected and is not evidence of ambiguity.
- **Display it with the query length**, e.g. `MAPQ 7 (1.0 kb query)`, so the
  number is read in context.
- **Secondary alignments (`index` ≥ 1) always report 0.** That is a label, not a
  score; show them as "secondary" rather than as "MAPQ 0".
- **On long sequences, a low MAPQ is a real warning.** In near-identical
  segmental duplications the mapper may be unable to tell copies apart and may
  place the read on the other copy; every surjection then follows that
  placement. Example: a 5 kb sequence cut from GRCh38 chr8:8,100,000 (8p23.1,
  inverted duplications) mapped with MAPQ 1 and surjected to chr8:7,182,499 on
  the opposite strand.

---

## Checklist

- [ ] Show the map result's Coverage/Identity list right away; call `surject_all` in the background.
- [ ] Key records by `requested`; get coordinates from `haplotype` via `toContig`.
- [ ] Coordinates are 0-based, half-open. Add 1 to the start for 1-based display.
- [ ] `identity` is 0–1; `coverage` and `graph_identity` are 0–100.
- [ ] For `-` strand, `query_start/end` are on the sequence as submitted; the CIGAR runs along the target's forward strand.
- [ ] When `truncated` is true, offer a way to see more (raise `max_targets`).
- [ ] Treat 404 as "re-map".
- [ ] Show `mapping_quality` once per alignment, with the query length beside it; never apply a fixed MAPQ threshold across lengths.
- [ ] Show secondary alignments (`index` ≥ 1) as "secondary", not "MAPQ 0".
