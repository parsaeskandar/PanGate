# PanGate

The backend of the pangenome tools in the UCSC Genome Browser. It sits between
the browser and a pangenome graph and answers three kinds of requests:

- **Map** a sequence to the graph and report which haplotypes carry it.
- **Surject** a mapped sequence onto any haplotype, with no per-haplotype index.
- **Lift** a region from one haplotype to any other, or to all of them at once.

Mapping and surjection are done by `vg giraffe-server`, which PanGate starts
and talks to. Liftover, haplotype scoring and the anchors that guide
surjection come from PanGate's own index code, which needs only the graph
(GBZ) and its SequenceLocate index (`.sri`).

## Parts

| Folder | What it is |
|---|---|
| `src/` | The native index: translation, liftover, haplotype scoring, surjection anchors, and the Python bindings (`liftover_ext`). |
| `tools/` | Command-line tools: `sri_build`, `sri_anchors`, `sequence_translate`. |
| `pangate/` | The Python package: the `vg giraffe-server` client, the middleware that combines it with the index, and the HTTP API. |
| `tests/` | Unit tests, end-to-end scripts, and a check of `vg giraffe-server` against saved output. |
| `docs/` | The HTTP endpoints for liftover and surjection, and the `vg giraffe-server` protocol. |

## Build

PanGate builds against a built [vg](https://github.com/vgteam/vg) tree, so it
uses the same gbwt, gbwtgraph, libhandlegraph and sdsl as the `vg` it runs.
The vg must have the `giraffe-server` subcommand. It also needs Python 3 with
pybind11, zstd and OpenSSL's libcrypto.

```bash
make VG_DIR=/path/to/vg
```

This makes `liftover_ext.so` in the repo root and the tools in `bin/`.

## Indexes

| File | Made by |
|---|---|
| `graph.gbz` | vg |
| `graph.dist`, `graph.min`, `graph.zipcodes` | `vg autoindex` or `vg index` / `vg minimizer`, with long-read minimizers for the long-read presets |
| `graph.sri` | `bin/sri_build graph.gbz graph.sri` |

The `.sri` must be built from the same GBZ it is loaded with.

## Run the API

```bash
PANGENOME_API_TOKEN=... python3 -m pangate.pangenome_api \
    --vg /path/to/vg/bin/vg --gbz graph.gbz --sri graph.sri \
    --minimizer graph.min --dist graph.dist --zipcodes graph.zipcodes \
    --threads 16 --port 8791
```

The service listens on localhost and answers `/healthz` while the indexes
load. Without `PANGENOME_API_TOKEN` it runs with authentication off and says
so. `--stub` starts it with canned answers and no indexes. The endpoints are
listed at the top of `pangate/pangenome_api.py`; `docs/liftover_api.md` and
`docs/surject_all_api.md` describe the two largest ones.

## Use it from Python

```python
import liftover_ext

index = liftover_ext.Index()
index.load("graph.gbz", "graph.sri")

# Where does this region of CHM13 land on two other haplotypes?
run = index.lift("CHM13#0#chr20", 1_000_000, 1_050_000, ["GRCh38#0", "HG002#1"], False, 0.0)
for piece in run.pieces:
    print(piece.haplotype, piece.target_start, piece.target_end, piece.strand)
```

`pangate.PangenomeMiddleware.from_paths(...)` gives the same index together
with a running `vg giraffe-server`, for mapping and surjection.

## Tests

```bash
make VG_DIR=/path/to/vg test
```

This runs the C++ check of the interval folding and the pytest suite on a
small chrM graph. Tests that need reads or their own graphs call the `vg` in
`VG_DIR`.

| Also in `tests/` | What it does |
|---|---|
| `integration/test_anchor_surject.py` | Compares anchor-based surjection with vg's own surjection, read by read, on a running server. |
| `integration/smoke_test_middleware.py` | A short run of the whole pipeline, or an interactive session. |
| `integration/soak_test_persistent_giraffe.py` | Keeps one `vg giraffe-server` busy for a long time. |
| `giraffe_server/check.sh` | Sends a fixed set of requests to `vg giraffe-server` under 14 configs and compares the answers with a saved baseline. |

## License

MIT. See `LICENSE`.
