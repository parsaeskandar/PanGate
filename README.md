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

## Documentation

| Page | What is in it |
|---|---|
| [docs/install.md](docs/install.md) | What to install, building vg, building PanGate, running the tests. |
| [docs/indexes.md](docs/indexes.md) | The five index files, the command for each, and what a whole-genome build costs. |
| [docs/running.md](docs/running.md) | Every flag, the token, a systemd unit, the log, what to do after a change. |
| [docs/api.md](docs/api.md) | Every endpoint, with a request and its answer. |
| [docs/liftover_api.md](docs/liftover_api.md) | The liftover endpoint in detail. |
| [docs/surject_all_api.md](docs/surject_all_api.md) | Surjection onto every haplotype in detail. |
| [docs/giraffe_server_protocol.md](docs/giraffe_server_protocol.md) | What PanGate and `vg giraffe-server` send each other. |
| [docs/how_it_works.md](docs/how_it_works.md) | The index, translation, folding, scoring and anchors, for someone who will change the code. |
| [docs/troubleshooting.md](docs/troubleshooting.md) | Symptoms, causes and fixes. |

## Quick start

This goes from a fresh clone to a mapped sequence on the small chrM graph that
comes with the tests. It needs a built [vg](https://github.com/vgteam/vg) with
the `giraffe-server` subcommand; [docs/install.md](docs/install.md) has the
details.

Build, with `VG_DIR` set to the top of the vg tree:

```bash
export VG_DIR=/path/to/vg
make VG_DIR=$VG_DIR
```

Make the indexes for the test graph. This takes a few seconds:

```bash
mkdir demo
cp tests/data/chrM.gbz demo/graph.gbz
$VG_DIR/bin/vg index -j demo/graph.dist demo/graph.gbz
$VG_DIR/bin/vg minimizer -k 31 -w 50 -W -d demo/graph.dist \
    -z demo/graph.zipcodes -o demo/graph.min demo/graph.gbz
bin/sri_build demo/graph.gbz demo/graph.sri
```

Start the service, here with the token `secret`:

```bash
PANGENOME_API_TOKEN=secret python3 -m pangate.pangenome_api \
    --vg $VG_DIR/bin/vg --gbz demo/graph.gbz --sri demo/graph.sri \
    --minimizer demo/graph.min --dist demo/graph.dist --zipcodes demo/graph.zipcodes \
    --threads 4 --port 8791
```

From a second terminal, wait until it is ready:

```bash
curl -s http://127.0.0.1:8791/healthz
```

```json
{"status": "ok", "ready": true, ...}
```

List the haplotypes:

```bash
curl -s -H "X-Pangenome-Token: secret" http://127.0.0.1:8791/api/v1/haplotypes
```

```json
{"haplotypes": ["CHM13#0", "GRCh38#0", "HG00438#2", ...]}
```

Lift a region of CHM13 to two other haplotypes:

```bash
curl -s -H "X-Pangenome-Token: secret" http://127.0.0.1:8791/api/v1/liftover \
    -d '{"src":"CHM13#0#chrM","start":1000,"end":1200,"tgt":["GRCh38#0","HG00438#2"]}'
```

```json
{"intervals": [{"haplotype": "GRCh38#0#chrM", "start": 1576, "end": 1776, "strand": "+"},
               {"haplotype": "HG00438#2#MT", "start": 1576, "end": 1776, "strand": "+"}],
 "warnings": []}
```

Map a sequence. This one is 300 bases cut from CHM13:

```bash
SEQ=$($VG_DIR/bin/vg paths -x demo/graph.gbz -F -Q 'CHM13#0#chrM' | grep -v '>' | tr -d '\n' | cut -c 2001-2300)
curl -s -H "X-Pangenome-Token: secret" 'http://127.0.0.1:8791/api/v1/map?sync=1' \
    -d "{\"sequences\":[{\"name\":\"q1\",\"sequence\":\"$SEQ\"}]}"
```

The answer has a `job_id`, the alignment to the graph, and
`haplotype_coverage`: every haplotype with the share of the sequence it
carries, best first.

Surject that alignment onto GRCh38, with the `job_id` from the answer:

```bash
curl -s -H "X-Pangenome-Token: secret" http://127.0.0.1:8791/api/v1/surject \
    -d '{"tgt":"GRCh38#0","job_id":"<job_id>","name":"q1","index":0}'
```

```json
{"haplotype": "GRCh38#0", "surjection": {"status": "ok", "target": "GRCh38#0#chrM[576]",
 "position": 2000, "strand": "+", "cigar": "300M", "identity": 1.0, ...}}
```

Every endpoint is in [docs/api.md](docs/api.md).

## A real graph

For a whole-genome graph the steps are the same, but the index builds are
large jobs and the service needs a machine with enough memory.
[docs/indexes.md](docs/indexes.md) has the commands and the measured cost for
the HPRC v2.0 graph, and [docs/running.md](docs/running.md) shows how to run
the service under systemd.

## Parts

| Folder | What it is |
|---|---|
| `src/` | The native index: translation, liftover, haplotype scoring, surjection anchors, and the Python bindings (`liftover_ext`). |
| `tools/` | Command-line tools: `sri_build`, `sri_anchors`, `sequence_translate`. |
| `pangate/` | The Python package: the `vg giraffe-server` client, the middleware that combines it with the index, and the HTTP API. |
| `tests/` | Unit tests, end-to-end scripts, and a check of `vg giraffe-server` against saved output. |
| `docs/` | The pages listed above. Docs are Bot generated but checked by hand. |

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

## License

MIT. See `LICENSE`.
