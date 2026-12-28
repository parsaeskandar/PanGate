# Indexes

The service needs five files. All of them are made from one GBZ graph, and all
of them must come from the same GBZ.

| File | Flag | Made by | Used by |
|---|---|---|---|
| `graph.gbz` | `--gbz` | vg, or downloaded with the graph | both |
| `graph.dist` | `--dist` | `vg index -j` | `vg giraffe-server` |
| `graph.min` | `--minimizer` | `vg minimizer` | `vg giraffe-server` |
| `graph.zipcodes` | `--zipcodes` | `vg minimizer -z` | `vg giraffe-server` |
| `graph.sri` | `--sri` | `bin/sri_build` | PanGate |

The distance index must exist before the minimizer index, because
`vg minimizer` reads it. The `.sri` does not depend on the other two and can be
built at the same time.

## Distance index

```bash
vg index -t 32 -p -j graph.dist graph.gbz
```

On a whole-genome graph add `--snarl-limit 5000`. vg does not store distances
for snarls larger than the limit. Its default is 50000, which makes a much
larger file and needs much more memory to build.

## Minimizer index and zipcodes

The parameters depend on the preset the service runs with.

| Preset | Parameters |
|---|---|
| `hifi`, `r10`, `blat` | `-k 31 -w 50 -W` (long-read) |
| `default`, `fast`, `chaining-sr` | `-k 29 -w 11` (short-read) |

For the long-read presets:

```bash
vg minimizer -t 16 -p -k 31 -w 50 -W \
    -d graph.dist -z graph.zipcodes -o graph.min graph.gbz
```

- `-W` is a flag with no value and is easy to lose. It makes the index
  weighted, which is what vg's own long-read recipe uses.
- `-z` is needed. Without it the zipcodes that do not fit in the minimizer
  index are thrown away, and mapping needs them.
- More than 16 threads rarely helps.

vg writes temporary files while it builds. If `/tmp` is small, set `TMPDIR` to
a folder on a large disk first.

## SequenceLocate index

```bash
bin/sri_build graph.gbz graph.sri
```

It prints one line when it is done:

```
built graph.sri: 88 sequences, size=5382
```

The `.sri` holds positions in the GBWT of that exact GBZ. With a `.sri` from
another graph, or from another build of the same graph, liftover and anchors
give wrong answers or none. Build it again whenever the GBZ changes.

## What a whole-genome build costs

Measured on the HPRC v2.0 Minigraph-Cactus CHM13 graph
(`hprc-v2.0-mc-chm13.gbz`, 5.7 GB), on a node with 32 cores:

| File | Command | Time | Peak memory | File size |
|---|---|---|---|---|
| `graph.dist` | `vg index -t 32 --snarl-limit 5000` | 1 h 7 min | 210 GB | 74 GB |
| `graph.min`, `graph.zipcodes` | `vg minimizer -t 16 -k 31 -w 50 -W` | 28 h 37 min | 305 GB | 10.5 GB and 4.2 GB |
| `graph.sri` | `bin/sri_build` | 23 min | 62 GB | 12.1 GB |

So the distance and minimizer indexes need a machine with more than 300 GB of
memory, once. The service itself needs less.

## What the service needs

With the same graph, PanGate's index (GBZ and `.sri`) takes 28 GB of memory.
`vg giraffe-server` loads the GBZ, the distance index, the minimizer index and
the zipcodes on top of that, about 94 GB of files. Keep the files on a fast
local disk, because loading reads all of them.

## Checking the files

After the service starts, ask for a liftover that must work, a region of one
reference onto the other:

```bash
curl -s -H "X-Pangenome-Token: $TOKEN" http://127.0.0.1:8791/api/v1/liftover \
    -d '{"src":"CHM13#0#chr20","start":1000000,"end":1001000,"tgt":["GRCh38#0"]}'
```

If `intervals` is empty for a region the two clearly share, first check that
the `.sri` was built from the GBZ the service loaded.
