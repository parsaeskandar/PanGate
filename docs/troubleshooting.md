# Troubleshooting

Find the symptom, do the check, apply the fix.

## Building vg

| Symptom | Cause | Fix |
|---|---|---|
| `error: no matching function for call to 'chop(...)'` in `src/dedup.cpp`, or another compile error right after a `git pull` | The submodules are older than the code. | `git submodule update --init --recursive`, then `make` again. |
| The same error after that | The installed copy of a library was not rebuilt. | Delete `lib/libhandlegraph.a` and `include/handlegraph` in the vg tree, then `make`. |
| `cannot find -lz`, `-lbz2`, `-llzma`, `-lprotobuf` or `-ljansson` at the link step | vg links these statically and the system has only shared versions. Common on RHEL-family systems. | Install the static packages, or change vg's `Makefile` to link them dynamically. |
| `bin/vg: error while loading shared libraries` | vg's own `lib/` is not on the library path. | `export LD_LIBRARY_PATH=/path/to/vg/lib:$LD_LIBRARY_PATH`, also for the service. |

## Building PanGate

| Symptom | Cause | Fix |
|---|---|---|
| `Set VG_DIR to a built vg tree` | `VG_DIR` was not given. | `make VG_DIR=/path/to/vg`. |
| `No rule to make target '.../lib/libgbwtgraph.a'`, or headers such as `gbwt/sequence_locate.h` not found | `VG_DIR` is not the top of a vg tree that has been built. | Build vg first, and point `VG_DIR` at the folder that holds `lib/` and `include/`. |
| `pybind11/pybind11.h: No such file` | `pybind11` is not installed for the Python that `make` uses. | `python3 -m pip install pybind11`, or name the right Python with `PYTHON=`. |
| `python3-config: not found` | The Python development package is missing. | Install `python3-dev` or `python3-devel`. |
| `cannot find -lzstd` or `-lcrypto` | The zstd or OpenSSL development package is missing. | Install them. |
| Undefined symbols at the link step after vg was updated | The object files are from the older vg. | `make VG_DIR=... clean`, then `make VG_DIR=...`. |

## Starting the service

| Symptom | Cause | Fix |
|---|---|---|
| `No module named 'pangate'` or `'liftover_ext'` | The service was not started from the repo root. | `cd` to the repo root, or set `WorkingDirectory` in the unit. |
| `liftover_ext` is there but does not import | It was built for another Python. | Rebuild with `PYTHON=` set to the Python that runs the service. |
| `unrecognized arguments: --ri` (or `--tags`, `--gbwt-ri`, `--t1`, `--t2`) | Flags of an older version. | Remove them. Only `--sri` is needed. |
| `Required path does not exist` | An index path is wrong. | Fix the path. |
| The log says authentication is off | `PANGENOME_API_TOKEN` is not set. | Set it, in the env file when under systemd. |
| It never becomes ready, and the vg help shows `--framed-output` | The vg is older than `giraffe-server` as PanGate speaks it. | Update vg, see [install.md](install.md). |
| It never becomes ready on a large graph | The indexes are still loading, or the machine is out of memory. | Watch the log and the memory. See [indexes.md](indexes.md) for the sizes. |
| The port is in use | An earlier copy is still running. | Stop it. Under systemd, `KillMode=control-group` in the unit prevents leftovers. |

To see what `vg giraffe-server` itself says, start the service with
`GIRAFFE_SERVER_STDERR=1`. Its messages then appear in the log.

## Requests

| Symptom | Cause | Fix |
|---|---|---|
| 401 | No token, or the wrong one. | Send `X-Pangenome-Token`. |
| 503 | Still loading. | Wait for `"ready": true` on `/healthz`. |
| 429 | More jobs are waiting than `--max-queued` allows. | Retry later, or raise `--max-concurrent` and `--max-queued`. |
| 404 on `/api/v1/surject` or `/api/v1/map/{job_id}` | The job is older than `--job-ttl`. | Map the sequence again. |
| A job ends with `error: timed out` | It ran longer than `--job-timeout`. | Send fewer or shorter sequences, or raise the limit. |
| A result is `mapped` but `graph_path` is `*` | The sequence did not align. | Treat it as unmapped. |
| Liftover returns an empty list | The source name is not a full contig name, or a name is not in the graph. | Compare with `GET /api/v1/haplotypes`. A source looks like `CHM13#0#chr20`. |
| Liftover returns an empty list for names that are right | The `.sri` is from another GBZ. | Rebuild it from the GBZ the service loads. |
| Liftover has a `warnings` entry | A target ran out of time. | Ask for a smaller region, or raise `timeout_ms`. |
| `surjection_failed` with `no_anchors (unknown_path)` | The target is not in the graph. | Check the name. |
| `surjection_failed` with `no_anchors (no_common_nodes)` | The target shares no node with the alignment. | Choose a haplotype from `haplotype_coverage`. |
| Surjection onto many haplotypes is slow under load | Mapping and surjection share `--threads`. | Raise `--threads`. |

## After changing vg

Run the saved check. It sends a fixed set of requests to `vg giraffe-server`
and compares the answers with a baseline:

```bash
tests/giraffe_server/check.sh /path/to/vg/bin/vg
```

`ALL SAME` means the vg answers as before. `DIFFERENT` is not always a fault:
read the diff, and see `tests/giraffe_server/README.md` for how to accept a
new baseline.

## Known issues

- **Liftover to fewer than 8 targets can miss pieces.** With 8 or more
  targets, or `"tgt": "*"`, the region is scanned in one pass and the pieces
  are complete.
- **A sequence that does not align is reported as `mapped`** with
  `graph_path` `*`.

## Testing a client without indexes

`--stub` starts the service with canned answers and no index files, so a
client can be written and tested on any machine:

```bash
python3 -m pangate.pangenome_api --stub --port 8791
```
