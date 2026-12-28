# Running the service

The service is one Python process. It loads PanGate's index, starts one
`vg giraffe-server` as a child process, and answers HTTP requests.

```bash
cd /path/to/PanGate
PANGENOME_API_TOKEN=... python3 -m pangate.pangenome_api \
    --vg /path/to/vg/bin/vg \
    --gbz graph.gbz --sri graph.sri \
    --minimizer graph.min --dist graph.dist --zipcodes graph.zipcodes \
    --preset blat --threads 32 --max-concurrent 32 \
    --host 127.0.0.1 --port 8791
```

Start it from the repo root, where `liftover_ext.so` is. How to make the index
files is in [indexes.md](indexes.md).

## Startup

The port opens at once, and `/healthz` answers while the indexes load, with
`"ready": false`. Requests to the other endpoints get `503` until loading is
done. The log shows three steps for PanGate's index and then
`Indexes ready — accepting jobs.`

```bash
curl -s http://127.0.0.1:8791/healthz
```

`/healthz` needs no token. It also reports the queue depth, the counters of
finished and rejected requests, and the latency of recent jobs.

## The token

Every endpoint but `/healthz` needs the token, in one of two headers:

```
X-Pangenome-Token: <token>
Authorization: Bearer <token>
```

The service reads it from the environment variable `PANGENOME_API_TOKEN`.
Without the variable it runs with authentication off and says so in the log.
Keep the token in a file that only the service user can read, and out of the
repository.

## Flags

Required, unless `--stub` is given:

| Flag | Value |
|---|---|
| `--vg` | The `vg` binary. |
| `--gbz` | The graph. |
| `--sri` | The SequenceLocate index built from that graph. |
| `--minimizer`, `--zipcodes` | Minimizer index and its zipcodes. They must match the preset, see [indexes.md](indexes.md). |
| `--dist` | Distance index. |

Mapping:

| Flag | Default | Meaning |
|---|---|---|
| `--preset NAME` | `hifi` | The `vg giraffe` parameter preset. `blat` is the one made for sequences of any length pasted by a user. |
| `--set NAME[=VALUE]` | | Sets one `vg giraffe` option by its long name, on top of the preset. A flag takes no value. May repeat. |
| `--threads N` | 8 | Threads of `vg giraffe-server`. Mapping and surjection share them. |
| `--max-multimaps N` | 1 | The most alignments `vg` reports per sequence. Fixed at startup. |
| `--default-multimaps N` | 1 | Alignments per sequence when a request does not say. At most `--max-multimaps`. |

Network:

| Flag | Default | Meaning |
|---|---|---|
| `--host` | `127.0.0.1` | Address to listen on. |
| `--port` | 8791 | Port. |

Limits:

| Flag | Default | Meaning |
|---|---|---|
| `--max-concurrent` | 1 | Mapping jobs that run at the same time. |
| `--max-queued` | 32 | Jobs that may wait. One more gets `429`. |
| `--max-sequences` | 50 | Sequences in one request. |
| `--max-seq-len` | 100000 | Length of one sequence. |
| `--max-total-bytes` | 10000000 | Size of one request body. |
| `--job-timeout` | 120 | Seconds one job may run. |
| `--job-ttl` | 1800 | Seconds a finished job is kept. `/api/v1/surject` can refer to it for that long. |
| `--max-jobs` | 1000 | Finished jobs kept. |

`--stub` starts the service with canned answers and no indexes, to test a
client.

## Environment variables

| Variable | Meaning |
|---|---|
| `PANGENOME_API_TOKEN` | The token. |
| `LD_LIBRARY_PATH` | Add vg's `lib/` if `vg` does not start without it. |
| `GIRAFFE_SERVER_STDERR=1` | Copies everything `vg giraffe-server` writes to stderr into the log. |
| `PANINDEX_QUIET_LOAD=1` | No progress lines while the index loads. |
| `PANINDEX_MLOCK=1` | Locks the index in memory, so it is never swapped out. Raise `ulimit -l` first. |

## As a systemd service

A user unit, in `~/.config/systemd/user/pangate.service`. Change the paths
and the numbers.

```ini
[Unit]
Description=PanGate pangenome API
After=network-online.target
Wants=network-online.target

[Service]
WorkingDirectory=/opt/PanGate
EnvironmentFile=%h/.config/pangate/pangate.env
StandardOutput=append:%h/pangate.log
StandardError=append:%h/pangate.log
ExecStart=/usr/bin/python3 -m pangate.pangenome_api \
  --vg /opt/vg/bin/vg \
  --gbz /data/graph/graph.gbz \
  --sri /data/graph/graph.sri \
  --minimizer /data/graph/graph.min \
  --dist /data/graph/graph.dist \
  --zipcodes /data/graph/graph.zipcodes \
  --host 127.0.0.1 --port 8791 \
  --threads 32 --max-concurrent 32 \
  --max-multimaps 20 --default-multimaps 1 \
  --preset blat
KillMode=control-group
TimeoutStopSec=15
Restart=on-failure
RestartSec=5

[Install]
WantedBy=default.target
```

`KillMode=control-group` makes a stop or restart also end the
`vg giraffe-server` child.

The env file, readable only by the service user (`chmod 600`):

```
PANGENOME_API_TOKEN=<a long random string>
```

Commands:

| To | Run |
|---|---|
| Load a new or changed unit | `systemctl --user daemon-reload` |
| Start now and at boot | `systemctl --user enable --now pangate` |
| Restart | `systemctl --user restart pangate` |
| See the state | `systemctl --user status pangate` |
| Read the log | `tail -f ~/pangate.log` |

A user unit stops when the user logs out, unless lingering is on:
`loginctl enable-linger <user>`.

## Reaching it from another machine

The service listens on localhost by default and speaks plain HTTP. Put it
behind something that adds TLS and decides who may call it: a web server on
the same machine that proxies to the port, or an SSH tunnel from the machine
that calls it. Do not set `--host 0.0.0.0` on a machine that is open to the
internet.

## The log

One JSON line per mapping job:

```
{"ev": "job", "job_id": "f2be9c48ce5e", "n_sequences": 1, "total_bp": 300, "queue_wait_s": 0.0, "run_s": 0.007, "outcome": "done"}
```

`outcome` is `done`, or the error if the job failed. Lines of other kinds are
plain text: the load steps, and errors with a Python traceback.

## After a change

| What changed | What to do |
|---|---|
| PanGate's code | `git pull`, `make VG_DIR=...`, restart. |
| vg | Rebuild vg, then `make VG_DIR=... clean` and `make VG_DIR=...` in PanGate, restart. |
| The graph | Rebuild every index from the new GBZ, the `.sri` too, then restart. |
