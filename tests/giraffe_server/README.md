# Check of `vg giraffe-server`

A fixed set of requests, sent to `vg giraffe-server` under 14 configs, with the
answers of a known vg saved as the baseline. Run it when the vg binary changes,
and look at what changed.

```bash
./check.sh /path/to/vg/bin/vg
```

It takes about two minutes. It prints `same` or `DIFF` per config and ends with
`ALL SAME` or `DIFFERENT`. The output of each run goes to `runs/<date>/`, so
`diff baseline/hifi.out runs/<date>/hifi.out` shows the lines.

The baseline is from the `giraffe-server-engine` branch of vg merged with
master `a7934aaa0` (vgteam/vg pull request 4879 at `29a507452`).

## Files

| File | What it is |
|---|---|
| `requests.reads.txt` | 35 lines: reads, reads with a surjection target, bad reads. Frozen. |
| `requests.anchors.txt` | 14 `SURJECT_WITH_ANCHORS` requests, good and bad, and one last read. Frozen. |
| `make_requests.py` | How the two files were made. Kept for the record. |
| `requests.extra.txt` | 6 anchored requests that are wrong in ways the server must survive, and one last read. Sent after `requests.anchors.txt`. |
| `make_extra_requests.py` | Makes `requests.extra.txt` from copies of `sa_exact_chm13`. Needs no vg and always gives the same file. |
| `indexes/` | chrM graph (233 haplotypes) with short-read and long-read minimizers, and a 40-sample subset (`chrM40`) whose minimizers are built with `--rec-mode`. |
| `run.sh VG OUTDIR` | Runs every config and writes `NAME.out` (frames sorted by read name), `NAME.raw`, `NAME.err`, `status`. |
| `frames.py` | Sorts frames by read name. Needed because anchored surjections answer in any order. |
| `check.sh VG` | `run.sh` + compare with `baseline/`. |
| `baseline/` | The saved answers: `NAME.out`, `NAME.err` and `status`. |

## Configs

| Name | Graph and minimizers | Options | Anchored requests |
|---|---|---|---|
| `default` | chrM, short-read | `--parameter-preset default` | yes |
| `fast` | chrM, short-read | `--parameter-preset fast` | yes |
| `chaining` | chrM, short-read | `--parameter-preset chaining-sr` | yes |
| `blat` | chrM, short-read | `--parameter-preset blat -M 20` | yes |
| `hifi` | chrM, long-read | `--parameter-preset hifi` | yes |
| `r10` | chrM, long-read | `--parameter-preset r10` | yes |
| `options` | chrM, short-read | `default`, `-M 3 -b 4 --emit-header --set mapq-score-scale=1 --set mapq-score-window=150` | yes |
| `inline` | chrM, short-read | `default`, `-t 1` (anchored surjections run inline) | yes |
| `no_targets` | chrM, short-read | `default`, no `-S` | yes |
| `hifi_rec` | chrM40, long-read + rec | `--parameter-preset hifi` (rec mode comes on) | no |
| `r10_rec` | chrM40, long-read + rec | `--parameter-preset r10` | no |
| `hifi_norec` | chrM40, long-read + rec | `--parameter-preset hifi --no-rec-mode` | no |
| `foreign_anchors` | chrM40, long-read + rec | `--parameter-preset hifi` | yes, made for the other graph |
| `bad_preset` | chrM, short-read | `--parameter-preset nope` (must exit 1) | no |

All but `no_targets` and `bad_preset` pass `-S CHM13#0#chrM -S GRCh38#0#chrM`,
and all use `-t 4`.

The anchors hold GBWT positions of the full chrM graph, so the anchored
requests go to the full graph. `foreign_anchors` sends them to `chrM40` on
purpose: there every anchored request must get an error frame, and the server
must still exit 0. Rec mode needs a graph with at most 64 samples, which is why
`chrM40` exists.

## What the requests cover

| Group | Requests |
|---|---|
| Plain reads | exact, reverse strand, no quality, bare sequence line (`read_0`), 3 mismatches, 5 bp deletion, 5 bp insertion, 2 kb exact, 2 kb with 20 mismatches, soft clip, random, 20 bp, with `N`, lower case, low quality, chimera |
| Batching | `PROCESS_BATCH` between groups |
| Per-read target | CHM13, GRCh38 with empty quality, 2 kb, reverse strand, a path that is not indexed, a path that does not exist, an unmapped read |
| Bad reads | empty sequence, non-IUPAC sequence, bad quality character, quality length mismatch, 5 fields, unknown command, empty line |
| Anchored, good | exact onto CHM13, GRCh38 and a haplotype path; 2 kb; mismatches; reverse strand; path length 0 |
| Anchored, bad | 4 header fields, anchor count not a number, path length not a number, 5-field anchor line, unknown target name, zero anchors, GAF line that is not GAF |
| Anchored, extra | see `make_extra_requests.py` |

When a diff is the one you wanted, make it the new baseline:

```bash
rm -r baseline && ./run.sh /path/to/vg/bin/vg baseline && rm baseline/*.raw
```
