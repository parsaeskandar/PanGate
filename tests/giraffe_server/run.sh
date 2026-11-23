#!/bin/bash
# Run the fixed requests through vg giraffe-server under each config.
#
#   ./run.sh /path/to/vg OUTDIR
#
# For each config this writes
#   OUTDIR/NAME.out  frames sorted by read name (this is what gets diffed)
#   OUTDIR/NAME.raw  stdout as the server wrote it
#   OUTDIR/NAME.err  stderr, without thread ids and stack traces
# and one line in OUTDIR/status: NAME, exit code, number of frames.

set -u
VG=$(readlink -f "$1")
OUT=$2
HERE=$(cd "$(dirname "$0")" && pwd)
IDX=$HERE/indexes
mkdir -p "$OUT"

# vg loads libhandlegraph.so at run time. Use the one built with this vg.
export LD_LIBRARY_PATH=$(dirname "$(dirname "$VG")")/lib:${LD_LIBRARY_PATH:-}

# The full graph, with short-read and long-read minimizers, and a 40-sample
# subset whose long-read minimizers are built with --rec-mode.
FULL_SR="-Z $IDX/chrM.gbz -d $IDX/chrM.dist -m $IDX/chrM.sr.min -z $IDX/chrM.sr.zipcodes"
FULL_LR="-Z $IDX/chrM.gbz -d $IDX/chrM.dist -m $IDX/chrM.lr.min -z $IDX/chrM.lr.zipcodes"
SUB_LR="-Z $IDX/chrM40.gbz -d $IDX/chrM40.dist -m $IDX/chrM40.lr.min -z $IDX/chrM40.lr.zipcodes"
TARGETS="-S CHM13#0#chrM -S GRCh38#0#chrM"

# name | indexes | anchors? | options
# The anchors are made for the full graph (see make_requests.py). Only
# foreign_anchors sends them to the other graph, where each must get an error.
# With one thread (inline) the server runs an anchored surjection itself,
# instead of starting a task for it.
CONFIGS="
default    | $FULL_SR | yes | --parameter-preset default
fast       | $FULL_SR | yes | --parameter-preset fast
chaining   | $FULL_SR | yes | --parameter-preset chaining-sr
blat       | $FULL_SR | yes | --parameter-preset blat -M 20
hifi       | $FULL_LR | yes | --parameter-preset hifi
r10        | $FULL_LR | yes | --parameter-preset r10
options    | $FULL_SR | yes | --parameter-preset default -M 3 -b 4 --emit-header --set mapq-score-scale=1 --set mapq-score-window=150
inline     | $FULL_SR | yes | --parameter-preset default -t 1
no_targets | $FULL_SR | yes | --parameter-preset default
hifi_rec   | $SUB_LR  | no  | --parameter-preset hifi
r10_rec    | $SUB_LR  | no  | --parameter-preset r10
hifi_norec | $SUB_LR  | no  | --parameter-preset hifi --no-rec-mode
foreign_anchors | $SUB_LR | yes | --parameter-preset hifi
bad_preset | $FULL_SR | no  | --parameter-preset nope
"

: > "$OUT/status"
while IFS='|' read -r name idx anchors opts; do
    name=$(echo $name)
    [ -z "$name" ] && continue
    targets=$TARGETS
    [ "$name" = no_targets ] && targets=
    input=$HERE/requests.reads.txt
    [ "$(echo $anchors)" = yes ] && input="$input $HERE/requests.anchors.txt $HERE/requests.extra.txt"
    cat $input | timeout 300 "$VG" giraffe-server $idx -t 4 $targets $opts \
        > "$OUT/$name.raw" 2> "$OUT/$name.err.full"
    rc=$?
    python3 "$HERE/frames.py" < "$OUT/$name.raw" > "$OUT/$name.out"
    # Thread ids change from run to run, and a crash dumps a long stack trace.
    sed -E 's/^T[0-9]+:[[:space:]]*//' "$OUT/$name.err.full" \
        | grep -E '^(warning|error|\[vg giraffe-server\]|vg: )' | sort > "$OUT/$name.err"
    rm -f "$OUT/$name.err.full"
    frames=$(grep -c -E '^(READ|ERROR)	' "$OUT/$name.out")
    printf '%s\texit=%s\tframes=%s\n' "$name" "$rc" "$frames" | tee -a "$OUT/status"
done <<< "$CONFIGS"
