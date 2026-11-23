#!/bin/bash
# Run the requests with this vg and compare with the saved baseline.
#
#   ./check.sh /path/to/vg [OUTDIR]
#
# Exit 0 if every config gives the same frames as baseline/.

HERE=$(cd "$(dirname "$0")" && pwd)
OUT=${2:-$HERE/runs/$(date +%Y%m%d-%H%M%S)}
"$HERE/run.sh" "$1" "$OUT" > /dev/null || exit 2

bad=0
for base in "$HERE"/baseline/*.out; do
    name=$(basename "$base" .out)
    if ! cmp -s "$base" "$OUT/$name.out"; then
        echo "DIFF  $name  ($(diff "$base" "$OUT/$name.out" | grep -c '^[<>]') lines)"
        bad=1
    elif ! cmp -s "$HERE/baseline/$name.err" "$OUT/$name.err"; then
        echo "same  $name  (stderr differs)"
    else
        echo "same  $name"
    fi
done
if ! cmp -s "$HERE/baseline/status" "$OUT/status"; then
    echo "status differs:"
    diff "$HERE/baseline/status" "$OUT/status"
    bad=1
fi
echo "output in $OUT"
[ $bad = 0 ] && echo "ALL SAME" || echo "DIFFERENT: diff baseline/NAME.out $OUT/NAME.out"
exit $bad
