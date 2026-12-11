#!/bin/sh
# Local-refinement acceptance for the wall-hotspot handoff case.
#
#   sh tools/accept-local.sh [build-dir]
#
# Gates (normal Release build only, the 96 MiB RSS budget applies here):
#   1. coarse checkpoint at the prewarm handoff (existing pause workflow);
#   2. refine-measure runs the complete refined continuation AND renders the
#      report in one process; peak RSS must stay <= 98304 KiB (96 MiB);
#   3. the r=2 delivered report is byte-replay verified and explains the
#      probe exposure on both sides of the handoff;
#   4. coarse-only and r=4 levels are produced for the resolution table;
#   5. the standalone uniform-grid reference (tools/ref_reference.cpp) is run
#      and tools/compare_local.py checks peak error <= 0.25 K at the delivered
#      r=2 level and strictly decreasing error as effective resolution grows.
#
# Environment:
#   REF_MULT  uniform reference multiplier (default 4; set 2 for a fast smoke)
#   PYTHON    interpreter for tools/compare_local.py (stdlib only)
set -eu

root=$(CDPATH='' cd "$(dirname "$0")/.." && pwd)
build=${1:-"$root/build"}
app="$build/thermal-handoff"
ref="$build/thermal-refref"
tests="$build/thermal-tests"
py=${PYTHON:-python3}
scene="$root/fixtures/wall-hotspot.therm"
comparator="$root/tools/compare_local.py"
probe="wall-hot"
handoff=1
rss_limit_kib=98304          # 96 MiB
ref_mult=${REF_MULT:-4}

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
echo "==> configuring/building $build (Release)"
cmake -S "$root" -B "$build" -DCMAKE_BUILD_TYPE=Release >/dev/null
cmake --build "$build" --parallel 4

echo "==> local unit suite (topology, corners, equivalence, handoff, trend)"
"$tests" local

echo "==> saving coarse handoff checkpoint after stage $handoff"
"$app" pause "$scene" "$handoff" "$work/cp.coarse"

echo "==> RSS gate: complete r=2 continuation + report (limit ${rss_limit_kib} KiB)"
"$app" refine-measure "$scene" "$work/cp.coarse" "$rss_limit_kib"

echo "==> delivered r=2 refined report + deterministic verification"
"$app" refine "$scene" "$work/cp.coarse" "$work/r2.report"
"$app" refine-verify "$scene" "$work/cp.coarse" "$work/r2.report"
"$app" inspect "$work/r2.report" "$probe" \
  | grep -E '^(grid hybrid|handoff-probe|exposure-split|probe '"$probe"'|outcome )'

echo "==> coarse-only continuation level"
"$app" resume "$scene" "$work/cp.coarse" "$work/coarse.report"
"$app" verify "$scene" "$work/coarse.report"

echo "==> r=4 local refinement level (explicit region override)"
"$app" refine "$scene" "$work/cp.coarse" "$work/r4.report" 0 12 0 352 4
"$app" refine-verify "$scene" "$work/cp.coarse" "$work/r4.report"

echo "==> independent uniform fine-grid reference (multiplier $ref_mult)"
"$ref" "$scene" "$ref_mult" "$work/ref-m${ref_mult}.txt"

echo "==> convergence and accuracy comparison"
"$py" "$comparator" \
  --scenario "$scene" --probe "$probe" --handoff "$handoff" \
  --ref "$work/ref-m${ref_mult}.txt" \
  --level "coarse=$work/coarse.report" \
  --level "r2=$work/r2.report" \
  --level "r4=$work/r4.report" \
  --delivered r2 --peak-tol 0.25 \
  --out "$build/local-convergence.txt"

echo "==> acceptance artifacts in $work"
echo "accept-local passed"
