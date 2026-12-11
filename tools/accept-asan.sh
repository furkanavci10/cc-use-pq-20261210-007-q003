#!/bin/sh
# Independent AddressSanitizer build for the handoff project. The CTest set
# includes the `local` suite (coarse/fine topology, four-corner T-junctions,
# remap, cross-handoff exposure, convergence trend) and the
# local-handoff-pause/refine/verify CLI cases which exercise a real refined
# continuation through the ASan-instrumented binary.
set -eu

root=$(CDPATH='' cd "$(dirname "$0")/.." && pwd)
build=${1:-"$root/build-asan"}

cmake -S "$root" -B "$build" -DCMAKE_BUILD_TYPE=Debug -DTHERMAL_ASAN=ON
cmake --build "$build" --parallel 4
ctest --test-dir "$build" --output-on-failure
"$build/thermal-tests" local
echo "accept-asan passed"
