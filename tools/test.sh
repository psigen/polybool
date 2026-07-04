#!/usr/bin/env bash
# Run the test suite with a hard wall-clock limit so a runaway/hang is KILLED
# (SIGKILL) instead of pegging the CPU indefinitely. This is the standard way to
# run polybool's tests.
#
#   tools/test.sh                 # whole suite, default 300s limit
#   tools/test.sh --lib oneroot   # forwards args to `cargo test`
#   POLYBOOL_TEST_TIMEOUT=60 tools/test.sh
#
# Defense in depth, three layers:
#   1. Potentially-unbounded algorithms hard-cap their iterations and panic
#      instead of looping forever (e.g. oneroot::rational_between).
#   2. Heavy property/fuzz tests wrap their body in `rng::deadline(secs, ..)`,
#      which fails the test fast if it overruns.
#   3. This wrapper bounds the whole process as a final backstop.
set -euo pipefail
TIMEOUT="${POLYBOOL_TEST_TIMEOUT:-300}"
exec timeout --signal=KILL "${TIMEOUT}" cargo test "$@"
