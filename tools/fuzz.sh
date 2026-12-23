#!/bin/sh
# Random and damaged input against ./minidna-check (build it first).
#   tools/fuzz.sh [SECONDS] [SEED]
# Any crash, sanitizer report, hang, output next to an error, or answer that
# changes with the instructions or the method is kept in
# fuzz-crashes/ and ends in exit code 1.
cd "$(dirname "$0")/.." && exec python3 tools/fuzz.py "${1:-60}" "${2:-}"
