#!/bin/sh
# How long the seed scan takes with each word length and step (best of 7), to
# check the numbers in src/scan_seeds.c:
#   tools/words.sh "-k 3 --forward-only -f patterns.fa" genome.mdna 10,2 11,2 10,4
options=$1 genome=$2
shift 2
for words in "$@"; do
    best=$(for _ in 1 2 3 4 5 6 7; do
        # shellcheck disable=SC2086
        MINIDNA_SCAN=${MINIDNA_SCAN:-seeds} MINIDNA_WORDS=$words MINIDNA_TRACE=1 "$(dirname "$0")/../minidna" search $options "$genome" 2>&1 >/dev/null
    done | awk '/ scanned$/ {print $1}' | sort -n | head -n 1)
    echo "$words  $best ms"
done
