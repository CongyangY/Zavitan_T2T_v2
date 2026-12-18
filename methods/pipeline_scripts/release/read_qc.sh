#!/usr/bin/env bash
set -euo pipefail
export TMPDIR="$PWD"
cc -O2 -I"$HTS/include" read_qc.c -L"$HTS/lib" -Wl,-rpath,"$HTS/lib" -lhts -o read_qc
seq 10 | xargs -n1 -P4 bash -ec './read_qc "$1" "../production/tissue$1.bam.sorted.bam" >"qc.$1.tsv"' _
printf 'tissue\tend\tunmapped\tNH_1\tNH_gt1\tNH_missing\n' >reduced/primary_ends.tsv
cat qc.{1..10}.tsv >>reduced/primary_ends.tsv
