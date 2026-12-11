#!/usr/bin/env bash
# Lift a GWAS summary-statistics table from hg19 to hg38.
# Usage: code/liftover_gwas.sh in.tsv.gz out.tsv.gz out_unmapped.bed [chain.over.chain.gz]
set -euo pipefail
in=$1; out=$2; unmapped=$3
chain=${4:-OBiWoW-2026-responsible-ai/data/liftover/hg19ToHg38.over.chain.gz}
here=$(dirname "$0")
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT

python3 "$here/gwas_to_bed.py" "$in" "$tmp/in.bed"
liftOver "$tmp/in.bed" "$chain" "$tmp/mapped.bed" "$tmp/unmapped.txt"
python3 "$here/bed_to_gwas.py" "$in" "$tmp/mapped.bed" "$tmp/unmapped.txt" "${out%.gz}" "$unmapped"
gzip -f "${out%.gz}"
