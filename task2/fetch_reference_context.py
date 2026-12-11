#!/usr/bin/env python3
"""Show the hg19 reference sequence around a CAS variant and compare it with its alleles.

Usage: python3 task2/fetch_reference_context.py [variant_id] [flank]
"""
import csv
import gzip
import subprocess
import sys
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "OBiWoW-2026-responsible-ai" / "data"
VARIANT = sys.argv[1] if len(sys.argv) > 1 else "rs567840133"
FLANK = int(sys.argv[2]) if len(sys.argv) > 2 else 5

with gzip.open(DATA / "gwas" / "CAS.tsv.gz", "rt") as fh:
    rec = next(r for r in csv.DictReader(fh, delimiter="\t") if r["variant_id"] == VARIANT)

chrom = "chr" + rec["chromosome"]
pos = int(rec["base_pair_location"])  # GWAS positions are 1-based
effect, other = rec["effect_allele"], rec["other_allele"]

# samtools faidx regions are 1-based and inclusive, like the GWAS position, so no shift is needed.
start, end = pos - FLANK, pos + FLANK
fasta = DATA / "reference" / "hg19-chr21.fa.gz"
out = subprocess.run(
    ["samtools", "faidx", str(fasta), f"{chrom}:{start}-{end}"],
    check=True, capture_output=True, text=True,
).stdout.splitlines()
seq = "".join(out[1:])
assert len(seq) == 2 * FLANK + 1

ref = seq[FLANK]
print(f"Variant {VARIANT}: {chrom}:{pos} (GRCh37/hg19, 1-based), effect={effect}, other={other}")
print(f"Window {chrom}:{start}-{end} (1-based, inclusive): {seq}")
print(f"Marked:  {seq[:FLANK]}[{ref}]{seq[FLANK + 1:]}")
print(f"{'position':<9}" + "".join(f"{p:>10}" for p in range(start, end + 1)))
print(f"{'base':<9}" + "".join(f"{b:>10}" for b in seq))
print(f"Reference base at {pos}: {ref} (lowercase = soft-masked repeat in UCSC files)")
print(f"matches other_allele: {ref.upper() == other}; matches effect_allele: {ref.upper() == effect}")
