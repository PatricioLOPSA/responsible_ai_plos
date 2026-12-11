"""GWAS table -> BED6 for liftOver. Usage: gwas_to_bed.py in.tsv.gz out.bed
BED is 0-based half-open, GWAS base_pair_location is 1-based, so start = pos-1, end = pos.
The name column is the 0-based input row number, used to rejoin after liftOver."""
import sys
import pandas as pd

gwas = pd.read_csv(sys.argv[1], sep="\t", usecols=["chromosome", "base_pair_location"])
bed = pd.DataFrame({
    "chrom": "chr" + gwas["chromosome"].astype(str).str.replace("^chr", "", regex=True),
    "start": gwas["base_pair_location"] - 1,
    "end": gwas["base_pair_location"],
    "name": gwas.index,
    "score": 0,
    "strand": "+",
})
bed.to_csv(sys.argv[2], sep="\t", header=False, index=False)
