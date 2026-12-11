"""Merge liftOver output back into the GWAS table.
Usage: bed_to_gwas.py in.tsv.gz mapped.bed unmapped.bed(liftOver) out.tsv.gz out_unmapped.bed
Mapped rows keep all GWAS columns with chromosome / base_pair_location replaced (hg38, 1-based = BED end).
Unmapped rows are written as BED (original hg19 coordinates) with the liftOver reason in the 4th column."""
import sys
import pandas as pd

gwas_path, mapped_path, unmapped_path, out_path, out_unmapped = sys.argv[1:6]
# Read every column as text so untouched columns are written back exactly as they were
# (no float re-formatting such as "128" -> "128.0", and no NA rewriting).
gwas = pd.read_csv(gwas_path, sep="\t", dtype=str, keep_default_na=False, na_filter=False)

cols = ["chrom", "start", "end", "name", "score", "strand"]
mapped = pd.read_csv(mapped_path, sep="\t", header=None, names=cols).set_index("name")
out = gwas.loc[mapped.index].copy()
out["chromosome"] = mapped["chrom"].str.replace("^chr", "", regex=True)
out["base_pair_location"] = mapped["end"]
out = out.sort_index()
out.to_csv(out_path, sep="\t", index=False)

# liftOver -unmapped file: "#reason" comment line followed by the BED record
reasons, rows = [], []
reason = ""
with open(unmapped_path) as f:
    for line in f:
        if line.startswith("#"):
            reason = line[1:].strip().replace(" ", "_")
        elif line.strip():
            p = line.split("\t")
            rows.append((p[0], int(p[1]), int(p[2]), f"{p[3]}|{reason}"))
pd.DataFrame(rows).to_csv(out_unmapped, sep="\t", header=False, index=False)

n_flip = (mapped["strand"] == "-").sum()
n_move = (out["chromosome"] != gwas.loc[out.index, "chromosome"].astype(str)).sum()
print(f"input {len(gwas)}  mapped {len(out)}  unmapped {len(rows)}")
print(f"mapped to minus strand (alleles would need complementing): {n_flip}")
print(f"mapped to a different chromosome/contig: {n_move}")
