#!/usr/bin/env python3
"""Check which reference build (hg19 vs hg38) chr21 GWAS records agree with.

For each study, chr21 records whose effect and other alleles are single A/C/G/T bases
are compared with the reference base at the supplied (1-based) position in both FASTA files.
A hit means the reference base equals effect_allele or other_allele.

Usage: python3 task2/check_genome_build.py
"""
from pathlib import Path

import pandas as pd
import pysam

REPO = Path(__file__).resolve().parent.parent
DATA = REPO / "OBiWoW-2026-responsible-ai" / "data"
OUT = Path(__file__).resolve().parent / "build_check_results.tsv"

STUDIES = {"CAS": DATA / "gwas" / "CAS.tsv.gz", "IHD": DATA / "gwas" / "IHD.tsv.gz"}
REFERENCES = {"hg19": DATA / "reference" / "hg19-chr21.fa.gz", "hg38": DATA / "reference" / "hg38-chr21.fa.gz"}
CHROM, CHROM_NAME = 21, "chr21"
BASES = set("ACGT")


def load_sequences():
    seqs = {}
    for build, path in REFERENCES.items():
        with pysam.FastaFile(str(path)) as fa:
            seqs[build] = fa.fetch(CHROM_NAME).upper()
    return seqs


def load_records(path):
    cols = ["chromosome", "base_pair_location", "effect_allele", "other_allele"]
    df = pd.read_csv(path, sep="\t", usecols=cols, dtype={"effect_allele": str, "other_allele": str})
    return df[df["chromosome"] == CHROM].reset_index(drop=True)


def classify(df, seqs):
    """Label each record as eligible or with the reason it is excluded (same rule for both builds)."""
    def reason(row):
        eff, oth, pos = row.effect_allele, row.other_allele, int(row.base_pair_location)
        if not (isinstance(eff, str) and isinstance(oth, str) and len(eff) == 1 and len(oth) == 1
                and eff.upper() in BASES and oth.upper() in BASES):
            return "not single unambiguous base alleles"
        if any(pos < 1 or pos > len(s) for s in seqs.values()):
            return "position outside a contig"
        if any(s[pos - 1] not in BASES for s in seqs.values()):
            return "reference base is N or ambiguous"
        return "eligible"

    out = df.copy()
    out["status"] = [reason(r) for r in df.itertuples()]
    return out


def chance_hit_rate(df, seq):
    """Expected hit fraction if the position were unrelated to the sequence (base composition only)."""
    counts = pd.Series(list(seq)).value_counts()
    freq = (counts.reindex(list(BASES)).fillna(0) / counts.reindex(list(BASES)).sum()).to_dict()
    pair_rate = [freq[a.upper()] + (freq[b.upper()] if a.upper() != b.upper() else 0)
                 for a, b in zip(df["effect_allele"], df["other_allele"])]
    return sum(pair_rate) / len(pair_rate)


def main():
    seqs = load_sequences()
    rows, excluded = [], []
    for study, path in STUDIES.items():
        recs = classify(load_records(path), seqs)
        for status, n in recs["status"].value_counts().items():
            if status != "eligible":
                excluded.append({"study": study, "reason": status, "records": n})
        elig = recs[recs["status"] == "eligible"]
        for build, seq in seqs.items():
            ref = [seq[int(p) - 1] for p in elig["base_pair_location"]]
            hit = [(r == e.upper()) or (r == o.upper())
                   for r, e, o in zip(ref, elig["effect_allele"], elig["other_allele"])]
            rows.append({"study": study, "reference": build, "eligible": len(elig), "hits": sum(hit),
                         "misses": len(hit) - sum(hit), "hit_fraction": sum(hit) / len(hit),
                         "chance_expectation": chance_hit_rate(elig, seq)})

    results = pd.DataFrame(rows)
    results.to_csv(OUT, sep="\t", index=False, float_format="%.4f")
    pd.set_option("display.width", 200)
    print("Chromosome 21 records (positions as supplied, 1-based)\n")
    print(results.to_string(index=False, float_format=lambda v: f"{v:.4f}"))
    print("\nExcluded records (same exclusions apply to both references)")
    print(pd.DataFrame(excluded).to_string(index=False) if excluded else "none")
    total = pd.concat([load_records(p).assign(study=s) for s, p in STUDIES.items()]).groupby("study").size()
    print("\nchr21 records per study:", total.to_dict())


if __name__ == "__main__":
    main()
