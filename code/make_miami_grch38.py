#!/usr/bin/env python3
"""Miami plots of CAS (lifted to GRCh38, top) vs IHD (GRCh38, bottom): all chromosomes and chromosome 19.

Run code/liftover_gwas.sh first to create task3/CAS_GRCh38.tsv.gz.
Usage: python3 code/make_miami_grch38.py
"""
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))

from miami import load_gwas, miami_plot  # noqa: E402

CAS_FILE = REPO / "task3" / "CAS_GRCh38.tsv.gz"
IHD_FILE = REPO / "OBiWoW-2026-responsible-ai" / "data" / "gwas" / "IHD.tsv.gz"
OUT = REPO / "task3"

CAS = {"label": "Coronary atherosclerosis (CAS), GRCh38 (lifted), p < 0.05 shown", "colors": ("#0072B2", "#7FB5D9")}
IHD = {"label": "Chronic ischaemic heart disease (IHD), GRCh38, p < 0.01 shown", "colors": ("#D55E00", "#EBAA7F")}

NOTE = (
    "Dashed lines: genome-wide significance, p = 5e-8. CAS lifted from GRCh37 to GRCh38 with UCSC liftOver; "
    "unmapped variants and alt-contig hits are excluded.\n"
    "Input files are pre-filtered, so low-signal variants are absent and the two halves have different floors "
    "(CAS -log10(p) >= 1.3, IHD >= 2)."
)


def autosomes(df):
    """Keep chromosomes 1-22 (drops alt contigs, X/Y) and make the label an integer."""
    df = df[df["chromosome"].astype(str).str.fullmatch(r"\d+")].copy()
    df["chromosome"] = df["chromosome"].astype(int)
    return df[df["chromosome"].between(1, 22)].reset_index(drop=True)


def main():
    cas = autosomes(load_gwas(CAS_FILE))
    ihd = autosomes(load_gwas(IHD_FILE))

    fig = miami_plot(cas, ihd, CAS, IHD, title="Miami plot (GRCh38): CAS (top) vs IHD (bottom)", note=NOTE)
    fig.savefig(OUT / "miami_grch38.png", dpi=200)

    fig = miami_plot(cas, ihd, CAS, IHD, chromosomes=[19], figsize=(12, 7),
                     title="Miami plot (GRCh38), chromosome 19: CAS (top) vs IHD (bottom)", note=NOTE)
    fig.savefig(OUT / "miami_grch38_chr19.png", dpi=200)
    print(f"Saved figures to {OUT}")


if __name__ == "__main__":
    main()
