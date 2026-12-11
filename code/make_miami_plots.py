#!/usr/bin/env python3
"""Create the CAS (top) vs IHD (bottom) Miami plots: all chromosomes and chromosome 19.

Usage: python3 code/make_miami_plots.py
"""
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))

from miami import load_gwas, miami_plot  # noqa: E402

DATA = REPO / "OBiWoW-2026-responsible-ai" / "data" / "gwas"
OUT = REPO / "task2"

CAS = {"label": "Coronary atherosclerosis (CAS), p < 0.05 shown", "colors": ("#0072B2", "#7FB5D9")}
IHD = {"label": "Chronic ischaemic heart disease (IHD), p < 0.01 shown", "colors": ("#D55E00", "#EBAA7F")}

NOTE = (
    "Dashed lines: genome-wide significance, p = 5e-8. Positions are as reported (both files stated to be GRCh37), "
    "not lifted over.\n"
    "Input files are pre-filtered, so low-signal variants are absent and the two halves have different floors "
    "(CAS -log10(p) >= 1.3, IHD >= 2)."
)


def main():
    cas = load_gwas(DATA / "CAS.tsv.gz")
    ihd = load_gwas(DATA / "IHD.tsv.gz")
    OUT.mkdir(exist_ok=True)

    fig = miami_plot(cas, ihd, CAS, IHD, title="Miami plot: CAS (top) vs IHD (bottom)", note=NOTE)
    fig.savefig(OUT / "miami_original.png", dpi=200)

    fig = miami_plot(cas, ihd, CAS, IHD, chromosomes=[19], figsize=(12, 7),
                     title="Miami plot, chromosome 19: CAS (top) vs IHD (bottom)", note=NOTE)
    fig.savefig(OUT / "miami_original_chr19.png", dpi=200)
    print(f"Saved figures to {OUT}")


if __name__ == "__main__":
    main()
