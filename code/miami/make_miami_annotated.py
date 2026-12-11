#!/usr/bin/env python3
"""Gene-labelled Miami plot: CAS (GRCh38, top) vs IHD (GRCh38, bottom), six lead variants per study.

Needs task3/CAS_GRCh38.tsv.gz (run code/liftover_gwas.sh first).
Usage: python3 code/make_miami_annotated.py
Optional overrides (used for testing): --cas, --ihd, --gtf, --out-dir
"""
import argparse
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))

import pandas as pd  # noqa: E402

from make_miami_grch38 import CAS, IHD, NOTE, autosomes  # noqa: E402
from miami import load_gwas, miami_plot  # noqa: E402
from miami.annotate import annotate_peaks, label_text, load_protein_coding_genes, select_peaks  # noqa: E402

DATA = REPO / "OBiWoW-2026-responsible-ai" / "data"

LABEL_NOTE = (
    "Rings mark the six most significant variants per study (>= 1 Mb apart on a chromosome). Label: rank, nearest "
    "protein-coding gene (GENCODE v50; 'in gene' = overlap, else distance to gene body), variant position.\n"
    "The nearest gene is a proximity label, not evidence that it is causal. "
)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cas", type=Path, default=REPO / "task3" / "CAS_GRCh38.tsv.gz")
    ap.add_argument("--ihd", type=Path, default=DATA / "gwas" / "IHD.tsv.gz")
    ap.add_argument("--gtf", type=Path, default=DATA / "annotation" / "gencode.v50.primary_assembly.genes.gtf.gz")
    ap.add_argument("--out-dir", type=Path, default=REPO / "task4")
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    cas = autosomes(load_gwas(args.cas))
    ihd = autosomes(load_gwas(args.ihd))
    genes = load_protein_coding_genes(args.gtf)

    cas_peaks = annotate_peaks(select_peaks(cas), genes)
    ihd_peaks = annotate_peaks(select_peaks(ihd), genes)

    table = pd.concat([cas_peaks.assign(study="CAS"), ihd_peaks.assign(study="IHD")])
    table = table[["study", "rank", "chromosome", "position", "p_value", "gene", "distance_bp"]]
    table.to_csv(args.out_dir / "miami_grch38_annotated_peaks.tsv", sep="\t", index=False)
    print(table.to_string(index=False))

    fig = miami_plot(cas, ihd, CAS, IHD, title="Miami plot (GRCh38) with nearest-gene labels: CAS (top) vs IHD (bottom)",
                     note=LABEL_NOTE + NOTE, top_peaks=cas_peaks, bottom_peaks=ihd_peaks,
                     label_fn=label_text, figsize=(16, 9))
    out = args.out_dir / "miami_grch38_annotated.png"
    fig.savefig(out, dpi=200)
    print(f"Saved {out}")


if __name__ == "__main__":
    main()
