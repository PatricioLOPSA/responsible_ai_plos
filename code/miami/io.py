"""Loading GWAS summary statistics into a minimal, uniform table."""
from pathlib import Path

import numpy as np
import pandas as pd

CHROMOSOME_LABELS = {23: "X"}  # numeric code 23 is conventionally the X chromosome


def load_gwas(path, chromosome="chromosome", position="base_pair_location", p_value="p_value"):
    """Read the three plotting columns and return chromosome, position, p_value, neglog10p."""
    df = pd.read_csv(Path(path), sep="\t", usecols=[chromosome, position, p_value])
    df = df.rename(columns={chromosome: "chromosome", position: "position", p_value: "p_value"})
    df = df.dropna()
    df = df[df["p_value"] > 0]  # p = 0 cannot be log-transformed
    df["neglog10p"] = -np.log10(df["p_value"])
    return df.reset_index(drop=True)


def chromosome_label(chrom):
    return CHROMOSOME_LABELS.get(chrom, str(chrom))
