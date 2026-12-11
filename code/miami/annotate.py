"""Select lead variants (peaks) and assign the nearest protein-coding gene."""
import numpy as np
import pandas as pd

MIN_SEPARATION = 1_000_000  # bp between selected variants on the same chromosome
MAX_PEAKS = 6


def select_peaks(df, n=MAX_PEAKS, min_separation=MIN_SEPARATION):
    """Greedy selection of the lowest p-values; same-chromosome picks must be >= min_separation apart."""
    order = df.sort_values(["p_value", "chromosome", "position"], kind="mergesort")
    chosen = []  # list of (chromosome, position)
    rows = []
    for row in order.itertuples(index=False):
        if any(c == row.chromosome and abs(row.position - p) < min_separation for c, p in chosen):
            continue
        chosen.append((row.chromosome, row.position))
        rows.append(row._asdict())
        if len(rows) == n:
            break
    peaks = pd.DataFrame(rows, columns=list(df.columns))
    peaks.insert(0, "rank", np.arange(1, len(peaks) + 1))
    return peaks


def load_protein_coding_genes(gtf_path):
    """Return chromosome (int, 1-22), start, end, name for protein-coding genes."""
    gtf = pd.read_csv(gtf_path, sep="\t", header=None, comment="#", dtype=str,
                      usecols=[0, 2, 3, 4, 8], names=["chromosome", "feature", "start", "end", "attributes"])
    gtf = gtf[(gtf["feature"] == "gene") & gtf["attributes"].str.contains('gene_type "protein_coding"', regex=False)]
    chrom = gtf["chromosome"].str.replace(r"^chr", "", regex=True)
    gtf = gtf[chrom.str.fullmatch(r"\d+")].copy()
    gtf["chromosome"] = chrom[gtf.index].astype(int)
    gtf = gtf[gtf["chromosome"].between(1, 22)]
    gtf["start"] = gtf["start"].astype(int)
    gtf["end"] = gtf["end"].astype(int)
    name = gtf["attributes"].str.extract(r'gene_name "([^"]+)"')[0]
    gene_id = gtf["attributes"].str.extract(r'gene_id "([^"]+)"')[0]
    gtf["name"] = name.fillna(gene_id)
    return gtf[["chromosome", "start", "end", "name"]].reset_index(drop=True)


def nearest_gene(chromosome, position, genes):
    """Nearest gene on the chromosome: (name, distance_bp); distance 0 if inside (inclusive)."""
    g = genes[genes["chromosome"] == chromosome]
    if g.empty:
        return None, None
    dist = np.maximum(np.maximum(g["start"].to_numpy() - position, position - g["end"].to_numpy()), 0)
    g = g.assign(distance=dist).sort_values(["distance", "start", "name"], kind="mergesort")
    best = g.iloc[0]
    return best["name"], int(best["distance"])


def annotate_peaks(peaks, genes):
    peaks = peaks.copy()
    hits = [nearest_gene(c, p, genes) for c, p in zip(peaks["chromosome"], peaks["position"])]
    peaks["gene"] = [h[0] for h in hits]
    peaks["distance_bp"] = [h[1] for h in hits]
    return peaks


def label_text(row):
    gene = row["gene"] if row["gene"] else "no gene"
    d = row["distance_bp"]
    dist = "" if d is None or pd.isna(d) else (" (in gene)" if d == 0 else f" ({d / 1000:,.0f} kb)")
    return f"{row['rank']}  {gene}{dist}\nchr{row['chromosome']}:{row['position'] / 1e6:.2f} Mb"
