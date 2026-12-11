"""Plotting inputs and peak/gene logic from spec Step 2, on small fictional tables.

Each expected value is worked out by hand in the comment next to it.
"""
import numpy as np
import pandas as pd
import pytest

from miami.annotate import annotate_peaks, load_protein_coding_genes, nearest_gene, select_peaks
from miami.io import load_gwas
from miami.layout import add_x, compute_layout


# --- load_gwas: spec "Drop rows with missing p or p <= 0"; y-axis is -log10(p) ------------------

def test_load_gwas_drops_missing_and_nonpositive_p_and_takes_neglog10(tmp_path):
    path = tmp_path / "gwas.tsv"
    path.write_text(
        "chromosome\tbase_pair_location\tp_value\tother\n"
        "1\t10\t0.01\tx\n"      # kept: -log10(0.01) = 2
        "1\t20\t0\tx\n"         # dropped: p = 0
        "2\t30\t\tx\n"          # dropped: missing p
        "2\t40\t0.00000001\tx\n"  # kept: -log10(1e-8) = 8
        "3\t50\t-0.5\tx\n"      # dropped: negative p
    )
    df = load_gwas(path)
    assert list(df.columns) == ["chromosome", "position", "p_value", "neglog10p"]
    assert df["position"].tolist() == [10, 40]
    np.testing.assert_allclose(df["neglog10p"].to_numpy(), [2.0, 8.0])


# --- compute_layout / add_x: shared x-axis for the two halves ---------------------------------

def _frame(rows):
    return pd.DataFrame(rows, columns=["chromosome", "position"])


def test_layout_uses_largest_position_across_both_files(tmp_path):
    top = _frame([(1, 100), (1, 40), (2, 50)])
    bottom = _frame([(1, 120), (2, 10)])
    layout = compute_layout([top, bottom], gap_fraction=0.0)
    # chr1 length = max over both files = 120; chr2 length = 50.
    assert layout["length"].tolist() == [120, 50]
    assert layout["offset"].tolist() == [0, 120]
    assert layout["center"].tolist() == [60, 145]


def test_layout_gap_and_shared_x_for_both_halves():
    top = _frame([(1, 100), (2, 50)])
    bottom = _frame([(1, 100), (2, 50)])
    layout = compute_layout([top, bottom], gap_fraction=0.1)
    # sum of lengths = 150, gap = 15; chr2 starts after chr1 (100) plus the gap.
    assert layout.attrs["gap"] == pytest.approx(15)
    assert layout["offset"].tolist() == [0, 115]
    # Equal positions on the two halves land on the same x (this is what makes them line up).
    xt = add_x(top, layout)
    xb = add_x(bottom, layout)
    assert xt["x"].tolist() == [100, 115 + 50]
    assert xb["x"].tolist() == xt["x"].tolist()


def test_layout_restricted_to_requested_chromosomes():
    frame = _frame([(1, 100), (2, 50), (3, 70)])
    layout = compute_layout([frame], chromosomes=[2, 3], gap_fraction=0.0)
    assert layout.index.tolist() == [2, 3]
    assert add_x(frame, layout)["chromosome"].tolist() == [2, 3]


# --- select_peaks: greedy lowest-p picks, >= 1 Mb apart on one chromosome ---------------------

def test_select_peaks_is_greedy_with_minimum_separation():
    df = pd.DataFrame({
        "chromosome": [1, 1, 1, 2, 1],
        "position":   [1000, 1500, 2000, 1200, 2500],
        "p_value":    [1e-10, 1e-9, 1e-8, 1e-7, 1e-6],
        "neglog10p":  [10, 9, 8, 7, 6],
    })
    peaks = select_peaks(df, n=3, min_separation=1000)
    # 1500 is 500 bp from 1000 -> rejected. 2000 is exactly 1000 bp away -> allowed (>= rule).
    # 1200 is on chr2 -> allowed. Ranks follow p-value order.
    assert peaks["position"].tolist() == [1000, 2000, 1200]
    assert peaks["chromosome"].tolist() == [1, 1, 2]
    assert peaks["rank"].tolist() == [1, 2, 3]


# --- gene annotation: fictional GTF and nearest-gene distance ---------------------------------

FAKE_GTF = (
    '##description: fictional\n'
    'chr1\tHAVANA\tgene\t1000\t2000\t.\t+\t.\tgene_id "G1.1"; gene_type "protein_coding"; gene_name "G1";\n'
    'chr1\tHAVANA\tgene\t5000\t6000\t.\t+\t.\tgene_id "G2.1"; gene_type "protein_coding"; gene_name "G2";\n'
    'chr1\tHAVANA\tgene\t3000\t3500\t.\t+\t.\tgene_id "L1.1"; gene_type "lncRNA"; gene_name "L1";\n'
    'chr1\tHAVANA\ttranscript\t1000\t2000\t.\t+\t.\tgene_id "G1.1"; gene_type "protein_coding"; gene_name "G1";\n'
    'chrX\tHAVANA\tgene\t100\t200\t.\t+\t.\tgene_id "X1"; gene_type "protein_coding"; gene_name "X1";\n'
    'chr2\tHAVANA\tgene\t100\t200\t.\t+\t.\tgene_id "G3.1"; gene_type "protein_coding"; gene_name "G3";\n'
)


@pytest.fixture
def genes(tmp_path):
    path = tmp_path / "fake.gtf"
    path.write_text(FAKE_GTF)
    return load_protein_coding_genes(path)


def test_gtf_loader_keeps_protein_coding_autosome_genes_only(genes):
    # lncRNA, the transcript line, and chrX are excluded.
    assert genes["name"].tolist() == ["G1", "G2", "G3"]
    assert genes["chromosome"].tolist() == [1, 1, 2]
    assert genes[["start", "end"]].values.tolist() == [[1000, 2000], [5000, 6000], [100, 200]]


def test_nearest_gene_distances(genes):
    assert nearest_gene(1, 1500, genes) == ("G1", 0)        # inside G1 (inclusive)
    assert nearest_gene(1, 2000, genes) == ("G1", 0)        # last base of G1
    assert nearest_gene(1, 2500, genes) == ("G1", 500)      # 500 bp past G1's end
    assert nearest_gene(1, 4000, genes) == ("G2", 1000)     # 2000 from G1, 1000 from G2
    assert nearest_gene(3, 10, genes) == (None, None)       # no genes on chr3


def test_annotate_peaks_adds_gene_columns(genes):
    peaks = pd.DataFrame({"rank": [1], "chromosome": [1], "position": [2500]})
    out = annotate_peaks(peaks, genes)
    assert out["gene"].tolist() == ["G1"]
    assert out["distance_bp"].tolist() == [500]
