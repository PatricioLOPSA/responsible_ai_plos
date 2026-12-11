"""Step 1 of spec/spec.md: GWAS table <-> BED conversion and liftOver, on fictional data.

The chain file here is a single ungapped block that shifts coordinates by +1000
(chr1 source 0-5000 -> target 1000-6000). Expected values are worked out by hand.
Nothing here reads the real GWAS, chain or annotation files.
"""
import gzip
import shutil
import subprocess
import sys

import pandas as pd
import pytest

FAKE_CHAIN = "chain 1000 chr1 5000 + 0 5000 chr1 6000 + 1000 6000 1\n5000\n\n"


def run(args, **kw):
    return subprocess.run([sys.executable, *map(str, args)], capture_output=True, text=True, check=True, **kw)


def test_gwas_to_bed_uses_zero_based_half_open_coordinates(tmp_path, code_dir):
    gwas = tmp_path / "in.tsv"
    gwas.write_text("chromosome\tbase_pair_location\tvariant_id\n"
                    "1\t100\trsA\n"
                    "chr2\t1\trsB\n")
    bed = tmp_path / "out.bed"
    run([code_dir / "gwas_to_bed.py", gwas, bed])

    lines = bed.read_text().splitlines()
    # 1-based 100 -> start 99, end 100; chr prefix added exactly once; name = 0-based row index.
    assert lines[0].split("\t") == ["chr1", "99", "100", "0", "0", "+"]
    assert lines[1].split("\t") == ["chr2", "0", "1", "1", "0", "+"]


def test_bed_to_gwas_merges_mapped_and_unmapped_rows(tmp_path, code_dir):
    gwas = tmp_path / "in.tsv"
    gwas.write_text(
        "chromosome\tvariant_id\tbase_pair_location\tT\tN\tp_value\n"
        "1\trsA\t100\t128\t\t0.001\n"      # row 0 -> chr1 1100 (plus strand)
        "1\trsB\t200\t11.3695\t50\t0.02\n"  # row 1 -> chr2 500 (moves chromosome)
        "1\trsC\t5000\t-197\t\t0.3\n"        # row 2 -> chr1 6000 (minus strand); mapped rows out of order
        "1\trsD\t400\t1.0\t7\t0.5\n"        # row 3 -> unmapped
    )
    mapped = tmp_path / "mapped.bed"
    mapped.write_text("chr1\t5999\t6000\t2\t0\t-\n"
                      "chr1\t1099\t1100\t0\t0\t+\n"
                      "chr2\t499\t500\t1\t0\t+\n")
    unmapped = tmp_path / "unmapped.txt"
    unmapped.write_text("#Deleted in new\nchr1\t399\t400\t3\t0\t+\n")

    out = tmp_path / "out.tsv"
    out_unmapped = tmp_path / "out_unmapped.bed"
    res = run([code_dir / "bed_to_gwas.py", gwas, mapped, unmapped, out, out_unmapped])

    # Counts printed by the script (spec: report input / mapped / unmapped / minus strand / moved).
    assert "input 4  mapped 3  unmapped 1" in res.stdout
    assert "mapped to minus strand (alleles would need complementing): 1" in res.stdout
    assert "mapped to a different chromosome/contig: 1" in res.stdout

    # Mapped rows keep input order, with chromosome and position replaced by the lifted values.
    result = pd.read_csv(out, sep="\t", dtype=str, keep_default_na=False)
    assert result["variant_id"].tolist() == ["rsA", "rsB", "rsC"]
    assert result["chromosome"].tolist() == ["1", "2", "1"]
    assert result["base_pair_location"].tolist() == ["1100", "500", "6000"]
    # Untouched columns are byte-for-byte the same text: "128" stays "128", "" stays "", "1.0" stays.
    assert result["T"].tolist() == ["128", "11.3695", "-197"]
    assert result["N"].tolist() == ["", "50", ""]
    assert result["p_value"].tolist() == ["0.001", "0.02", "0.3"]

    # Unmapped rows: original hg19 coordinates, row id and liftOver reason in the name column.
    assert out_unmapped.read_text() == "chr1\t399\t400\t3|Deleted_in_new\n"


@pytest.mark.skipif(shutil.which("liftOver") is None, reason="UCSC liftOver not on PATH")
def test_liftover_script_end_to_end_with_fake_chain(tmp_path, code_dir):
    # Input: a gzipped GWAS-style table. Expected results follow from the +1000 chain:
    #   1-based 100  -> 1100   (inside the block)
    #   1-based 5000 -> 6000   (last base of the block)
    #   1-based 5001 -> unmapped (just past the block)
    #   chr2 position 10 -> unmapped (no chain on chr2)
    gz_in = tmp_path / "in.tsv.gz"
    with gzip.open(gz_in, "wt") as f:
        f.write("chromosome\tvariant_id\tbase_pair_location\tp_value\n"
                "1\trsA\t100\t0.01\n"
                "1\trsB\t5000\t0.02\n"
                "1\trsC\t5001\t0.03\n"
                "2\trsD\t10\t0.04\n")
    chain = tmp_path / "fake.chain"
    chain.write_text(FAKE_CHAIN)

    out_gz = tmp_path / "out.tsv.gz"
    out_unmapped = tmp_path / "unmapped.bed"
    subprocess.run(["bash", code_dir / "liftover_gwas.sh", gz_in, out_gz, out_unmapped, chain],
                   check=True, capture_output=True, text=True)

    result = pd.read_csv(out_gz, sep="\t", dtype=str, keep_default_na=False)
    assert result["variant_id"].tolist() == ["rsA", "rsB"]
    assert result["base_pair_location"].tolist() == ["1100", "6000"]
    assert result["chromosome"].tolist() == ["1", "1"]

    unmapped = out_unmapped.read_text().splitlines()
    assert [line.split("\t")[1:3] for line in unmapped] == [["5000", "5001"], ["9", "10"]]
    # The row identifier in the name column is the 0-based input row index, not the variant_id.
    assert [line.split("\t")[3] for line in unmapped] == ["2|Deleted_in_new", "3|Deleted_in_new"]
