"""Plot hg19 vs hg38 aligned blocks from a UCSC liftOver chain file (chr9, chr19)."""
import gzip, sys
from collections import Counter
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CHAIN = "OBiWoW-2026-responsible-ai/data/liftover/hg19ToHg38.over.chain.gz"
OUT = "task3/chain_chr9_chr19.png"
CHROMS = ["chr9", "chr19"]

def blocks(path, chroms):
    """Yield (chrom, q_name, strand, h19_start, h19_end, h38_start, h38_end, chain_id) per ungapped block."""
    with gzip.open(path, "rt") as f:
        keep = False
        for line in f:
            if line.startswith("chain"):
                p = line.split()
                tname, tstart, qname, qsize, qstrand, qstart, cid = p[2], int(p[5]), p[7], int(p[8]), p[9], int(p[10]), p[12]
                keep = tname in chroms
                t, q = tstart, qstart
            elif keep and line.strip():
                v = line.split()
                size = int(v[0])
                # on '-' strand chains qStart counts from the end; convert to forward hg38 coords
                if qstrand == "+":
                    q0, q1 = q, q + size
                else:
                    q0, q1 = qsize - (q + size), qsize - q
                yield tname, qname, qstrand, t, t + size, q0, q1, cid
                if len(v) == 3:
                    t += size + int(v[1]); q += size + int(v[2])

data = list(blocks(CHAIN, set(CHROMS)))
fig, axes = plt.subplots(1, 2, figsize=(12, 5.5))
for ax, chrom in zip(axes, CHROMS):
    rows = [b for b in data if b[0] == chrom]
    same_plus = [b for b in rows if b[1] == chrom and b[2] == "+"]
    same_minus = [b for b in rows if b[1] == chrom and b[2] == "-"]
    other = [b for b in rows if b[1] != chrom]
    print(chrom, "blocks:", len(rows), "same-chr +:", len(same_plus), "same-chr -:", len(same_minus),
          "other-contig:", len(other), Counter(b[1] for b in other).most_common(5))
    mx = max(b[4] for b in rows) / 1e6
    ax.plot([0, mx], [0, mx], "k--", lw=0.8, label="y = x", zorder=1)
    for grp, col, lab in [(same_plus, "#1f77b4", f"to {chrom}, + strand"),
                          (same_minus, "#d62728", f"to {chrom}, − strand (inverted)"),
                          (other, "#2ca02c", "to other contig (alt/unplaced/other chr)")]:
        first = True
        for _, qn, _, t0, t1, q0, q1, _ in grp:
            if qn == chrom and grp is not same_minus:
                x, y = [t0 / 1e6, t1 / 1e6], [q0 / 1e6, q1 / 1e6]
            elif grp is same_minus:
                x, y = [t0 / 1e6, t1 / 1e6], [q1 / 1e6, q0 / 1e6]
            else:
                continue  # other contigs have no meaningful y on this chromosome's axis
            ax.plot(x, y, color=col, lw=2, label=lab if first else None, zorder=2); first = False
    # rug of blocks that map elsewhere, drawn on the x axis
    if other:
        ax.plot([b[3] / 1e6 for b in other], [0] * len(other), "|", color="#2ca02c", ms=8,
                label=f"maps to other contig (n={len(other)}, shown on y=0)")
    ax.set_title(f"{chrom}"); ax.set_xlabel("hg19 position (Mb)"); ax.set_ylabel("hg38 position (Mb)")
    ax.set_aspect("equal", adjustable="box"); ax.grid(alpha=.25); ax.legend(fontsize=7, loc="upper left")
fig.suptitle("liftOver chain blocks: hg19 → hg38", y=0.98)
fig.tight_layout(); fig.savefig(OUT, dpi=200)
