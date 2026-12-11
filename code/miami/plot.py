"""Matplotlib Miami plot: one GWAS above the axis, a second mirrored below."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np

from .io import chromosome_label
from .layout import add_x, compute_layout

GENOME_WIDE_SIGNIFICANCE = 5e-8


def _draw_half(ax, frame, sign, colors, by_chromosome):
    if by_chromosome:
        for k, (_, sub) in enumerate(frame.groupby("chromosome")):
            ax.scatter(sub["x"], sign * sub["neglog10p"], s=3, linewidths=0,
                       color=colors[k % 2], rasterized=True)
    else:
        ax.scatter(frame["x"], sign * frame["neglog10p"], s=6, linewidths=0,
                   color=colors[0], rasterized=True)


def miami_plot(top, bottom, top_spec, bottom_spec, chromosomes=None, title="", note="",
               significance=GENOME_WIDE_SIGNIFICANCE, figsize=(15, 8)):
    """Return a Figure with `top` plotted upward and `bottom` mirrored downward.

    top, bottom: DataFrames from io.load_gwas.
    top_spec, bottom_spec: dicts with "label" and "colors" (a dark and a light color).
    chromosomes: chromosome numbers to include; with a single chromosome the x-axis is
        the position in Mb, otherwise chromosomes are laid out end to end.
    """
    layout = compute_layout([top, bottom], chromosomes)
    single = len(layout) == 1
    top, bottom = add_x(top, layout), add_x(bottom, layout)
    if single:
        for frame in (top, bottom):
            frame["x"] = frame["position"] / 1e6

    fig, ax = plt.subplots(figsize=figsize)
    for frame, spec, sign in ((top, top_spec, 1), (bottom, bottom_spec, -1)):
        _draw_half(ax, frame, sign, spec["colors"], by_chromosome=not single)
        ax.axhline(sign * -np.log10(significance), color="0.35", ls="--", lw=0.9)
        ax.text(0.005, 0.97 if sign > 0 else 0.03, spec["label"], transform=ax.transAxes,
                ha="left", va="top" if sign > 0 else "bottom",
                fontsize=11, fontweight="bold", color=spec["colors"][0])
    ax.axhline(0, color="black", lw=0.8)

    ymax = max(top["neglog10p"].max(), bottom["neglog10p"].max()) * 1.12
    ax.set_ylim(-ymax, ymax)
    ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{abs(v):g}"))
    ax.set_ylabel("-log10(p-value)")
    ax.spines[["top", "right"]].set_visible(False)

    if single:
        chrom = layout.index[0]
        ax.set_xlabel(f"Position on chromosome {chromosome_label(chrom)} (Mb)")
        ax.set_xlim(0, layout["length"].iloc[0] / 1e6)
    else:
        gap = layout.attrs["gap"]
        ax.set_xticks(layout["center"])
        ax.set_xticklabels([chromosome_label(c) for c in layout.index])
        ax.set_xlabel("Chromosome")
        ax.set_xlim(-gap, layout["offset"].iloc[-1] + layout["length"].iloc[-1] + gap)

    ax.set_title(title, fontsize=14, pad=12)
    fig.text(0.01, 0.01, note, ha="left", va="bottom", fontsize=8, color="0.3")
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    return fig
