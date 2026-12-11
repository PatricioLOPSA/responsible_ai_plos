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


def _spread(xs, min_gap, lo, hi):
    """Spread sorted label x positions so neighbours are >= min_gap apart, within [lo, hi]."""
    order = np.argsort(xs)
    pos = np.array(xs, dtype=float)[order]
    for i in range(1, len(pos)):
        pos[i] = max(pos[i], pos[i - 1] + min_gap)
    if len(pos) and pos[-1] > hi:  # shift back from the right edge
        pos[-1] = hi
        for i in range(len(pos) - 2, -1, -1):
            pos[i] = min(pos[i], pos[i + 1] - min_gap)
    pos = np.clip(pos, lo, hi)
    out = np.empty_like(pos)
    out[order] = pos
    return out


def _draw_peaks(ax, peaks, sign, color, ymax, xlim, label_fn):
    """Ring each peak and attach a staggered, non-overlapping text label by a connector line."""
    if peaks is None or peaks.empty:
        return
    peaks = peaks.sort_values("x")
    ax.scatter(peaks["x"], sign * peaks["neglog10p"], s=70, facecolors="none",
               edgecolors="black", linewidths=1.2, zorder=5)
    width = xlim[1] - xlim[0]
    lx = _spread(peaks["x"].to_numpy(), 0.095 * width, xlim[0] + 0.045 * width, xlim[1] - 0.045 * width)
    for k, ((_, row), x_text) in enumerate(zip(peaks.iterrows(), lx)):
        y_peak = sign * row["neglog10p"]
        y_text = y_peak + sign * ymax * (0.07 if k % 2 == 0 else 0.20)
        ax.annotate(label_fn(row), xy=(row["x"], y_peak), xytext=(x_text, y_text),
                    ha="center", va="bottom" if sign > 0 else "top", fontsize=8.5, color="black",
                    bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=color, lw=1.2, alpha=0.9),
                    arrowprops=dict(arrowstyle="-", color="0.25", lw=0.9, shrinkA=0, shrinkB=5),
                    zorder=6, annotation_clip=False)


def miami_plot(top, bottom, top_spec, bottom_spec, chromosomes=None, title="", note="",
               significance=GENOME_WIDE_SIGNIFICANCE, figsize=(15, 8),
               top_peaks=None, bottom_peaks=None, label_fn=None):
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

    annotated = top_peaks is not None or bottom_peaks is not None
    ymax = max(top["neglog10p"].max(), bottom["neglog10p"].max()) * (1.8 if annotated else 1.12)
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

    if annotated:
        xlim = ax.get_xlim()
        for peaks, spec, sign in ((top_peaks, top_spec, 1), (bottom_peaks, bottom_spec, -1)):
            if peaks is not None:
                peaks = add_x(peaks, layout)
                if single:
                    peaks["x"] = peaks["position"] / 1e6
                _draw_peaks(ax, peaks, sign, spec["colors"][0], ymax, xlim, label_fn)

    ax.set_title(title, fontsize=14, pad=12)
    fig.text(0.01, 0.01, note, ha="left", va="bottom", fontsize=8, color="0.3")
    fig.tight_layout(rect=(0, 0.10 if annotated else 0.07, 1, 1))
    return fig