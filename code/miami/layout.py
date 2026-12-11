"""Shared genome-wide x-axis layout so both halves of a Miami plot line up."""
import pandas as pd


def compute_layout(frames, chromosomes=None, gap_fraction=0.005):
    """Return a table of chromosome, length, offset and center for the shared x-axis.

    Chromosome length is the largest position observed in any input (the files do not
    carry true chromosome sizes), which is sufficient to separate and label blocks.
    """
    lengths = pd.concat([f.groupby("chromosome")["position"].max() for f in frames], axis=1).max(axis=1)
    if chromosomes is not None:
        lengths = lengths.reindex(chromosomes).dropna()
    lengths = lengths.sort_index()
    gap = lengths.sum() * gap_fraction
    layout = lengths.rename("length").to_frame()
    layout["offset"] = (layout["length"] + gap).cumsum().shift(fill_value=0)
    layout["center"] = layout["offset"] + layout["length"] / 2
    layout.attrs["gap"] = gap
    return layout


def add_x(frame, layout):
    """Return a copy of frame restricted to laid-out chromosomes, with a cumulative x column."""
    out = frame[frame["chromosome"].isin(layout.index)].copy()
    out["x"] = out["position"] + out["chromosome"].map(layout["offset"])
    return out
