#!/usr/bin/env python3
"""
Clean derived-allele-frequency trajectory plot from an AGES (Akbari et al.)
trajectory TSV. Plots the observed AF and the model-predicted AF, each with
its confidence band (Figure 1g). 

Usage:
    python plot_trajectory.py INPUT.tsv OUTPUT.pdf [--title "chr16:67,680,806 G>A"]
    (output format follows the extension; use .pdf for vector/print quality)
"""
import argparse
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

# ---- palette (muted, print-friendly) ---------------------------------------
COL_OBS   = "#2F6DB5"   # observed line   (steel blue)
COL_OBS_B = "#2F6DB5"   # observed band
COL_PRED  = "#D9772B"   # model line      (warm orange)
COL_PRED_B= "#D9772B"   # model band
BAND_ALPHA = 0.18


def plot_trajectory(tsv, out, title=None, xmax=10000, xstep=2000, date_col="date_center"):
    d = pd.read_csv(tsv, sep="\t").sort_values(date_col)

    fig, ax = plt.subplots(figsize=(6.2, 5.4), dpi=220)

    # confidence bands (drawn first, lines on top)
    ax.fill_between(d[date_col], d["pt_low"], d["pt_up"],
                    color=COL_PRED_B, alpha=BAND_ALPHA, linewidth=0, zorder=1)
    ax.fill_between(d[date_col], d["af_low"], d["af_up"],
                    color=COL_OBS_B, alpha=BAND_ALPHA, linewidth=0, zorder=2)

    # trajectory lines
    ax.plot(d[date_col], d["pt"], color=COL_PRED, lw=2.4, zorder=3,
            solid_capstyle="round")
    ax.plot(d[date_col], d["af"], color=COL_OBS, lw=1.6, zorder=4,
            solid_capstyle="round")

    # ---- axes ---------------------------------------------------------------
    ax.set_xlim(xmax, 0)                       # reversed: past on left, present on right
    ax.set_ylim(bottom=0)
    ax.xaxis.set_major_locator(MultipleLocator(xstep))
    ax.set_xlabel("Date (years before present)", fontsize=17, labelpad=8)
    ax.set_ylabel("Derived allele frequency", fontsize=17, labelpad=8)

    # clean spines + subtle horizontal guides
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#444444")
    ax.tick_params(labelsize=14, color="#444444")
    ax.grid(axis="y", color="#000000", alpha=0.06, lw=0.8)
    ax.set_axisbelow(True)

    # ---- legend -------------------------------------------------------------
    handles = [
        (Line2D([], [], color=COL_OBS, lw=1.8),
         Patch(facecolor=COL_OBS_B, alpha=BAND_ALPHA)),
        (Line2D([], [], color=COL_PRED, lw=2.4),
         Patch(facecolor=COL_PRED_B, alpha=BAND_ALPHA)),
    ]
    ax.legend(handles, ["Observed", "Model prediction"],
              loc="upper left", frameon=False, fontsize=15,
              handlelength=1.9, handletextpad=0.7, borderaxespad=0.2,
              handler_map={tuple: __import__("matplotlib.legend_handler",
                           fromlist=["HandlerTuple"]).HandlerTuple(ndivide=None)})

    if title:
        ax.set_title(title, fontsize=16, pad=12, loc="left")

    fig.tight_layout()
    fig.savefig(out, bbox_inches="tight", facecolor="white")
    print("wrote", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("tsv")
    p.add_argument("out")
    p.add_argument("--title", default=None)
    p.add_argument("--xmax", type=float, default=10000)
    p.add_argument("--xstep", type=float, default=2000)
    p.add_argument("--date-col", default="date_center")
    a = p.parse_args()
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["Arial", "Liberation Sans", "DejaVu Sans"]
    plot_trajectory(a.tsv, a.out, a.title, a.xmax, a.xstep, a.date_col)
