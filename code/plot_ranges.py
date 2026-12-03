"""Plot sharp ranges, bootstrap limits and Mao's published estimates.

Thin grey lines: [2.5% quantile of the lower endpoint, 97.5% quantile of the
upper endpoint] from certificates/bootstrap.csv (patient bootstrap).

Run with Python 3 and matplotlib. Published point values (two decimal places)
come from Mao (2025), sections 3.1 and 3.2, doi:10.1016/j.spl.2025.110478.
The curves, the discrete tie rule and the two published point estimators use
separate procedures. In particular a published estimate can lie outside a
range computed from the plug-in curves.
"""

import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

BUNDLE = Path(__file__).resolve().parents[1]
# Per horizon: count-adjusted approximation, individual-record IPCW estimate.
PUBLISHED = {
    "colon": {1: (1.71, 1.65), 2: (1.47, 1.47), 4: (1.53, 1.51), 7: (1.48, 1.51)},
    "hfaction": {1: (1.27, 1.23), 2: (1.27, 1.29), 3: (1.21, 1.21), 4: (1.21, 1.26)},
}
STUDIES = {"colon": "Colon cancer", "hfaction": "HF-ACTION subgroup"}
RANGE = "#136460"
ADJUSTED = "#963E17"
IPCW = "#644069"
INK = "#252C30"


def read_ranges():
    bounds = {study: {} for study in STUDIES}
    with (BUNDLE / "certificates" / "results.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            if row["input"] != "raw_km":
                continue
            case, year = row["case"], int(row["year"])
            if case not in STUDIES or year in bounds[case]:
                raise ValueError(f"Unexpected or repeated study/horizon: {case}, {year}")
            low, high = float(row["lower_ratio"]), float(row["upper_ratio"])
            if not all(math.isfinite(x) for x in (low, high)) or not 0 <= low <= high:
                raise ValueError(f"Invalid range for {case}, {year}: {low}, {high}")
            bounds[case][year] = (low, high)
    for case, years in bounds.items():
        if set(years) != set(PUBLISHED[case]):
            raise ValueError(f"Curve and published horizons differ for {case}")
    return bounds


def read_bootstrap():
    out = {study: {} for study in STUDIES}
    with (BUNDLE / "certificates" / "bootstrap.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            out[row["case"]][int(row["year"])] = (float(row["boot_lower_q025"]), float(row["boot_upper_q975"]))
    return out


def main():
    bounds = read_ranges()
    boot = read_bootstrap()
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                         "text.color": INK, "xtick.color": INK, "ytick.color": INK,
                         "axes.labelcolor": INK, "pdf.fonttype": 42})
    fig, axes = plt.subplots(1, 2, figsize=(6.3, 3.3), sharex=True)
    fig.subplots_adjust(left=0.067, right=0.992, bottom=0.30, top=0.88, wspace=0.20)
    for ax, (case, name) in zip(axes, STUDIES.items()):
        years = sorted(bounds[case])
        rows = list(range(len(years), 0, -1))
        ax.set_title(name, loc="left", fontweight="semibold", fontsize=11.2, pad=8,
                     color=INK)
        ax.axvline(1, color="#666C6D", linestyle=(0, (2.2, 2.2)), linewidth=0.9, zorder=0)
        for y, year in zip(rows, years):
            low, high = bounds[case][year]
            adjusted, benchmark = PUBLISHED[case][year]
            blow, bhigh = boot[case][year]
            if min(blow, adjusted, benchmark) < 0.62 or max(bhigh, adjusted, benchmark) > 2.75:
                raise ValueError(f"Figure scale would clip {case}, {year}")
            ax.hlines(y, blow, bhigh, colors="#A7AEAC", linewidth=0.9, zorder=1)
            ax.vlines([blow, bhigh], y-0.05, y+0.05, colors="#A7AEAC", linewidth=0.9, zorder=1)
            ax.hlines(y, low, high, colors=RANGE, linewidth=2.45, zorder=2)
            ax.vlines([low, high], y-0.080, y+0.080, colors=RANGE, linewidth=1.55, zorder=2)
            # Separate coincident published values vertically, preserving their x coordinates.
            ax.plot(adjusted, y+0.066, marker="D", markersize=3.9, markerfacecolor=ADJUSTED,
                    markeredgecolor="white", markeredgewidth=0.38, zorder=3)
            ax.plot(benchmark, y-0.073, marker="o", markersize=4.1, markerfacecolor="white",
                    markeredgecolor=IPCW, markeredgewidth=1.05, zorder=4)
            ax.text((low+high)/2, y+0.22, f"{low:.3f}–{high:.3f}", ha="center",
                    va="bottom", color=RANGE, fontsize=7.4)
        ax.set_yticks(rows, [f"{year} y" for year in years])
        ax.set_ylim(0.54, len(years)+0.53)
        ax.set_xlim(0.62, 2.75)
        ax.set_xticks([1.0, 1.5, 2.0, 2.5])
        ax.tick_params(axis="x", labelsize=8, width=0.6, length=3.0, pad=3, color="#A7AEAC")
        ax.tick_params(axis="y", length=0, pad=3.5, labelsize=8.5)
        for side in ("top", "left", "right"):
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color("#A7AEAC")
        ax.spines["bottom"].set_linewidth(0.7)
    fig.text(0.51, 0.19, "Treatment-to-control win ratio", ha="center", fontsize=9.6)
    handles = [Line2D([], [], color=RANGE, linewidth=2.3, label="Four-curve range"),
               Line2D([], [], color="#A7AEAC", linewidth=0.9, label="95% bootstrap limits"),
               Line2D([], [], color=ADJUSTED, marker="D", markersize=4.4, linestyle="none",
                      label="Mao, count-adjusted"),
               Line2D([], [], color=IPCW, marker="o", markersize=4.6, linestyle="none",
                      markerfacecolor="white", label="Mao, individual records (IPCW)")]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.51, 0.017), ncol=2,
               frameon=False, handlelength=1.45, handletextpad=0.55, columnspacing=1.5,
               fontsize=8.0)
    fig.savefig(BUNDLE / "figure.pdf", metadata={"Title": "Four-curve win-ratio ranges and published estimates"})
    plt.close(fig)


if __name__ == "__main__":
    main()
