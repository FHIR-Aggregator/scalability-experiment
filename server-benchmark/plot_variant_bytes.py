#!/usr/bin/env python3
"""Figure for one_line_compare_results.json: bytes per somatic variant by format.

  A  bytes per variant for the 110 variants matched one to one between the open GDC MAF and
     the FHIR Observations served for the same tumor (TCGA-W7-A93O-01A, TCGA-CHOL); one dot per
     variant, bar at the median. VCF lines are derived from the MAF row (hollow markers): GDC
     has no open-access VCF, so they are lower bounds.
  B  storage estimated for larger callsets: mean bytes per variant x number of variants, at
     this tumor (116), 1,000, an exome callset (3,000) and TCGA-CHOL (51 tumors x 3,000).

Journal layout: Helvetica/Arial, 6-7 pt, bold panel letters, no titles, units on axes,
colour-blind-safe colours plus marker shapes; two-column width (12.1 cm).

    pip install matplotlib
    python3 plot_variant_bytes.py [--results one_line_compare_results.json] [--out figures]
"""
import argparse
import json
import os
import random
import statistics

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
WIDTH_CM, HEIGHT_CM = 12.1, 5.6
# key, label, colour, marker, derived (hollow)
FORMATS = [
    ("fhir_observation_minified", "FHIR\nObservation", "#0072B2", "o", False),
    ("maf_line", "MAF\nline", "#D55E00", "s", False),
    ("vcf_with_tumor_normal_format_derived", "VCF line\nGT:AD:DP*", "#009E73", "^", True),
    ("vcf_site_line_derived", "VCF site\nline*", "#E69F00", "D", True),
]
SCALES = [(116, "this tumor"), (3000, "exome"), (153000, "TCGA-CHOL")]

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 7, "axes.labelsize": 7, "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 6,
    "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.minor.width": 0.4,
    "ytick.minor.width": 0.4, "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.minor.size": 1.5,
    "ytick.minor.size": 1.5, "xtick.direction": "out", "ytick.direction": "out", "axes.spines.top": False,
    "axes.spines.right": False, "lines.linewidth": 0.8, "lines.markersize": 1.9, "legend.frameon": False,
    "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.dpi": 600,
})


def size_label(value, _):
    for unit, scale in (("GB", 1e9), ("MB", 1e6), ("KB", 1e3)):
        if value >= scale:
            return f"{value / scale:g} {unit}"
    return f"{value:g} B"


def count_label(value, _):
    if value >= 1e6:
        return f"{value / 1e6:g}M"
    return f"{value / 1e3:g}k" if value >= 1e3 else f"{value:g}"


def short_size(value):
    for unit, scale in (("GB", 1e9), ("MB", 1e6), ("KB", 1e3)):
        if value >= scale:
            return f"{value / scale:.3g} {unit}"
    return f"{value:.0f} B"


def panel_per_variant(ax, rows):
    rng = random.Random(0)  # fixed jitter, so the figure is the same on every run
    for i, (key, label, colour, marker, derived) in enumerate(FORMATS):
        values = [r[key] for r in rows]
        xs = [i + rng.uniform(-0.22, 0.22) for _ in values]
        ax.plot(xs, values, linestyle="none", marker=marker, color=colour, alpha=0.8,
                markerfacecolor="white" if derived else colour, markeredgewidth=0.5)
        med = statistics.median(values)
        ax.plot([i - 0.32, i + 0.32], [med, med], color="black", linewidth=0.8, zorder=3)
        ax.annotate(short_size(med), (i + 0.34, med), xytext=(1, 0), textcoords="offset points",
                    va="center", fontsize=6)
    fhir = statistics.mean(r[FORMATS[0][0]] for r in rows)
    maf = statistics.mean(r[FORMATS[1][0]] for r in rows)
    ax.annotate(f"{fhir / maf:.1f}×", xy=(0.5, (fhir * maf) ** 0.5), ha="center", va="center", fontsize=6,
                bbox={"boxstyle": "round,pad=0.15", "facecolor": "white", "edgecolor": "none"})
    ax.set_xticks(range(len(FORMATS)), [f[1] for f in FORMATS])
    ax.set_xlim(-0.5, len(FORMATS) - 0.3)
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(FixedLocator([10, 100, 1e3, 1e4]))
    ax.yaxis.set_major_formatter(FuncFormatter(size_label))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_ylim(20, 2e4)
    ax.set_ylabel("Bytes per variant")
    ax.tick_params(axis="x", length=0)



def panel_estimate(ax, mean, n_this_tumor):
    ns = [10, 1e6]
    for key, label, colour, marker, derived in FORMATS:
        per = mean[key]
        ax.plot(ns, [n * per for n in ns], color=colour, linewidth=0.7,
                linestyle=(0, (2, 1.5)) if derived else "-")
        pts = [n for n, _ in SCALES]
        ax.plot(pts, [n * per for n in pts], linestyle="none", marker=marker, color=colour,
                markerfacecolor="white" if derived else colour, markeredgewidth=0.5,
                label=label.replace("\n", " ").replace(" line", "").replace("VCF site", "VCF site"))
    for n, name in SCALES:
        ax.axvline(n, color="0.75", linewidth=0.5, linestyle=":", zorder=0)
        ax.text(n, 1.0, f"{name}\n{n:,}", transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                fontsize=5.5, color="0.35")
    # label the two real formats at the cohort scale: FHIR above-left of its point, MAF below-right
    n = SCALES[-1][0]
    fhir, maf = n * mean[FORMATS[0][0]], n * mean[FORMATS[1][0]]
    ax.text(n / 1.3, fhir * 2.2, short_size(fhir), ha="right", va="center", fontsize=6)
    ax.text(n * 1.3, maf / 2.4, short_size(maf), ha="left", va="center", fontsize=6)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(40, 1e6)
    ax.set_ylim(1e3, 1e11)
    ax.xaxis.set_major_formatter(FuncFormatter(count_label))
    ax.yaxis.set_major_locator(FixedLocator([1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10]))
    ax.yaxis.set_major_formatter(FuncFormatter(size_label))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("Somatic variants")
    ax.set_ylabel("Estimated storage")
    ax.legend(loc="upper left", handletextpad=0.3, borderaxespad=0.2, labelspacing=0.3)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default=os.path.join(HERE, "one_line_compare_results.json"))
    ap.add_argument("--out", default=os.path.join(HERE, "figures"))
    a = ap.parse_args()
    res = json.load(open(a.results))
    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(WIDTH_CM / 2.54, HEIGHT_CM / 2.54),
                                     gridspec_kw={"width_ratios": [1.1, 1]}, constrained_layout=True)
    panel_per_variant(ax_a, res["per_variant_bytes"])
    panel_estimate(ax_b, res["mean_bytes_over_matched"], res["maf"]["rows"])
    fig.text(0.0, -0.02, "*VCF lines constructed from each MAF row (CHROM to INFO; FORMAT GT:AD:DP from the MAF read "
             "counts), because GDC VCF files are\ncontrolled access. They omit the annotation a GDC VCF carries in INFO, "
             "so they are lower bounds for a real VCF line.", ha="left", va="top", fontsize=5.5, color="0.3")
    for letter, ax in (("A", ax_a), ("B", ax_b)):
        ax.text(-0.33, 1.0, letter, transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom")
    os.makedirs(a.out, exist_ok=True)
    for suffix, meta in (("pdf", {"CreationDate": None}), ("png", {"Software": None})):
        path = os.path.join(a.out, f"variant_bytes.{suffix}")
        fig.savefig(path, bbox_inches="tight", metadata=meta)
        print(path)


if __name__ == "__main__":
    main()
