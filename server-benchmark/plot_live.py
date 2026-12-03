#!/usr/bin/env python3
"""Figure for the read-only server measurements in results.ndjson.

  A  cohort retrieval with the client (fq research-study-part-of): wall time against
     resources retrieved, one point per study run (one colour: position reflects study size, not source); dotted lines mark 1 min and 1 h
  B  where the time goes: time to page each resource type's study search against the
     number of resources of that type (Observation, DocumentReference, Specimen, Patient,
     Condition, ResearchSubject)
  C  specimen hierarchy: time to retrieve one patient's GDC specimen tree against tree size,
     for three retrieval strategies (median of repeats; bar from fastest to slowest)

Journal layout: Helvetica/Arial, 6-7 pt, bold panel letters, no titles, units on axes,
colour-blind-safe colours plus marker shapes. Two-column width (12.1 cm) by default.

    pip install matplotlib
    python3 plot_live.py [--results results.ndjson] [--out figures]
"""
import argparse
import json
import os
import statistics

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, LogLocator  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
WIDTH_CM, HEIGHT_CM = 18.4, 6.4
COLORS = ["#0072B2", "#D55E00", "#009E73", "#E69F00", "#CC79A7", "#56B4E9", "#7F7F7F"]
MARKERS = ["o", "s", "^", "D", "v", "P", "X"]

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 7, "axes.labelsize": 7, "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 6,
    "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.minor.width": 0.4,
    "ytick.minor.width": 0.4, "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.minor.size": 1.5,
    "ytick.minor.size": 1.5, "xtick.direction": "out", "ytick.direction": "out", "axes.spines.top": False,
    "axes.spines.right": False, "lines.linewidth": 0.8, "lines.markersize": 1.9, "legend.frameon": False,
    "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.dpi": 600,
})


def seconds_label(value, _):
    if value >= 3600:
        return f"{value / 3600:g} h"
    if value >= 60:
        return f"{value / 60:g} min"
    return f"{value:g} s"


def count_label(value, _):
    for suffix, scale in (("M", 1e6), ("k", 1e3)):
        if value >= scale:
            return f"{value / scale:g}{suffix}"
    return f"{value:g}"


def log_log(ax, xlabel, ylabel):
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.xaxis.set_major_locator(LogLocator(base=10, numticks=12))
    ax.xaxis.set_major_formatter(FuncFormatter(count_label))
    ax.yaxis.set_major_locator(FixedLocator([0.1, 1, 10, 60, 600, 3600, 36000]))
    ax.yaxis.set_major_formatter(FuncFormatter(seconds_label))
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)


def guides(ax, xs):
    for seconds, label in ((60, "1 min"), (3600, "1 h")):
        lo, hi = ax.get_ylim()
        if lo <= seconds <= hi * 4:
            ax.axhline(seconds, color="0.6", linestyle=":", linewidth=0.6, zorder=0)


def panel_cohort(ax, rows):
    # One colour: each point is one study, and its position depends on study size, not source.
    done = [(r["retrieved_total"], r["seconds"]) for r in rows if r["complete"]]
    bad = [(r["retrieved_total"] or r["expected_total"], r["seconds"]) for r in rows if not r["complete"]]
    if done:
        ax.plot(*zip(*done), linestyle="none", color=COLORS[0], marker=MARKERS[0])
    if bad:
        ax.plot(*zip(*bad), linestyle="none", color=COLORS[0], marker=MARKERS[0], markerfacecolor="white",
                label="incomplete")
        ax.legend(loc="upper left", handletextpad=0.2, borderaxespad=0.2)
    log_log(ax, "Resources retrieved per study", "Retrieval time")
    ax.set_ylim(top=max(r["seconds"] for r in rows) * 3)
    guides(ax, None)


def panel_types(ax, rows):
    by_type = {}
    for r in rows:
        if r["matches"]:
            by_type.setdefault(r["resource_type"], []).append((r["matches"], r["seconds_all_pages"]))
    # Only the types used in biomedical analysis are drawn (not ServiceRequest, Procedure, Group, ...).
    # Fixed colour per resource type, so a type keeps its colour whatever data is present.
    fixed = ["Observation", "DocumentReference", "Specimen", "Patient", "Condition", "ResearchSubject"]
    for i, rtype in enumerate(fixed):
        if rtype in by_type:
            ax.plot(*zip(*sorted(by_type[rtype])), linestyle="none", color=COLORS[i], marker=MARKERS[i], label=rtype)
    log_log(ax, "Resources of one type per study", "Paging time")
    ax.legend(loc="upper left", handletextpad=0.2, borderaxespad=0.2)


def panel_tree(ax, rows):
    strategies = ["one query by patient", "one request per level", "one request per specimen"]
    for i, strategy in enumerate(strategies):
        by_size = {}
        for r in rows:
            if r["strategy"] == strategy and r["retrieved"] == r["specimens"]:
                by_size.setdefault(r["specimens"], []).append(r["seconds"])
        if not by_size:
            continue
        sizes = sorted(by_size)
        med = [statistics.median(by_size[s]) for s in sizes]
        err = [[m - min(by_size[s]) for s, m in zip(sizes, med)], [max(by_size[s]) - m for s, m in zip(sizes, med)]]
        ax.errorbar(sizes, med, yerr=err, color=COLORS[i], marker=MARKERS[i], capsize=1.5, elinewidth=0.5,
                    capthick=0.5, label=strategy)
    log_log(ax, "Specimens in patient tree", "Retrieval time")
    ax.legend(loc="upper left", handletextpad=0.4, borderaxespad=0.2)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default=os.path.join(HERE, "results.ndjson"))
    ap.add_argument("--out", default=os.path.join(HERE, "figures"))
    a = ap.parse_args()
    rows = [json.loads(l) for l in open(a.results) if l.strip()]
    panels = [(k, f, [r for r in rows if r["kind"] == k]) for k, f in
              (("cohort_fq", panel_cohort), ("cohort_type", panel_types), ("tree", panel_tree))]
    panels = [p for p in panels if p[2]]
    fig, axes = plt.subplots(1, len(panels), figsize=(WIDTH_CM / 2.54 * len(panels) / 3, HEIGHT_CM / 2.54),
                             squeeze=False, constrained_layout=True)
    for letter, (_, draw, data), ax in zip("ABC", panels, axes[0]):
        draw(ax, data)
        ax.text(-0.3, 1.0, letter, transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom")
    os.makedirs(a.out, exist_ok=True)
    for suffix, meta in (("pdf", {"CreationDate": None}), ("png", {"Software": None})):
        path = os.path.join(a.out, f"server_benchmark.{suffix}")
        fig.savefig(path, bbox_inches="tight", metadata=meta)
        print(path)


if __name__ == "__main__":
    main()
