"""Draw the benchmark figure from the generator manifests and benchmark results.

Panels are drawn for the data that exists:
  storage  NDJSON size per tier (measured tiers filled; planned tiers open, estimated from the
           measured bytes per Observation)
  import   import time per tier (results/benchmark.ndjson, kind "import")
  query    time to retrieve all pages per query and tier (kind "query")

Layout follows common journal figure rules: Helvetica/Arial, 7 pt text, bold panel letters,
thin axes, no in-figure titles, units in axis labels, colour-blind-safe colours plus distinct
marker shapes. PANEL_WIDTH_CM sets the size; three panels make a three-column (18.4 cm) figure.

    pip install matplotlib
    python3 plot_results.py [--results results/benchmark.ndjson] [--out figures]
"""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import FuncFormatter, LogLocator  # noqa: E402

ROOT = Path(__file__).resolve().parent
EXPORT = ROOT / "fhir-aggregator-public"
ROOT_MANIFEST = ROOT / "Observation-synthetic-manifest.yaml"
PANEL_WIDTH_CM = 6.1      # three panels fill a three-column (18.4 cm) figure; one panel fits one column
PANEL_HEIGHT_CM = 7.4
TIERS = (10, 100, 1000)
# Okabe-Ito order, checked for colour-vision deficiency separation between neighbours.
COLORS = ["#0072B2", "#D55E00", "#009E73", "#E69F00", "#CC79A7", "#56B4E9", "#7F7F7F"]
MARKERS = ["o", "s", "^", "D", "v", "P", "X"]
LABELS = {"FHIRIZED-1KGENOMES": "1000 Genomes", "FHIRIZED-CDA": "CDA", "FHIRIZED-CELLOSAURUS": "Cellosaurus",
          "FHIRIZED-GDC": "GDC", "FHIRIZED-GTEX": "GTEx", "FHIRIZED-HTAN": "HTAN", "FHIRIZED-ICGC": "ICGC"}

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 7, "axes.labelsize": 7, "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 6,
    "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.minor.width": 0.4, "ytick.minor.width": 0.4, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "xtick.minor.size": 1.5, "ytick.minor.size": 1.5, "xtick.direction": "out", "ytick.direction": "out",
    "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 0.8, "lines.markersize": 3.5,
    "legend.frameon": False, "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.dpi": 600,
})


def read_manifest_yaml(path):
    """Parse the root manifest written by generate.write_yaml (JSON scalars, two-space indent)."""
    root, stack = {}, [(-1, {})]
    stack[0] = (-1, root)
    for line in path.read_text(encoding="utf-8").splitlines():
        indent = len(line) - len(line.lstrip())
        key, _, value = line.strip().partition(":")
        key = json.loads(key) if key.startswith('"') else int(key)
        while stack[-1][0] >= indent:
            stack.pop()
        parent = stack[-1][1]
        if value.strip():
            parent[key] = json.loads(value)
        else:
            parent[key] = {}
            stack.append((indent, parent[key]))
    return root


def size_label(value, _):
    for unit, scale in (("TB", 1e12), ("GB", 1e9), ("MB", 1e6), ("KB", 1e3)):
        if value >= scale:
            return f"{value / scale:g} {unit}"
    return f"{value:g} B"


def style(dataset, index):
    return {"color": COLORS[index % len(COLORS)], "marker": MARKERS[index % len(MARKERS)]}


def storage_panel(ax, manifest):
    datasets = sorted(manifest["datasets"], key=lambda d: manifest["datasets"][d].get("specimens", 0))
    measured = [(t["produced_observations"], t["uncompressed_bytes"])
                for d in datasets for t in manifest["datasets"][d].get("tiers", {}).values()
                if t.get("uncompressed_bytes")]
    per_observation = sum(b for _, b in measured) / sum(n for n, _ in measured)
    for index, dataset in enumerate(datasets):
        entry, st = manifest["datasets"][dataset], style(dataset, index)
        tiers = entry.get("tiers", {})
        done = [(t["produced_observations"], t["uncompressed_bytes"]) for t in tiers.values() if t.get("uncompressed_bytes")]
        if done:
            ax.plot(*zip(*done), color=st["color"], marker=st["marker"], label=LABELS.get(dataset, dataset))
        else:
            planned = [(t["planned_observations"], t["planned_observations"] * per_observation) for t in tiers.values()]
            ax.plot(*zip(*planned), color=st["color"], marker=st["marker"], linestyle=(0, (2, 1.5)),
                    markerfacecolor="white", markeredgewidth=0.7, label=LABELS.get(dataset, dataset))
    totals = manifest["totals_by_tier"]
    all_planned = [(totals[t]["planned_observations"], totals[t]["planned_observations"] * per_observation) for t in TIERS]
    ax.plot(*zip(*all_planned), color="black", linestyle=(0, (2, 1.5)), marker="o", markerfacecolor="white",
            markeredgewidth=0.7, label="All seven")
    n, b = all_planned[-1]
    ax.annotate(f"{b / 1e12:.1f} TB", (n, b), xytext=(-4, 3), textcoords="offset points", ha="right", fontsize=6)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=12))
    ax.yaxis.set_major_formatter(FuncFormatter(size_label))
    ax.set_xlabel("Synthetic Observations")
    ax.set_ylabel("Uncompressed NDJSON size")
    return per_observation


def results_panel(ax, records, kind):
    if kind == "import":
        groups = {}
        for r in records:
            groups.setdefault(r.get("dataset") or "other", []).append((r["success"], r["seconds_wall"]))
        ax.set_ylabel("Import time (s)")
    else:
        groups = {}
        for r in records:
            groups.setdefault(r["query"].split(" (")[0].replace("shared variant ClinVar", "shared variant"), []).append(
                (r["tier"], r["seconds_all_pages"]))
        ax.set_ylabel("Time to all pages (s)")
    for index, (name, points) in enumerate(sorted(groups.items())):
        st = style(name, index)
        points.sort()
        ax.plot(*zip(*points), linestyle="none" if kind == "query" else "-", label=LABELS.get(name, name), **st)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Observations imported" if kind == "import" else "Observations per specimen")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", type=Path, default=ROOT / "results" / "benchmark.ndjson")
    parser.add_argument("--out", type=Path, default=ROOT / "figures")
    args = parser.parse_args()

    manifest = read_manifest_yaml(ROOT_MANIFEST)
    records = []
    if args.results.exists():
        records = [json.loads(line) for line in args.results.read_text(encoding="utf-8").splitlines() if line.strip()]
    panels = ["storage"] + [kind for kind in ("import", "query") if any(r["kind"] == kind for r in records)]

    fig, axes = plt.subplots(1, len(panels), figsize=(PANEL_WIDTH_CM * len(panels) / 2.54, PANEL_HEIGHT_CM / 2.54),
                             squeeze=False, constrained_layout=True)
    for letter, kind, ax in zip("ABC", panels, axes[0]):
        if kind == "storage":
            per_observation = storage_panel(ax, manifest)
            handles, labels = ax.get_legend_handles_labels()
            handles += [Line2D([], [], color="0.3", marker="o"),
                        Line2D([], [], color="0.3", marker="o", markerfacecolor="white", linestyle=(0, (2, 1.5)))]
            labels += ["generated", f"planned, {per_observation:,.0f} B each"]
            ax.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.45, -0.22), ncol=2, handlelength=2.2,
                      columnspacing=1.0, labelspacing=0.3)
        else:
            results_panel(ax, [r for r in records if r["kind"] == kind], kind)
            ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.22), ncol=2, columnspacing=1.0, labelspacing=0.3)
        ax.text(-0.28, 1.0, letter, transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom")

    args.out.mkdir(parents=True, exist_ok=True)
    for suffix in ("pdf", "png"):
        path = args.out / f"benchmark.{suffix}"
        fig.savefig(path, bbox_inches="tight")
        print(path)


if __name__ == "__main__":
    main()
