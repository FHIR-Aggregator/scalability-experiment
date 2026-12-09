"""Composite performance figure (A-D) from the server benchmark and bytes-per-variant results.
A: study retrieval with fq (results_postfix.ndjson, 2026-12-04, current client incl. Medication)
B: specimen-tree retrieval strategies (results.ndjson, 2026-12-03)
C: bytes per variant, D: storage estimate (one_line_compare_results.json)
Panels are drawn by the original panel functions in plot_live.py and plot_variant_bytes.py."""
import json, os, sys
BENCH = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BENCH)
import plot_live as L
import plot_variant_bytes as V
import matplotlib.pyplot as plt

OUT = sys.argv[1]
load = lambda f: [json.loads(l) for l in open(os.path.join(BENCH, f)) if l.strip()]
cohort = [r for r in load("results_postfix.ndjson") if r["kind"] == "cohort_fq"]
tree = [r for r in load("results.ndjson") if r["kind"] == "tree"]
vb = json.load(open(os.path.join(BENCH, "one_line_compare_results.json")))
assert all(r.get("complete") for r in cohort), "incomplete cohort run"

fig, axes = plt.subplots(2, 2, figsize=(18.4 / 2.54, 12.4 / 2.54), constrained_layout=True,
                         gridspec_kw={"width_ratios": [1, 1], "hspace": 0.08, "wspace": 0.06})
(a, b), (c, d) = axes
L.panel_cohort(a, cohort)
L.panel_tree(b, tree)
NAMES = {"one query by patient": "one query per patient", "one request per level": "one query per level",
         "one request per specimen": "one query per specimen"}   # same strategy names as legend, text and Methods
for t in b.get_legend().get_texts(): t.set_text(NAMES.get(t.get_text(), t.get_text()))
V.panel_per_variant(c, vb["per_variant_bytes"])
V.panel_estimate(d, vb["mean_bytes_over_matched"], vb["maf"]["rows"])
for t in c.texts:                       # the ratio is of means; the lines and their labels are medians
    if t.get_text().endswith("\u00d7"): t.set_text(t.get_text() + " (mean)")
for t in d.texts:                       # 153,000 is a projection (51 tumors x 3,000), not a measured count
    if t.get_text().startswith("exome\n"): t.set_text(t.get_text().replace("exome", "exome scale"))
    if t.get_text().startswith("TCGA-CHOL"): t.set_text("TCGA-CHOL scale\n51 \u00d7 3,000")
for letter, ax in zip("ABCD", (a, b, c, d)):
    ax.text(-0.22, 1.02, letter, transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom")
for ext in ("pdf", "svg", "png"):
    fig.savefig(os.path.join(OUT, f"Fig_performance.{ext}"), bbox_inches="tight",
                metadata={"CreationDate": None} if ext == "pdf" else ({"Software": None} if ext == "png" else None))

# numbers behind the panels, for the legend
import statistics as st
from collections import defaultdict
med = defaultdict(list)
for r in cohort: med[(r["identifier"], r["source"], r["retrieved_total"])].append(r["seconds"])
tm = defaultdict(list)
for r in tree: tm[(r["specimens"], r["strategy"])].append(r["seconds"])
summary = {"cohort_runs": len(cohort), "studies": len(med),
           "cohort_median_s": {f"{k[0]} ({k[1]}, {k[2]:,})": round(st.median(v), 1) for k, v in sorted(med.items(), key=lambda kv: kv[0][2])},
           "tree_runs": len(tree), "tree_patients": len({k[0] for k in tm}),
           "tree_median_s": {f"{k[0]} specimens / {k[1]}": round(st.median(v), 2) for k, v in sorted(tm.items())},
           "bytes_mean": vb["mean_bytes_over_matched"], "maf_rows": vb["maf"]["rows"]}
json.dump(summary, open(os.path.join(OUT, "performance_numbers.json"), "w"), indent=1)
print(json.dumps({k: summary[k] for k in ("cohort_runs", "studies", "tree_runs", "tree_patients", "bytes_mean", "maf_rows")}, indent=1))
