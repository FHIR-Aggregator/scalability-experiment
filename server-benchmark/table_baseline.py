"""Supplementary table: study retrieval with the GraphDefinition client (fq) vs per-type study searches (results_postfix.ndjson)."""
import json, os, sys, csv, statistics as st
from collections import defaultdict
BENCH = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1]
rows = [json.loads(l) for l in open(os.path.join(BENCH, "results_postfix.ndjson")) if l.strip()]
fq, per, ok, meta = defaultdict(list), defaultdict(lambda: defaultdict(float)), defaultdict(lambda: True), {}
for r in rows:
    s = r["identifier"]
    if r["kind"] == "cohort_fq":
        fq[s].append(r["seconds"]); ok[s] &= bool(r["complete"]); meta[s] = (r["source"], r["retrieved_total"])
    elif r["kind"] == "cohort_type":
        per[s][r["repeat"]] += r["seconds_all_pages"]; ok[s] &= r["matches"] == r["expected"]
out = []
for s in sorted(fq, key=lambda s: meta[s][1]):
    a, b = st.median(fq[s]), st.median(per[s].values())
    out.append({"Study": s, "Source": meta[s][0], "Resources": meta[s][1], "Runs": len(fq[s]),
                "GraphDefinition (fq), s": round(a, 1), "Per-type searches, s": round(b, 1),
                "Ratio (per-type / fq)": f"{b / a:.2f}", "Complete (both)": "yes" if ok[s] else "NO"})
assert len({len(per[s]) for s in per} - {1, 3}) == 0 and all(len(per[s]) == len(fq[s]) for s in fq)
with open(os.path.join(OUT, "TableS_retrieval_baseline.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
md = ["| " + " | ".join(out[0]) + " |", "|" + "---|" * len(out[0])]
md += ["| " + " | ".join(f"{v:,}" if isinstance(v, int) else str(v) for v in r.values()) + " |" for r in out]
open(os.path.join(OUT, "TableS_retrieval_baseline.md"), "w").write("\n".join(md) + "\n")
print("\n".join(md)); print("runs fq", sum(len(v) for v in fq.values()), "baseline", sum(len(v) for v in per.values()),
      "requests baseline types/run:", {len({r['resource_type'] for r in rows if r['kind']=='cohort_type' and r['identifier']==s}) for s in fq})
