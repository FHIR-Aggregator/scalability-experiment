#!/usr/bin/env python3
"""Read-only performance measurements on the public FHIR Aggregator server.

Two experiments, each checked against exact expected counts from the deployed NDJSON
(~/FHIR-AGGREGATOR-UPLOAD, identical ids to the live store):

  select     choose studies spread over cohort size and GDC patients spread over specimen-tree
             size; writes plan.json
  cohort     for each planned study: (1) time the client's own study retrieval
             (fq run research-study-part-of) end to end, and (2) page each resource type's
             part-of-study search on its own to see where the time goes
  specimens  for each planned patient, retrieve the specimen tree three ways: one flat query
             by patient, one batched request per hierarchy level, and one request per
             specimen (naive recursion)

Results are appended to results.ndjson, one JSON object per measurement.
Only GET requests are sent. Parent searches use the parent:Specimen=<id> form, which the public proxy accepts. Requests run one at a time, except inside fq (its own
concurrency, 10 requests).

    python3 live_benchmark.py select
    python3 live_benchmark.py cohort [--repeat 3] [--fq PATH]
    python3 live_benchmark.py specimens [--repeat 3]
"""
import argparse
import collections
import datetime
import glob
import json
import math
import os
import platform
import re
import sqlite3
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.expanduser(os.environ.get("FHIR_AGGREGATOR_DATA", "~/FHIR-AGGREGATOR-UPLOAD"))
BASE = os.environ.get("FHIR_BASE", "https://google-fhir.fhir-aggregator.org").rstrip("/")
PLAN = os.path.join(HERE, "plan.json")
RESULTS = os.environ.get("BENCHMARK_RESULTS", os.path.join(HERE, "results.ndjson"))
# Resource types the client's research-study-part-of GraphDefinition fetches for a study.
STUDY_TYPES = ["ResearchSubject", "Group", "Patient", "Specimen", "Observation", "Procedure", "DocumentReference",
               "ServiceRequest", "ImagingStudy", "Condition", "MedicationAdministration", "Medication"]
PART_OF = re.compile(r'part-of-study", ?"valueReference": ?\{"reference": ?"ResearchStudy/([^"]+)"')
STUDY_REF = re.compile(r'"study": ?\{"reference": ?"ResearchStudy/([^"]+)"')
TIMEOUT, ATTEMPTS = 300, 6


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def record(row):
    row = {"recorded_at": now(), "python": platform.python_version(), "base": BASE, **row}
    with open(RESULTS, "a") as f:
        f.write(json.dumps(row) + "\n")
    return row


def get(url):
    """GET with retries on network errors, 429 and 5xx. Returns (bundle, seconds, attempts)."""
    for attempt in range(1, ATTEMPTS + 1):
        started = time.perf_counter()
        try:
            req = urllib.request.Request(url, headers={"Accept": "application/fhir+json"})
            with urllib.request.urlopen(req, timeout=TIMEOUT) as r:
                return json.load(r), time.perf_counter() - started, attempt
        except urllib.error.HTTPError as e:
            if e.code != 429 and e.code < 500:
                raise RuntimeError(f"HTTP {e.code} for {url}: {e.read()[:300]!r}") from None
            reason = f"HTTP {e.code}"
        except (urllib.error.URLError, TimeoutError, ConnectionError, ValueError) as e:
            reason = f"{type(e).__name__}: {e}"
        if attempt == ATTEMPTS:
            raise RuntimeError(f"gave up after {ATTEMPTS} attempts ({reason}): {url}")
        time.sleep(min(2 ** attempt, 60))


def page_all(path, params):
    """Follow every next link. Returns ids, pages, seconds to first page and to all pages, retries."""
    url = f"{BASE}/{path}?{urllib.parse.urlencode(params)}"
    started, first, ids, pages, retries = time.perf_counter(), None, set(), 0, 0
    while url:
        bundle, _, attempts = get(url)
        retries += attempts - 1
        pages += 1
        first = first if first is not None else time.perf_counter() - started
        for e in bundle.get("entry", []):
            r = e.get("resource") or {}
            if r.get("resourceType") == path and (e.get("search") or {}).get("mode", "match") == "match":
                ids.add(r["id"])
        url = next((l["url"] for l in bundle.get("link", []) if l.get("relation") == "next"), None)
    return ids, pages, first, time.perf_counter() - started, retries


# ---------------------------------------------------------------- select
def study_sizes():
    counts = collections.defaultdict(collections.Counter)
    for f in glob.glob(f"{DATA}/FHIRIZED-*/META/*.ndjson"):
        rtype = os.path.basename(f)[:-len(".ndjson")]
        if rtype not in STUDY_TYPES:
            continue
        with open(f) as handle:
            for line in handle:
                refs = STUDY_REF.findall(line)[:1] if rtype == "ResearchSubject" else set(PART_OF.findall(line))
                for ref in refs:
                    counts[ref][rtype] += 1
    meta = {}
    for f in glob.glob(f"{DATA}/FHIRIZED-*/META/ResearchStudy.ndjson"):
        with open(f) as handle:
            for line in handle:
                r = json.loads(line)
                ident = [i.get("value") for i in r.get("identifier", []) if i.get("value")]
                meta[r["id"]] = {"source": f.split("/")[-3].replace("FHIRIZED-", ""),
                                 "identifier": ident[0] if ident else r["id"], "has_parent": bool(r.get("partOf"))}
    return counts, meta


def specimen_trees():
    path = f"{DATA}/FHIRIZED-GDC/META/Specimen.ndjson"
    parent, subject = {}, {}
    with open(path) as handle:
        for line in handle:
            r = json.loads(line)
            p = (r.get("parent") or [{}])[0].get("reference")
            parent[r["id"]] = p.split("/", 1)[1] if p else None
            subject[r["id"]] = (r.get("subject") or {}).get("reference")
    trees = collections.defaultdict(list)
    for sid, subj in subject.items():
        trees[subj].append(sid)
    return parent, trees


def select(args):
    counts, meta = study_sizes()
    studies = []
    for sid, c in counts.items():
        m = meta.get(sid, {})
        if not m.get("has_parent"):  # umbrella studies (e.g. a whole source) are containers, not cohorts
            continue
        studies.append({"id": sid, **m, "expected_total": sum(c.values()), "expected_by_type": dict(c)})
    studies.sort(key=lambda s: s["expected_total"])
    chosen, targets = [], [10 ** (1.5 + 0.3 * k) for k in range(30)]
    for t in targets:
        if t > studies[-1]["expected_total"] * 1.01:
            break
        best = min(studies, key=lambda s: abs(math.log10(s["expected_total"]) - math.log10(t)))
        if best not in chosen:
            chosen.append(best)
    if studies[-1] not in chosen:
        chosen.append(studies[-1])

    parent, trees = specimen_trees()
    by_size = collections.defaultdict(list)
    for subj, members in trees.items():
        if subj:
            by_size[len(members)].append(subj)
    patients = []
    for size in sorted({min(by_size, key=lambda s: abs(s - t)) for t in (4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 154)}):
        subj = sorted(by_size[size])[0]
        members = trees[subj]
        roots = [m for m in members if not parent[m] or parent[m] not in members]
        depth = max(_depth(m, parent) for m in members)
        patients.append({"patient": subj, "specimens": len(members), "roots": sorted(roots), "levels": depth + 1})
    json.dump({"created_at": now(), "studies": chosen, "patients": patients}, open(PLAN, "w"), indent=1)
    for s in chosen:
        print(f"study {s['source']:5s} {s['identifier']:28s} {s['expected_total']:>9,} resources")
    for p in patients:
        print(f"patient {p['patient']} {p['specimens']:>4} specimens, {p['levels']} levels")
    print(f"-> {PLAN}")


def _depth(sid, parent):
    d = 0
    while parent.get(sid):
        sid, d = parent[sid], d + 1
    return d


# ---------------------------------------------------------------- cohort
def run_fq(fq, study_id):
    with tempfile.TemporaryDirectory() as tmp:
        db, log = os.path.join(tmp, "graph.sqlite"), os.path.join(tmp, "fq.log")
        env = {**os.environ, "HOME": tmp}
        started = time.perf_counter()
        proc = subprocess.run([fq, "run", "--fhir-base-url", BASE, "--db-path", db, "--log-file", log,
                               "research-study-part-of", f"/ResearchStudy?_id={study_id}"],
                              capture_output=True, text=True, env=env)
        seconds = time.perf_counter() - started
        by_type = {}
        if os.path.exists(db):
            con = sqlite3.connect(db)
            by_type = dict(con.execute("select resource_type, count(*) from resources group by resource_type"))
            con.close()
        tail = (proc.stdout + proc.stderr)[-600:]
        return seconds, proc.returncode, by_type, tail


def cohort(args):
    plan = json.load(open(PLAN))
    for study in plan["studies"]:
        expected = study["expected_by_type"]
        repeats = 1 if study["expected_total"] > args.single_above else args.repeat
        for repeat in range(1, repeats + 1):
            seconds, code, got, tail = run_fq(args.fq, study["id"])
            retrieved = sum(v for k, v in got.items() if k in STUDY_TYPES)
            complete = all(got.get(k, 0) == v for k, v in expected.items())
            record({"kind": "cohort_fq", "study": study["id"], "identifier": study["identifier"],
                    "source": study["source"], "repeat": repeat, "seconds": round(seconds, 2), "exit_code": code,
                    "expected_total": study["expected_total"], "retrieved_total": retrieved,
                    "retrieved_by_type": got, "complete": complete, "output_tail": None if code == 0 else tail})
            print(f"fq  {study['identifier']:28s} r{repeat} {retrieved:>9,}/{study['expected_total']:<9,} "
                  f"{'ok' if complete else 'INCOMPLETE'} {seconds:8.1f}s", flush=True)
            for rtype, n in sorted(expected.items(), key=lambda kv: -kv[1]):
                params = ({"study": f"ResearchStudy/{study['id']}"} if rtype == "ResearchSubject"
                          else {"part-of-study": f"ResearchStudy/{study['id']}"})
                ids, pages, first, total, retries = page_all(rtype, {**params, "_count": 1000})
                record({"kind": "cohort_type", "study": study["id"], "identifier": study["identifier"],
                        "source": study["source"], "repeat": repeat, "resource_type": rtype, "expected": n,
                        "matches": len(ids), "pages": pages, "seconds_first_page": round(first, 3),
                        "seconds_all_pages": round(total, 3), "retries": retries})


# ---------------------------------------------------------------- specimens
def specimens(args):
    plan = json.load(open(PLAN))
    for p in plan["patients"]:
        for repeat in range(1, args.repeat + 1):
            ids, pages, _, flat, retries = page_all("Specimen", {"subject": p["patient"], "_count": 1000})
            record({"kind": "tree", "strategy": "one query by patient", "patient": p["patient"], "repeat": repeat,
                    "specimens": p["specimens"], "levels": p["levels"], "retrieved": len(ids), "requests": pages,
                    "seconds": round(flat, 3), "retries": retries})

            started, found, requests, retries, frontier = time.perf_counter(), set(p["roots"]), 0, 0, list(p["roots"])
            while frontier:
                level = set()
                for k in range(0, len(frontier), 50):  # batch parent references per request
                    batch = ",".join(frontier[k:k + 50])
                    got, pages, _, _, r = page_all("Specimen", {"parent:Specimen": batch, "_count": 1000})
                    requests, retries, level = requests + pages, retries + r, level | got
                frontier = sorted(level - found)
                found |= level
            record({"kind": "tree", "strategy": "one request per level", "patient": p["patient"], "repeat": repeat,
                    "specimens": p["specimens"], "levels": p["levels"], "retrieved": len(found),
                    "requests": requests, "seconds": round(time.perf_counter() - started, 3), "retries": retries})

            started, found, requests, retries, stack = time.perf_counter(), set(p["roots"]), 0, 0, list(p["roots"])
            while stack:
                node = stack.pop()
                got, pages, _, _, r = page_all("Specimen", {"parent:Specimen": node, "_count": 1000})
                requests, retries = requests + pages, retries + r
                stack.extend(sorted(got - found))
                found |= got
            record({"kind": "tree", "strategy": "one request per specimen", "patient": p["patient"],
                    "repeat": repeat, "specimens": p["specimens"], "levels": p["levels"], "retrieved": len(found),
                    "requests": requests, "seconds": round(time.perf_counter() - started, 3), "retries": retries})
            print(f"tree {p['specimens']:>4} specimens r{repeat}: flat {flat:.2f}s ({len(ids)}) ...", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("select")
    c = sub.add_parser("cohort")
    c.add_argument("--repeat", type=int, default=3)
    c.add_argument("--single-above", type=int, default=150_000, help="run studies larger than this once")
    c.add_argument("--fq", default="fq", help="path to the fhir-aggregator-client fq command")
    s = sub.add_parser("specimens")
    s.add_argument("--repeat", type=int, default=3)
    a = ap.parse_args()
    {"select": select, "cohort": cohort, "specimens": specimens}[a.cmd](a)


if __name__ == "__main__":
    main()
