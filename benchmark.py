"""Measure import and query performance for one synthetic Observation tier.

Commands
  import   Import one Cloud Storage NDJSON object into a FHIR store and time the operation.
  queries  Run the standard queries for a dataset and tier, page through every result, and
           compare the exact counts with the generator manifest.
  count    Page through one search and report the exact match count and timings.

Results are appended as JSON lines to --results (default results/benchmark.ndjson), one line
per measurement, for plot_results.py.

Counts are always taken by following every Bundle "next" link. Bundle.total is recorded for
reference only: on the Cloud Healthcare API it can be an estimate, also with _total=accurate.
"""

import argparse
import datetime
import json
from pathlib import Path
import platform
import random
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

ROOT = Path(__file__).resolve().parent
EXPORT = ROOT / "fhir-aggregator-public"
DATASET_MANIFEST = "Observation-Synthetic-manifest.json"
TAG = "http://fhir-aggregator.org/fhir/CodeSystem/benchmark|synthetic-genomics"
HEALTHCARE = "https://healthcare.googleapis.com/v1"
TIMEOUT = 300
ATTEMPTS = 6


class BenchmarkError(Exception):
    """An error with a message that says what to check."""


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def access_token():
    try:
        return subprocess.run(["gcloud", "auth", "print-access-token"], check=True, capture_output=True,
                              text=True).stdout.strip()
    except FileNotFoundError:
        raise BenchmarkError("gcloud is not installed or not on PATH; install the Google Cloud CLI or use --no-auth")
    except subprocess.CalledProcessError as error:
        raise BenchmarkError(f"gcloud could not print an access token; run 'gcloud auth login'. {error.stderr.strip()}")


def explain(status, url, body):
    detail = ""
    try:
        issues = json.loads(body).get("issue") or []
        detail = "; ".join(i.get("diagnostics") or i.get("details", {}).get("text", "") for i in issues if i)
        if not detail:
            detail = json.loads(body).get("error", {}).get("message", "")
    except (ValueError, AttributeError):
        detail = body[:300]
    hints = {
        400: "the request is invalid; check the search parameters and their URL encoding",
        401: "the token is missing or expired; run 'gcloud auth login' or check --no-auth",
        403: "the account lacks permission on this store or bucket",
        404: "not found; check project, location, dataset, FHIR store, and object names",
        409: "conflict; another operation may be using this store",
    }
    return f"HTTP {status} for {url}: {hints.get(status, 'request failed')}" + (f" ({detail})" if detail else "")


def request(method, url, token=None, body=None):
    """JSON request with retries on network errors, 429, and 5xx. Returns (payload, seconds)."""
    headers = {"Accept": "application/fhir+json, application/json"}
    if token:
        headers["Authorization"] = f"Bearer {token}"
    data = None
    if body is not None:
        data = json.dumps(body).encode()
        headers["Content-Type"] = "application/json"
    for attempt in range(1, ATTEMPTS + 1):
        started = time.perf_counter()
        try:
            req = urllib.request.Request(url, data=data, headers=headers, method=method)
            with urllib.request.urlopen(req, timeout=TIMEOUT) as response:
                payload = json.load(response)
            return payload, time.perf_counter() - started
        except urllib.error.HTTPError as error:
            text = error.read().decode("utf-8", "replace")
            if error.code != 429 and error.code < 500:
                raise BenchmarkError(explain(error.code, url, text)) from None
            reason = explain(error.code, url, text)
        except (urllib.error.URLError, TimeoutError, ConnectionError, ValueError) as error:
            reason = f"{type(error).__name__}: {error}"
        if attempt == ATTEMPTS:
            raise BenchmarkError(f"gave up after {ATTEMPTS} attempts: {reason}")
        wait = min(2 ** attempt, 60)
        print(f"  retry {attempt}/{ATTEMPTS - 1} in {wait}s: {reason}", file=sys.stderr, flush=True)
        time.sleep(wait)


def search(base, resource, params, token=None):
    """Follow every next link; return exact unique match count and timings."""
    url = f"{base.rstrip('/')}/{resource}?{urllib.parse.urlencode(params)}"
    started = time.perf_counter()
    ids, pages, first_page, reported_total = set(), 0, None, None
    while url:
        bundle, _ = request("GET", url, token)
        pages += 1
        if first_page is None:
            first_page = time.perf_counter() - started
            reported_total = bundle.get("total")
        for entry in bundle.get("entry", []):
            item = entry.get("resource") or {}
            if item.get("resourceType") == resource and entry.get("search", {}).get("mode", "match") == "match":
                ids.add(item["id"])
        url = next((link["url"] for link in bundle.get("link", []) if link.get("relation") == "next"), None)
    return {"matches": len(ids), "pages": pages, "seconds_first_page": round(first_page, 3),
            "seconds_all_pages": round(time.perf_counter() - started, 3), "bundle_total_reported": reported_total}


def append(path, record):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a", encoding="utf-8") as file:
        file.write(json.dumps(record) + "\n")


def environment():
    return {"host": platform.node(), "python": platform.python_version()}


def store_path(args):
    return (f"projects/{args.project}/locations/{args.location}/datasets/{args.dataset_id}"
            f"/fhirStores/{args.fhir_store}")


def base_url(args):
    return args.fhir_base or f"{HEALTHCARE}/{store_path(args)}/fhir"


def load_manifest(dataset):
    path = EXPORT / dataset / "META" / DATASET_MANIFEST
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except FileNotFoundError:
        raise BenchmarkError(f"{path} not found; run generate.py --dataset {dataset} first") from None


def run_import(args):
    token = access_token()
    url = f"{HEALTHCARE}/{store_path(args)}:import"
    body = {"contentStructure": "RESOURCE", "gcsSource": {"uri": args.gcs_uri}}
    started = time.time()
    operation, _ = request("POST", url, token, body)
    name = operation["name"]
    print(f"import started: {name}", flush=True)
    while not operation.get("done"):
        time.sleep(args.poll)
        if time.time() - started > 3000:  # tokens last about an hour
            token = access_token()
        operation, _ = request("GET", f"{HEALTHCARE}/{name}", token)
        counter = operation.get("metadata", {}).get("counter", {})
        print(f"  {time.time() - started:,.0f}s success={counter.get('success', 0)} "
              f"failure={counter.get('failure', 0)}", flush=True)
    metadata = operation.get("metadata", {})
    counter = metadata.get("counter", {})
    record = {
        "kind": "import", "recorded_at": now(), "store": store_path(args), "gcs_uri": args.gcs_uri,
        "dataset": args.dataset, "tier": args.tier, "operation": name,
        "create_time": metadata.get("createTime"), "end_time": metadata.get("endTime"),
        "seconds_wall": round(time.time() - started, 1),
        "success": int(counter.get("success", 0)), "failure": int(counter.get("failure", 0)),
        "error": operation.get("error"), "logs_url": metadata.get("logsUrl"), **environment(),
    }
    if args.dataset and args.tier:
        manifest = load_manifest(args.dataset)
        stats = manifest["tiers"][f"Observation-Synthetic-{args.tier}.ndjson.gz"]
        record.update(expected=stats["observations"], uncompressed_bytes=stats.get("uncompressed_bytes"))
    append(args.results, record)
    status = "failed" if record["error"] or record["failure"] else "complete"
    print(f"import {status}: {record['success']:,} succeeded, {record['failure']:,} failed, "
          f"{record['seconds_wall']:,.0f}s", flush=True)
    if record["error"]:
        raise BenchmarkError(f"import operation error: {record['error'].get('message')} (logs: {record['logs_url']})")
    if record["failure"]:
        raise BenchmarkError(f"{record['failure']:,} resources failed to import; see {record['logs_url']}")
    if "expected" in record and record["success"] != record["expected"]:
        raise BenchmarkError(f"imported {record['success']:,} resources, expected {record['expected']:,}")


def specimen_sample(dataset, size, seed):
    path = EXPORT / dataset / "META" / "Specimen.ndjson"
    with path.open(encoding="utf-8") as file:
        ids = sorted(json.loads(line)["id"] for line in file)
    return random.Random(seed).sample(ids, min(size, len(ids)))


def run_queries(args):
    token = None if args.no_auth else access_token()
    manifest = load_manifest(args.dataset)
    tier_name = f"Observation-Synthetic-{args.tier}.ndjson.gz"
    if tier_name not in manifest["tiers"]:
        raise BenchmarkError(f"tier {args.tier} not in {args.dataset} manifest")
    base = base_url(args)
    queries = []
    for variant in manifest["shared_variants"]:
        queries.append((f"shared variant ClinVar {variant['clinvar']} ({variant['gene']})",
                        {"_tag": TAG, "component-code-value-concept":
                         f"http://loinc.org|81252-9$http://www.ncbi.nlm.nih.gov/clinvar|{variant['clinvar']}"},
                        variant["observations_per_tier"], "exact"))
    apc = manifest["shared_variants"][0]
    queries.append((f"all {apc['gene']} variants",
                    {"_tag": TAG, "component-code-value-concept":
                     f"http://loinc.org|48018-6$http://www.genenames.org|{apc['hgnc']}"},
                    apc["observations_per_tier"], "minimum"))
    for specimen in specimen_sample(args.dataset, args.specimens, args.seed):
        queries.append(("variants for one specimen", {"_tag": TAG, "specimen": f"Specimen/{specimen}"},
                        args.tier, "exact"))
    failures = 0
    for label, params, expected, rule in queries:
        params = {**params, "_count": args.page_size}
        result = search(base, "Observation", params, token)
        ok = result["matches"] == expected if rule == "exact" else result["matches"] >= expected
        failures += not ok
        record = {"kind": "query", "recorded_at": now(), "base": base, "dataset": args.dataset, "tier": args.tier,
                  "query": label, "params": params, "expected": expected, "expected_rule": rule, "ok": ok,
                  **result, **environment()}
        append(args.results, record)
        print(f"{'ok  ' if ok else 'FAIL'} {label}: {result['matches']:,} (expected {'' if rule == 'exact' else '>= '}"
              f"{expected:,}), {result['pages']} pages, first page {result['seconds_first_page']}s, "
              f"all {result['seconds_all_pages']}s", flush=True)
    if failures:
        raise BenchmarkError(f"{failures} queries returned unexpected counts; if the import just finished, "
                             "search indexing may still be running, so retry")


def run_count(args):
    token = None if args.no_auth else access_token()
    params = dict(p.split("=", 1) for p in args.param)
    params.setdefault("_count", str(args.page_size))
    result = search(base_url(args), args.resource, params, token)
    append(args.results, {"kind": "count", "recorded_at": now(), "base": base_url(args), "resource": args.resource,
                          "params": params, **result, **environment()})
    print(json.dumps(result, indent=1))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)

    def store_options(command, required):
        command.add_argument("--project", required=required)
        command.add_argument("--location", required=required)
        command.add_argument("--dataset-id", required=required, help="Cloud Healthcare dataset")
        command.add_argument("--fhir-store", required=required)
        command.add_argument("--results", default=str(ROOT / "results" / "benchmark.ndjson"))

    imp = commands.add_parser("import", help="import one Cloud Storage object and time it")
    store_options(imp, True)
    imp.add_argument("--gcs-uri", required=True, help="gs:// URI of an uncompressed NDJSON object")
    imp.add_argument("--dataset", help="generator dataset, e.g. FHIRIZED-ICGC, to check the imported count")
    imp.add_argument("--tier", type=int, choices=(10, 100, 1000))
    imp.add_argument("--poll", type=int, default=15, help="seconds between operation checks")

    for name, helptext in (("queries", "run the standard queries for a dataset and tier"),
                           ("count", "page through one search and count matches")):
        command = commands.add_parser(name, help=helptext)
        store_options(command, False)
        command.add_argument("--fhir-base", help="FHIR base URL instead of --project/--location/...")
        command.add_argument("--no-auth", action="store_true", help="send no access token (public endpoints)")
        command.add_argument("--page-size", type=int, default=1000)
        if name == "queries":
            command.add_argument("--dataset", required=True)
            command.add_argument("--tier", type=int, required=True, choices=(10, 100, 1000))
            command.add_argument("--specimens", type=int, default=5, help="specimens sampled for the per-specimen query")
            command.add_argument("--seed", type=int, default=20261202)
        else:
            command.add_argument("resource")
            command.add_argument("param", nargs="*", help="search parameters as name=value")

    args = parser.parse_args()
    if args.command != "import" and not args.fhir_base and not all(
            (args.project, args.location, args.dataset_id, args.fhir_store)):
        parser.error("give --fhir-base or all of --project, --location, --dataset-id, --fhir-store")
    try:
        {"import": run_import, "queries": run_queries, "count": run_count}[args.command](args)
    except BenchmarkError as error:
        parser.exit(1, f"error: {error}\n")
    except KeyboardInterrupt:
        parser.exit(130, "interrupted\n")


if __name__ == "__main__":
    main()
