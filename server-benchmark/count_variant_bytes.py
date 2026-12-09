#!/usr/bin/env python3
"""Bytes per variant in real GDC MAF and VCF files, one TCGA-CHOL tumor (TCGA-W7-A93O-01A, WXS).

Question (K. Ellrott): how many bytes describe one variant in a VCF or MAF file, compared with
a FHIR variant Observation; and how many variants (lines) are in one somatic exome MAF.

Files (GDC portal pages; all for case TCGA-W7-A93O, whole exome):
  open        masked MAF (ensemble, PASS-only, public)
              https://portal.gdc.cancer.gov/files/d8b95f89-437a-47a3-910e-578a681b43ce
  controlled  MuTect2 annotated MAF (all calls)
              https://portal.gdc.cancer.gov/files/1701a26f-98fa-43ca-aac8-d6ca7cd44dc5
  controlled  MuTect2 annotated VCF (all calls, VEP annotation in INFO)
              https://portal.gdc.cancer.gov/files/900ef0ab-00d6-4eca-ac70-643cffdc8611
  controlled  MuTect2 raw VCF (caller output, before annotation)
              https://portal.gdc.cancer.gov/files/b0686732-48e1-42f5-98e5-f8d4fb692cf8

Controlled files need TCGA dbGaP approval (phs000178). Either
  a) download them from the portal pages above into one folder and run
         python3 count_variant_bytes.py --dir ~/controlled_gdc
  b) or let the script download them with a GDC token file (portal -> username -> Download Token)
         python3 count_variant_bytes.py --dir ~/controlled_gdc --token ~/gdc-token.txt

Every file is checked against the md5 in GDC's public metadata. Files that are missing are
skipped and reported. Python 3.8+, standard library only.

Output: a table on screen and variant_bytes_results.json (aggregate numbers only: sizes,
line counts, bytes per line; no variant content, so it is safe to share).

Definitions
  data line      a line that describes one variant: VCF lines not starting with '#';
                 MAF lines after the column header, not starting with '#'
  header bytes   '#' lines plus the MAF column header (paid once per file, not per variant)
  raw / variant  bytes of the data lines (incl. newline) / data lines
  gzip / variant gzip -9 of the data lines / data lines
  file / variant the .gz file as GDC distributes it (header included) / data lines
  PASS lines     FILTER == PASS (VCF column 7; MAF column FILTER). The open masked MAF has no
                 FILTER column (it holds PASS calls only), so PASS is left blank for it
"""
import argparse
import datetime
import gzip
import hashlib
import json
import os
import shutil
import sys
import urllib.parse
import urllib.request

GDC = "https://api.gdc.cancer.gov"
FILES = [
    ("masked_maf_open", "d8b95f89-437a-47a3-910e-578a681b43ce"),
    ("mutect2_annotated_maf", "1701a26f-98fa-43ca-aac8-d6ca7cd44dc5"),
    ("mutect2_annotated_vcf", "900ef0ab-00d6-4eca-ac70-643cffdc8611"),
    ("mutect2_raw_vcf", "b0686732-48e1-42f5-98e5-f8d4fb692cf8"),
]
# Measured 2026-12-02/03 by the FHIR Aggregator team, same cohort (TCGA-CHOL), for comparison:
FHIR_REFERENCE = {
    "fhir_observation_on_server_raw_bytes_per_variant": 6276,
    "fhir_observation_on_server_note": "mean JSON size of the server's variant Observations matched 1:1 to "
                                       "1,483 rows of 3 TCGA-CHOL masked MAFs (W7-A93O 110, W5-AA39 714, "
                                       "ZH-A8Y7 659); W7-A93O alone 6,259; gzip -9 125/variant",
    "synthetic_template_minified_bytes": 2716,
    "synthetic_template_note": "K. Ellrott's synthetic genomics-reporting variant Observation, minified",
}


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def metadata(file_id):
    q = urllib.parse.urlencode({"fields": "file_name,file_size,md5sum,access,data_type,data_format,"
                                          "experimental_strategy,analysis.workflow_type,cases.submitter_id"})
    with urllib.request.urlopen(f"{GDC}/files/{file_id}?{q}", timeout=120) as r:
        return json.load(r)["data"]


def download(file_id, path, token):
    req = urllib.request.Request(f"{GDC}/data/{file_id}", headers={"X-Auth-Token": token} if token else {})
    with urllib.request.urlopen(req, timeout=600) as r, open(path + ".part", "wb") as out:
        shutil.copyfileobj(r, out, 1 << 20)
    os.replace(path + ".part", path)


def measure(path, fmt):
    header, data = 0, []
    col_header_seen = fmt != "MAF"
    filter_col = 6 if fmt == "VCF" else None
    with gzip.open(path, "rb") as f:
        for line in f:
            if line.startswith(b"#"):
                header += len(line)
                continue
            if not col_header_seen:  # MAF column header line
                header += len(line)
                cols = line.rstrip(b"\n").split(b"\t")
                filter_col = cols.index(b"FILTER") if b"FILTER" in cols else None
                col_header_seen = True
                continue
            data.append(line)
    body = b"".join(data)
    n = len(data)
    passed = None
    if filter_col is not None:
        passed = sum(1 for l in data if l.rstrip(b"\n").split(b"\t")[filter_col] == b"PASS")
    return {
        "data_lines": n,
        "pass_lines": passed,
        "header_bytes": header,
        "data_bytes_raw": len(body),
        "data_bytes_gzip9": len(gzip.compress(body, 9)),
        "file_bytes_gz": os.path.getsize(path),
        "raw_per_variant": round(len(body) / n, 1) if n else None,
        "gzip9_per_variant": round(len(gzip.compress(body, 9)) / n, 1) if n else None,
        "file_gz_per_variant": round(os.path.getsize(path) / n, 1) if n else None,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", required=True, help="folder holding (or receiving) the GDC files")
    ap.add_argument("--token", help="GDC token file; only needed to download controlled files")
    ap.add_argument("--out", default="variant_bytes_results.json")
    a = ap.parse_args()
    d = os.path.expanduser(a.dir)
    os.makedirs(d, exist_ok=True)
    token = open(os.path.expanduser(a.token)).read().strip() if a.token else None

    results = {"run_at": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
               "case": "TCGA-W7-A93O (TCGA-CHOL), WXS", "files": {}, "missing": [],
               "fhir_reference": FHIR_REFERENCE}
    for label, fid in FILES:
        m = metadata(fid)
        path = os.path.join(d, m["file_name"])
        if not os.path.exists(path) and (m["access"] == "open" or token):
            try:
                download(fid, path, token)
            except Exception as e:  # 401/403 = token missing, expired, or not authorized
                print(f"download failed for {label} ({fid}): {e}", file=sys.stderr)
        if not os.path.exists(path):
            results["missing"].append({"label": label, "file_id": fid, "file_name": m["file_name"],
                                       "portal": f"https://portal.gdc.cancer.gov/files/{fid}"})
            continue
        if md5(path) != m["md5sum"]:
            sys.exit(f"md5 mismatch for {path}; re-download it")
        r = measure(path, m["data_format"])
        r.update(file_id=fid, file_name=m["file_name"], access=m["access"], format=m["data_format"],
                 data_type=m["data_type"], workflow=(m.get("analysis") or {}).get("workflow_type"),
                 md5_ok=True)
        results["files"][label] = r

    with open(a.out, "w") as f:
        json.dump(results, f, indent=1)

    print(f"\nTCGA-W7-A93O (TCGA-CHOL, WXS) - bytes per variant\n")
    print(f"{'file':24s}{'access':>11}{'lines':>8}{'PASS':>7}{'raw/var':>9}{'gz9/var':>9}{'file/var':>10}")
    for label, r in results["files"].items():
        p = "" if r["pass_lines"] is None else f"{r['pass_lines']:,}"
        print(f"{label:24s}{r['access']:>11}{r['data_lines']:>8,}{p:>7}{r['raw_per_variant']:>9,.0f}"
              f"{r['gzip9_per_variant']:>9,.0f}{r['file_gz_per_variant']:>10,.0f}")
    fr = FHIR_REFERENCE["fhir_observation_on_server_raw_bytes_per_variant"]
    print(f"{'FHIR Obs (server)':24s}{'':>11}{'':>8}{'':>7}{fr:>9,}")
    print(f"{'FHIR synthetic template':24s}{'':>11}{'':>8}{'':>7}{FHIR_REFERENCE['synthetic_template_minified_bytes']:>9,}")
    for m in results["missing"]:
        print(f"missing {m['label']}: download {m['portal']} into {d}")
    print(f"\n-> {os.path.abspath(a.out)} (aggregate numbers only)")


if __name__ == "__main__":
    main()
