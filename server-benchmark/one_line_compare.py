#!/usr/bin/env python3
"""One variant, three formats: bytes of a MAF line, a VCF line, and the equivalent FHIR
Observation, then extrapolated to N variants (K. Ellrott's question).

Cohort: TCGA-CHOL, tumor TCGA-W7-A93O-01A (whole exome). Open data only.
  MAF   GDC open masked somatic MAF for this tumor (real file)
        https://portal.gdc.cancer.gov/files/d8b95f89-437a-47a3-910e-578a681b43ce
  FHIR  the same variants as served by the FHIR Aggregator (real records)
        https://google-fhir.fhir-aggregator.org/Observation?subject=Patient/642fe125-a996-590e-a261-dec7d10ee51c
  VCF   GDC has no open-access VCF. The VCF lines are WRITTEN from the MAF row (derived, not a
        GDC file): a minimal 8-column site line, and the same plus FORMAT GT:AD:DP for the
        tumor and normal (from the MAF read counts). A caller's real VCF has more INFO/FORMAT
        fields, so both are lower bounds; count_variant_bytes.py measures a real one.

A MAF row and an Observation are matched on (Hugo_Symbol, Transcript_ID, Reference_Allele,
Tumor_Seq_Allele2); only 1:1 matches are used.
Sizes: MAF/VCF = one tab-separated line incl. newline; FHIR = minified JSON incl. newline
(one NDJSON line, as it would be stored/imported). Python 3.8+, standard library only.

    python3 one_line_compare.py        writes one_line_compare_results.json next to this script
"""
import collections
import gzip
import hashlib
import json
import os
import statistics
import urllib.parse
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
GDC = "https://api.gdc.cancer.gov"
FHIR = "https://google-fhir.fhir-aggregator.org"
MAF_FILE_ID = "d8b95f89-437a-47a3-910e-578a681b43ce"
PATIENT = "Patient/642fe125-a996-590e-a261-dec7d10ee51c"   # TCGA-W7-A93O in the CDA source
MUTATION_CODE = "http://purl.obolibrary.org/obo/|NCIT_C164934"
EXTRAPOLATE = [("this tumor, masked MAF", None), ("1,000 variants", 1000),
               ("few-thousand exome (3,000)", 3000), ("TCGA-CHOL, 51 tumors x 3,000", 153000)]


def get_json(url):
    req = urllib.request.Request(url, headers={"Accept": "application/fhir+json"})
    with urllib.request.urlopen(req, timeout=300) as r:
        return json.load(r)


def fetch_maf():
    os.makedirs(os.path.join(HERE, "downloads"), exist_ok=True)
    path = os.path.join(HERE, "downloads", f"{MAF_FILE_ID}.maf.gz")
    meta = get_json(f"{GDC}/files/{MAF_FILE_ID}?fields=file_name,md5sum,access,data_type")["data"]
    if not os.path.exists(path):
        urllib.request.urlretrieve(f"{GDC}/data/{MAF_FILE_ID}", path)
    if hashlib.md5(open(path, "rb").read()).hexdigest() != meta["md5sum"]:
        os.remove(path)
        raise SystemExit("MAF md5 mismatch; rerun")
    lines = [l for l in gzip.open(path, "rt").read().split("\n") if l and not l.startswith("#")]
    cols = lines[0].split("\t")
    return meta, cols, [dict(zip(cols, l.split("\t"))) | {"_line": l + "\n"} for l in lines[1:]]


def fetch_observations():
    url = f"{FHIR}/Observation?" + urllib.parse.urlencode({"subject": PATIENT, "code": MUTATION_CODE, "_count": 500})
    out = []
    while url:
        b = get_json(url)
        out += [e["resource"] for e in b.get("entry", []) if e.get("resource", {}).get("resourceType") == "Observation"]
        url = next((l["url"] for l in b.get("link", []) if l.get("relation") == "next"), None)
    return out


def comp(o):
    return {c["code"]["coding"][0]["code"]: c.get("valueString") for c in o.get("component", [])}


def vcf_lines(r):
    pos, ref, alt = r["Start_Position"], r["Reference_Allele"], r["Tumor_Seq_Allele2"]
    if ref == "-" or alt == "-":  # indel: VCF needs the padding base, not in the MAF; mark it
        ref, alt = "N" + ref.strip("-"), "N" + alt.strip("-")
    site = [r["Chromosome"], pos, r.get("dbSNP_RS") or ".", ref, alt, ".", "PASS", "."]
    td = int(r.get("t_depth") or 0); tr = int(r.get("t_ref_count") or 0); ta = int(r.get("t_alt_count") or 0)
    nd = int(r.get("n_depth") or 0); nr = int(r.get("n_ref_count") or 0); na = int(r.get("n_alt_count") or 0)
    with_format = site + ["GT:AD:DP", f"0/1:{tr},{ta}:{td}", f"0/0:{nr},{na}:{nd}"]
    return "\t".join(site) + "\n", "\t".join(with_format) + "\n"


def main():
    meta, cols, rows = fetch_maf()
    obs = fetch_observations()
    key_maf = lambda r: (r["Hugo_Symbol"], r["Transcript_ID"], r["Reference_Allele"], r["Tumor_Seq_Allele2"])
    key_obs = lambda o: (lambda c: (c.get("hugo_symbol"), c.get("transcript_id"), c.get("reference_allele"),
                                    c.get("tumor_seq_allele2")))(comp(o))
    m_by, o_by = collections.defaultdict(list), collections.defaultdict(list)
    for r in rows:
        m_by[key_maf(r)].append(r)
    for o in obs:
        o_by[key_obs(o)].append(o)
    pairs = [(m_by[k][0], o_by[k][0]) for k in sorted(m_by) if len(m_by[k]) == 1 and len(o_by.get(k, [])) == 1]

    def sizes(r, o):
        v8, v11 = vcf_lines(r)
        return {"maf_line": len(r["_line"].encode()),
                "vcf_site_line_derived": len(v8.encode()),
                "vcf_with_tumor_normal_format_derived": len(v11.encode()),
                "fhir_observation_minified": len((json.dumps(o, separators=(",", ":")) + "\n").encode()),
                "fhir_observation_minified_without_meta": len((json.dumps({k: v for k, v in o.items() if k != "meta"},
                                                                          separators=(",", ":")) + "\n").encode())}

    every = [sizes(r, o) for r, o in pairs]
    mean = {k: round(statistics.mean(s[k] for s in every)) for k in every[0]}
    ex_r, ex_o = next((r, o) for r, o in pairs if r["Variant_Type"] == "SNP")
    ex = sizes(ex_r, ex_o)

    res = {"tumor": "TCGA-W7-A93O-01A (TCGA-CHOL, WXS)",
           "maf": {"file_id": MAF_FILE_ID, "file_name": meta["file_name"], "access": meta["access"],
                   "rows": len(rows), "columns": len(cols)},
           "fhir": {"server": FHIR, "patient": PATIENT, "observations": len(obs)},
           "matched_1to1": len(pairs),
           "example_variant": {"gene": ex_r["Hugo_Symbol"], "hgvsc": ex_r.get("HGVSc"), "chrom": ex_r["Chromosome"],
                               "pos": ex_r["Start_Position"], "ref": ex_r["Reference_Allele"],
                               "alt": ex_r["Tumor_Seq_Allele2"], "fhir_id": ex_o["id"], "bytes": ex},
           "mean_bytes_over_matched": mean,
           "median_bytes_over_matched": {k: statistics.median(s[k] for s in every) for k in every[0]},
           "per_variant_bytes": [{"gene": r["Hugo_Symbol"], "variant_type": r["Variant_Type"], **sizes(r, o)}
                                 for r, o in pairs]}
    n_tumor = len(rows)
    res["extrapolated_bytes"] = {label: {k: (n or n_tumor) * mean[k] for k in mean} for label, n in EXTRAPOLATE}
    out = os.path.join(HERE, "one_line_compare_results.json")
    json.dump(res, open(out, "w"), indent=1)

    print(f"TCGA-W7-A93O-01A (TCGA-CHOL): MAF {len(rows)} rows x {len(cols)} columns | FHIR {len(obs)} Observations "
          f"| matched 1:1 {len(pairs)}")
    print(f"\nexample: {ex_r['Hugo_Symbol']} {ex_r.get('HGVSc')} ({ex_r['Chromosome']}:{ex_r['Start_Position']} "
          f"{ex_r['Reference_Allele']}>{ex_r['Tumor_Seq_Allele2']})")
    labels = [("maf_line", "MAF line (real)"), ("vcf_site_line_derived", "VCF line, 8 columns (derived)"),
              ("vcf_with_tumor_normal_format_derived", "VCF line + tumor/normal GT:AD:DP (derived)"),
              ("fhir_observation_minified", "FHIR Observation (real, minified)")]
    print(f"{'bytes per variant':44s}{'example':>9}{'mean':>8}{'x MAF':>7}")
    for k, lab in labels:
        print(f"{lab:44s}{ex[k]:>9,}{mean[k]:>8,}{mean[k] / mean['maf_line']:>7.2f}")
    print(f"\n{'extrapolated (mean x N)':34s}{'MAF':>10}{'VCF+FMT':>10}{'FHIR':>10}")
    for label, n in EXTRAPOLATE:
        n = n or n_tumor
        f = lambda b: f"{b / 1e6:.2f} MB" if b >= 1e6 else f"{b / 1e3:.0f} KB"
        print(f"{label + f' ({n:,})':34s}{f(n * mean['maf_line']):>10}"
              f"{f(n * mean['vcf_with_tumor_normal_format_derived']):>10}{f(n * mean['fhir_observation_minified']):>10}")
    print("\nVCF lines are written from the MAF row (GDC has no open VCF): minimum size, without the")
    print("VEP annotation a GDC annotated VCF carries in INFO. Real VCF: count_variant_bytes.py (controlled).")
    print(f"\n-> {out}")


if __name__ == "__main__":
    main()
