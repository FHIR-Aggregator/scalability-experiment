"""Extract a reproducible benchmark panel from NCBI's variant_summary.txt.gz."""

import argparse
import csv
import gzip
import hashlib
import json
import random
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SOURCE = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"
SHARED = ("797", "439", "1620", "244")
PANEL_SIZE = 16_384
SEED = 20261202
HGVS_NAME = re.compile(r"(NM_\d+\.\d+)\(([A-Z0-9-]+)\):(c\.\d+[ACGT]>[ACGT])(?: \(p\..+\))?")


def build(source):
    variants = {}
    with gzip.open(source, "rt", encoding="utf-8", newline="") as file:
        for row in csv.DictReader(file, delimiter="\t"):
            if (row["Assembly"], row["Type"], row["ClinicalSignificance"]) != (
                "GRCh38", "single nucleotide variant", "Benign"
            ):
                continue
            if row["ReviewStatus"] not in (
                "criteria provided, multiple submitters, no conflicts", "reviewed by expert panel"
            ):
                continue
            match = HGVS_NAME.fullmatch(row["Name"])
            if not match or match[2] != row["GeneSymbol"] or not re.fullmatch(r"HGNC:\d+", row["HGNC_ID"]):
                continue
            chrom, accession = row["Chromosome"], row["ChromosomeAccession"]
            if not chrom.isdecimal() or not 1 <= int(chrom) <= 22:
                continue
            if not re.fullmatch(rf"NC_{int(chrom):06d}\.\d+", accession):
                continue
            pos, ref, alt = (row[k] for k in ("PositionVCF", "ReferenceAlleleVCF", "AlternateAlleleVCF"))
            if not pos.isdecimal() or int(pos) < 1 or pos != row["Start"] or pos != row["Stop"]:
                continue
            if not re.fullmatch(r"[ACGT]{2}", ref + alt) or len(ref) != 1 or len(alt) != 1 or ref == alt:
                continue
            variant_id = row["VariationID"]
            if not variant_id.isdecimal():
                continue
            variant = {
                "clinvar": variant_id, "gene": match[2], "hgnc": row["HGNC_ID"],
                "hgvs_c": f"{match[1]}:{match[3]}", "chromosome": chrom,
                "accession": accession, "position": int(pos), "ref": ref, "alt": alt,
            }
            if variant_id in variants and variants[variant_id] != variant:
                raise ValueError(f"Conflicting GRCh38 rows for ClinVar Variation ID {variant_id}")
            variants[variant_id] = variant

    # Keep one Variation ID per genomic allele, preferring the shared panel.
    shuffled = sorted(variants, key=int)
    random.Random(SEED).shuffle(shuffled)
    panel, alleles = [], set()
    for variant_id in (*SHARED, *shuffled):
        variant = variants[variant_id]
        allele = tuple(variant[k] for k in ("accession", "position", "ref", "alt"))
        if allele not in alleles:
            panel.append(variant)
            alleles.add(allele)
        if len(panel) == PANEL_SIZE:
            break
    if len(panel) != PANEL_SIZE or tuple(v["clinvar"] for v in panel[:len(SHARED)]) != SHARED:
        raise ValueError("ClinVar snapshot did not contain the required distinct alleles")
    with source.open("rb") as file:
        digest = hashlib.file_digest(file, "sha256").hexdigest()
    return {"source": SOURCE, "source_sha256": digest, "assembly": "GRCh38", "variants": panel}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("summary", type=Path, help="NCBI variant_summary.txt.gz")
    args = parser.parse_args()
    catalog = build(args.summary)
    output = ROOT / "clinvar-panel.json"
    with output.open("w", encoding="utf-8") as file:
        print(json.dumps(catalog, separators=(",", ":")), file=file)
    print(f"Wrote {len(catalog['variants']):,} variants to {output}")
