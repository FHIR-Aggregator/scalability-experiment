"""Write three tiers of synthetic FHIR variant Observations per specimen."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import errno
import hashlib
import json
import os
from pathlib import Path
import random
import re
import shutil
from tempfile import NamedTemporaryFile
import zlib

ROOT = Path(__file__).resolve().parent
EXPORT = ROOT / "fhir-aggregator-public"
EXCLUDED = ("IG", "PATCHES")
ROOT_MANIFEST = ROOT / "Observation-synthetic-manifest.yaml"
DATASET_MANIFEST = "Observation-Synthetic-manifest.json"
TIERS = (10, 100, 1000)
SEED = 20261202
SHARED_QUARTILES = (4, 3, 2, 1)
LOINC = "http://loinc.org"
LOINC_DISPLAYS = {
    "69548-6": "Genetic variant assessment",
    "81252-9": "Discrete genetic variant",
    "48018-6": "Gene studied [ID]",
    "48004-6": "DNA change (c.HGVS)",
    "81290-9": "Genomic DNA change (gHGVS)",
    "48013-7": "Genomic reference sequence [ID]",
    "92822-6": "Genomic coordinate system [Type]",
    "81254-5": "Genomic allele start-end",
    "69547-8": "Genomic ref allele [ID]",
    "69551-0": "Genomic alt allele [ID]",
    "53034-5": "Allelic state",
    "LA30102-0": "1-based character counting",
    "LA6706-1": "Heterozygous",
}
GZIP_LEVEL = 6
SPECIMENS_PER_MEMBER = 16
CLINVAR = "http://www.ncbi.nlm.nih.gov/clinvar"
HGNC = "http://www.genenames.org"
HGVS = "http://varnomen.hgvs.org"
VARIANT_PROFILE = "http://hl7.org/fhir/uv/genomics-reporting/StructureDefinition/variant|3.0.0"
TAG_SYSTEM = "http://fhir-aggregator.org/fhir/CodeSystem/benchmark"
FHIR_ID = re.compile(r"[A-Za-z0-9.\-]{1,64}")


def resource_rows(path, resource_type):
    seen = set()
    with path.open(encoding="utf-8") as file:
        for line_number, line in enumerate(file, 1):
            resource = json.loads(line)
            ident = resource.get("id", "")
            if resource.get("resourceType") != resource_type or not FHIR_ID.fullmatch(ident) or ident in seen:
                raise ValueError(f"{path}:{line_number}: invalid or repeated {resource_type} ID {ident!r}")
            seen.add(ident)
            yield resource


def load_specimens(input_dir):
    patients = {"Patient/" + row["id"] for row in resource_rows(input_dir / "Patient.ndjson", "Patient")}
    specimens = []
    for row in resource_rows(input_dir / "Specimen.ndjson", "Specimen"):
        subject = (row.get("subject") or {}).get("reference")
        if subject is not None and subject not in patients:
            raise ValueError(f"Specimen/{row['id']} has unresolved Patient reference {subject!r}")
        specimens.append((row["id"], subject))
    if not specimens:
        raise ValueError(f"No specimens in {input_dir}")
    # Make the prevalence tiers independent of source file order.
    return sorted(specimens, key=lambda pair: hashlib.sha256(f"{SEED}:{pair[0]}".encode()).digest())


def concept(system, code, display=None):
    coding = {"system": system, "code": code}
    if system == LOINC:
        display = LOINC_DISPLAYS[code]
    if display:
        coding["display"] = display
    return {"coding": [coding]}


def encode(data):
    return json.dumps(data, separators=(",", ":")).encode("ascii")


def digest(data):
    return hashlib.sha256(encode(data)).hexdigest()


def tier_filename(tier):
    return f"Observation-Synthetic-{tier}.ndjson.gz"


def shared_hits(specimen_count, quartile):
    groups, remainder = divmod(specimen_count, 4)
    return groups * quartile + min(remainder, quartile)


def generation_key(dataset, specimens, catalog, seed):
    return {
        "dataset": dataset, "seed": seed, "specimens": len(specimens),
        "specimens_sha256": digest(specimens), "catalog_sha256": digest(catalog),
    }


def variant_payload(variant):
    def component(code, datatype, value):
        return {"code": concept(LOINC, code), f"value{datatype}": value}

    accession, pos, ref, alt = (variant[k] for k in ("accession", "position", "ref", "alt"))
    hgvs_c = concept(HGVS, variant["hgvs_c"])
    clinvar = concept(CLINVAR, variant["clinvar"])
    return {
        "resourceType": "Observation",
        "meta": {"profile": [VARIANT_PROFILE], "tag": [{"system": TAG_SYSTEM, "code": "synthetic-genomics"}]},
        "status": "final",
        "category": [
            concept("http://terminology.hl7.org/CodeSystem/observation-category", "laboratory"),
            concept("http://terminology.hl7.org/CodeSystem/v2-0074", "GE"),
        ],
        "code": concept(LOINC, "69548-6"),
        "component": [
            component("81252-9", "CodeableConcept", clinvar),
            component("48018-6", "CodeableConcept", concept(HGNC, variant["hgnc"], variant["gene"])),
            component("48004-6", "CodeableConcept", hgvs_c),
            component("81290-9", "CodeableConcept", concept(HGVS, f"{accession}:g.{pos}{ref}>{alt}")),
            component("48013-7", "CodeableConcept", concept("http://www.ncbi.nlm.nih.gov/nuccore", accession, f"GRCh38 chromosome {variant['chromosome']}")),
            component("92822-6", "CodeableConcept", concept(LOINC, "LA30102-0")),
            component("81254-5", "Range", {"low": {"value": pos}, "high": {"value": pos}}),
            component("69547-8", "String", ref),
            component("69551-0", "String", alt),
            component("53034-5", "CodeableConcept", concept(LOINC, "LA6706-1")),
        ],
    }


def generate(dataset, specimens, catalog, output, seed):
    variants = catalog["variants"]
    shared = range(len(SHARED_QUARTILES))
    background = range(len(shared), len(variants))
    ids = [v["clinvar"] for v in variants]
    if len(set(ids)) != len(ids) or len(background) < max(TIERS) or not all(re.fullmatch(r"[0-9]{1,24}", v) for v in ids):
        raise ValueError("Catalog needs unique numeric ClinVar IDs and at least 1,000 background variants")

    # Serialize variant-specific JSON once for millions of repeated lookups.
    suffixes = [v["clinvar"].encode("ascii") + b'",' + encode(variant_payload(v))[1:] + b"\n" for v in variants]

    def specimen_lines(rank, specimen, subject):
        common = [i for i, quartile in enumerate(SHARED_QUARTILES) if rank % 4 < quartile]
        specimen_key = hashlib.sha256(f"{dataset}:{specimen}".encode()).hexdigest()[:32]
        rng = random.Random(f"{seed}:{dataset}:{specimen}")
        selected = common + rng.sample(background, max(TIERS) - len(common))
        references = {"specimen": {"reference": f"Specimen/{specimen}"}}
        if subject is not None:
            references = {"subject": {"reference": subject}, **references}
        prefix = encode(references)[:-1] + f',"id":"synth-{specimen_key}-'.encode()
        return [prefix + suffixes[i] for i in selected]

    def compress_member(start):
        compressors = [zlib.compressobj(GZIP_LEVEL, wbits=31) for _ in TIERS]
        members = [bytearray() for _ in TIERS]
        raw_blocks = [[] for _ in TIERS]
        for rank in range(start, min(start + SPECIMENS_PER_MEMBER, len(specimens))):
            rows = specimen_lines(rank, *specimens[rank])
            for index, (member, compressor, tier) in enumerate(zip(members, compressors, TIERS)):
                block = b"".join(rows[:tier])
                raw_blocks[index].append(block)
                member.extend(compressor.compress(block))
        for member, compressor in zip(members, compressors):
            member.extend(compressor.flush())
        return members, raw_blocks

    # shortcut: estimate from two gzip members and handle ENOSPC during writing.
    batch = SPECIMENS_PER_MEMBER * 2
    starts = range(0, len(specimens), SPECIMENS_PER_MEMBER)
    sample = [compress_member(start) for start in starts[:2]]
    sample_bytes = sum(len(member) for group, _ in sample for member in group)
    estimated_bytes = sample_bytes * len(specimens) / min(batch, len(specimens)) * 1.05
    output.mkdir(parents=True, exist_ok=True)
    if shutil.disk_usage(output).free < estimated_bytes:
        raise OSError(errno.ENOSPC, f"Output generation needs about {estimated_bytes / 1024**3:.1f} GiB free including a margin", str(output))

    paths = [output / tier_filename(tier) for tier in TIERS]
    uncompressed = [0 for _ in TIERS]
    # Content digests do not depend on the zlib build, unlike compressed sizes.
    content_digests = [hashlib.sha256() for _ in TIERS]
    temporaries = []
    try:
        with ExitStack() as stack:
            files = []
            for path in paths:
                temp = stack.enter_context(NamedTemporaryFile(dir=output, prefix=path.name + ".", delete=False))
                temporaries.append(Path(temp.name))
                files.append(temp)
            def write(group, raw_blocks):
                for index, (file, member) in enumerate(zip(files, group)):
                    file.write(member)
                    for block in raw_blocks[index]:
                        uncompressed[index] += len(block)
                        content_digests[index].update(block)

            for group, raw_blocks in sample:
                write(group, raw_blocks)
            workers = min(8, os.cpu_count() or 1)
            with ThreadPoolExecutor(max_workers=workers) as pool:
                for index in range(2, len(starts), workers):
                    stop = min(index + workers, len(starts))
                    for group, raw_blocks in pool.map(compress_member, starts[index:stop]):
                        write(group, raw_blocks)
                    if stop // 512 > index // 512:
                        print(f"{dataset}: {min(stop * SPECIMENS_PER_MEMBER, len(specimens)):,}/{len(specimens):,} specimens compressed", flush=True)
        manifest = {
            **generation_key(dataset, specimens, catalog, seed),
            "tiers": {path.name: {"observations": len(specimens) * tier, "bytes": temp.stat().st_size,
                                  "uncompressed_bytes": raw, "uncompressed_sha256": content.hexdigest()}
                      for path, tier, temp, raw, content in zip(paths, TIERS, temporaries, uncompressed, content_digests)},
            "shared_variants": [{**variants[i], "observations_per_tier": shared_hits(len(specimens), SHARED_QUARTILES[i])} for i in shared],
        }
        with NamedTemporaryFile(dir=output, prefix=DATASET_MANIFEST + ".", delete=False) as file:
            manifest_temp = Path(file.name)
            temporaries.append(manifest_temp)
            file.write((json.dumps(manifest, indent=2) + "\n").encode())
        for temp, path in zip(temporaries, [*paths, output / DATASET_MANIFEST]):
            temp.replace(path)
        return manifest
    finally:
        for path in temporaries:
            path.unlink(missing_ok=True)


def existing_generation(output, key):
    try:
        manifest = json.loads((output / DATASET_MANIFEST).read_text(encoding="utf-8"))
        if all(manifest[k] == v for k, v in key.items()) and all(
            manifest["tiers"][name]["observations"] == key["specimens"] * tier
            and "uncompressed_sha256" in manifest["tiers"][name]
            and (output / name).stat().st_size == manifest["tiers"][name]["bytes"]
            for tier in TIERS for name in (tier_filename(tier),)
        ):
            return manifest
    except (OSError, ValueError, KeyError):
        pass
    return None


def display_path(path):
    """Path relative to the repository when it is inside it, so manifests are portable."""
    resolved = path.resolve()
    try:
        return str(resolved.relative_to(ROOT))
    except ValueError:
        return str(resolved)


def write_yaml(path, report):
    # JSON scalar and flow sequence syntax is valid YAML 1.2.
    def lines(mapping, indent=0):
        for key, value in mapping.items():
            prefix = " " * indent + json.dumps(key) + ":"
            if isinstance(value, dict) and value:
                yield prefix + "\n"
                yield from lines(value, indent + 2)
            else:
                yield prefix + " " + json.dumps(value) + "\n"

    with NamedTemporaryFile(dir=path.parent, prefix=path.name + ".", delete=False) as file:
        temp = Path(file.name)
    try:
        temp.write_text("".join(lines(report)), encoding="utf-8")
        temp.replace(path)
    finally:
        temp.unlink(missing_ok=True)


def run_project(export, output_root, manifest_path, catalog, seed, selected=None, force=False):
    directories = [path for path in export.iterdir() if path.is_dir() and path.name not in EXCLUDED]
    def specimen_file_size(path):
        try:
            return (path / "META" / "Specimen.ndjson").stat().st_size
        except OSError:
            return 0
    datasets = [path.name for path in sorted(directories, key=lambda path: (specimen_file_size(path), path.name))]
    if selected is not None and selected not in datasets:
        raise ValueError(f"Unknown dataset {selected!r}. Available datasets: {', '.join(datasets)}")

    common = catalog["variants"][:len(SHARED_QUARTILES)]
    report = {
        "seed": seed, "catalog_sha256": digest(catalog), "output_root": display_path(output_root),
        "compression": "gzip",
        "excluded_directories": EXCLUDED, "observations_per_specimen": TIERS,
        "shared_variants": {
            v["clinvar"]: {"gene": v["gene"], "hgvs_c": v["hgvs_c"], "target_specimen_pct": quartile * 25}
            for v, quartile in zip(common, SHARED_QUARTILES)
        },
        "datasets": {},
    }
    failed = False
    for dataset in datasets:
        entry = {"status": "pending"}
        report["datasets"][dataset] = entry
        output = output_root / dataset / "META"
        try:
            specimens = load_specimens(export / dataset / "META")
            count = len(specimens)
            entry.update(specimens=count, specimens_without_patient=sum(subject is None for _, subject in specimens))
            entry["tiers"] = {tier: {"planned_observations": count * tier, "produced_observations": 0} for tier in TIERS}
            entry["shared_variants"] = {}
            for v, quartile in zip(common, SHARED_QUARTILES):
                hits = shared_hits(count, quartile)
                entry["shared_variants"][v["clinvar"]] = {
                    "expected_hits_per_tier": hits,
                    "expected_specimen_pct": round(100 * hits / count, 6),
                    "expected_observation_pct_by_tier": {tier: round(100 * hits / (count * tier), 6) for tier in TIERS},
                }
            manifest = existing_generation(output, generation_key(dataset, specimens, catalog, seed))
            if selected in (None, dataset) and (manifest is None or force):
                print(f"{dataset}: generating {count:,} specimens", flush=True)
                manifest = generate(dataset, specimens, catalog, output, seed)
            if manifest is not None:
                entry["status"] = "complete"
                for tier in TIERS:
                    name = tier_filename(tier)
                    stats = manifest["tiers"][name]
                    entry["tiers"][tier].update(produced_observations=stats["observations"], bytes=stats["bytes"],
                                                file=str(Path(dataset) / "META" / name))
                    for field in ("uncompressed_bytes", "uncompressed_sha256"):
                        if field in stats:
                            entry["tiers"][tier][field] = stats[field]
            else:
                entry["status"] = "not_requested"
        except (OSError, ValueError) as error:
            status = "insufficient_space" if getattr(error, "errno", None) == errno.ENOSPC else "error"
            entry.update(status=status, error=str(error))
            failed |= selected in (None, dataset)
        print(f"{dataset}: {entry['status']}", flush=True)
        if "error" in entry:
            print(f"  {entry['error']}", flush=True)

    report["totals_by_tier"] = {
        tier: {
            field: sum(entry.get("tiers", {}).get(tier, {}).get(field, 0) for entry in report["datasets"].values())
            for field in ("planned_observations", "produced_observations", "bytes", "uncompressed_bytes")
        } for tier in TIERS
    }
    datasets_with_counts = [entry for entry in report["datasets"].values() if "shared_variants" in entry]
    for code, summary in report["shared_variants"].items():
        summary["planned_hits_per_tier"] = sum(entry["shared_variants"][code]["expected_hits_per_tier"] for entry in datasets_with_counts)
        summary["expected_hits_in_produced_files_per_tier"] = sum(
            entry["shared_variants"][code]["expected_hits_per_tier"]
            for entry in datasets_with_counts if entry["status"] == "complete"
        )
    write_yaml(manifest_path, report)
    return failed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", help="generate only this dataset under fhir-aggregator-public (default: all except IG and PATCHES)")
    parser.add_argument("--output-root", type=Path, default=EXPORT, help="root to write <dataset>/META under")
    parser.add_argument("--seed", type=int, default=SEED)
    parser.add_argument("--force", action="store_true", help="regenerate completed tiers")
    args = parser.parse_args()
    try:
        catalog = json.loads((ROOT / "clinvar-panel.json").read_text(encoding="utf-8"))
        failed = run_project(EXPORT, args.output_root, ROOT_MANIFEST, catalog, args.seed, args.dataset, args.force)
    except (OSError, ValueError) as error:
        parser.exit(1, f"{error}\n")
    print(f"Manifest: {ROOT_MANIFEST}")
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
