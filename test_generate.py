import gzip
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from generate import CLINVAR, LOINC, ROOT, SEED, TIERS, generate, load_specimens, run_project, tier_filename, write_yaml


class BenchmarkTest(unittest.TestCase):
    def test_default_project_manifest(self):
        catalog = json.loads((ROOT / "clinvar-panel.json").read_text())
        with TemporaryDirectory() as directory:
            path = Path(directory)
            export = path / "exports"
            for name in ("project-a", "project-b", "IG", "PATCHES"):
                (export / name / "META").mkdir(parents=True)
            for name in ("project-a", "project-b"):
                meta = export / name / "META"
                (meta / "Patient.ndjson").write_text("")
                (meta / "Specimen.ndjson").write_text('{"resourceType":"Specimen","id":"s1"}\n')
            manifest_path = path / "Observation-synthetic-manifest.yaml"
            for attempt in range(2):
                with patch("generate.write_yaml", wraps=write_yaml) as write_manifest:
                    self.assertFalse(run_project(export, export, manifest_path, catalog, SEED))
                report = write_manifest.call_args.args[1]
                self.assertEqual(set(report["datasets"]), {"project-a", "project-b"})
                self.assertEqual(report["totals_by_tier"][1000]["produced_observations"], 2000)
                for entry in report["datasets"].values():
                    self.assertEqual(entry["status"], "complete")
                    self.assertEqual(entry["specimens_without_patient"], 1)
                    self.assertEqual(entry["shared_variants"]["797"]["expected_hits_per_tier"], 1)
                observation_path = export / "project-a" / "META" / "Observation-Synthetic-10.ndjson.gz"
                with gzip.open(observation_path, "rt", encoding="utf-8") as file:
                    observation = json.loads(next(file))
                self.assertNotIn("subject", observation)
                if attempt == 0:
                    written = observation_path.stat().st_mtime_ns
                else:
                    self.assertEqual(observation_path.stat().st_mtime_ns, written)
            self.assertTrue(manifest_path.is_file())

    def test_tiers_and_shared_variant_counts(self):
        catalog = json.loads((ROOT / "clinvar-panel.json").read_text())
        variants = {v["clinvar"]: v for v in catalog["variants"]}
        with TemporaryDirectory() as directory:
            path = Path(directory)
            inputs = {
                "Patient": [{"id": "p"}],
                "Specimen": [{"id": f"s{i}", "subject": {"reference": "Patient/p"}} for i in range(36)],
            }
            for name, rows in inputs.items():
                (path / f"{name}.ndjson").write_text(
                    "".join(json.dumps({"resourceType": name, **row}) + "\n" for row in rows)
                )
            specimens = load_specimens(path)
            manifest = generate("FHIRIZED-TEST", specimens, catalog, path, SEED)
            tiers = []
            for tier in TIERS:
                with gzip.open(path / tier_filename(tier), "rb") as file:
                    raw = file.read()
                self.assertEqual(manifest["tiers"][tier_filename(tier)]["uncompressed_bytes"], len(raw))
                self.assertEqual(manifest["tiers"][tier_filename(tier)]["uncompressed_sha256"], hashlib.sha256(raw).hexdigest())
                rows = [json.loads(line) for line in raw.decode("utf-8").splitlines()]
                self.assertEqual(len(rows), len(specimens) * tier)
                self.assertEqual(len({r["id"] for r in rows}), len(rows))
                blocks = []
                all_ids = []
                for index, (specimen, subject) in enumerate(specimens):
                    block = rows[index * tier:(index + 1) * tier]
                    ids = []
                    for resource in block:
                        self.assertEqual(resource["specimen"]["reference"], f"Specimen/{specimen}")
                        self.assertEqual(resource["subject"]["reference"], subject)
                        self.assertNotIn("extension", resource)
                        by_code = {c["code"]["coding"][0]["code"]: c for c in resource["component"]}
                        self.assertEqual(len(by_code), len(resource["component"]))
                        self.assertEqual(resource["code"]["coding"][0]["display"], "Genetic variant assessment")
                        for component in resource["component"]:
                            self.assertTrue(component["code"]["coding"][0]["display"])
                            for value in component.get("valueCodeableConcept", {}).get("coding", []):
                                if value["system"] == LOINC:
                                    self.assertTrue(value["display"])
                        coding = by_code["81252-9"]["valueCodeableConcept"]["coding"][0]
                        self.assertEqual(coding["system"], CLINVAR)
                        v = variants[coding["code"]]
                        ids.append(v["clinvar"])
                        self.assertEqual(by_code["48004-6"]["valueCodeableConcept"]["coding"][0]["code"], v["hgvs_c"])
                        self.assertEqual(by_code["81254-5"]["valueRange"]["low"]["value"], v["position"])
                        self.assertEqual(by_code["69547-8"]["valueString"], v["ref"])
                        self.assertEqual(by_code["69551-0"]["valueString"], v["alt"])
                    self.assertEqual(len(set(ids)), tier)
                    all_ids.extend(ids)
                    blocks.append(block)
                for variant, expected in zip(manifest["shared_variants"], (36, 27, 18, 9)):
                    self.assertEqual(variant["observations_per_tier"], expected)
                    self.assertEqual(all_ids.count(variant["clinvar"]), expected)
                if tiers:
                    self.assertEqual([block[:tiers[-1][0]] for block in blocks], tiers[-1][1])
                tiers.append((tier, blocks))


if __name__ == "__main__":
    unittest.main()
