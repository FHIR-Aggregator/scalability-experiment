# Synthetic FHIR variant Observation benchmark

Generate 10, 100, or 1,000 variant Observations per specimen to measure FHIR R4 ingestion, indexing, and query performance. The generator links Observations to existing specimens and patients from local FHIR Aggregator exports. Variant identities come from ClinVar. Assignments to specimens are synthetic benchmark data.

## Generate a dataset

Use Python 3.11 or later. The bundled catalog lets you run the generator offline. Run the command below from the workspace root to generate ICGC, the smallest of the current exports.

```sh
python3 scalability-example/generate.py --dataset FHIRIZED-ICGC
```

Each dataset needs `Patient.ndjson` and `Specimen.ndjson` in `scalability-example/fhir-aggregator-public/<dataset>/META/`. The generator writes `Observation-Synthetic-{10,100,1000}.ndjson.gz` and `Observation-Synthetic-manifest.json` in that directory. Each gzip file expands to one FHIR Observation per line.

```sh
# Generate every dataset except IG and PATCHES.
python3 scalability-example/generate.py

# Rebuild all tiers on a different volume.
python3 scalability-example/generate.py --force --output-root /path/to/benchmark-volume
```

`--output-root` changes only the destination. Files go under `<output-root>/<dataset>/META/`. `--seed` changes the background variant assignment and defaults to `20261202`. Use the same seed, catalog, and source exports to reproduce a dataset. By default a rerun reuses completed files when their sizes and generation inputs match the dataset manifest. Use `--force` to regenerate them.

## Tiers and completed files

The current seven exports contain **1,393,466 specimens**. The table shows the planned counts for a complete run.

| Observations per specimen | HTAN, 7,532 specimens | All seven projects |
| ---: | ---: | ---: |
| 10 | 75,320 | 13,934,660 |
| 100 | 753,200 | 139,346,600 |
| 1,000 | 7,532,000 | 1,393,466,000 |

The [root manifest](Observation-synthetic-manifest.yaml) records planned and produced counts, compressed bytes, and expected shared-variant hits by project and tier. It refreshes when the run ends. While a rebuild is running, use its log for progress and each dataset's JSON manifest for finished file sizes. The generator stages output files and publishes them after writing all three tiers for that dataset. Use the exact filenames from the manifest for import.

The full run is a long local job. A sample-based estimate was **about 110 GiB** of gzip output including a space margin. Use the manifest for measured sizes. Replacing existing tiers requires room for both copies until the replacement is ready. A dataset that cannot fit is recorded as `insufficient_space`. The generator continues to the next dataset and exits with a nonzero status.

## Variant selection and expected hits

The bundled [catalog](clinvar-panel.json) contains 16,384 distinct autosomal GRCh38 single nucleotide variants with benign ClinVar classifications. Each entry ties its ClinVar Variation ID and HGNC gene identifier to a RefSeq transcript HGVS expression and the corresponding genomic accession, position, and alleles. To rebuild the catalog, run `python3 scalability-example/build_catalog.py /path/to/variant_summary.txt.gz` using the source snapshot whose SHA-256 is recorded in the catalog. [NCBI ClinVar downloads](https://www.ncbi.nlm.nih.gov/clinvar/docs/downloads/)

The Observations use LOINC `69548-6` and carry the `synthetic-genomics` tag. The ClinVar ID and coding HGVS each appear once in their searchable components. LOINC codings include display names. Each Observation references its specimen and carries the specimen's Patient reference when one exists. Specimens without a Patient reference, including some in Cellosaurus, still contribute to specimen and variant queries. [FHIR Genomics Reporting Variant profile](https://hl7.org/fhir/uv/genomics-reporting/STU3/StructureDefinition-variant.html)

Every project uses the same four shared variants. The target rates are rounded to whole specimens. Background variants are sampled without replacement per specimen. The 10 and 100 tiers are subsets of the 1,000 tier and reuse its IDs. As a result, each shared variant has the same expected hit count in all three tiers for a given project.

| ClinVar Variation ID | Gene | Target specimen rate | Expected HTAN hits per tier |
| --- | --- | ---: | ---: |
| [797](https://www.ncbi.nlm.nih.gov/clinvar/variation/797/) | APC | 100% | 7,532 |
| [439](https://www.ncbi.nlm.nih.gov/clinvar/variation/439/) | BCAM | 75% | 5,649 |
| [1620](https://www.ncbi.nlm.nih.gov/clinvar/variation/1620/) | ACADL | 50% | 3,766 |
| [244](https://www.ncbi.nlm.nih.gov/clinvar/variation/244/) | CYB5R3 | 25% | 1,883 |

`expected_specimen_pct` divides hits by specimens. `expected_observation_pct_by_tier` divides the same hits by all Observations in that tier. These rates are controlled benchmark inputs and do not describe population allele frequencies.

## Import and query one tier

See the [Google import guide](Google-import.md) for commands to stage a gzip tier in Cloud Storage, import it with its reference resources, and verify the expected counts.

1. Load the matching `Patient.ndjson` and `Specimen.ndjson` into an isolated R4 benchmark store.
2. Expand one synthetic tier with `gzip -dc`. Upload the resulting NDJSON to Cloud Storage and import its exact URI with `gcloud healthcare fhir-stores import gcs` and `--content-structure=resource`. For ingestion comparisons, start each tier from the same store state. Loading overlapping tiers into the same store reuses Observation IDs and changes the workload. [Google Cloud import reference](https://docs.cloud.google.com/sdk/gcloud/reference/healthcare/fhir-stores/import/gcs)
3. Run the same queries for each tier. Record time to first page and time to retrieve all pages separately. Follow every Bundle `next` link and compare the final match count with the manifest.

The following are decoded `GET /Observation` parameters. URL-encode their values in requests. The composite parameter matches the component code and its value within the same component. [Google Cloud search reference](https://docs.cloud.google.com/healthcare-api/docs/how-tos/fhir-advanced-search)

| Query | Parameters | Expected HTAN hits |
| --- | --- | --- |
| Variants for a specimen | `specimen=Specimen/<id>` and `_tag=http://fhir-aggregator.org/fhir/CodeSystem/benchmark\|synthetic-genomics` | 10, 100, or 1,000 |
| Shared APC variant | `component-code-value-concept=http://loinc.org\|81252-9$http://www.ncbi.nlm.nih.gov/clinvar\|797` | 7,532 in each tier |
| All APC variants | `component-code-value-concept=http://loinc.org\|48018-6$http://www.genenames.org\|HGNC:583` | At least 7,532 in each tier |

## Check the generator locally

```sh
python3 -m unittest discover -s scalability-example -v
```

The tests read the gzip output and check tier sizes, shared-variant hit counts, overlapping IDs, specimen and Patient references, and LOINC displays.
