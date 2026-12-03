# Import synthetic Observations into Google Cloud Healthcare API

Use the same Cloud Storage bulk import workflow as the submission project. The synthetic Observations are already FHIR R4. Expand the `.ndjson.gz` file to plain NDJSON for import with `contentStructure: RESOURCE`. The submission guide's `*.ndjson` wildcard skips files ending in `.ndjson.gz`. [Submission Google import guide](https://github.com/FHIR-Aggregator/submission/blob/main/Google-import.md) · [Cloud Healthcare API import reference](https://docs.cloud.google.com/healthcare-api/docs/reference/rest/v1/projects.locations.datasets.fhirStores/import)

## Stage and import one tier

Use a dedicated R4 benchmark store and a writable Cloud Storage bucket that the Healthcare Service Agent can read. Set the variables below for that destination. Run the commands from the repository root. The example uses the ICGC tier with 10 Observations per specimen. The [README](README.md) explains how to generate another dataset or tier.

```bash
set -euo pipefail

GOOGLE_PROJECT=my-google-project
LOCATION=us-central1
DATASET_ID=my-healthcare-dataset
FHIR_STORE_ID=my-r4-benchmark-store
BUCKET=my-staging-bucket
RUN_ID=icgc-10-run-01

dataset=FHIRIZED-ICGC
tier=10
meta="fhir-aggregator-public/${dataset}/META"
prefix="gs://${BUCKET}/benchmark/${RUN_ID}/${dataset}"
observation="Observation-Synthetic-${tier}.ndjson"

import_resource_file() {
  gcloud healthcare fhir-stores import gcs "$FHIR_STORE_ID" \
    --project="$GOOGLE_PROJECT" --location="$LOCATION" --dataset="$DATASET_ID" \
    --content-structure=resource --gcs-uri="$1"
}

# Stage the reference resources from the same export.
gcloud storage cp "$meta/Patient.ndjson" "$prefix/Patient.ndjson"
gcloud storage cp "$meta/Specimen.ndjson" "$prefix/Specimen.ndjson"

# Expand into the Cloud Storage object without writing a local NDJSON copy.
gzip -dc "$meta/${observation}.gz" | gcloud storage cp - "$prefix/$observation"

import_resource_file "$prefix/Patient.ndjson"
import_resource_file "$prefix/Specimen.ndjson"
import_resource_file "$prefix/$observation"
```

If the matching Patient and Specimen resources are already in the benchmark store, skip their uploads and imports. Use a fresh store or reset to the same baseline for each tier comparison. The tiers share Observation IDs, so loading them into the same store changes the ingestion workload. [Cloud Storage streaming uploads](https://docs.cloud.google.com/storage/docs/streaming-uploads) · [Google Cloud CLI import reference](https://docs.cloud.google.com/sdk/gcloud/reference/healthcare/fhir-stores/import/gcs)

## Check the result

Every expected count follows from the generator design, so each result can be checked exactly.

1. **Import.** ICGC has 813 specimens and this tier has 10 Observations per specimen, so the file holds 813 × 10 = **8,130 Observations**. The import operation reports a success and a failure counter; a complete import shows **success 8,130 and failure 0**. Failures usually mean a referenced Specimen or Patient is missing from the store.
2. **Search.** Four variants are assigned to fixed shares of specimens, one Observation per specimen: ClinVar `797` (APC) to all, `439` (BCAM) to 75%, `1620` (ACADL) to 50%, and `244` (CYB5R3) to 25%. For ICGC that is **813, 610, 407, and 204** matches. The counts are the same in every tier, because the 10 and 100 tiers are subsets of the 1,000 tier and always include these variants. The manifest lists them as `expected_hits_per_tier`.
3. **Indexing.** The Cloud Healthcare API indexes imported resources for search asynchronously. A query run right after an import can return fewer matches; repeat it before treating a lower count as an error.

`benchmark.py` checks both. It times the import, compares its success count with the manifest, and pages through every query result:

```bash
store="--project $GOOGLE_PROJECT --location $LOCATION --dataset-id $DATASET_ID --fhir-store $FHIR_STORE_ID"
python3 benchmark.py import $store --gcs-uri "$prefix/$observation" --dataset "$dataset" --tier "$tier"
python3 benchmark.py queries $store --dataset "$dataset" --tier "$tier"
```

To check one query by hand:

```bash
fhir_base="https://healthcare.googleapis.com/v1/projects/${GOOGLE_PROJECT}/locations/${LOCATION}/datasets/${DATASET_ID}/fhirStores/${FHIR_STORE_ID}/fhir"

curl --fail --silent --show-error --get "$fhir_base/Observation" \
  --header "Authorization: Bearer $(gcloud auth print-access-token)" \
  --data-urlencode '_tag=http://fhir-aggregator.org/fhir/CodeSystem/benchmark|synthetic-genomics' \
  --data-urlencode 'component-code-value-concept=http://loinc.org|81252-9$http://www.ncbi.nlm.nih.gov/clinvar|797' \
  --data-urlencode '_count=1000'
```

Count the returned matches and follow every Bundle `next` link, then compare with `expected_hits_per_tier` in the [root manifest](Observation-synthetic-manifest.yaml). Do not use `Bundle.total` as the count: the Cloud Healthcare API can return an estimate, also with `_total=accurate`. [Google Cloud FHIR search documentation](https://docs.cloud.google.com/healthcare-api/docs/how-tos/fhir-advanced-search)
