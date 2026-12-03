# Import synthetic Observations into Google Cloud Healthcare API

Use the same Cloud Storage bulk import workflow as the submission project. The synthetic Observations are already FHIR R4. Expand the `.ndjson.gz` file to plain NDJSON for import with `contentStructure: RESOURCE`. The submission guide's `*.ndjson` wildcard skips files ending in `.ndjson.gz`. [Submission Google import guide](https://github.com/FHIR-Aggregator/submission/blob/main/Google-import.md) · [Cloud Healthcare API import reference](https://docs.cloud.google.com/healthcare-api/docs/reference/rest/v1/projects.locations.datasets.fhirStores/import)

## Stage and import one tier

Use a dedicated R4 benchmark store and a writable Cloud Storage bucket that the Healthcare Service Agent can read. Set the variables below for that destination. Run the commands from the workspace root. The example uses the ICGC tier with 10 Observations per specimen. The [README](README.md) explains how to generate another dataset or tier.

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
meta="scalability-example/fhir-aggregator-public/${dataset}/META"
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

Check that the Observation import operation reports the expected number of successes and zero failures. For this example the expected count is **8,130 Observations**, from 813 specimens. Then query a shared variant to check search indexing. The example below should return **813 matches** for ClinVar Variation ID `797` (APC) after indexing.

```bash
fhir_base="https://healthcare.googleapis.com/v1/projects/${GOOGLE_PROJECT}/locations/${LOCATION}/datasets/${DATASET_ID}/fhirStores/${FHIR_STORE_ID}/fhir"

curl --fail --silent --show-error --get "$fhir_base/Observation" \
  --header "Authorization: Bearer $(gcloud auth print-access-token)" \
  --data-urlencode '_tag=http://fhir-aggregator.org/fhir/CodeSystem/benchmark|synthetic-genomics' \
  --data-urlencode 'component-code-value-concept=http://loinc.org|81252-9$http://www.ncbi.nlm.nih.gov/clinvar|797' \
  --data-urlencode '_total=accurate' \
  --data-urlencode '_count=1'
```

Compare `Bundle.total` with `expected_hits_per_tier` in the [root manifest](Observation-synthetic-manifest.yaml). For a retrieval benchmark, follow all Bundle `next` links and count the returned matches. [Google Cloud FHIR search documentation](https://docs.cloud.google.com/healthcare-api/docs/how-tos/fhir-advanced-search)
