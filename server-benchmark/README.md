# Server benchmark and bytes per variant

Measurements on the deployed FHIR Aggregator: how retrieval time grows with cohort size and specimen-hierarchy size, and how many bytes a somatic variant takes as FHIR compared with MAF and VCF. Everything here is read-only and uses open data. Only GET requests are sent to the public server.

| | |
|---|---|
| Server | `https://google-fhir.fhir-aggregator.org` (public proxy to the Google Cloud Healthcare API FHIR store) |
| Client | `fhir-aggregator-client` 0.3.0 (`fq`), GraphDefinition `research-study-part-of` |
| Measured | 2026-12-03, 20:07 to 22:01 UTC, from one client on a university network; cohort retrieval rerun 2026-12-04 with Medication added to the study resource types |
| Checks | every result compared with the exact expected count; all 41 cohort runs, 216 per-type searches and 108 specimen trees complete |

## Files

| File | What it is |
|---|---|
| `live_benchmark.py` | Runs the measurements (`select`, `cohort`, `specimens`); standard library only |
| `plan.json` | The 15 studies and 12 patients measured, with expected counts per resource type |
| `results.ndjson` | One JSON object per measurement (`kind`: `cohort_fq`, `cohort_type`, `tree`), 2026-12-03; tree patients are labelled P01 to P12 by tree size |
| `results_postfix.ndjson` | Cohort retrieval rerun, 2026-12-04 (`cohort_fq`, `cohort_type`) |
| `fig_performance.py` | Draws the manuscript Figure 6 (A: `results_postfix.ndjson`, B: `results.ndjson`, C and D: `one_line_compare_results.json`) |
| `table_baseline.py` | Writes Supplementary Table 2, `fq` against per-type searches, from `results_postfix.ndjson` |
| `plot_live.py` | Draws `figures/server_benchmark.pdf/.png` from `results.ndjson` |
| `one_line_compare.py` | Bytes per variant: open GDC MAF against the FHIR Observations for the same tumor |
| `one_line_compare_results.json` | Its output, per variant and summarised |
| `plot_variant_bytes.py` | Draws `figures/variant_bytes.pdf/.png` |
| `count_variant_bytes.py` | Same comparison against the controlled GDC VCF and MAF, for someone with dbGaP access (phs000178) |

## Run

```bash
pip install fhir-aggregator-client matplotlib        # fq and plotting; the scripts themselves need only Python 3.8+

python3 live_benchmark.py specimens --repeat 3
python3 live_benchmark.py cohort --repeat 3            # studies above 150,000 resources run once (--single-above)
python3 plot_live.py

python3 one_line_compare.py
python3 plot_variant_bytes.py

python3 fig_performance.py figures      # Figure 6
python3 table_baseline.py figures       # Supplementary Table 2
```

`plan.json` is included, so `select` is only needed to choose new studies. It reads the deployed NDJSON (set `FHIR_AGGREGATOR_DATA`, default `~/FHIR-AGGREGATOR-UPLOAD`) to compute exact expected counts. Set `FHIR_BASE` to measure another server.

## What is measured

**Cohort retrieval (`cohort`).** For 15 studies from 32 to 413,857 resources, chosen at roughly even steps on a log scale, two measurements per repeat:

1. `fq run research-study-part-of '/ResearchStudy?_id=<id>'`, timed end to end. This is how a user retrieves a study with the toolkit. The resources stored in `fq`'s SQLite database are counted by type and compared with the expected counts.
2. Each resource type's study search (`<Type>?part-of-study=ResearchStudy/<id>&_count=1000`, or `ResearchSubject?study=…`), paged to the end one request at a time, to show where the time goes.

Umbrella studies that contain a whole source (no `partOf`) are excluded, since they are containers rather than cohorts.

**Specimen hierarchy (`specimens`).** For 12 GDC patients with 4 to 154 specimens in a four-level tree (sample, portion, analyte, aliquot), the full tree is retrieved three ways and checked against the expected set:

| Strategy | Requests |
|---|---|
| One query by patient: `Specimen?subject=Patient/<id>` | 1 |
| One request per level: `Specimen?parent:Specimen=<id1>,<id2>,…` for all specimens of the level above | one per level (4 to 6) |
| One request per specimen: `Specimen?parent:Specimen=<id>` for each specimen (naive recursion) | one per specimen |

**Bytes per variant (`one_line_compare.py`).** One TCGA-CHOL tumor (TCGA-W7-A93O-01A, whole exome): the open masked MAF from GDC and the FHIR Observations served for the same patient, matched one to one on gene, transcript, reference allele and tumor allele (110 of 116 variants). Sizes are one line including its newline: a MAF row, and a FHIR Observation as minified NDJSON. VCF lines are constructed from each MAF row, because GDC VCFs are controlled access; they omit the annotation a GDC VCF carries in INFO and are lower bounds.

## Results

Cohort retrieval with `fq`, 2026-12-03 run (median of 3 runs; 1 run above 150,000 resources). Figure 6A and Supplementary Table 2 use the 2026-12-04 rerun in `results_postfix.ndjson`:

| Study | Source | Resources | Time |
|---|---|---:|---:|
| PDC000244 | CDA | 32 | 2.2 s |
| PDC000448 | CDA | 501 | 2.4 s |
| tcga_ucec | CDA | 3,989 | 10.8 s |
| TCGA-MESO | GDC | 16,055 | 15.0 s |
| TCGA-THCA | CDA | 31,294 | 27.9 s |
| REBC-THYR | GDC | 63,907 | 51.7 s |
| HTAPP | HTAN | 128,756 | 2.8 min |
| CPTAC-3 | GDC | 251,330 | 3.7 min |
| FM-AD | GDC | 413,857 | 5.9 min |

Below about 500 resources a study takes about 2 s. Above about 10,000 resources, time grows in proportion to size at roughly 1,100 resources per second. HTAPP is slower (about 760 per second) because its 43,766 Observations page at about 360 per second, against 700 to 1,100 per second for the other large result sets. The full list is in `results.ndjson`.

Specimen trees (median of 3 runs):

| Specimens | One query by patient | One request per level | One request per specimen |
|---:|---:|---:|---:|
| 4 | 0.49 s | 1.95 s | 1.74 s |
| 16 | 0.55 s | 1.77 s | 6.82 s |
| 48 | 0.55 s | 1.80 s | 20.6 s |
| 96 | 0.60 s | 1.85 s | 40.3 s |
| 154 | 0.67 s | 3.07 s | 66.0 s |

Bytes per variant (110 matched variants; mean, with median in brackets):

| Format | Bytes per variant | 3,000 variants | 153,000 variants (TCGA-CHOL, 51 × 3,000) |
|---|---:|---:|---:|
| FHIR Observation | 6,259 (6,285) | 18.8 MB | 958 MB |
| MAF line | 1,570 (1,381) | 4.7 MB | 240 MB |
| VCF line with GT:AD:DP, constructed | 68 (68) | 0.20 MB | 10.4 MB |
| VCF site line, constructed | 35 (34) | 0.11 MB | 5.4 MB |

## Notes

- **Counts come from paging, not `Bundle.total`.** The Cloud Healthcare API's `Bundle.total` is an estimate, also with `_total=accurate`.
- **Parent searches on the public proxy.** The proxy rejects `Specimen?parent=Specimen/<id>` with 400 and accepts `Specimen?parent:Specimen=<id>`, which is equivalent.
- **Retries.** The client retries network errors, 429 and 5xx with backoff. Across about 3,500 requests there were 2 retries. In one of them, a page of HTAPP's ServiceRequest search stalled until the 300 s timeout; that run (339 s, against 35 to 38 s for the other two repeats) is kept in `results.ndjson` and is outside the resource types drawn in the figure.
- **Variation.** Times depend on the network path and server load at the time of measurement; repeats differ by up to about 25% for the larger studies.
