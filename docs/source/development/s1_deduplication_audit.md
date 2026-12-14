# Archive-wide Sentinel-1 deduplication audit

**Audit date:** 2026-12-14  
**Scope:** Sentinel-1 GRD; shared deduplication in `s1ard.search`  
**Development branch:** `feature/stacarchive`  
**Operational baseline:** `eb2cbe23c703e63891449c449c414e65ea3962c5`

## Executive summary

The shared Sentinel-1 deduplication implementation was evaluated against a frozen GeoParquet inventory of 3,791,907 GRD products from Sentinel-1A/B/C/D. The audit was undertaken to validate the centralization of deduplication in `STACArchive` and `STACParquetArchive`, identify scientific limitations, and establish a reusable benchmark for future development.

The operational GeoParquet implementation is the primary regression baseline: it was refined through operational processing, whereas the older STAC API implementation was no longer actively developed. Neither historical implementation constitutes scientific ground truth.

The shared algorithm agrees with the operational baseline on 99.900% of product selection decisions. All 1,950 products newly removed relative to that baseline have temporal replacement coverage within an exploratory 50 ms tolerance at the product-family level. One independent IW acquisition is recovered, nine products gain polarization channels, 1,820 selections change from medium to high resolution, and 21 change in the opposite direction. Configuration homogeneity improves in four datatake families.

The independent audit nevertheless identifies important scientific limitations: 1,492 superseded NRT products have no temporal replacement by retained regular products, and 20 removed regular products have no temporal replacement by any retained product of the same family. These limitations are inherited from the operational GeoParquet policy in the investigated snapshot, but the adoption of that policy in the STAC API backend changes its historical behavior. Configuration harmonization also removes legitimate alternative resolutions. The shared implementation takes approximately six times as long as the legacy GeoParquet filter in the archive-wide benchmark.

**Development decision:** retain the architectural scope of the current PR, explicitly document the changed behavior and known limitations, and address coverage-aware deduplication in a dedicated follow-up. This is not a declaration of scientific correctness. Final CI verification is separate.

## 1. Objectives and validation criteria

1. Inventory source metadata and independently parse product names.
2. Execute production deduplication across the complete snapshot.
3. Check selection and grouping invariants.
4. Quantify temporal coverage losses and configuration compatibility independently of the algorithm.
5. Compare against the operational legacy GeoParquet implementation and, secondarily, the historical STAC policy.
6. Preserve evidence and reproducible queries for future algorithm development.

Temporal coverage is the union of sensing-time intervals within a specified compatibility group. It is a useful necessary check, not proof of spatial, radiometric or scientific equivalence. The audit also distinguishes strict product deduplication (redundant processing versions) from configuration harmonization (selection between legitimate product representations).

## 2. Reproduction and provenance

The script is [`scripts/audit_s1_deduplication.py`](../../scripts/audit_s1_deduplication.py). Its tests are in [`tests/test_audit_s1_deduplication.py`](../../tests/test_audit_s1_deduplication.py). The shared implementation is in [`s1ard/search.py`](../../s1ard/search.py). The legacy stage was introduced in commit `16000f5718adc2ac3f9c63950639a48a426eae15` and its tests in `a622f74a48d9281852f55863ab9e94826eeec63f`.

From the repository checkout (use a new database path for the first command):

```bash
python scripts/audit_s1_deduplication.py sentinel-1-grd.parquet audit.duckdb

git fetch origin main
python scripts/audit_s1_deduplication.py \
    --legacy-ref eb2cbe23c703e63891449c449c414e65ea3962c5 \
    audit.duckdb

duckdb -readonly audit.duckdb
```

The original run named its output `audit.parquet`; it was a DuckDB database, not Parquet, and was subsequently renamed. No conversion was necessary. The source inventory need not be rebuilt to execute the legacy stage. Close other database sessions and back up the database before adding a selection. The legacy stage executes the actual historical static method from a trusted local Git revision, constructs independent legacy batches, and persists the selection transactionally. It refuses to overwrite an existing legacy selection.

### Database tables

| Table | Content |
|---|---|
| `audit_run` | Execution provenance, status, performance and counts |
| `input_files` | Source snapshot paths, file sizes, modification times and column types |
| `metadata` | Original projected catalog metadata and stable row identifiers |
| `product_metadata` | Independently parsed filenames and production grouping keys |
| `inventory` | Counts by platform, family, configuration, slicing regime and date source |
| `metadata_anomalies` | Row-level diagnostic findings |
| `product_batches` | Production batch assignments |
| `selection` | Shared algorithm retention decisions |
| `selection_legacy_parquet` | Historical GeoParquet retention decisions |

The original database and GeoParquet snapshot are not bundled with this report. Source paths and local account identifiers are intentionally omitted. `row_id` identifies a file and its original row position. Both executions preserve complete interacting groups rather than naively splitting by file or date. The production stage uses transitive connections between filename-derived and catalog-derived datatake identities; the legacy stage uses platform and catalog datatake alone.

### Recorded execution details

| Field | Shared | Legacy GeoParquet |
|---|---|---|
| Products examined | 3,791,907 | 3,791,907 |
| Batches | 38 | 38 |
| Target / largest batch | 100,000 / 100,000 | 100,000 / 100,000 |
| Largest interacting component / datatake | 76 | 76 |
| Algorithm runtime (s) | 1853.306916 | 308.978943 |
| Total runtime (s) | 1975.602415 | 384.458716 |
| Peak RSS (bytes) | 9,949,102,080 | 3,303,833,600 |
| Python | 3.14.7 | 3.14.7 |
| DuckDB | 2.0.1 | 2.0.1 |
| pandas | 3.0.6 | 3.0.6 |

The inventory stage took 67.029810 s. The shared run recorded NumPy 2.5.3, python-dateutil 2.9.0.post0 and pyroSAR `0.39.2.dev0+ga6a781be0.d20261001`.

- Shared algorithm file SHA-256: `044ea793b8f11d1972262a4a60cfcef3388d6d1964303f0ab01cd87eceab79fd` (entire imported `search.py`).
- Legacy function SHA-256: `b9758ea916925ebb764ea243156fc0eeec750519d8ae7afbc24986b6bbdf9f4c` (extracted method definition, not the entire module).
- Shared run `git_commit` was null; installed s1ard version was `2.13.2.dev17+ge8b5ee638.d20261001`. An editable installation can report stale version metadata. The imported source checksum is the available algorithm identifier; an exact source commit has not been independently established. Do not equate these two checksum scopes.

The historical GeoParquet method is executed with current dependency versions and stored row order. Its original sort and tie-breaking can depend on ordering, so exact tie winners need not reproduce a historical live invocation. No missing legacy selection records were reported.

## 3. Inventory and metadata consistency

| Platform | Products |
|---|---:|
| S1A | 2,422,756 |
| S1B | 984,107 |
| S1C | 283,564 |
| S1D | 101,480 |
| **Total** | **3,791,907** |

| Slicing regime | Original | Retained | Removed | Removal rate |
|---|---:|---:|---:|---:|
| Regular | 3,709,441 | 3,654,012 | 55,429 | 1.494% |
| NRT | 82,034 | 35,186 | 46,848 | 57.108% |
| Unsliced | 432 | 432 | 0 | 0% |
| Unknown | 0 | 0 | 0 | — |
| **Total** | **3,791,907** | **3,689,630** | **102,277** | **2.697%** |

The slicing regimes are operational classifications of catalog metadata: regular is positive integral slice number no greater than total slices, NRT is `(0, 0)`, and unsliced has both fields missing. The `(0, 0)` convention is not asserted to be a universal normative NRT marker in SAFE metadata.

All rows have processing dates. No unrecognized product names, family parser disagreements, invalid slicing values or platform, mode, product type, polarization or filename-time mismatches were reported by the implemented checks.

### 3.1 Datatake identifiers

The initial inventory reported 721,766 `frame_number` name mismatches. Every mismatch was explained by missing leading hexadecimal zeros (e.g. `0673D` versus `00673D`). Grouping by filename platform and datatake revealed zero datatakes with multiple catalog representations. These differences therefore do not interfere with datatake grouping in this snapshot. Normalize valid hexadecimal strings when comparing identifiers in future audit diagnostics. Explicit datatake search filters may still have a padding issue; search behavior was not validated here.

### 3.2 Absolute orbit

All 11,582 mismatches have catalog orbit minus filename orbit equal to +1: S1A 7,093; S1B 2,985; S1C 1,141; S1D 363. The filename convention refers to orbit at product start. The results are consistent with catalog orbit at stop for orbit-crossing products, but this hypothesis has not been verified against manifests. Catalog absolute orbit is not used in the current selection rule; fallback uses the filename orbit.

### 3.3 Missing slicing metadata

Exactly 432 products lack both slicing fields; all are retained. The audit found no unknown slicing regimes in this snapshot.

## 4. Independent coverage analysis

A removed product's interval is intersected with all eligible retained intervals, and the union of those intersections is calculated. Adjacent and overlapping intervals must not be double-counted. The uncovered duration is the original interval duration minus that union. Acquisition timestamps are taken from the catalog at microsecond precision, not the filename's second-resolution timestamps.

Unless explicitly stated otherwise, compatibility means identical platform, catalog datatake and product family (platform, acquisition mode/swath, basic product type). This permits resolution and polarization differences. Stricter compatibility is evaluated separately. Durations reported below are summed **per product** and can double-count overlap between removed products. Unique lost time across the entire archive was not calculated; the proposed union-difference query (Query 26) was deliberately deferred.

### 4.1 NRT supersession

| Regular slices present in same family | Original NRT | Retained | Removed |
|---|---:|---:|---:|
| Yes | 46,748 | 0 | 46,748 |
| No | 35,286 | 35,186 | 100 |

The 100 NRT removals in groups without regular slicing are attributable to fallback deduplication. The unconditional NRT supersession rule accounts for the remaining 46,748 removals.

Coverage of these 46,748 superseded NRT products by retained regular products:

| Coverage | Products | Duration (s) | Uncovered duration (s) |
|---|---:|---:|---:|
| Fully covered | 2,904 | 59,896.636 | 0 |
| Partially covered | 42,352 | 1,083,007.762 | 1,137.702 |
| Not covered | 1,492 | 37,774.845 | 37,774.845 |

The mean uncovered duration of partially covered products is approximately 26.86 ms; this mean hides a highly skewed distribution. Of the 1,492 completely uncovered NRT products, none overlaps even a removed regular product in the original snapshot.

| Location relative to retained regular coverage | Products | Datatakes in category | Duration (s) |
|---|---:|---:|---:|
| Internal gap | 1,063 | 241 | 26,535.018 |
| Before | 380 | 110 | 9,942.719 |
| After | 49 | 7 | 1,297.107 |

Datatake counts in different categories are not necessarily additive. The incomplete regular coverage exists in the source snapshot, not as a consequence of regular deduplication for these cases. Suppressing NRT prevents these products from filling gaps.

### 4.2 Regular slice identity and actual coverage

Each of the 55,429 removed regular products has exactly one retained counterpart under the existing key `(platform, datatake, family, slice_number, total_slices)`.

| Interval relationship to counterpart | Same configuration | Different configuration |
|---|---:|---:|
| Identical | 10,245 | 78 |
| Fully covered (not identical) | 2,084 | 6,936 |
| Partially covered | 8,035 | 28,031 |
| Disjoint | 20 | 0 |
| **Total** | **20,384** | **35,045** |

The 20 disjoint cases occur in 13 datatakes. All 20 also have zero overlap with the union of **all** retained products of their family. They account for 448.534156 s of summed uncovered duration.

- S1B: twelve recurring Stripmap datatakes with two independent products having identical `1/1` slicing metadata. Starts differ by approximately 33 s; the gaps are approximately 6–7 s. Datatakes recur at 12-day / 175-orbit intervals.
- S1C: datatake `012E55` contains two complete eight-slice sequences with identical numbering and total count; their starts differ by approximately 647 s. Only two products of the first sequence and six of the second survive. Eight removed products account for 214.840696 s.

These observations support the hypothesis that separate acquisition or processing segments may reuse slice numbering. The `segmentStartTime` SAFE metadata field is a candidate for investigation; the original manifests have not been checked. The grouping key should identify candidates, not establish equivalence by itself.

### 4.3 Distribution of uncovered durations

| Uncovered duration | Removed regular (all retained family products) | Superseded NRT (retained regular products) |
|---|---:|---:|
| Fully covered | 19,343 | 2,904 |
| (0, 1] ms | 10,720 | 2,907 |
| (1, 10] ms | 24,453 | 39,362 |
| (10, 50] ms | 848 | 2 |
| (50, 100] ms | 0 | 0 |
| (100, 500] ms | 42 | 4 |
| (0.5, 1] s | 1 | 11 |
| (1, 5] s | 2 | 5 |
| >5 s, partially covered | 0 | 61 |
| Completely uncovered | 20 | 1,492 |
| **Total** | **55,429** | **46,748** |

Regular removed products have summed uncovered duration of 572.141 s. For superseded NRT the corresponding figure is 38,912.547 s (rounded source outputs). Among partially covered products in the 10–50 ms bucket, the maximum uncovered time is 21.761 ms for regular and 11.645 ms for NRT.

| Exploratory tolerance | Regular products flagged | Superseded NRT products flagged | Total |
|---|---:|---:|---:|
| 0 ms | 36,086 | 43,844 | 79,930 |
| 10 ms | 913 | 1,575 | 2,488 |
| 50 ms | 65 | 1,573 | 1,638 |

A product with no overlap is flagged regardless of tolerance. These are counts against the current retained selection, not simulated results of a revised algorithm. The 100 fallback removals are excluded from this table. The observed separation around 10–50 ms is useful for developing hypotheses, but no tolerance has been scientifically justified. Relate a future threshold to image timing, azimuth sampling and the position of missing intervals rather than simply adopting a global empirical threshold.

## 5. Configuration compatibility and harmonization

Of 35,045 regular products replaced by different configurations, 35,024 change resolution between EW GRDH and GRDM, and 21 change polarization at the same resolution. The latter are all replacements by a superset of channels (10 HV → HH+HV, 7 HH → HH+HV, 3 VH → VV+VH, 1 VV → VV+VH).

Four temporal compatibility policies were evaluated:

- Family: identical family, no extra constraint.
- Polarization: each covering product contains all required channels.
- Resolution and polarization: identical resolution and all required channels.
- Configuration: identical full 16-character configuration prefix.

| Regime | Policy | Fully covered | Covered within 50 ms | Partially uncovered >50 ms | Completely uncovered | Uncovered seconds |
|---|---|---:|---:|---:|---:|---:|
| NRT (all 46,848 removals) | Family | 2,964 | 45,275 | 81 | 1,492 | 38,912.548 |
| NRT | Polarization | 2,964 | 45,275 | 81 | 1,492 | 38,912.548 |
| NRT | Resolution and polarization | 2,964 | 45,274 | 81 | 1,493 | 38,958.096 |
| NRT | Configuration | 2,964 | 45,274 | 81 | 1,493 | 38,958.096 |
| Regular (55,429 removals) | Family | 19,343 | 55,364 | 45 | 20 | 572.141 |
| Regular | Polarization | 19,343 | 55,364 | 45 | 20 | 572.141 |
| Regular | Resolution and polarization | 12,340 | 20,340 | 45 | 35,044 | 2,048,222.615 |
| Regular | Configuration | 12,329 | 20,319 | 45 | 35,065 | 2,049,209.579 |

`Covered within 50 ms` includes `Fully covered`. The polarization policy requires the entire channel set in each covering product; it is not a general channel-by-channel union.

Alternative resolutions are legitimate products. Treating them as interchangeable is a harmonization decision for processing, not strict duplicate detection. The current policy achieves high homogeneity but intentionally preserves other configurations if the dominant configuration lacks a candidate slice identity.

| Initially heterogeneous families | Count | Legacy homogeneous | Shared homogeneous | Legacy success | Shared success |
|---|---:|---:|---:|---:|---:|
| Multiple resolutions | 12,596 | 12,574 | 12,578 | 99.825% | 99.857% |
| Multiple configurations | 12,606 | 12,580 | 12,584 | 99.794% | 99.825% |

Four datatake families become homogeneous that were heterogeneous under the legacy policy, with unchanged product counts. Eighteen families remain mixed-resolution and 22 remain mixed-configuration in the current selection.

## 6. Operational regression comparison: legacy GeoParquet

| Selection decision | Products |
|---|---:|
| Retained by both | 3,687,779 |
| Removed by both | 100,327 |
| Legacy only | 1,950 |
| Current only | 1,851 |
| **Total** | **3,791,907** |

Legacy retained 3,689,729 and removed 102,178. Current retained 3,689,630 and removed 102,277. There are 3,801 changed decisions (0.100%); 99 additional removals net.

| Direction | Regime | Products | Fully covered by other selection | Within 50 ms | Completely uncovered | Uncovered seconds | Maximum uncovered seconds |
|---|---|---:|---:|---:|---:|---:|---:|
| Current only | NRT | 1 | 0 | 0 | 1 | 24.616203 | 24.616203 |
| Current only | Regular | 1,850 | 535 | 1,850 | 0 | 3.796472 | 0.009744 |
| Legacy only | NRT | 100 | 60 | 100 | 0 | 0.001269 | 0.000317 |
| Legacy only | Regular | 1,850 | 347 | 1,850 | 0 | 7.941386 | 0.018014 |

No partially uncovered products exceed 50 ms in this comparison. All 46,748 NRT supersessions of the shared implementation also occur under the old GeoParquet policy. The legacy policy additionally removes one NRT product in a different family (`S1A_004823`, see Section 9). All 100 newly removed NRT products are covered within 0.317 ms by identical configurations.

All 1,850 changed regular selections are one-to-one replacements under the slice identity key. At identical configuration, all 1,850 in each direction are completely uncovered by the other algorithm; this is a change in configuration rather than a loss of family-level acquisition coverage.

| Legacy → current configuration change | Products |
|---|---:|
| GRDM → GRDH | 1,820 |
| GRDH → GRDM | 21 |
| Single → dual polarization (same resolution) | 9 |
| Unmatched | 0 |

No additional polarization loss is observed within the exploratory tolerance, while nine current-only products provide additional polarization coverage. The exact cause of each dominance change was not isolated; distinct-slice counting and deterministic tie-breaking may both contribute. The current algorithm is not guaranteed to always select higher resolution.

**Assessment:** no substantial new family-level temporal coverage losses relative to the operational baseline were detected in the full-snapshot comparison. This does not imply preservation of every resolution or exact configuration, nor correctness of the inherited policy.

## 7. Secondary historical comparison: STACArchive

The original STAC policy groups by full filename configuration and second-resolution start/stop, then selects the most recent catalog `created` timestamp (first in basename order for ties). It does not use slicing metadata. Its behavior was reconstructed in SQL using the frozen GeoParquet metadata, not executed against a historical STAC API response. Asset-path resolution, response order in ties, and backend metadata differences are not reproduced exactly.

| Slicing regime | Both removed | Current only | Legacy STAC only | Both retained |
|---|---:|---:|---:|---:|
| NRT | 1,937 | 4 | 44,911 | 35,182 |
| Regular | 8,785 | 14,123 | 46,644 | 3,639,889 |
| Unsliced | 0 | 0 | 0 | 432 |
| **Total** | **10,722** | **14,127** | **91,555** | **3,675,503** |

Legacy STAC retained 3,767,058 and removed 24,849. There are 105,682 changed decisions, with 77,428 additional removals net.

| Direction | Regime | Products | Fully covered | Within 50 ms | Partially uncovered >50 ms | Completely uncovered | Uncovered seconds |
|---|---|---:|---:|---:|---:|---:|---:|
| Current only | NRT | 4 | 3 | 4 | 0 | 0 | 0.000013 |
| Current only | Regular | 14,123 | 7,037 | 14,094 | 29 | 0 | 11.830633 |
| Legacy STAC only | NRT | 44,911 | 2,465 | 43,347 | 81 | 1,483 | 38,691.961617 |
| Legacy STAC only | Regular | 46,644 | 13,468 | 46,582 | 42 | 20 | 568.461579 |

There are 1,503 newly removed products with no temporal replacement and 123 with partial coverage losses greater than 50 ms relative to this historical reference. Summed uncovered time of legacy-only products is 39,260.423196 s; this is not a unique acquisition-time union or geographical area.

The historical STAC policy is not the primary merge criterion because it predates the operational slicing-aware policy. The differences are still real behavioral changes on the reconstructed snapshot and should be communicated to STAC users. In particular, default filtering can remove independent acquisition intervals; `filter_duplicates=False` avoids deduplication but does not bypass search constraints or other filters. A full historical STAC regression study and unique-union analysis were intentionally deferred.

## 8. Performance and limitations

The algorithm runtime is approximately 6.0 times higher for the shared implementation (about 2,046 products/s versus 12,273 products/s). Peak memory cannot be directly compared because the original run includes the inventory stage and the legacy stage does not. The benchmark does not measure live API latency or representative small queries. Parsing, timestamp normalization, and validation are plausible contributors but have not been profiled. Optimize after establishing the desired semantics, and benchmark identical workloads and dependencies.

Additional limitations:

- One GRD snapshot only; no empirical SLC/OCN validation here.
- No spatial footprint or radiometric validation; temporal and configuration overlap is insufficient to establish measurement equivalence.
- Dominance and supersession depend on query extent; full-snapshot results do not prove safety for restricted AOI/time searches.
- The 50 ms threshold is exploratory, not an accepted scientific requirement or an implemented tolerance.
- The original shared algorithm source commit remains unverified (checksum available).
- Changed-product comparisons do not substitute for independent interval-union comparisons across all compatibility groups.
- The report records supplied run and SQL outputs; the consolidated queries below have not been rerun against the original database during report preparation.

## 9. Real-world regression cases for follow-up

Preserve these cases in synthetic tests using the observed product identifiers and slicing metadata. Do not require access to original SAFE files for unit tests. Verify manifest details separately when available.

### Independent NRT family recovered by the shared algorithm

Datatake `004823`, S1A, 2014-12-18:

| Product ID | Slice / total |
|---|---|
| `S1A_EW_GRDM_1SDH_20141218T180535_20141218T180639_003777_004823_BB5F` | 1/3 |
| `S1A_EW_GRDM_1SDH_20141218T180639_20141218T180739_003777_004823_9AF9` | 2/3 |
| `S1A_EW_GRDM_1SDH_20141218T180739_20141218T180819_003777_004823_1747` | 3/3 |
| `S1A_IW_GRDH_1SSV_20141218T181834_20141218T181858_003777_004823_27CE` | 0/0 |

The legacy GeoParquet implementation discards the IW product despite its unrelated mode, polarization and acquisition time. The shared implementation keeps all four.

### Regular Stripmap collision

Datatake `023AAB`, S1B, both products `1/1`:

- Removed: `S1B_S2_GRDH_1SDH_20191113T153508_20191113T153524_018910_023AAB_CA98`
- Retained: `S1B_S2_GRDH_1SDH_20191113T153435_20191113T153501_018910_023AAB_FA0F`

Additional affected S1B datatakes: `02404D`, `024B69`, `025101`, `025C22`, `0261CF`, `026771`, `026D11`, `02729C`, `027823`, `027DAD`, `028338`.

### Regular collision between two eight-slice sequences

S1C `012E55`, 2026-09-18, orbit 009498, configuration `S1C_IW_GRDH_1SDV`. Product IDs can be reconstructed as `configuration_start_stop_009498_012E55_identifier` from the following table (start/stop have date prefix `20260918T`).

| Slice | First sequence start–stop | ID | Retained | Second sequence start–stop | ID | Retained |
|---:|---|---|---|---|---|---|
| 1 | 063335–063404 | FBC0 | No | 064422–064451 | F1C3 | Yes |
| 2 | 063404–063429 | 788B | No | 064451–064516 | C926 | Yes |
| 3 | 063429–063454 | 93B4 | Yes | 064516–064541 | CE5D | No |
| 4 | 063454–063519 | 9B45 | No | 064541–064606 | 7785 | Yes |
| 5 | 063519–063544 | BFED | No | 064606–064631 | EB64 | Yes |
| 6 | 063544–063609 | 4B30 | No | 064631–064656 | 9D76 | Yes |
| 7 | 063609–063634 | 1A1A | No | 064656–064721 | B011 | Yes |
| 8 | 063634–063658 | 6CB4 | Yes | 064721–064757 | A497 | No |

## 10. Follow-up development

- Separate candidate identification from duplicate verification; do not assume slice identity guarantees acquisition identity.
- Evaluate coverage-aware NRT supersession against the union of compatible regular coverage, including incomplete and restricted searches.
- Detect independent acquisition/processing segments and retain distinct intervals even when slice counts match.
- Establish physically justified temporal tolerances and investigate boundary versus internal gaps; avoid relying on mean uncovered duration.
- Distinguish strict deduplication from optional configuration harmonization, preserving useful operational behavior explicitly.
- Validate spatial footprints and measurement channel compatibility; consider SLC and other product types separately.
- Profile runtime and memory and optimize after semantics are stable.
- Reuse the frozen database with a separately named selection for each algorithm revision; retain provenance and original selections.
- Normalize hexadecimal identifiers in audit checks and investigate explicit datatake search filtering.

Reference for metadata interpretation: *Sentinel-1 Product Specification*, S1-RS-MDA-52-7441, issue/revision 3/16/3 (14 November 2025; internal sections may retain revision 3/16/2 headers), especially Level-1 slicing and product naming conventions (Sections 3.4 and 3.5 / Figure 3-7), and Level-1 product information and slice annotations (Chapter 6). Consult the original specification for normative field definitions; this report records empirical catalog behavior rather than asserting catalog conventions are normative.

## Appendix A. Reproducible SQL

These queries consolidate the interactive audit (Queries 1–25) into reusable diagnostics. They preserve the original comparison criteria for the observed snapshot; they are not a verbatim transcript. Run them in order in one DuckDB CLI session against the completed audit database (including Stage E1). They create only temporary views/tables and do not alter persistent audit results. Explicit UTC timestamp conversion is used to avoid implicit string comparisons. The consolidated queries were reviewed but have not been executed against the source database during report preparation.

### A.1. Setup and integrity

```sql
SET TimeZone = 'UTC';
.mode markdown
.timer on
```

The dot commands are CLI commands, not SQL; omit them when executing through Python.

```sql
SELECT * FROM audit_run ORDER BY key;
SELECT * FROM inventory ORDER BY category, products DESC, value;
SELECT field, issue, count(*) AS products
FROM metadata_anomalies GROUP BY ALL ORDER BY products DESC;

SELECT 'metadata' AS source, count(*) AS rows,
       count(DISTINCT row_id) AS unique_rows FROM metadata
UNION ALL
SELECT 'selection', count(*), count(DISTINCT row_id) FROM selection
UNION ALL
SELECT 'selection_legacy_parquet', count(*), count(DISTINCT row_id)
FROM selection_legacy_parquet;

SELECT count(*) AS missing_current
FROM metadata ANTI JOIN selection USING (row_id);
SELECT count(*) AS missing_legacy
FROM metadata ANTI JOIN selection_legacy_parquet USING (row_id);
```

All three counts and unique counts should be 3,791,907; both missing counts should be zero.

Construct a common view of the observed snapshot and the three selection policies. The historical STAC ranking reconstructs the legacy sort by basename and `created`; file/row order breaks remaining ties. The slicing CASE below is suitable for this verified snapshot, not a general replacement for production metadata validation (e.g. malformed strings, fractional numbers or booleans).

```sql
CREATE OR REPLACE TEMP VIEW audit_products AS
WITH legacy_stac AS (
    SELECT m.row_id,
           row_number() OVER (
               PARTITION BY p.configuration, p.name_start, p.name_stop
               ORDER BY CAST(m.created AS TIMESTAMPTZ) DESC,
                        regexp_extract(m.scene, '[^/]+$') ASC,
                        m.file_id, m.file_row_number
           ) = 1 AS retained_stac
    FROM metadata m JOIN product_metadata p USING (row_id)
)
SELECT m.row_id, m.scene, m.platform, m.frame_number,
       m.slice_number, m.total_slices, m.processing_date,
       p.product_id, p.family, p.configuration,
       p.name_resolution AS resolution,
       CASE p.name_polarization
           WHEN 'SH' THEN ['HH']
           WHEN 'SV' THEN ['VV']
           WHEN 'DH' THEN ['HH', 'HV']
           WHEN 'DV' THEN ['VV', 'VH']
           WHEN 'HH' THEN ['HH']
           WHEN 'HV' THEN ['HV']
           WHEN 'VV' THEN ['VV']
           WHEN 'VH' THEN ['VH']
       END AS channels,
       CAST(m.start_datetime AS TIMESTAMPTZ) AS t_start,
       CAST(m.end_datetime AS TIMESTAMPTZ) AS t_stop,
       CASE
           WHEN m.slice_number = 0 AND m.total_slices = 0 THEN 'nrt'
           WHEN m.slice_number IS NULL AND m.total_slices IS NULL THEN 'unsliced'
           WHEN m.slice_number > 0 AND m.slice_number <= m.total_slices THEN 'regular'
           ELSE 'unknown'
       END AS slicing_regime,
       s.retained AS retained_new,
       l.retained AS retained_parquet,
       h.retained_stac
FROM metadata m
JOIN product_metadata p USING (row_id)
JOIN selection s USING (row_id)
JOIN selection_legacy_parquet l USING (row_id)
JOIN legacy_stac h USING (row_id);
```

### A.2. Metadata discrepancy diagnosis (Queries 1–4)

```sql
-- Most common mismatched catalog/filename ID pairs.
SELECT m.platform, m.frame_number AS catalog_datatake,
       p.name_datatake AS filename_datatake, count(*) AS products
FROM metadata m
JOIN product_metadata p USING (row_id)
JOIN metadata_anomalies a USING (row_id)
WHERE a.field = 'frame_number' AND a.issue = 'name_mismatch'
GROUP BY ALL ORDER BY products DESC LIMIT 30;

-- Distinguish formatting differences from other mismatches.
WITH mismatches AS (
    SELECT upper(trim(CAST(m.frame_number AS VARCHAR))) AS catalog_id,
           p.name_datatake AS filename_id
    FROM metadata m
    JOIN product_metadata p USING (row_id)
    JOIN metadata_anomalies a USING (row_id)
    WHERE a.field = 'frame_number' AND a.issue = 'name_mismatch'
)
SELECT CASE
           WHEN regexp_full_match(catalog_id, '[0-9A-F]{1,6}')
                AND lpad(catalog_id, 6, '0') = filename_id
               THEN 'missing leading zeros'
           ELSE 'other mismatch'
       END AS explanation, count(*) AS products
FROM mismatches GROUP BY ALL ORDER BY products DESC;

-- Inconsistent representations of a single datatake (expected: zero rows).
SELECT p.name_sensor AS sensor, p.name_datatake AS datatake,
       count(DISTINCT m.frame_number) AS n_representations,
       list(DISTINCT m.frame_number ORDER BY m.frame_number) AS representations,
       count(*) AS products
FROM metadata m JOIN product_metadata p USING (row_id)
WHERE m.frame_number IS NOT NULL
GROUP BY ALL HAVING n_representations > 1
ORDER BY products DESC;

-- Distribution of orbit discrepancies.
SELECT m.platform,
       CAST(m.absolute_orbit AS BIGINT) - CAST(p.name_orbit AS BIGINT) AS orbit_difference,
       count(*) AS products
FROM metadata m
JOIN product_metadata p USING (row_id)
JOIN metadata_anomalies a USING (row_id)
WHERE a.field = 'absolute_orbit' AND a.issue = 'name_mismatch'
GROUP BY ALL ORDER BY products DESC;
```

### A.3. Removal counts and NRT supersession (Queries 5, 6, 17, 18)

```sql
SELECT slicing_regime, count(*) AS original,
       count(*) FILTER (WHERE retained_new) AS retained,
       count(*) FILTER (WHERE NOT retained_new) AS removed,
       round(100.0 * count(*) FILTER (WHERE NOT retained_new) / count(*), 3) AS removed_pct
FROM audit_products GROUP BY ALL ORDER BY original DESC;

CREATE OR REPLACE TEMP VIEW audit_regular_groups AS
SELECT DISTINCT platform, frame_number, family
FROM audit_products WHERE slicing_regime = 'regular';

SELECT CASE WHEN r.family IS NOT NULL THEN 'Regular slices available'
            ELSE 'No regular slices available' END AS category,
       count(*) AS original,
       count(*) FILTER (WHERE n.retained_new) AS retained,
       count(*) FILTER (WHERE NOT n.retained_new) AS removed
FROM audit_products n
LEFT JOIN audit_regular_groups r USING (platform, frame_number, family)
WHERE n.slicing_regime = 'nrt'
GROUP BY ALL ORDER BY category;

-- Legacy GeoParquet NRT comparison (actual Stage E1 selection).
SELECT retained_parquet AS retained_old, retained_new,
       count(*) AS products,
       count(DISTINCT (platform, frame_number)) AS datatakes
FROM audit_products WHERE slicing_regime = 'nrt'
GROUP BY ALL ORDER BY retained_old, retained_new;

-- Inspect the recovered NRT product's entire datatake.
WITH recovered AS (
    SELECT DISTINCT platform, frame_number
    FROM audit_products
    WHERE slicing_regime = 'nrt' AND retained_new AND NOT retained_parquet
)
SELECT p.product_id, p.slice_number, p.total_slices, p.processing_date,
       p.retained_parquet, p.retained_new,
       p.retained_new AND NOT p.retained_parquet AS recovered_product
FROM audit_products p JOIN recovered USING (platform, frame_number)
ORDER BY p.t_start, p.processing_date;
```

### A.4. Regular counterpart identity and configuration competition (Queries 10–12, 14)

```sql
CREATE OR REPLACE TEMP VIEW audit_regular_pairs AS
SELECT d.row_id, d.platform, d.frame_number, d.family,
       d.slice_number, d.total_slices,
       d.product_id AS removed_product, r.product_id AS retained_product,
       d.configuration AS removed_configuration,
       r.configuration AS retained_configuration,
       d.t_start AS removed_start, d.t_stop AS removed_stop,
       r.t_start AS retained_start, r.t_stop AS retained_stop,
       r.row_id AS winner_id,
       CASE
           WHEN r.row_id IS NULL THEN 'No retained counterpart'
           WHEN d.t_start = r.t_start AND d.t_stop = r.t_stop THEN 'Identical interval'
           WHEN d.t_stop <= r.t_start OR d.t_start >= r.t_stop THEN 'Disjoint intervals'
           WHEN d.t_start >= r.t_start AND d.t_stop <= r.t_stop THEN 'Fully covered'
           ELSE 'Partially covered'
       END AS interval_relation
FROM audit_products d
LEFT JOIN audit_products r
    ON d.platform = r.platform AND d.frame_number = r.frame_number
   AND d.family = r.family AND d.slice_number = r.slice_number
   AND d.total_slices = r.total_slices
   AND r.slicing_regime = 'regular' AND r.retained_new
WHERE d.slicing_regime = 'regular' AND NOT d.retained_new;

SELECT interval_relation,
       removed_configuration = retained_configuration AS same_configuration,
       count(*) AS products, count(DISTINCT row_id) AS unique_products,
       count(DISTINCT (platform, frame_number)) AS datatakes,
       round(max(abs(date_diff('microsecond', removed_start, retained_start))) / 1e6, 6) AS max_start_shift_s,
       round(max(abs(date_diff('microsecond', removed_stop, retained_stop))) / 1e6, 6) AS max_stop_shift_s
FROM audit_regular_pairs GROUP BY ALL ORDER BY products DESC;

-- Exact product pairs for the 20 slice-identity collisions.
SELECT frame_number AS datatake, slice_number, total_slices,
       removed_product, retained_product,
       date_diff('microsecond', removed_start, retained_start) / 1e6 AS start_shift_s,
       date_diff('microsecond', least(removed_stop, retained_stop),
                 greatest(removed_start, retained_start)) / 1e6 AS gap_s
FROM audit_regular_pairs WHERE interval_relation = 'Disjoint intervals'
ORDER BY platform, datatake, slice_number, total_slices;

-- Configuration transitions in the shared selection.
SELECT removed_configuration, retained_configuration, count(*) AS products,
       count(DISTINCT (platform, frame_number)) AS datatakes
FROM audit_regular_pairs
WHERE removed_configuration <> retained_configuration
GROUP BY ALL ORDER BY products DESC;
```

### A.5. Reusable interval-union coverage calculation (Queries 7, 9, 12, 13, 15, 20, 21, 25)

The temporary target table defines which products are examined and which selection covers them. The `nrt_supersession` analysis uses retained regular products only, matching the original NRT coverage query. `shared_removed` uses all retained products. The bidirectional comparison targets examine only changed decisions, against the entire opposite selection. Running all four compatibility policies is useful for further analyses; only family-level results were collected for the historical STAC comparison in this audit.

```sql
CREATE OR REPLACE TEMP TABLE audit_targets AS
SELECT p.*, 'nrt_supersession' AS analysis, 'Removed' AS direction,
       'new_regular' AS covering_selection
FROM audit_products p JOIN audit_regular_groups USING (platform, frame_number, family)
WHERE p.slicing_regime = 'nrt' AND NOT p.retained_new
UNION ALL
SELECT p.*, 'shared_removed', 'Removed', 'new'
FROM audit_products p WHERE NOT p.retained_new
UNION ALL
SELECT p.*, 'legacy_parquet',
       CASE WHEN p.retained_parquet THEN 'Legacy only' ELSE 'Current only' END,
       CASE WHEN p.retained_parquet THEN 'new' ELSE 'parquet' END
FROM audit_products p WHERE p.retained_parquet <> p.retained_new
UNION ALL
SELECT p.*, 'legacy_stac',
       CASE WHEN p.retained_stac THEN 'Legacy only' ELSE 'Current only' END,
       CASE WHEN p.retained_stac THEN 'new' ELSE 'stac' END
FROM audit_products p WHERE p.retained_stac <> p.retained_new;

CREATE OR REPLACE TEMP TABLE audit_coverage AS
WITH policies AS (
    SELECT * FROM (VALUES
        (1, 'Family'), (2, 'Polarization'),
        (3, 'Resolution and polarization'), (4, 'Configuration')
    ) AS q(policy_id, policy)
), targets AS (
    SELECT d.*, q.* FROM audit_targets d CROSS JOIN policies q
), overlapping_intervals AS (
    SELECT d.analysis, d.row_id, d.policy_id,
           greatest(d.t_start, r.t_start) AS t_start,
           least(d.t_stop, r.t_stop) AS t_stop
    FROM targets d JOIN audit_products r USING (platform, frame_number, family)
    WHERE CASE d.covering_selection
              WHEN 'new_regular' THEN r.retained_new AND r.slicing_regime = 'regular'
              WHEN 'new' THEN r.retained_new
              WHEN 'parquet' THEN r.retained_parquet
              WHEN 'stac' THEN r.retained_stac
          END
      AND d.t_stop > d.t_start AND r.t_stop > r.t_start
      AND d.t_start < r.t_stop AND d.t_stop > r.t_start
      AND CASE d.policy_id
              WHEN 1 THEN true
              WHEN 2 THEN list_has_all(r.channels, d.channels)
              WHEN 3 THEN list_has_all(r.channels, d.channels) AND r.resolution = d.resolution
              WHEN 4 THEN r.configuration = d.configuration
          END
), ordered AS (
    SELECT *, max(t_stop) OVER (
        PARTITION BY analysis, row_id, policy_id
        ORDER BY t_start, t_stop
        ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING
    ) AS previous_stop
    FROM overlapping_intervals
), coverage AS (
    SELECT analysis, row_id, policy_id,
           sum(greatest(0, date_diff('microsecond',
               greatest(t_start, coalesce(previous_stop, t_start)), t_stop))) AS covered_us
    FROM ordered GROUP BY ALL
), results AS (
    SELECT d.analysis, d.direction, d.row_id, d.platform, d.frame_number, d.family,
           d.product_id, d.slicing_regime, d.policy_id, d.policy,
           date_diff('microsecond', d.t_start, d.t_stop) AS duration_us,
           coalesce(c.covered_us, 0) AS covered_us
    FROM targets d LEFT JOIN coverage c USING (analysis, row_id, policy_id)
)
SELECT *, duration_us - covered_us AS uncovered_us
FROM results;
```

The running maximum of earlier interval ends ensures that nested and overlapping intervals contribute only their previously uncovered tails. Identical interval ties do not change the summed union. Invalid intervals are flagged separately rather than treated as covered.

```sql
-- General summary. Fully covered is included in covered_within_50ms.
SELECT analysis, direction, slicing_regime, policy, count(*) AS products,
       count(*) FILTER (WHERE duration_us IS NULL OR duration_us <= 0) AS invalid_intervals,
       count(*) FILTER (WHERE duration_us > 0 AND uncovered_us = 0) AS fully_covered,
       count(*) FILTER (WHERE duration_us > 0 AND covered_us > 0
                        AND uncovered_us <= 50000) AS covered_within_50ms,
       count(*) FILTER (WHERE covered_us > 0 AND uncovered_us > 50000) AS partially_uncovered,
       count(*) FILTER (WHERE duration_us > 0 AND covered_us = 0) AS completely_uncovered,
       round(sum(uncovered_us) FILTER (WHERE duration_us > 0) / 1e6, 6) AS uncovered_seconds,
       round(max(uncovered_us) FILTER (WHERE duration_us > 0) / 1e6, 6) AS max_uncovered_s
FROM audit_coverage
GROUP BY analysis, direction, slicing_regime, policy_id, policy
ORDER BY analysis, direction, slicing_regime, policy_id;

-- Duration distribution for regular removals and NRT supersession.
WITH bucketed AS (
    SELECT *, CASE
        WHEN duration_us IS NULL OR duration_us <= 0 THEN 0
        WHEN covered_us = 0 THEN 10
        WHEN uncovered_us = 0 THEN 1
        WHEN uncovered_us <= 1000 THEN 2
        WHEN uncovered_us <= 10000 THEN 3
        WHEN uncovered_us <= 50000 THEN 4
        WHEN uncovered_us <= 100000 THEN 5
        WHEN uncovered_us <= 500000 THEN 6
        WHEN uncovered_us <= 1000000 THEN 7
        WHEN uncovered_us <= 5000000 THEN 8
        ELSE 9 END AS bucket
    FROM audit_coverage
    WHERE policy_id = 1 AND (analysis = 'nrt_supersession'
          OR (analysis = 'shared_removed' AND slicing_regime = 'regular'))
)
SELECT analysis, slicing_regime,
       CASE bucket WHEN 0 THEN 'Invalid interval' WHEN 1 THEN 'Fully covered'
           WHEN 2 THEN '0-1 ms' WHEN 3 THEN '1-10 ms' WHEN 4 THEN '10-50 ms'
           WHEN 5 THEN '50-100 ms' WHEN 6 THEN '100-500 ms' WHEN 7 THEN '0.5-1 s'
           WHEN 8 THEN '1-5 s' WHEN 9 THEN '>5 s' WHEN 10 THEN 'Not covered'
       END AS coverage_status,
       count(*) AS products, count(DISTINCT (platform, frame_number)) AS datatakes,
       round(sum(duration_us) / 1e6, 6) AS duration_s,
       round(sum(uncovered_us) / 1e6, 6) AS total_uncovered_s,
       round(max(uncovered_us) / 1e6, 6) AS max_uncovered_s
FROM bucketed GROUP BY analysis, slicing_regime, bucket
ORDER BY analysis, bucket;

-- Check the actual coverage of the 20 disjoint regular pairs.
SELECT c.platform, c.frame_number AS datatake, count(*) AS removed_products,
       count(*) FILTER (WHERE c.covered_us = 0) AS completely_uncovered,
       sum(c.duration_us) / 1e6 AS duration_s,
       sum(c.covered_us) / 1e6 AS covered_s,
       sum(c.uncovered_us) / 1e6 AS uncovered_s
FROM audit_coverage c JOIN audit_regular_pairs p USING (row_id)
WHERE c.analysis = 'shared_removed' AND c.policy_id = 1
  AND p.interval_relation = 'Disjoint intervals'
GROUP BY ALL ORDER BY c.platform, datatake;
```

For exact original NRT supersession three-way coverage counts, query `audit_coverage` with `analysis = 'nrt_supersession' AND policy_id = 1`, grouping by `covered_us = 0`, `uncovered_us = 0` or partial coverage. The distribution query already provides the necessary durations and counts.

### A.6. Locate completely uncovered NRT products (Query 8)

```sql
WITH regular AS (
    SELECT * FROM audit_products WHERE slicing_regime = 'regular'
), bounds AS (
    SELECT platform, frame_number, family,
           min(t_start) AS regular_start, max(t_stop) AS regular_stop
    FROM regular WHERE retained_new GROUP BY ALL
), uncovered AS (
    SELECT p.*, b.regular_start, b.regular_stop
    FROM audit_products p
    JOIN bounds b USING (platform, frame_number, family)
    JOIN audit_coverage c USING (row_id)
    WHERE c.analysis = 'nrt_supersession' AND c.policy_id = 1
      AND c.duration_us > 0 AND c.covered_us = 0
), classified AS (
    SELECT *, CASE WHEN t_stop <= regular_start THEN 'Before regular coverage'
                   WHEN t_start >= regular_stop THEN 'After regular coverage'
                   ELSE 'Internal coverage gap' END AS location,
           EXISTS (
               SELECT 1 FROM regular r
               WHERE NOT r.retained_new AND r.platform = u.platform
                 AND r.frame_number = u.frame_number AND r.family = u.family
                 AND u.t_start < r.t_stop AND u.t_stop > r.t_start
           ) AS overlaps_removed_regular
    FROM uncovered u
)
SELECT location, overlaps_removed_regular, count(*) AS products,
       count(DISTINCT (platform, frame_number)) AS datatakes,
       round(sum(date_diff('microsecond', t_start, t_stop)) / 1e6, 3) AS duration_seconds
FROM classified GROUP BY ALL ORDER BY products DESC;
```

### A.7. Legacy comparisons and harmonization (Queries 16, 19, 22–24)

```sql
-- Four-way comparisons by slicing regime.
SELECT 'GeoParquet' AS baseline, slicing_regime,
       retained_parquet AS retained_old, retained_new, count(*) AS products
FROM audit_products GROUP BY ALL
UNION ALL
SELECT 'STAC', slicing_regime, retained_stac, retained_new, count(*)
FROM audit_products GROUP BY ALL
ORDER BY baseline, slicing_regime, retained_old, retained_new;

-- Pair changed regular selections across the operational baseline.
WITH old_only AS (
    SELECT * FROM audit_products
    WHERE slicing_regime = 'regular' AND retained_parquet AND NOT retained_new
), new_only AS (
    SELECT * FROM audit_products
    WHERE slicing_regime = 'regular' AND retained_new AND NOT retained_parquet
)
SELECT l.configuration AS legacy_configuration, c.configuration AS current_configuration,
       count(*) AS pairs, count(DISTINCT l.row_id) AS legacy_products,
       count(DISTINCT c.row_id) AS current_products,
       count(DISTINCT (coalesce(l.platform, c.platform),
                       coalesce(l.frame_number, c.frame_number))) AS datatakes
FROM old_only l FULL OUTER JOIN new_only c
    ON l.platform = c.platform AND l.frame_number = c.frame_number
   AND l.family = c.family AND l.slice_number = c.slice_number AND l.total_slices = c.total_slices
GROUP BY ALL ORDER BY pairs DESC;

-- Compare how many distinct configurations/resolutions remain per datatake family.
WITH datatake_groups AS (
    SELECT platform, frame_number, family,
           count(DISTINCT resolution) AS resolutions_before,
           count(DISTINCT resolution) FILTER (WHERE retained_parquet) AS resolutions_old,
           count(DISTINCT resolution) FILTER (WHERE retained_new) AS resolutions_new,
           count(DISTINCT configuration) AS configurations_before,
           count(DISTINCT configuration) FILTER (WHERE retained_parquet) AS configurations_old,
           count(DISTINCT configuration) FILTER (WHERE retained_new) AS configurations_new,
           count(*) AS original_products,
           count(*) FILTER (WHERE retained_parquet) AS products_old,
           count(*) FILTER (WHERE retained_new) AS products_new
    FROM audit_products WHERE slicing_regime = 'regular' GROUP BY ALL
)
SELECT resolutions_before, resolutions_old, resolutions_new,
       configurations_before, configurations_old, configurations_new,
       count(*) AS datatake_families, sum(original_products) AS original_products,
       sum(products_old) AS products_old, sum(products_new) AS products_new
FROM datatake_groups WHERE configurations_before > 1
GROUP BY ALL ORDER BY datatake_families DESC;
```

## Appendix B. Proposed future validation

For the next algorithm revision, add a separate selection table keyed by `row_id`, record the exact algorithm revision/checksum and parameters, and reuse the coverage queries with that selection. Independently validate the following before promoting a new default policy:

- Every retained row comes from the input; every input row has exactly one decision; no input mutation.
- Determinism under input permutations except explicitly documented exact ties; idempotence; equivalent metadata across backends.
- No unjustified complete or significant partial acquisition coverage losses relative to original compatible products.
- Exact union differences per datatake and compatibility key, using a sweep line over interval endpoints; this is distinct from sums of uncovered durations per removed product.
- Preservation of required polarization channels, explicit resolution policy, and spatial coverage for flagged cases.
- Restricted queries (AOI, date interval, partial datatake) as well as complete snapshots.
- Runtime and memory on identical workloads, with realistic small searches as well as full-archive runs.

No numerical acceptance criterion is prescribed here. In particular, the exploratory 50 ms tolerance must not silently become the production definition of a duplicate.
