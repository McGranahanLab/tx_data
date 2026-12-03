# tx_data — implementation progress

Session-safe log so any future session can pick up cleanly. Update as you go.

## Goal

Semantic data layer over `/Nemo` TRACERx cohort files: YAML catalog + Parquet
canonical store + synthetic `nemo_mock/` for local dev. Downstream projects
(currently `mut_essential_wgd`) consume via `import tx_data`.

## Design (locked)

- **Cohorts** (2026-10-27): two sequencing cohorts, `wes` (multi-region exome,
  Tx842 release `lungTx/Tx842/release/tracerx_842`) and `wgs` (whole genome,
  mostly `CN-CCF/wgs_resources`). `_sources.yml` `cohorts:` declares each root;
  every source entry and every `catalog/<table>.yml` carries `cohort:`
  (`wes` / `wgs` / `reference`). All tables so far are `wes`; hg19 tables are
  `reference`. The build manifest records `table_cohorts`. Genome builds:
  WES hg19 (moving to hg38 soon), WGS hg38. WGS tables are named `wgs_<table>`;
  WGS mocks come from `scripts/generate_mocks_wgs.py` (own seed, own
  `nemo_mock/_cohort_manifest_wgs.json`). First WGS table:
  `wgs_battenberg_inventory` (2026-10-27).
- **WGS tumour labels** (2026-10-27): WGS sources (inventory `PATIENT`, Battenberg
  folder names) label tumours as bare `LTX0001` (single tumour) or
  `LTX0002_tumour<n>`. Canonical WGS tables standardise to WES form via
  `tx_data.ids.wgs_tumour_id` (`LTX0001-Tumour1`) and keep the raw string as
  `wgs_tumour_label` for locating files.
- **WGS CN tables** (2026-10-27): `wgs_consensus_segments` (fractional sample-level
  CN from Battenberg `tree_input/`) and `wgs_clone_proportions` (ALPACA input
  cp_table). Both discover tumours from the built inventory; sample names in
  other sources are matched via `tx_data.wgs_samples.match_sample`.
  2026-10-28: segments come from the MSAI-adjusted consensus file (single-sample
  tumours: `_MSAI_NOT_adjusted_segments_tree_input.tsv`, flagged `msai_adjusted`), and
  `wgs_tree_clones` (ALPACA `tree_paths.json`) defines single-clone tumours
  (`n_clones_tree = 1`). Pending: remaining tree_input / alpaca input files.
- **WGS WGD pipeline inputs** (2026-11-17, Piotr): `wgs_conipher_mutations` (SCoutput.CLEAN +
  treeTable), `wgs_conipher_tree_edges` (default tree of allTrees.txt), `wgs_conipher_cluster_info`
  (clusterInfo, CCF QC columns), all from the CONIPHER run `2026_08_mean_max_absent/runs/
  cleaning_noisefloor_artefact/snv/<label>/` (alias `conipher_wgs`); `wgs_alpaca` and
  `wgs_alpaca_wgd_ratios` from `wgs_resources/alpaca/output/tumour_results/<label>/` (parquet,
  same format as WES). Mocks consistent with the WGS CN model (clusters = clones); ratio mock
  from the real ALPACA `calculate_wgd_ratios`. Read by darwins_analysis `WGD_WGS_pipeline`.
  The manual QC table is **not** a tx_data table: the WGS pipeline reads the WES file
  (`tracerx/_RELEASE/release_tx842/_aggregate/20250729_tx842_manual_qc_complete_post_refphase.tsv`,
  every WGS tumour is in the WES cohort) from its path; `nemo_mock/` has a minimal mock of it.
  **TODO:** give that mock the real file's full column set (today: patient, tumour_id,
  selected_solution, FINALIZED only).
- **Path resolution**: every root in `_sources.yml` is an absolute `/nemo/...`
  path, re-rooted under `tx_data.paths.nemo_root()` (`TX_NEMO_ROOT` env var,
  then `config/paths.yml` `nemo_root:`, default `nemo_mock/`). `nemo_mock/`
  mirrors `/nemo` 1:1, so WES, WGS and alt roots all mock the same way.
  `TX_DATA_ROOT` is retired and raises if set. `data_root()` still returns the
  WES release root.
- **Alt source roots**: `catalog/_sources.yml` `alt_source_roots:` map lets a
  table declare `source_root: <alias>` to live outside its cohort's main tree
  (used for AlphaMissense at `CN-CCF/alphamissense/…`).
- **Canonical IDs**:
  - `tumour_id` canonical form: `LTX0001-Tumour1` (matches wgd_calls).
  - `clone` canonical form: string `clone1`, `clone10` (matches wgd_calls).
  - Loaders coerce muttable's `LTX0001_tumour1` / `1.0` on import.
- **Grain rules** (see catalog per-table):
  - muttable: per (mutation × sample). Filter by `is_present`.
  - wgd_calls: per (tumour × clone). Filter by `status == 'resolved'`.
  - alphamissense: raw per (variant × transcript × sample); dedup to per variant.
  - clinical: per patient; loader unpivots two-lesion columns to per-tumour.

## Status

| Step | Status | Files |
|---|---|---|
| Catalog: muttable | ✅ | `catalog/muttable.yml` |
| Catalog: wgd_calls | ✅ | `catalog/wgd_calls.yml` |
| Catalog: alphamissense | ✅ | `catalog/alphamissense.yml` |
| Catalog: clinical | ✅ | `catalog/clinical.yml` |
| Sources registry | ✅ | `catalog/_sources.yml` |
| Path resolver | ✅ | `src/tx_data/paths.py` |
| Catalog loader | ✅ | `src/tx_data/catalog.py` |
| Sources loader | ✅ | `src/tx_data/sources.py` |
| Normalise helpers | ✅ | `src/tx_data/normalize.py` |
| Build: muttable | ✅ | `src/tx_data/builds/muttable.py` |
| Build: wgd_calls | ✅ | `src/tx_data/builds/wgd_calls.py` |
| Build: alphamissense | ✅ | `src/tx_data/builds/alphamissense.py` |
| Build: clinical | ✅ | `src/tx_data/builds/clinical.py` |
| Mock generator | ✅ | `scripts/generate_mocks.py` |
| Mock: PGDD outputs (WGD project) | ✅ mock only, no catalog/build yet | `scripts/generate_mock_pgdd.R`, `synthetic/pgdd/`, `nemo_mock/.../WGD/release_tx842/pgdd/` |
| Catalog + build + mock: alpaca_wgd_ratios (`alpaca wgd`) | ✅ mock; real path confirmed (Piotr 2026-11-09) | `catalog/alpaca_wgd_ratios.yml`, `src/tx_data/builds/alpaca_wgd_ratios.py`, `scripts/generate_mock_alpaca_wgd.py` |
| Catalog + build + mock: alpaca_corrected + alpaca_wgd_ratios_corrected (darwins_analysis `alpaca_post_hoc_correction`) | ✅ mock (no clone corrected with the placeholder wgd_calls); location passed at build time (`--source-dir` / `TX_ALPACA_CORRECTED_DIR`), nothing hardcoded (Piotr, 2026-11-13). TODO: realistic mocks (absent parents above parallel GDs, matching WGD calls) so the correction is exercised on the mock cohort | `catalog/alpaca_corrected.yml`, `catalog/alpaca_wgd_ratios_corrected.yml`, `src/tx_data/builds/alpaca_corrected.py`, `scripts/generate_mock_alpaca_corrected.py` |
| Catalog + build + mock: wgs_conipher_mutations, wgs_conipher_tree_edges, wgs_conipher_cluster_info, wgs_alpaca, wgs_alpaca_wgd_ratios (WGS WGD pipeline) | ✅ mock; paths from Piotr 2026-11-17 | `catalog/wgs_*.yml`, `src/tx_data/builds/wgs_*.py`, `scripts/generate_mocks_wgs.py`, `scripts/generate_mock_alpaca_wgd.py` |
| Trees: alpaca_trees (WES), wgs_alpaca_trees (WGS): tumour_id, child, parent from ALPACA input `tree_paths.json` (not CONIPHER: its alternative trees are resolved before ALPACA) | ✅ mock; WES location next to cp_table assumed, TO CONFIRM | `catalog/*alpaca_trees.yml`, `src/tx_data/builds/{_alpaca_tree,alpaca_trees,wgs_alpaca_trees}.py` |
| conipher_mutations, conipher_tree_edges, conipher_cluster_info (WES): SCoutput.CLEAN (`release_tx842/<patient>/mutation_clusters/tumour_<n>/`) + treeTable / allTrees / clusterInfo (`.../mutation_trees/tumour_<n>/`), alias `tx842_release`; R-style SAMPLE converted to the dash form. WES inputs of WGD_pipeline `config.wes.toml` | ✅ mock; paths from Piotr 2026-11-24 | `catalog/conipher_*.yml`, `src/tx_data/builds/{_wes_release_files,conipher_mutations,conipher_tree_edges,conipher_cluster_info}.py`, `scripts/generate_mocks_conipher_wes.py` |
| msai_segments (WES): ALPACA input `ALPACA/input/<tumour_id>/ALPACA_input_table.csv` (Refphase CN, already MSAI-corrected), segment split into chr/start/end, cn_major/minor = max/min(cpnA, cpnB). ALPACA/input and output are unsynchronised symlinks; build logs both targets | ✅ mock (clone mixture of the ALPACA output mock); real header to confirm | `catalog/msai_segments.yml`, `src/tx_data/builds/msai_segments.py`, `scripts/generate_mock_alpaca_input_wes.py` |
| alpaca_ci (WES, 2026-12-03): ALPACA input `<alpaca_wes_input>/<tumour_id>/ci_table.csv`, per-sample CI of phased allele CN per segment (lower/upper_CI_A/B, ci_value); sample in dash form as msai_segments; for the TX viewer Segment view | ✅ mock (observed CN ± 0.25); real header to confirm | `catalog/alpaca_ci.yml`, `src/tx_data/builds/alpaca_ci.py`, `scripts/generate_mock_alpaca_input_wes.py`, `tests/test_alpaca_ci.py` |
| alpaca_ci_modified_report (WES, 2026-12-03): ALPACA output `reports/ci_modified_report.csv` (cohort-wide; intervals widened to min_ci per tumour/segment/sample/allele); missing file → empty table; for the TX viewer Segment view | ✅ mock (5 rows); real header + 'always written?' to confirm | `catalog/alpaca_ci_modified_report.yml`, `src/tx_data/builds/alpaca_ci_modified_report.py`, `scripts/generate_mock_alpaca_input_wes.py`, `tests/test_alpaca_ci_modified_report.py` |
| alpaca_all_solutions + alpaca_elbow (WES, 2026-12-03): ALPACA output `all_solutions/<t>/all_solutions/{all_<t>.csv, <t>_elbow_table.csv}`: every candidate solution per segment × complexity, and the elbow (D score per complexity, selected complexity); for the TX viewer Segment view | ✅ mock (selected = alpaca output; one worse alternative); real header to confirm | `catalog/alpaca_all_solutions.yml`, `catalog/alpaca_elbow.yml`, `src/tx_data/builds/alpaca_all_solutions.py`, `scripts/generate_mock_alpaca_input_wes.py`, `tests/test_alpaca_all_solutions.py` |
| sample_clone_counts (WES), wgs_sample_clone_counts (WGS): per tumour n_samples, n_clones, single_sample / single_clone / category, from cp_table (clone_proportions), else CONIPHER; cohort_metadata gets computed *_tumours fields (count + ids). Single-sample / single-clone tumours can break multi-sample analyses (Piotr, 2026-11-25) | ✅ mock | `catalog/*sample_clone_counts.yml`, `src/tx_data/builds/sample_clone_counts.py`, `scripts/build_sample_clone_counts.py` |
| Per-tumour build issues (Piotr, 2026-11-26): per-tumour builders (WES release-tree + ALPACA input tables, clone_proportions, alpaca_wgd_ratios, all WGS per-tumour tables) skip a tumour with a missing / unreadable file instead of stopping, and record it (`skipped` / `partial` / `warning`, reason, path) in `data/_issues/<table>.tsv`; build_all combines them into `data/build_issues.tsv` and the build report | ✅ | `src/tx_data/builds/_base.py` (`Issues`), `scripts/build_all.py` |
| wgd_calls (WES) = step 05 wgd_calls.tsv of darwins_analysis WGD_pipeline config.wes.toml, same columns as wgs_wgd_calls (shared builder); location TX_WES_WGD_CALLS_DIR / --source-dir. Replaces the previous release table (Piotr, 2026-11-26: only ever generated via the pipeline) | ✅ mock = WES sandbox run | `catalog/wgd_calls.yml`, `src/tx_data/builds/wgd_calls.py` |
| wgs_alpaca_corrected + wgs_alpaca_wgd_ratios_corrected (WGS): the WGD_pipeline WGS correction in its own tables, so it does not overwrite the WES alpaca_corrected (Piotr, 2026-11-26); TX_WGS_ALPACA_CORRECTED_DIR / --source-dir | ✅ mock = WGS sandbox run | `catalog/wgs_alpaca_*corrected.yml`, `alpaca_corrected.build_wgs` |
| cohort_metadata (WES hg19, WGS hg38, assay, sources of trees / CN / WGD calls) | ✅ edit `references/cohorts/cohort_metadata.yml` | `catalog/cohort_metadata.yml`, `src/tx_data/builds/cohort_metadata.py` |
| chr_table_hg19, chr_table_hg38 (chr, len; 1-22, X, Y; UCSC chrom.sizes) | ✅ | `references/hg19/`, `references/hg38/`, `src/tx_data/builds/chr_table.py` |
| Catalog + build + mock: wgs_wgd_calls (WGD_WGS_pipeline step 05 output, all calls + quality_pass; location = build parameter `--source-dir` / `TX_WGS_WGD_CALLS_DIR`) | ✅ mock = the pipeline's sandbox run on the WGS mock (2026-11-19). WES `wgd_calls` stays the previous release table until a WES pipeline exists | `catalog/wgs_wgd_calls.yml`, `src/tx_data/builds/wgs_wgd_calls.py`, `nemo_mock/.../wgs_resources/WGD/WGD_WGS_pipeline/05_table/` |
| Mock: WES manual QC table (read by path by the WGS WGD pipeline, not a table) | ✅ minimal; TODO full column set | `nemo_mock/project/proj-tracerx-lung/tracerx/_RELEASE/release_tx842/_aggregate/` |
| WES ALPACA from the hg19 production run (Piotr, 2026-12-02): aliases `alpaca_wes_input` / `alpaca_wes_output` (`CN-CCF/tracerx800/hg19/alpaca_{input,output}/tx842/default_run`) instead of the `tracerx_842/ALPACA` release links; mocks moved to match. Coverage check: every CONIPHER tumour missing from a WES ALPACA table -> severity `missing` in the issues + report. `cohort_results/all_tumours_combined.csv` file name assumed, TO CONFIRM in the hg19 run. `alpaca_corrected` mock stays at `tracerx_842/ALPACA/output/post_hoc_corrected/` (location is a build parameter) | ✅ mock | `catalog/_sources.yml`, `src/tx_data/builds/alpaca_coverage.py`, `scripts/build_all.py` |
| alpaca_ccd_corrected (WES): ALPACA's clone copy number diversity per tumour on the corrected CN (+ ccd_original, ccd_delta) from the correction's `ccd_corrected.tsv` (darwins_analysis apc/ccd.py, port of ALPACA `calculate_ccd`; Piotr, 2026-12-02). Same location parameter as alpaca_corrected. WGS: `wgs_alpaca_ccd_corrected` (TX_WGS_ALPACA_CORRECTED_DIR, as wgs_alpaca_corrected) | ✅ mock | `catalog/{,wgs_}alpaca_ccd_corrected.yml`, `src/tx_data/builds/alpaca_ccd_corrected.py` |
| Tests | ✅ | `tests/test_pipeline.py` (6 passing) |

### PGDD / WGD notes (2026-11-06)

- (Until 2026-11-26) `wgd_calls` (`WGD_calls.tsv`) was a **made-up placeholder**; it is now the WGD_pipeline WES output. The WGD project
  will rebuild the integrated table from PGDD outputs + ALPACA.
- Real PGDD output: `/nemo/project/proj-tracerx-lung/tctProjects/lungTx/Tx842/release/tracerx_842/WGD/release_tx842/pgdd`.
  This is an **old run**. It will be regenerated with the new hg19 ALPACA
  results, then again once hg38 is available.
- Mock = the real `detect_par_gd()` (amf71/ParallelGDDetect `cb0437b`, bootstrap on)
  run on synthetic input. Needs R + data.table + jsonlite and `PGDD_SRC`.
  Scenario truth: `synthetic/pgdd/pgdd_mock_scenarios.json`.
- Mock deliberately includes WGD calls on clusters absent from the CONIPHER
  tree, multi-cluster events (`clusters = "3,6"`), and tumours with no tree.
- `tumour_id` = canonical `LTX0001-Tumour1` (as in real PGDD runs); `sample_id` =
  muttable `sample_name_hash`.
- `unstable_calls_*` files are for manual review of rejected calls only; never
  ingest them downstream.
- LTX0007 reproduces PGDD's `grepl` substring issue: parallel GDs on
  clusters 2 (R2) and 12 (R3) are merged into one event with `clusters = "2"`.

### ALPACA WGD ratios notes (2026-11-07)

- `alpaca_wgd_ratios` = ALPACA's per-tumour `wgd_ratio_scores.csv` (`alpaca wgd`,
  McGranahanLab/ALPACA-model `9d3c2f0`, `analysis.py::calculate_wgd_ratios`),
  concatenated to one row per (tumour × clone). ratio_X = segment-length-weighted
  mean of child CN / parent CN over segments with parent CN > 0; MRCA parent is
  `diploid` (1|1). Requested by Piotr.
- Release path CONFIRMED by Piotr 2026-11-09: `ALPACA/output/tumour_results/<tumour_id>/wgd_ratio_scores.csv`
  (an old, unused run had `tracerx800/output/tx842/snp_filt_0_cn_rec_FFT/tumour_results/<tumour>/`).
  Release run has the 12-column format and is consistent with `all_tumours_combined.csv`.
- Loader requires all 12 columns; older 4-column files are rejected.
- Downstream (Piotr 2026-11-09): the WGD analysis uses max(ratio_A, ratio_B) (after
  doubling, losses show in the minor allele; with phased data B is not always minor).
- Mock = the real `calculate_wgd_ratios` run on the mock ALPACA CN
  (`all_tumours_combined.csv`, split per tumour) + the manifest tree converted to
  `tree_paths.json` (temp files only). Needs the `alpaca` pixi env (pandas, scipy)
  and an ALPACA-model checkout:
  `ALPACA_SRC=/path/to/ALPACA-model pixi run -e alpaca mocks-alpaca-wgd`.
  Re-run after `pixi run mocks` if the ALPACA CN mock changes;
  `test_wgd_ratios_match_alpaca_cn` fails if it is stale.
- Mock caveat: the CN mock adds +1 per WGD (`1 + cumulative_gds`), so a second
  (sequential) WGD has a baseline ratio of 1.5, not 2 (LTX0006 clone3: ratio_total
  ≈ 1.2 after drift). Drift/LOH on the two large segments (chr10, chr11 ≈ 99% of
  the weight) can hide a doubling in ratio_A/B: LTX0005 clone5 ratio_A ≈ 1.0 but
  ratio_total ≈ 2.7; LTX0007 clone4 ratio_A ≈ 1.26, ratio_B ≈ 2.0.

## How to run (pixi)

```bash
cd projects/tx_data
pixi install       # once
pixi run mocks     # regenerate nemo_mock/
pixi run build     # → data/*.parquet
pixi run test      # 12 tests, ~0.6s
pixi run all       # all three, chained
```

Cluster / HPC: pixi works there too; for the final production run we'll wrap
this same env in an Apptainer container.

Mock cohort: 10 patients, 11 tumours. Covers every wgd_calls `class`
(no_wgd, clonal_wgd, mut_supported, ploidy_only), sub_class (single, parallel,
sequential), status (resolved, unresolved, needs_follow_up), a multi-tumour
patient (LTX0008), and a tumour with `number_of_gds_at_clone == 2` at MRCA.

WES mock consistency (2026-11-06, `tests/test_mock_consistency.py`):
- Tree clones = ALPACA's clones (cp_table / all_tumours_combined) = CONIPHER RDS
  rows = `clone_info.treeClones == TRUE`. Off-tree clusters (LTX0005 6,
  LTX0006 7, LTX0007 12) are in `clone_info` (`treeClones == FALSE`), the RDS
  `tree_removed_clusters` and the PGDD scenarios only. LTX0009/LTX0010 have no tree.
- One DNA hash per region (`generate_mocks.py::_region_hash`), shared by muttable,
  purity_ploidy, cp_table, CONIPHER RDS and PGDD. Kallisto (RNA) keeps its own.
- `clone_info` mock is generated (`generate_mocks.py::_write_clone_info`), not hand-written.
- Regenerate in order: `pixi run mocks`, then (R env with jsonlite + data.table)
  `Rscript scripts/generate_mock_conipher_trees.R` and
  `PGDD_SRC=... Rscript scripts/generate_mock_pgdd.R`; both read `_cohort_manifest.json`.
  Then `ALPACA_SRC=... pixi run -e alpaca mocks-alpaca-wgd` (ALPACA WGD ratios).

Legend: ✅ done · ⏳ in progress or todo.

## Layout to build

```
src/tx_data/
├── __init__.py
├── paths.py          # nemo_root(), nemo_path(), data_root() (WES)
├── catalog.py        # load_catalog(name) → dict; load_all() → dict[str,dict]
├── sources.py        # load_sources(); resolve_source(name); source_cohort(); cohort_root()
├── normalize.py      # canonical tumour_id / clone helpers
└── builds/
    ├── __init__.py
    ├── _base.py      # build_table() common runner
    ├── muttable.py
    ├── wgd_calls.py
    ├── alphamissense.py
    └── clinical.py

scripts/
├── build_muttable.py
├── build_wgd_calls.py
├── build_alphamissense.py
├── build_clinical.py
├── build_all.py
└── generate_mocks.py
```

## Resume playbook

1. Check this file's status table → find first `⏳` row.
2. Read the corresponding catalog YAML (`catalog/<name>.yml`) for column
   spec + normalisation rules + join keys.
3. Look at the previous build script for the pattern (same shape across
   tables: read source per _sources.yml → apply catalog columns + coercions
   → write Parquet to `data/<name>.parquet`).
4. Update this file's status row when done. Commit.

## Cross-references

- **Downstream project**: `../mut_essential_wgd/` (see its own PROGRESS.md).
- **Analysis plan**: `../mut_essential_wgd/notes/analysis_plan.md`.
- **Deferred items**: `../mut_essential_wgd/notes/TODO.md`.
