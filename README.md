# MPN endothelial mechanotransduction — analysis code and intermediate results

Analysis code and intermediate result tables for a secondary analysis of public single-cell and bulk RNA-seq datasets testing mechanotransduction gene-set and transcription-factor activity scores in myelofibrosis (MF) bone-marrow endothelial cells.

Manuscript: *Endothelial subtype-resolved mechanotransduction in primary myelofibrosis bone marrow: a sequencing-depth artifact dominates raw signals, with junction/barrier integrity and arteriolar Hippo-core as unresolved candidates* (in preparation; Thrombosis Research submission). Authors: Mingjing Wang, Yi Chen, Lv Yan, Richeng Quan, Xiaomei Hu (Xiyuan Hospital, China Academy of Chinese Medical Sciences).

## Data sources

All input data are public on GEO; no raw data are redistributed here.

| Role | Accession | Description |
|---|---|---|
| Discovery | GSE241825 | Human bone-marrow stromal scRNA-seq, 10x Genomics; 20 samples (9 MF, 7 labelled "Healthy" in GEO, 4 post-transplant); 2,110 endothelial cells |
| Validation 1 | GSE201398 | Human bone-marrow endothelial bulk RNA-seq, CML (5) vs normal (6) |
| Validation 2 | GSE228995 | Mouse MPL-W515L MF scRNA-seq, 22 samples (11 MPL, 11 GFP) |

## Repository layout

```
code/                         analysis and figure scripts (R and Python)
results/step1_endo_score/     cell-level scores, group tests, residualisation, subtype, VIPER, sample-level tables (TSV)
results/validation/           GSE201398 and GSE228995 validation tables (TSV)
results/replication/          endothelial recovery counts for GSE228995 (TSV)
```

Scripts were written for the authors' local working tree and contain absolute paths (e.g. `base <- ...`); adjust those paths (and the input file locations noted in the headers) to your environment before running. Input RDS objects for GSE228995 (~1.4 GB) and the downloaded GEO objects are not included.

**Multiplicity correction (v15n).** AUCell and UCell have identical ranks and p-values in this dataset (a constant score offset). They therefore contribute only once to each Benjamini–Hochberg family; UCell rows are retained in the result tables and inherit the corresponding AUCell FDR. Raw p-values and effect sizes are unchanged. `code/recalculate_fdr_v15n.R` documents the recalculation, and `results/v15n_fdr_changes.tsv` lists every adjusted value.

**Six-regulon correction (v15q).** Table 3 reports six distinct aREA regulon tests. The filtered core and proliferation sets contain none of the five mesenchymal genes removed by the filter, so they are identical to their full sets and are counted once in BH. `03e_viper_regulon_filtered.tsv` now contains those six unique rows; the per-cell table retains its legacy duplicate filtered columns for backward compatibility. `code/recalculate_table3_bh_v15q.R` documents the recalculation. Raw p-values and effect sizes are unchanged.

## Pipeline order

| Step | Script | Main outputs |
|---|---|---|
| Download GEO objects | `dl_geo.py`, `dl_geo_v2.py`, `dl_geo_v3.py` | local copies of GSE241825 / GSE201398 / GSE228995 |
| Endothelial extraction and scoring | `count_endothelium.R`, `01_endo_mechano_score.R` | `endo_scores.tsv`, `MF_vs_Control_test.tsv`, `MF_vs_Healthy_test.tsv`, `group_summary.tsv`, `specificity_meanexp.tsv` |
| Library-size drift and residualisation | `01b_drift_corrected_score.R` | `01_global_drift_endo.tsv`, `02_drift_corrected_cells.tsv`, `02_drift_corrected_scores.tsv` |
| VIPER aREA TF activity | `01c_viper_tf_activity.R`, `01d_viper_tf_activity.R`, `01e_viper_regulon_filtered.R` | `03_viper_tf_activity.tsv`, `03_viper_cells.tsv`, `03e_viper_*` |
| Endothelial subtype stratification | `01f_subtype_stratified.R`, `01g_subtype_stratified_resid.R`, `extract_umap.R` | `03f_subtype_stratified_*.tsv`, `umap_*.tsv` |
| Healthy-only sensitivity analysis | `01h_healthy_only_sensitivity.R` | `03g_healthy_only_sensitivity.tsv` |
| Annotation concordance | `01i_annotation_concordance.R` | `03h_annotation_concordance.tsv` |
| CML bulk validation (GSE201398) | `02a_gse201398_bulk_endo.R`, `02a2_gse201398_leave_one_out.R` | `results/validation/gse201398_*.tsv` |
| Mouse validation (GSE228995) | `02b_gse228995_mouse_endo.R` | `results/validation/gse228995_*.tsv`, `results/replication/endothelial_count.tsv` |
| Sample-level and mixed-effects re-analysis | `03a_extract_sample_map.R`, `03b_sample_level_analysis.R` | `sample_map_endo.tsv`, `04_sample_level_pseudobulk.tsv`, `04a_sample_level_tests.tsv`, `04b_mixed_model_tests.tsv`, `04c_subtype_sample_level_tests.tsv`, `04d_within_sample_residualization.tsv` |
| Sample-level depth check (Wilcoxon, LMM) | `verify_depth_v15l.R` | printed statistics; no table written |
| BH deduplication audit | `recalculate_fdr_v15n.R` | updated FDR columns; `results/v15n_fdr_changes.tsv` |
| Table 3 six-regulon BH | `recalculate_table3_bh_v15q.R` | updated `03e_viper_regulon_filtered.tsv` |
| Figures | `make_figs_1_4.py`, `make_fig1_fig2_fig4_v15n.py`, `make_fig3_v15j.py`, `make_fig5.py`, `06_fig_subtype_stratified.R` | main figures |

## Result tables mapped to the manuscript

- `step1_endo_score/MF_vs_Control_test.tsv` — cell-level MF vs pooled-control contrasts under GSVA (value-weighted), AUCell and UCell (median, delta, Cliff's delta, p, BH FDR). Table 2.
- `step1_endo_score/MF_vs_Healthy_test.tsv`, `03g_healthy_only_sensitivity.tsv` — sensitivity contrasts against the GEO "Healthy" stratum only.
- `step1_endo_score/group_summary.tsv` — per-group medians and Cliff's delta for Fig. 2.
- `step1_endo_score/01_global_drift_endo.tsv`, `02_drift_corrected_cells.tsv` — per-cell library size and raw/residualised scores (Fig. 4, §3.3).
- `step1_endo_score/03_viper_tf_activity.tsv`, `03e_viper_regulon_filtered.tsv` — VIPER aREA TEAD/TF activity (Table 3, Table 4); the latter contains the six distinct regulon tests used for Table 3.
- `step1_endo_score/03f_subtype_stratified_raw.tsv`, `03f_subtype_stratified_resid.tsv` — subtype-stratified raw and residualised scores (Table 5, Fig. 6).
- `step1_endo_score/03h_annotation_concordance.tsv` — agreement between deposited labels and marker score (§3.1).
- `step1_endo_score/04_sample_level_pseudobulk.tsv`, `04a_sample_level_tests.tsv`, `04b_mixed_model_tests.tsv`, `04c_subtype_sample_level_tests.tsv`, `04d_within_sample_residualization.tsv` — sample-level pseudobulk Wilcoxon tests, `lmer(score ~ group + (1|sample))` LRT, subtype sample-level tests and within-sample residualisation (Table S3, §3.9).
- `validation/gse201398_*.tsv` — CML bulk validation and leave-one-out sensitivity (§3.7.1, Fig. 5A, Table S2).
- `validation/gse228995_*.tsv`, `replication/endothelial_count.tsv` — mouse validation and endothelial recovery (§3.7.2, Fig. 5B, Table S2).

## Software

- R 4.5.2 with Seurat / SeuratObject (>= 5.0), GSVA, AUCell, UCell, lme4, data.table, dorothea, openxlsx, ggplot2, patchwork.
- VIPER activity: `decoupleR` v2.16.0 (VIPER) with DoRothEA v1.22.0 human regulon, plus a pure-R aREA implementation reproducing the same normalised enrichment statistic.
- Python 3 (pandas, numpy, scipy, matplotlib, seaborn, Pillow) for figure generation.

## Notes

- The mouse endothelial call used a top-quartile marker score and is liberal (56,075 of 118,411 cells); see manuscript Limitations.
- "Healthy" follows the GEO `condition` field and the `Disease Status` label `Rm_Normal` in the deposited Seurat object; the original data generators describe these seven samples as remission controls (treated for other haematological malignancies). See the manuscript for the exact wording.
- These files are provided as-is to document the analyses; please open an issue for questions.
