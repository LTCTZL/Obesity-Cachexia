# Obesity and cachexia

Code for Figures 1–8 of a comparative study of adipose tissue remodeling in obesity and cancer cachexia. The figure scripts use processed bulk and single-cell RNA-seq results. Public source datasets are available under GEO accessions GSE183239, GSE290937, GSE183288 and GSE176171. The processed cachexia single-cell data are available from the corresponding author upon reasonable request.

## FIGURES

| Figure | Script | Contents |
| --- | --- | --- |
| 1 | [01_Figure1.R](01_Figure1.R) | Bulk RNA-seq workflow, differential expression, RRHO2, cell-type signature enrichment and GSEA. |
| 2 | [02_Figure2.R](02_Figure2.R) | WGCNA module preservation, disease associations, functional enrichment, hub rewiring and overlap with RRHO2 quadrants. |
| 3 | [03_Figure3.R](03_Figure3.R) | Obesity adipose and myeloid UMAPs, marker expression, composition and Milo neighborhood results. |
| 4 | [04_Figure4.R](04_Figure4.R) | Cachexia adipose and myeloid UMAPs, marker expression, composition, observed-to-expected ratios and Milo neighborhood results. |
| 5 | [05_Figure5.py](05_Figure5.py) | Myeloid state and VISION scores, obesity-trained assignment, repeated cross-state similarity and polarization programs. |
| 6 | [06_Figure6.R](06_Figure6.R) | Trem2-positive macrophage differential expression and functional enrichment, Monocle2 trajectory, pseudotime-associated genes and program scores. |
| 7 | [07_Figure7.R](07_Figure7.R) | CellChat networks, pathway-level signaling roles, relative information flow, and TNF and CCL signaling and expression. |
| 8 | [08_Figure8.R](08_Figure8.R) | NicheNet ligand activity and target predictions (a–c), SCENIC regulon activity (d–f), and CellOracle and scTenifoldKnk perturbation results (g–l). |


### Run the panel scripts

Run the commands from the repository root. The scripts read processed inputs from `data/`, or from the directory specified by `OBESITY_CACHEXIA_DATA`. Use the layout below for the processed inputs supplied by the authors. Raw GEO downloads require the preprocessing and analysis described in the manuscript before they can be used here.

```sh
Rscript --vanilla 01_Figure1.R
Rscript --vanilla 08_Figure8.R
python 05_Figure5.py
```

Each command writes individual panel PDFs under `figures/figureN/`. An optional trailing argument sets the output root. Multi-plot panels use filenames such as `panel_A_count.pdf`. The scripts use Arial for figure text.

The scripts were tested with R 4.5.2 and Python 3.12. The Python packages are listed in [requirements.txt](requirements.txt). The R scripts use the following packages. `grid` is part of R.

| Figure | Direct R dependencies |
| --- | --- |
| 1–2 | data.table, ggplot2, patchwork, ggrepel (Figure 2) |
| 3 | Seurat, qs, dplyr, tidyr, readr, ggplot2, patchwork, scales |
| 4 | Seurat, dplyr, tidyr, ggplot2, patchwork, scales, miloR, SingleCellExperiment |
| 6 | monocle, Biobase, dplyr, tibble, readr, ggplot2, pheatmap |
| 7 | CellChat, ComplexHeatmap, ggplot2 |
| 8 | SCENIC, dplyr, tidyr, tibble, readr, ggplot2, igraph, ggraph |

Install `R.utils` if required by `data.table::fread()` for gzip-compressed tables. Use a CellChat package release compatible with the supplied RDS objects. The plotting scripts use Seurat v5 and Monocle 2 objects.

### Processed inputs

Place these files in the indicated subdirectories of the data root.

| Directory | Expected files |
| --- | --- |
| `figure1/` | `differential_expression_summary.tsv`, `rrho2_quadrant_summary.tsv`, `cell_type_marker_overlap.tsv`, `hallmark_reactome_gsea.tsv.gz`, `main_subcutaneous_GSE183239_scWAT_vs_GSE290937_iWAT_rrho2.tsv.gz`, `main_visceral_GSE183239_vWAT_vs_GSE290937_eWAT_rrho2.tsv.gz` |
| `figure2/` | `module_preservation.tsv`, `module_gene_set_enrichment.tsv`, `visceral_turquoise_hub_metrics.tsv`, `hub_class_summary.tsv`, `hub_class_enrichment.tsv`, `module_rrho2_overlap.tsv` |
| `figure3/` | `adipose.qs`, `myeloid.qs`, `milo_broad.tsv`, `milo_myeloid.tsv` |
| `figure4/` | `adipose.rds`, `myeloid.rds`, `milo.rds`, `milo_neighborhoods.csv` |
| `figure5/` | `obesity_specific_scores_by_cell.tsv`, `cachexia_specific_scores_by_cell.tsv`, `vision_obesity_specific_scores_by_cell.tsv`, `vision_cachexia_specific_scores_by_cell.tsv`, `elastic_net_mapping_assignment_fraction_long.tsv`, `panmyeloid_obese_train_cachexia_test_median_similarity.tsv`, `M1_M2_polarization_heatmap_summary.tsv` |
| `figure6/` | `trem2_mac_differential_expression.tsv`, `monocle2_trajectory.rds`, `pseudotime_signature_scores.tsv` |
| `figure7/` | `cellchat_cac.rds`, `cellchat_control_cac.rds` |
| `figure8/` | `nichenet_aspc.rds`, `ligand_receptor_fold_changes.tsv`, `aspc_aucell.csv`, `aspc_metadata.tsv`, `aspc_regulon_differential_activity.tsv`, `celloracle_nfkb_target_response.csv`, `sctenifold_nfkb_network.rds`, `sctenifold_nfkb_target_stability.csv`, `sctenifold_jun_network.rds`, `sctenifold_jun_run1.csv`, `sctenifold_jun_run2.csv`, `sctenifold_jun_run3.csv`, `celloracle_jun_target_response.csv` |

[Figure 6b display data](source_data/figure6b_displayed_terms.tsv) records the selected GO and KEGG terms, rounded −log₁₀(FDR) values and gene counts used in the archived plots. The available enrichment tables contain different numerical results, so this file preserves the values displayed in the archived panels.

In Figure 8, panel j shows the *Jun* knockout network, panel k shows the median scTenifoldKnk response across three runs, and panel l shows the CellOracle target-gene response.
