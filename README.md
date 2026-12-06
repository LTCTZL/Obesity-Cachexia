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
| 8 | [08_Figure8.R](08_Figure8.R) | NicheNet ligand activity and target predictions, SCENIC regulon activity, and CellOracle and scTenifoldKnk virtual perturbation outputs. |

Set `OBESITY_CACHEXIA_DATA` to the directory containing the processed inputs, or place them under `data/`. Expected paths are specified in each script. The scripts construct individual panels from the processed files.


Figure 8 uses the archived ligand–receptor fold-change table and JUN perturbation results. Their paths can also be set through `OBESITY_CACHEXIA_LIGAND_LFC` and `OBESITY_CACHEXIA_JUN`, respectively. The Nfkb1 and Jun centered network panels use scTenifoldKnk networks. CellOracle contributes the target-gene response panel.
