---
title: "README"
author: "Catherine Wu"
date: "2026-11-10"
output: html_document
---

# Data and Code Availability

## Overview:

Using publicly available data (Bi et al., 2021), we show that within the myeloid cell cluster and in S100A8/S100A9 enriched cells, there is significant evidence that NR1H4, the gene that encodes FXR, expression differs between ICB Non-Responders and Responders.

## Data Source:

The single-cell RNA-seq dataset used in this analysis is from:

-   Bi, K., He, M. X., Bakouny, Z., Kanodia, A., Napolitano, S., Wu, J., Grimaldi, G., Braun, D. A., Cuoco, M. S., Mayorga, A., DelloStritto, L., Bouchard, G., Steinharter, J., Tewari, A. K., Vokes, N. I., Shannon, E., Sun, M., Park, J., Chang, S. L., McGregor, B. A., … Van Allen, E. M. (2021). Tumor and immune reprogramming during immunotherapy in advanced renal cell carcinoma. *Cancer cell, 39(5)*, 649–661.e5. <https://doi.org/10.1016/j.ccell.2021.02.015>

    -   PMID: 33711272

The single-cell count matrix and sample metadata should be obtained from the original public data repository associated with the publication:

-   <https://singlecell.broadinstitute.org/single_cell/study/SCP1288/tumor-and-immune-reprogramming-during-immunotherapy-in-advanced-renal-cell-carcinoma#study-summary>

## Analysis Workflow

| Script | Purpose | Input | Output |
|---|---|---|---|
| `01_Create_Seurat.R` | Create and preprocess the Seurat object and subcluster cells of interest | `10X_output/`, `Final_SCP_Metadata.txt` | `Patient_Meta_Information.txt`, `Bi_Seurat_TME.rds` (optional), `Bi_Seurat_Subset.rds` |
| `02_Expression_Table.R` | Extract NR1H4 expression at resolution 0.05 | `Bi_Seurat_Subset.rds` | `NR1H4_Expression_Res_0.05.txt` |
| `03_Plot_Gene_Expression.R` | Plot NR1H4 expression and ICB response and test significance | `NR1H4_Expression_Res_0.05.txt` | plots, statistical results |

## Analysis Software

#### System Programs:

-   R version 4.5.0

#### R Packages:

-   Seurat version 5.5.0
-   tidyverse version 2.0.0
-   harmony version 2.0.5
-   ggplot2 version 4.0.3
-   RColorBrewer 1.1.3
-   ggtext version 0.2.0
-   ggpubr version 1.0.0

## Key contacts:

- Further information and requests regarding this analysis should be directed to Paulo Rodriguez (Paulo.Rodriguez@moffitt.org) and Catherine Wu (Catherine.Wu@moffitt.org).
