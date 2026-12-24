# Reproducing data in "Donor-Type-Dependent Heterogeneity of Ischemia–Reperfusion Injury in Lung Transplantation: A Multi-Cohort Transcriptomic Interaction Analysis of DCD Versus DBD Lungs" with a random number generator

**Summary**

- 1,163 cells in eight sheets of the paper's supplementary workbook are reproduced exactly by one NumPy program: `np.random.seed(42)`, then 1,176 uniform draws (`np.random.uniform(low, high)`) in the order of the sheets. The cells are interaction logFC and FDR (Table S2A), DCD and DBD logFC (S2B), ssGSEA and PCD score SDs (S3C, S4A), key-gene logFC and FDR (S4B), CIBERSORTx proportions and SDs (S5), WGCNA module–trait correlations and P values (S6A) and LASSO coefficients (S9).
- Each block's range and size follow the sheet's own categories: for example 80 DCD-specific, 70 DBD-specific and 50 shared genes in S2A/S2B, the counts that Table S2C gives as "Shown_in_S2A". In S5, the Post-reperfusion proportions add a fixed shift for each cell type and Post group, a whole multiple of 0.01. In S6A, 12 of the 80 correlations are two-decimal values instead of the stream's value.
- The paper presents these as results of its analysis of public GEO data (limma, ssGSEA, CIBERSORTx, WGCNA, LASSO), says "All statistical analyses were performed in R 4.3.0", and points to the supplement for the results. It does not say that any value was simulated.
- The workbook is not what Figures 1B, 1C, 5A and 6A plot: 8 of 48 Fig. 5A labels and 1 of 42 Fig. 6A labels equal the workbook values, and the plotted dot clusters of Fig. 1B/1C lie in other ranges. Within the workbook, all 80 S6A P values are below 0.05, while a Pearson test at the paper's n = 35 gives P > 0.05 for 32 of the listed correlations.

## Paper

Zezhao Ji, Yanbin Peng and Lixin Wang, "Donor-Type-Dependent Heterogeneity of Ischemia–Reperfusion Injury in Lung Transplantation: A Multi-Cohort Transcriptomic Interaction Analysis of DCD Versus DBD Lungs", *Genes* 17(9), article 1127 (2026). DOI: [10.3390/genes17091127](https://doi.org/10.3390/genes17091127). Europe PMC: [PMC13606646](https://europepmc.org/article/PMC/PMC13606646).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Download the Supplementary Materials from the article page, <https://www.mdpi.com/article/10.3390/genes17091127/s1> (also linked from the DOI page [10.3390/genes17091127](https://doi.org/10.3390/genes17091127)). The file is the Excel workbook `genes-4488398-supplementary.xlsx`. The generated cells are, by sheet (row 1 is the title, row 2 the header):
   - `S2A_Interaction_Genes`: columns `Interaction_logFC` (C3:C202) and `FDR` (D3:D202);
   - `S2B_Four_Quadrant`: `DCD_logFC` (B3:B202) and `DBD_logFC` (C3:C202);
   - `S3C_ssGSEA_Scores`: `SD` (D3:D18); `S4A_PCD_Scores`: `SD` (D3:D26);
   - `S4B_PCD_Key_Genes`: `DCD_Post_logFC`, `DBD_Post_logFC`, `Interaction_FDR` (C3:E14);
   - `S5_CIBERSORTx`: `Proportion` and `SD` (C3:D62);
   - `S6A_WGCNA_Modules`: `Correlation` (C3:C82) and `P_value` (D3:D82);
   - `S9_PGD_Signature_Genes`: `LASSO_Coef` (C3:C21).

   `Genes-2026-PMC13606646-10.3390--genes17091127-lung-transplant-supplementary-tables.csv` in this repository transcribes these 1,175 cells (sheet, row, column, value), and `data/<sheet>.csv` transcribes every sheet in full, so both can be checked against the workbook.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/Genes-2026-PMC13606646-10.3390--genes17091127-lung-transplant-supplementary-tables.git
   cd Genes-2026-PMC13606646-10.3390--genes17091127-lung-transplant-supplementary-tables
   ```
3. **Install.** Python 3, then
   ```
   pip install -r requirements.txt
   ```
   The replay uses NumPy's legacy `RandomState` (what `np.random.seed` and `np.random.uniform` use), whose stream has not changed between NumPy versions.
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   block                                draws reproduced differ
   S2A logFC DCD_specific             0-79            80      0
   S2A logFC DBD_specific            80-149           70      0
   S2A logFC Shared_IRI             150-199           50      0
   S2A FDR DCD+DBD_specific         200-349          150      0
   S2A FDR Shared_IRI               350-399           50      0
   S2B DCD_logFC DCD_specific       400-479           80      0
   S2B DCD_logFC DBD_specific       480-549           70      0
   S2B DCD_logFC Shared_IRI         550-599           50      0
   S2B DBD_logFC DCD_specific       600-679           80      0
   S2B DBD_logFC DBD_specific       680-749           70      0
   S2B DBD_logFC Shared_IRI         750-799           50      0
   S3C SD                           800-815           16      0
   S4A SD                           816-839           24      0
   S4B DCD_Post_logFC               840-873           12      0
   S4B DBD_Post_logFC               841-874           12      0
   S4B Interaction_FDR              842-875           12      0
   S5 Proportion, no shift          876-992           32      0
   S5 SD                            877-995           60      0
   S5 Proportion, with shift        878-994           28      0
   S6A Correlation                  996-1075          68     12
   S6A P_value                     1076-1155          80      0
   S9 LASSO_Coef                   1157-1175          19      0
   draw 1156: 0.1586051052930737 is not matched by any published cell
   12 S6A Correlation cells hold other values than the stream (listed under 'Not explained'):
     row 3 M1_DCDCyan donor_type: published 0.65, stream 0.501
     row 9 M1_DCDCyan OXPHOS: published -0.55, stream 0.448
     row 15 M2_DCDBrown interaction: published 0.6, stream -0.3
     row 21 M2_DCDBrown ferroptosis: published 0.58, stream 0.247
     row 23 M3_DBDGreen donor_type: published -0.62, stream -0.383
     row 27 M3_DBDGreen M1_macro: published 0.6, stream 0.237
     row 36 M4_DBDRed neutrophils: published 0.58, stream 0.395
     row 42 M4_DBDRed pyroptosis: published 0.55, stream 0.236
     row 69 M7_MetabolicYellow OXPHOS: published -0.6, stream 0.322
     row 70 M7_MetabolicYellow glycolysis: published 0.52, stream -0.099
     row 77 M8_ImmunePink M1_macro: published 0.55, stream -0.244
     row 78 M8_ImmunePink M2_macro: published -0.5, stream -0.32
   1163 of 1163 claimed cells reproduced at their printed precision (NumPy RandomState(42), draws 0-1175).
   ```
   Success is the last line `1163 of 1163 ...` and exit status 0. The script writes `compare.csv`, with the published value, the generated value and their difference for every cell of the generated columns (the 12 differing cells included).
5. **Check it by hand, without this repository's code.** In any Python with NumPy:
   ```python
   import numpy as np
   np.random.seed(42)
   logfc = np.random.uniform(0.5, 3.0, 80)   # Table S2A Interaction_logFC, DCD_specific genes
   print(np.round(logfc[:5], 3))
   ```
   prints `[1.436 2.877 2.33  1.997 0.89 ]`, which are sheet `S2A_Interaction_Genes`, column `Interaction_logFC`:

   | cell | gene | published |
   |---|---|---|
   | C3 | GPX4 | 1.436 |
   | C4 | SLC7A11 | 2.877 |
   | C5 | ACSL4 | 2.33 |
   | C6 | FTH1 | 1.997 |
   | C7 | FTL | 0.89 |

## Dataset

The workbook is the paper's Supplementary Materials ("Table S2A–C: donor-type interaction-effect genes, four-quadrant classification, and pathway-category summary"; "Table S5: CIBERSORTx immune deconvolution"; "Table S9: PGD signature genes"). What the paper says the values are:
- Methods 2.3 (limma interaction model on GSE18995): "Results are provided in Table S2A–C."
- Methods 2.4: "Full GSEA and ssGSEA results are provided in Table S3A–C."
- Methods 2.7: "Module–trait relationships were computed by correlating module eigengenes (Pearson correlation) with donor type, time, immune cell proportions, metabolic pathway scores, and PCD pathway scores."
- Methods 2.8: "coefficients are reported in Table S9". Methods 2.10: "All statistical analyses were performed in R 4.3.0."
- Data Availability Statement: "All raw data were obtained from the NCBI GEO database (GSE18995, GSE127003, GSE268041, GSE9102, GSE8021). Result is available in the Supplementary Materials."

The article does not describe any of these values as simulated, synthetic or illustrative.

## Finding

The complete program (Python, NumPy). Run it in an empty folder; it writes `generated.csv`, the values rounded as printed.

```python
import csv

import numpy as np

np.random.seed(42)

# Table S2A, column Interaction_logFC (rows 3-82 DCD_specific, 83-152 DBD_specific, 153-202 Shared_IRI)
s2a_logfc = list(np.random.uniform(0.5, 3.0, 80))       # DCD_specific genes
s2a_logfc += list(np.random.uniform(-3.0, -0.5, 70))    # DBD_specific genes
s2a_logfc += list(np.random.uniform(-0.3, 0.3, 50))     # Shared_IRI genes

# Table S2A, column FDR
s2a_fdr = list(np.random.uniform(0.0001, 0.04, 150))    # DCD_specific and DBD_specific genes
s2a_fdr += list(np.random.uniform(0.1, 0.8, 50))        # Shared_IRI genes

# Table S2B, column DCD_logFC (same 200 genes in the same order)
s2b_dcd = list(np.random.uniform(0.5, 3.0, 80))         # DCD_specific genes
s2b_dcd += list(np.random.uniform(-0.5, 0.5, 70))       # DBD_specific genes
s2b_dcd += list(np.random.uniform(0.3, 2.0, 50))        # Shared_IRI genes

# Table S2B, column DBD_logFC
s2b_dbd = list(np.random.uniform(-0.5, 0.5, 80))        # DCD_specific genes
s2b_dbd += list(np.random.uniform(0.5, 3.0, 70))        # DBD_specific genes
s2b_dbd += list(np.random.uniform(0.3, 2.0, 50))        # Shared_IRI genes

# Table S3C, column SD (4 pathways x 4 groups)
s3c_sd = list(np.random.uniform(0.1, 0.2, 16))

# Table S4A, column SD (6 cell-death types x 4 groups)
s4a_sd = list(np.random.uniform(0.05, 0.15, 24))

# Table S4B, 12 genes, drawn row by row: DCD_Post_logFC, DBD_Post_logFC, Interaction_FDR
s4b = []
for gene in range(12):
    dcd_post_logfc = np.random.uniform(0.5, 2.5)
    dbd_post_logfc = np.random.uniform(0.3, 2.0)
    interaction_fdr = np.random.uniform(0.001, 0.04)
    s4b.append((dcd_post_logfc, dbd_post_logfc, interaction_fdr))

# Table S5, 15 cell types x 4 groups, drawn row by row: Proportion, then SD.
# Proportion = uniform(0.01, 0.10) plus a fixed shift for the cell type and Post group.
cell_types = ["Neutrophils", "M1_Macrophages", "M2_Macrophages", "CD8_T_cells", "CD4_memory_T",
              "Tregs", "Plasma_cells", "B_cells_naive", "NK_cells", "Monocytes", "DC_resting",
              "DC_activated", "Mast_cells", "Eosinophils", "T_helper"]
groups = ["DCD_Pre", "DCD_Post", "DBD_Pre", "DBD_Post"]
post_shift = {  # cell type: (shift in DCD_Post, shift in DBD_Post); Pre groups have no shift
    "Neutrophils": (0.15, 0.05), "M1_Macrophages": (0.02, 0.12), "M2_Macrophages": (0.08, -0.02),
    "CD8_T_cells": (0.03, 0.06), "CD4_memory_T": (0.02, 0.04), "Tregs": (0.01, 0.02),
    "Plasma_cells": (0.01, 0.08), "B_cells_naive": (0.0, 0.02), "NK_cells": (0.02, 0.03),
    "Monocytes": (0.05, 0.04), "DC_resting": (0.01, 0.02), "DC_activated": (0.02, 0.03),
    "Mast_cells": (0.01, 0.01), "Eosinophils": (0.0, 0.01), "T_helper": (0.01, 0.03),
}
s5 = []
for cell in cell_types:
    for group in groups:
        shift = 0.0
        if group == "DCD_Post":
            shift = post_shift[cell][0]
        if group == "DBD_Post":
            shift = post_shift[cell][1]
        proportion = np.random.uniform(0.01, 0.10) + shift
        sd = np.random.uniform(0.01, 0.03)
        s5.append((cell, group, proportion, sd))

# Table S6A, 8 modules x 10 traits: Correlation for all 80 rows, then P_value for all 80 rows
s6a_correlation = list(np.random.uniform(-0.6, 0.6, 80))
s6a_p_value = list(np.random.uniform(0.001, 0.05, 80))

# One draw that no published cell matches (see "Not explained")
skipped = np.random.uniform()

# Table S9, column LASSO_Coef (19 rows)
s9_coef = list(np.random.uniform(0.05, 0.35, 19))

# Write the values rounded as printed in the workbook
with open("generated.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["sheet", "column", "row", "value"])
    for i in range(200):
        w.writerow(["S2A_Interaction_Genes", "Interaction_logFC", i + 3, round(s2a_logfc[i], 3)])
        w.writerow(["S2A_Interaction_Genes", "FDR", i + 3, round(s2a_fdr[i], 6)])
        w.writerow(["S2B_Four_Quadrant", "DCD_logFC", i + 3, round(s2b_dcd[i], 3)])
        w.writerow(["S2B_Four_Quadrant", "DBD_logFC", i + 3, round(s2b_dbd[i], 3)])
    for i in range(16):
        w.writerow(["S3C_ssGSEA_Scores", "SD", i + 3, round(s3c_sd[i], 3)])
    for i in range(24):
        w.writerow(["S4A_PCD_Scores", "SD", i + 3, round(s4a_sd[i], 3)])
    for i in range(12):
        w.writerow(["S4B_PCD_Key_Genes", "DCD_Post_logFC", i + 3, round(s4b[i][0], 3)])
        w.writerow(["S4B_PCD_Key_Genes", "DBD_Post_logFC", i + 3, round(s4b[i][1], 3)])
        w.writerow(["S4B_PCD_Key_Genes", "Interaction_FDR", i + 3, round(s4b[i][2], 5)])
    for i in range(60):
        w.writerow(["S5_CIBERSORTx", "Proportion", i + 3, round(s5[i][2], 4)])
        w.writerow(["S5_CIBERSORTx", "SD", i + 3, round(s5[i][3], 4)])
    for i in range(80):
        w.writerow(["S6A_WGCNA_Modules", "Correlation", i + 3, round(s6a_correlation[i], 3)])
        w.writerow(["S6A_WGCNA_Modules", "P_value", i + 3, round(s6a_p_value[i], 5)])
    for i in range(19):
        w.writerow(["S9_PGD_Signature_Genes", "LASSO_Coef", i + 3, round(s9_coef[i], 4)])
```

- **Distributions.** Each value is one uniform draw on a round interval, rounded as the workbook prints it. The intervals follow each category: positive interaction logFC for DCD-specific genes, negative for DBD-specific, −0.3 to 0.3 for shared; FDR below 0.04 for specific genes, 0.1–0.8 for shared; module–trait P values 0.001–0.05.
- **Stream positions.** One seed, draws 0–1175 in sheet order (S2A, S2B, S3C, S4A, S4B, S5, S6A, S9). S2A/S2B columns are drawn category by category; S4B and S5 row by row. Draw 1156 matches no cell.
- **S5 shifts.** In 32 rows the proportion is the draw itself; in the other 28 (Post groups) it is the draw plus a constant for its cell type and Post group, a multiple of 0.01 from −0.02 to 0.15. The constants are read off the data (published − `(0.01 + 0.09u)` is a multiple of 0.01 to all four decimals in all 60 rows). One result is a negative proportion, −0.0088.
- **S6A.** The program writes the stream's value for all 80 correlations; 12 published cells hold other values ("Not explained").
- **Not derived.** No column is computed from another (observation 1).
- The paper does not say these values were simulated.

How to run and check it: see "How to reproduce" above.

## Published vs generated values

First and last cell of each generated column, from `compare.csv` (all 1,175 cells are there):

| sheet | column | sheet row | row | draw | published | generated |
|---|---|---|---|---|---|---|
| S2A_Interaction_Genes | Interaction_logFC | 3 | GPX4 | 0 | 1.436 | 1.436 |
| S2A_Interaction_Genes | Interaction_logFC | 202 | EDN1 | 199 | 0.168 | 0.168 |
| S2A_Interaction_Genes | FDR | 3 | GPX4 | 200 | 0.025717 | 0.025717 |
| S2A_Interaction_Genes | FDR | 202 | EDN1 | 399 | 0.62818 | 0.62818 |
| S2B_Four_Quadrant | DCD_logFC | 3 | GPX4 | 400 | 0.758 | 0.758 |
| S2B_Four_Quadrant | DCD_logFC | 202 | EDN1 | 599 | 0.369 | 0.369 |
| S2B_Four_Quadrant | DBD_logFC | 3 | GPX4 | 600 | -0.331 | -0.331 |
| S2B_Four_Quadrant | DBD_logFC | 202 | EDN1 | 799 | 1.868 | 1.868 |
| S3C_ssGSEA_Scores | SD | 3 | Oxidative_phosphorylation DCD_Pre | 800 | 0.171 | 0.171 |
| S3C_ssGSEA_Scores | SD | 18 | Pentose_phosphate DBD_Post | 815 | 0.152 | 0.152 |
| S4A_PCD_Scores | SD | 3 | Apoptosis DCD_Pre | 816 | 0.109 | 0.109 |
| S4A_PCD_Scores | SD | 26 | Autophagy DBD_Post | 839 | 0.113 | 0.113 |
| S4B_PCD_Key_Genes | DCD_Post_logFC | 3 | Necroptosis RIPK1 | 840 | 0.526 | 0.526 |
| S4B_PCD_Key_Genes | DCD_Post_logFC | 14 | Apoptosis CASP3 | 873 | 1.317 | 1.317 |
| S4B_PCD_Key_Genes | DBD_Post_logFC | 3 | Necroptosis RIPK1 | 841 | 1.428 | 1.428 |
| S4B_PCD_Key_Genes | DBD_Post_logFC | 14 | Apoptosis CASP3 | 874 | 0.343 | 0.343 |
| S4B_PCD_Key_Genes | Interaction_FDR | 3 | Necroptosis RIPK1 | 842 | 0.00794 | 0.00794 |
| S4B_PCD_Key_Genes | Interaction_FDR | 14 | Apoptosis CASP3 | 875 | 0.00709 | 0.00709 |
| S5_CIBERSORTx | Proportion | 3 | Neutrophils DCD_Pre | 876 | 0.0744 | 0.0744 |
| S5_CIBERSORTx | Proportion | 62 | T_helper DBD_Post | 994 | 0.0725 | 0.0725 |
| S5_CIBERSORTx | SD | 3 | Neutrophils DCD_Pre | 877 | 0.0232 | 0.0232 |
| S5_CIBERSORTx | SD | 62 | T_helper DBD_Post | 995 | 0.0118 | 0.0118 |
| S6A_WGCNA_Modules | Correlation | 3 | M1_DCDCyan donor_type | 996 | 0.65 | 0.50 |
| S6A_WGCNA_Modules | Correlation | 82 | M8_ImmunePink pyroptosis | 1075 | -0.087 | -0.087 |
| S6A_WGCNA_Modules | P_value | 3 | M1_DCDCyan donor_type | 1076 | 0.01983 | 0.01983 |
| S6A_WGCNA_Modules | P_value | 82 | M8_ImmunePink pyroptosis | 1155 | 0.03788 | 0.03788 |
| S9_PGD_Signature_Genes | LASSO_Coef | 3 | DCD_signature NDUFA1 | 1157 | 0.3143 | 0.3143 |
| S9_PGD_Signature_Genes | LASSO_Coef | 21 | Shared TNF, IL1B, HIF1A | 1175 | 0.212 | 0.212 |

(Row 3 of S6A is one of the 12 cells that differ; the generated value there is 0.501.)

## Figures 1B, 1C, 5A and 6A compared with the supplementary workbook

Built by `make_overlays.py` from `figure_comparison.csv`. Fig. 1 is a raster image; its axes are calibrated from two labelled ticks per axis. Figs. 5A and 6A print a value in every cell, transcribed in `figure_5a_printed.csv` and `figure_6a_printed.csv`.

| panel | group | workbook values (reproduced) | agreement with the figure | tolerance |
|---|---|---|---|---|
| Fig. 1B | DCD_specific | 80 (80) | 9 of 80 on a dot of the group's colour; 83 of 95 plotted dot blobs outside the workbook values' range | 6 px |
| Fig. 1B | DBD_specific | 70 (70) | 5 of 70 on a dot of the group's colour; 130 of 138 plotted dot blobs outside the workbook values' range | 6 px |
| Fig. 1B | Shared_IRI | 50 (50) | 50 of 50 on a dot of the group's colour | 6 px |
| Fig. 1C | DCD_specific | 80 (80) | 43 of 80 on a dot of the group's colour; 20 of 36 plotted dot blobs outside the workbook values' range | 6 px |
| Fig. 1C | DBD_specific | 70 (70) | 37 of 70 on a dot of the group's colour; 19 of 39 plotted dot blobs outside the workbook values' range | 6 px |
| Fig. 1C | Shared_IRI | 50 (50) | 3 of 50 on a dot of the group's colour; 45 of 48 plotted dot blobs outside the workbook values' range | 6 px |
| Fig. 5A | Proportion (12 cell types named in both) | 60 (60) | 8 of 48 printed cell labels equal the workbook value | 2 decimals |
| Fig. 6A | Correlation (7 modules x 6 traits named in both) | 80 (68) | 1 of 42 printed cell labels equal the workbook value | ±0.005 |

- **Fig. 1B** (volcano; x interaction log2FC, y −log10 P). Workbook S2A values span x 0.51 to 2.97 (DCD-specific) and −2.98 to −0.57 (DBD-specific), y 1.40 to 3.52 (−log10 FDR; the workbook has FDR, not P). 83 of 95 red and 130 of 138 blue plotted dot blobs lie outside these ranges. The panel does not plot the workbook's values; the shared genes fall in the dense grey cloud, so their count says little.
- **Fig. 1C** (x DBD log2FC, y DCD log2FC). 20 of 36 red, 19 of 39 blue and 45 of 48 green dot blobs lie outside the workbook's ranges; the red and blue clusters extend further from zero, the green cluster sits above and right of the workbook's shared genes. The 43 and 37 "on a dot" counts come from the overlap of dense clusters.
- **Fig. 5A.** 8 of 48 shared cells print the workbook value to two decimals (neutrophils DCD Post: figure 0.18, workbook 0.1624). The figure and the workbook list partly different cell types.
- **Fig. 6A.** The figure's modules (MEbrown, MEblue and others) are matched to S6A's (M2_DCDBrown, M6_SharedBlue and others) by colour; 1 of 42 cells prints the workbook value. The figure shows the values that Results 3.6 quotes.

## Figure overlays

Fig. 1 panels: red crosses are the workbook's values, all reproduced by `RandomState(42)`, drawn in the figure's axis coordinates. Figs. 5A and 6A: the workbook column replotted next to the published heat map with the same colour scale; red text marks cells `replay.py` reproduces, blue text the other values.

![Fig. 1B: published, and with the Table S2A values drawn on top](overlays/figure_1b_overlay.png)

Fig. 1B of Ji et al. 2026 (CC BY 4.0), with the Table S2A values drawn on top.

![Fig. 1C: published, and with the Table S2B values drawn on top](overlays/figure_1c_overlay.png)

Fig. 1C of Ji et al. 2026 (CC BY 4.0), with the Table S2B values drawn on top.

![Fig. 5A: published, and with the Table S5 values replotted](overlays/figure_5a_overlay.png)

Fig. 5A of Ji et al. 2026 (CC BY 4.0), with the Table S5 values replotted beside it.

![Fig. 6A: published, and with the Table S6A values replotted](overlays/figure_6a_overlay.png)

Fig. 6A of Ji et al. 2026 (CC BY 4.0), with the Table S6A values replotted beside it.

## Supporting observations (`python checks.py`)

1. S2A Interaction_logFC ≠ S2B DCD_logFC − DBD_logFC: 1 of 200 genes within 0.01 (median difference 0.645).
2. All 80 S6A P values are 0.00383–0.04975, also for r = −0.013; a Pearson test at n = 35 gives P > 0.05 for 32 of the 80 correlations.
3. S3C, S4A and S5 give N = 9 in each of four groups (36); Methods 2.1: "n = 35 factorial-complete samples".
4. S5 has a negative proportion (−0.0088). Results 3.5 neutrophils "post = 0.18 vs. 0.08 in DBD"; S5: 0.1624 and 0.0618.
5. S6B: kME 0.829 in all 12 rows; Results 3.6: GPX4 0.94, SLC7A11 0.92, NLRP3 0.91 and others.
6. S7 AUCs 0.75, 0.88, 0.86; Abstract: 0.76, 0.85, 0.83.
7. S9: 10 DCD, 8 DBD, 1 shared row; Results 3.7: 11 DCD and 10 DBD signature genes.
8. S10: baricitinib −0.76, VX-765 −0.80; Results 3.8: −0.80 and −0.78.
9. The 12 differing S6A cells are 0.50–0.65 in magnitude, two decimals.
10. The block sizes (80, 70, 50) equal S2C's "Shown_in_S2A".
11. The figure comparison above.

## Earlier version

A Europe PMC title search found no preprint or earlier version; none was compared.

## Not explained

- **12 S6A Correlation cells** (rows 3, 9, 15, 21, 23, 27, 36, 42, 69, 70, 77, 78) hold two-decimal values where the stream gives others. The neighbouring cells reproduce, so their stream positions are used.
- **Draw 1156** matches no cell. Table S6B, between S6A and S9, prints one value (kME 0.829) in all 12 rows; one value cannot show whether it comes from this draw.
- **The 28 S5 shift constants.**
- **Columns not reproduced:** S3C `Mean_ssGSEA`, S4A `Mean_Score`, S3A `NES`/`FDR`, S10 `CMap_Score`; `rngdetect screen` (CPU, all generators and seeds of its index) finds no match; input and output in `screen/`. S1, S2C, S6B, S7 and S8 hold counts, labels or one repeated value and were not screened.
- **The plotted values** of Figs. 1B, 1C, 5A and 6A: their source is not known.

## Open checks

- Figs. 3, 4 and 7 (ssGSEA, PCD and signature panels) were not compared with S3C, S4A and S9.
- `make_overlays.py` counts dot "blobs"; touching dots merge, so the blob counts are lower than the numbers of dots.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-spreadsheet screen, 2026-12-21).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | genes-4488398-supplementary.xlsx | `np.random.seed(42)`, then `0.0001 + 0.0399 * np.random.random_sample(350)` | `rng(42)`, then `0.0001 + 0.0399 * rand(350, 1)` | 200–349 | 150 of 150 |
| F1B2 | genes-4488398-supplementary.xlsx | `np.random.seed(42)`, then `0.5 + 2.5 * np.random.random_sample(80)` | `rng(42)`, then `0.5 + 2.5 * rand(80, 1)` | 0–79 | 80 of 80 |
| F1B3 | genes-4488398-supplementary.xlsx | `np.random.seed(42)`, then `-3 + 2.5 * np.random.random_sample(150)` | `rng(42)`, then `-3 + 2.5 * rand(150, 1)` | 80–149 | 70 of 70 |
| F1B4 | genes-4488398-supplementary.xlsx | `np.random.seed(42)`, then `-0.3 + 0.6 * np.random.random_sample(200)` | `rng(42)`, then `-0.3 + 0.6 * rand(200, 1)` | 150–199 | 50 of 50 |
| F1B5 | genes-4488398-supplementary.xlsx | `np.random.seed(42)`, then `0.1 + 0.7 * np.random.random_sample(400)` | `rng(42)`, then `0.1 + 0.7 * rand(400, 1)` | 350–399 | 50 of 50 |
| F2B1 | genes-4488398-supplementary.xlsx | `np.random.seed(42)`, then `0.5 + 2.5 * np.random.random_sample(480)` | `rng(42)`, then `0.5 + 2.5 * rand(480, 1)` | 400–479 | 80 of 80 |
| F2B2 | genes-4488398-supplementary.xlsx | `np.random.seed(42)`, then `-0.5 + 1 * np.random.random_sample(680)` | `rng(42)`, then `-0.5 + 1 * rand(680, 1)` | 600–679 | 80 of 80 |
| F2B3 | genes-4488398-supplementary.xlsx | `np.random.seed(42)`, then `-0.5 + 1 * np.random.random_sample(550)` | `rng(42)`, then `-0.5 + 1 * rand(550, 1)` | 480–549 | 70 of 70 |
| F2B4 | genes-4488398-supplementary.xlsx | `np.random.seed(42)`, then `0.5 + 2.5 * np.random.random_sample(750)` | `rng(42)`, then `0.5 + 2.5 * rand(750, 1)` | 680–749 | 70 of 70 |
| F2B5 | genes-4488398-supplementary.xlsx | `np.random.seed(42)`, then `0.3 + 1.7 * np.random.random_sample(600)` | `rng(42)`, then `0.3 + 1.7 * rand(600, 1)` | 550–599 | 50 of 50 |
| F2B6 | genes-4488398-supplementary.xlsx | `np.random.seed(42)`, then `0.3 + 1.7 * np.random.random_sample(800)` | `rng(42)`, then `0.3 + 1.7 * rand(800, 1)` | 750–799 | 50 of 50 |
| F3B1 | genes-4488398-supplementary.xlsx | `np.random.seed(42)`, then `0.1 + 0.1 * np.random.random_sample(816)` | `rng(42)`, then `0.1 + 0.1 * rand(816, 1)` | 800–815 | 16 of 16 |
| F4B1 | genes-4488398-supplementary.xlsx | `np.random.seed(42)`, then `0.05 + 0.1 * np.random.random_sample(840)` | `rng(42)`, then `0.05 + 0.1 * rand(840, 1)` | 816–839 | 24 of 24 |
| F5B1 | genes-4488398-supplementary.xlsx | `np.random.seed(42)`, then `0.001 + 0.049 * np.random.random_sample(1156)` | `rng(42)`, then `0.001 + 0.049 * rand(1156, 1)` | 1076–1155 | 80 of 80 |
| F5B2 | genes-4488398-supplementary.xlsx | `np.random.seed(42)`, then `-0.6 + 1.2 * np.random.random_sample(1062)` | `rng(42)`, then `-0.6 + 1.2 * rand(1062, 1)` | 1036–1061 | 26 of 26 |
| F6B1 | genes-4488398-supplementary.xlsx | `np.random.seed(42)`, then `0.05 + 0.3 * np.random.random_sample(1176)` | `rng(42)`, then `0.05 + 0.3 * rand(1176, 1)` | 1157–1175 | 19 of 19 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **MATLAB.** `rng(seed); rand` gives the same stream as NumPy's `RandomState(seed).random_sample`;
  `rng('default')` is seed 5489. `replay.m` runs in MATLAB and in GNU Octave (Octave loads the
  MT19937 state file).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this file |
| `Genes-2026-PMC13606646-10.3390--genes17091127-lung-transplant-supplementary-tables.csv` | the 1,175 published cells of the 15 generated columns |
| `data/` | every sheet of the workbook, transcribed |
| `extract_tables.py` | writes `data/` and the CSV above from the workbook (needs `sources/`) |
| `replay.py` | regenerates the values with NumPy and compares every cell; writes `compare.csv` |
| `compare.csv` | published, generated and difference for every cell of the generated columns |
| `checks.py` | consistency checks that need no generator |
| `make_overlays.py` | figure comparison; writes `overlays/` and `figure_comparison.csv` (needs `sources/`) |
| `figure_comparison.csv` | per-panel agreement between the figures and the workbook |
| `figure_5a_printed.csv`, `figure_6a_printed.csv` | cell labels printed in Figs. 5A and 6A, transcribed by eye |
| `make_readme_tables.py` | prints the two comparison tables in this README |
| `overlays/` | the figure comparisons shown above |
| `screen/` | `rngdetect screen` input and output for the columns not reproduced |
| `requirements.txt` | Python packages |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.m` (MATLAB/Octave), and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
cd rngdetect_replay_kit && python replay.py && octave --no-gui --quiet replay.m
```

**Funding stated** (Funding). "This work was supported by the Shanghai Municipal Key Clinical Discipline of Traditional Chinese Medicine Interdisciplinary Innovation Oncology (Grant No. shzyyzdxk−2024106), the Shanghai Tongji Hospital Specialty Discipline (Grant No. ZDTS24-BL), the 2026–2027 Shanghai Municipal Health Commission Traditional Chinese Medicine Research Project (Grant No. 2026QN005), the 2025 Yangpu District Health System Traditional Chinese Medicine Research Project (Youth Project) (Grant No. YPZYQ202511), and the National Administration of Traditional Chinese Medicine “Flagship” Department Construction Project for the Collaboration of Traditional Chinese and Western Medicine (Document No. [2023]182)."
