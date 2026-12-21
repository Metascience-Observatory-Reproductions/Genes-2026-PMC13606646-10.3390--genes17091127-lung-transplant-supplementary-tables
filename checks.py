"""Consistency checks on the supplementary workbook of Ji et al. 2026 that need no generator.

Reads the transcribed sheets in data/ and, if make_overlays.py has been run, figure_comparison.csv.
Numbers quoted from the article text are written next to the section they come from.
"""

import csv
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent


def sheet(name):
    with open(HERE / "data" / f"{name}.csv", encoding="utf-8") as f:
        return list(csv.DictReader(f))


S2A, S2B, S2C = sheet("S2A_Interaction_Genes"), sheet("S2B_Four_Quadrant"), sheet("S2C_Category_Summary")
S3C, S4A, S5 = sheet("S3C_ssGSEA_Scores"), sheet("S4A_PCD_Scores"), sheet("S5_CIBERSORTx")
S6A, S6B, S7 = sheet("S6A_WGCNA_Modules"), sheet("S6B_WGCNA_Hub_Genes"), sheet("S7_PGD_Model_Comparison")
S9, S10 = sheet("S9_PGD_Signature_Genes"), sheet("S10_CMap_Drug_Repurposing")
n_obs = 0


def obs(text):
    global n_obs
    n_obs += 1
    print(f"\n{n_obs}. {text}")


# 1 -----------------------------------------------------------------------------------------
assert [r["Gene"] for r in S2A] == [r["Gene"] for r in S2B]
inter = np.array([float(r["Interaction_logFC"]) for r in S2A])
diff = np.array([float(r["DCD_logFC"]) - float(r["DBD_logFC"]) for r in S2B])
close = int((abs(inter - diff) <= 0.01).sum())
obs("Table S2A Interaction_logFC against Table S2B DCD_logFC - DBD_logFC (same 200 genes, same "
    "order; Methods 2.3 defines the interaction as the difference between the DCD and DBD IRI "
    f"effects): {close} of 200 genes agree within 0.01; Pearson r = "
    f"{np.corrcoef(inter, diff)[0, 1]:.3f}; median |difference| = {np.median(abs(inter - diff)):.3f}.")
for cat in ["DCD_specific", "DBD_specific", "Shared_IRI"]:
    idx = [i for i, r in enumerate(S2A) if r["Category"] == cat]
    print(f"   {cat}: n = {len(idx)}, r = {np.corrcoef(inter[idx], diff[idx])[0, 1]:+.3f}")

# 2 -----------------------------------------------------------------------------------------
r_ = np.array([float(r["Correlation"]) for r in S6A])
p_pub = np.array([float(r["P_value"]) for r in S6A])
n = 35   # "n = 35 factorial-complete samples" (Methods 2.1)
t = r_ * np.sqrt((n - 2) / (1 - r_ ** 2))
p_calc = 2 * stats.t.sf(abs(t), n - 2)
obs(f"Table S6A: all {len(p_pub)} module-trait P_values lie between {p_pub.min()} and "
    f"{p_pub.max()} (every one below 0.05), including correlations as small as "
    f"{r_[np.argmin(abs(r_))]:+.3f}. The two-sided Pearson P for the listed correlation with "
    f"n = 35 (Methods 2.1) exceeds 0.05 in {int((p_calc > 0.05).sum())} of 80 rows; it is "
    f"within a factor of 2 of the listed P_value in {int((abs(np.log(p_calc / p_pub)) < np.log(2)).sum())} rows.")

# 3 -----------------------------------------------------------------------------------------
ns = {name: sorted({r["N"] for r in rows}) for name, rows in
      [("S3C", S3C), ("S4A", S4A), ("S5", S5)]}
obs(f"Group sizes: column N is {ns} in every row of Tables S3C, S4A and S5, i.e. 4 x 9 = 36 "
    "samples over DCD_Pre, DCD_Post, DBD_Pre, DBD_Post; Methods 2.1 states 'n = 35 "
    "factorial-complete samples', and Figure 1A shows 'Pre (n≈9) Post (n≈9)' for DCD and "
    "'Pre (n≈9) Post (n≈8)' for DBD.")

# 4 -----------------------------------------------------------------------------------------
prop = {(r["Cell_Type"], r["Group"]): float(r["Proportion"]) for r in S5}
neg = [(k, v) for k, v in prop.items() if v < 0]
obs(f"Table S5 (CIBERSORTx proportions): {len(neg)} negative proportion(s): {neg}. "
    "Results 3.5 against the table: neutrophils 'post = 0.18 vs. 0.08 in DBD' -> table "
    f"DCD_Post {prop[('Neutrophils', 'DCD_Post')]}, DBD_Post {prop[('Neutrophils', 'DBD_Post')]}; "
    "M1 macrophages 'post = 0.15 vs. 0.06 in DCD' -> table DBD_Post "
    f"{prop[('M1_Macrophages', 'DBD_Post')]}, DCD_Post {prop[('M1_Macrophages', 'DCD_Post')]}; "
    "plasma cells 'post = 0.12 vs. 0.04' -> table DBD_Post "
    f"{prop[('Plasma_cells', 'DBD_Post')]}, DCD_Post {prop[('Plasma_cells', 'DCD_Post')]}.")

# 5 -----------------------------------------------------------------------------------------
kme = sorted({r["kME"] for r in S6B})
text_kme = {"GPX4": 0.94, "SLC7A11": 0.92, "ACSL4": 0.90, "NLRP3": 0.91, "CASP1": 0.89,
            "GSDMD": 0.87}   # Results 3.6
both = [(g, v) for g, v in text_kme.items() if g in {r["Gene"] for r in S6B}]
obs(f"Table S6B: kME is {kme} in all {len(S6B)} rows. Results 3.6 gives different kME values "
    f"for genes listed in Table S6B: {both}; it places GPX4, SLC7A11 and ACSL4 in MEbrown and "
    "NLRP3, CASP1, GSDMD in MEblue; Table S6B places them in M2_DCDBrown and M4_DBDRed.")

# 6 -----------------------------------------------------------------------------------------
auc = {r["Model"]: float(r["AUC"]) for r in S7}
obs(f"Table S7 AUC: {auc}. Abstract and Results 3.7: universal 0.76, DCD-stratified 0.85, "
    "DBD-stratified 0.83.")

# 7 -----------------------------------------------------------------------------------------
sets = {}
for r in S9:
    sets[r["Gene_Set"]] = sets.get(r["Gene_Set"], 0) + 1
obs(f"Table S9 rows per Gene_Set: {sets} ({len(S9)} LASSO coefficients). Results 3.7: '11 "
    "DCD-signature genes (8 unique + 3 shared) and 10 DBD signature genes (7 unique + 3 "
    "shared)'; Methods 2.8: LASSO 'features retained: 23'.")

# 8 -----------------------------------------------------------------------------------------
cmap = {r["Drug"]: float(r["CMap_Score"]) for r in S10}
obs("Table S10 against Results 3.8: ferrostatin-1 text -0.82, table "
    f"{cmap['Ferrostatin-1']}; necrostatin-1 text -0.78, table {cmap['Necrostatin-1']}; "
    f"baricitinib text -0.80, table {cmap['Baricitinib']}; VX-765 text -0.78, table {cmap['VX-765']}.")

# 9 -----------------------------------------------------------------------------------------
rows_replaced = [3, 9, 15, 21, 23, 27, 36, 42, 69, 70, 77, 78]   # replay.py: differ from the stream
rep = [r for r in S6A if int(r["sheet_row"]) in rows_replaced]
obs("Table S6A Correlation: the 12 cells that differ from the stream (replay.py) are "
    f"{[(r['Module'], r['Trait'], r['Correlation']) for r in rep]}. All have at most two "
    "decimals and magnitudes between "
    f"{min(abs(float(r['Correlation'])) for r in rep)} and "
    f"{max(abs(float(r['Correlation'])) for r in rep)}; in the whole column "
    f"{sum(1 for r in S6A if len(r['Correlation'].split('.')[-1]) < 3)} of 80 cells print with "
    "two or fewer decimals. Results 3.6 quotes r = 0.65, -0.52, 0.58, 0.50, 0.62, 0.55 and 0.60.")

# 10 ----------------------------------------------------------------------------------------
cnt = {r["Category"]: (r["Full_count"], r["Shown_in_S2A"]) for r in S2C if r["Full_count"]}
shown = {}
for r in S2A:
    shown[r["Category"]] = shown.get(r["Category"], 0) + 1
obs(f"Table S2C (Full_count, Shown_in_S2A): {cnt}; rows per category in Table S2A: {shown}. "
    "Results 3.1: 623 DCD-specific, 487 DBD-specific, 1845 shared and 256 donor-type baseline "
    "genes. The generated blocks follow these category sizes (80, 70, 50).")

# 11 ----------------------------------------------------------------------------------------
fc = HERE / "figure_comparison.csv"
if fc.exists():
    with open(fc, encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    lines = []
    for r in rows:
        if r["printed_labels_compared"]:
            lines.append(f"   {r['panel']} {r['group']}: {r['labels_equal_to_file']} of "
                         f"{r['printed_labels_compared']} printed cell labels equal the "
                         f"workbook value ({r['tolerance']})")
        else:
            lines.append(f"   {r['panel']} {r['group']}: {r['file_values_on_a_plotted_dot']} of "
                         f"{r['file_values']} workbook points on a dot of the group's colour "
                         f"(±{r['tolerance']}); workbook x {r['file_x_range']}, y "
                         f"{r['file_y_range']}"
                         + (f"; {r['plotted_blobs_outside_file_range']} of "
                            f"{r['plotted_dot_blobs']} plotted dot blobs of that colour lie "
                            "outside that range" if r["plotted_dot_blobs"] else ""))
    obs("Figures against the workbook (make_overlays.py):\n" + "\n".join(lines))
else:
    obs("figure_comparison.csv not found; run make_overlays.py (needs sources/) first.")
