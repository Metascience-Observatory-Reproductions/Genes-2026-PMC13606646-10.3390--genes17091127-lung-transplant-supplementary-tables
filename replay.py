"""Regenerate the generated cells of the supplementary workbook of Ji et al. 2026 (Genes 17:1127)
from NumPy's legacy RandomState seeded with 42, and compare every cell with the published value.

One program, seeded once, draws 1176 uniform numbers in the order of the workbook's sheets
(draw 1156 is not matched by any cell). Published values are read from data/<sheet>.csv, the
transcription of the workbook. Writes compare.csv (published, generated, diff for every cell of
the generated columns) and exits non-zero unless every claimed cell is reproduced at its printed
precision.
"""

import csv
import sys
from collections import OrderedDict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent

# ----------------------------------------------------------------------------- published values
def sheet(name):
    with open(HERE / "data" / f"{name}.csv", encoding="utf-8") as f:
        return list(csv.DictReader(f))


S2A, S2B = sheet("S2A_Interaction_Genes"), sheet("S2B_Four_Quadrant")
S3C, S4A, S4B = sheet("S3C_ssGSEA_Scores"), sheet("S4A_PCD_Scores"), sheet("S4B_PCD_Key_Genes")
S5, S6A, S9 = sheet("S5_CIBERSORTx"), sheet("S6A_WGCNA_Modules"), sheet("S9_PGD_Signature_Genes")

# ------------------------------------------------------------------------------ the generator
rs = np.random.RandomState(42)   # np.random.seed(42)
pos = 0                          # stream position of the next draw


def draw(low, high, n=None):
    """np.random.uniform(low, high[, n]); returns the values and their stream positions."""
    global pos
    v = rs.uniform(low, high, n)
    k = 1 if n is None else n
    p = list(range(pos, pos + k))
    pos += k
    return v, p


cells = []   # (block, sheet, sheet_row, label, column, draw, generated, decimals, published)


def add(block, sh, rows, label_cols, column, values, positions, decimals, offsets=None):
    for i, (r, v, p) in enumerate(zip(rows, values, positions)):
        g = float(v) + (offsets[i] if offsets else 0.0)
        cells.append((block, sh, int(r["sheet_row"]), " ".join(r[c] for c in label_cols),
                      column, p, g, decimals, float(r[column])))


G = ["Gene"]
# Table S2A: Interaction_logFC by category, then FDR
v, p = draw(0.5, 3.0, 80);     add("S2A logFC DCD_specific", "S2A_Interaction_Genes", S2A[0:80], G, "Interaction_logFC", v, p, 3)
v, p = draw(-3.0, -0.5, 70);   add("S2A logFC DBD_specific", "S2A_Interaction_Genes", S2A[80:150], G, "Interaction_logFC", v, p, 3)
v, p = draw(-0.3, 0.3, 50);    add("S2A logFC Shared_IRI", "S2A_Interaction_Genes", S2A[150:200], G, "Interaction_logFC", v, p, 3)
v, p = draw(0.0001, 0.04, 150); add("S2A FDR DCD+DBD_specific", "S2A_Interaction_Genes", S2A[0:150], G, "FDR", v, p, 6)
v, p = draw(0.1, 0.8, 50);     add("S2A FDR Shared_IRI", "S2A_Interaction_Genes", S2A[150:200], G, "FDR", v, p, 6)
# Table S2B: DCD_logFC by category, then DBD_logFC by category
v, p = draw(0.5, 3.0, 80);     add("S2B DCD_logFC DCD_specific", "S2B_Four_Quadrant", S2B[0:80], G, "DCD_logFC", v, p, 3)
v, p = draw(-0.5, 0.5, 70);    add("S2B DCD_logFC DBD_specific", "S2B_Four_Quadrant", S2B[80:150], G, "DCD_logFC", v, p, 3)
v, p = draw(0.3, 2.0, 50);     add("S2B DCD_logFC Shared_IRI", "S2B_Four_Quadrant", S2B[150:200], G, "DCD_logFC", v, p, 3)
v, p = draw(-0.5, 0.5, 80);    add("S2B DBD_logFC DCD_specific", "S2B_Four_Quadrant", S2B[0:80], G, "DBD_logFC", v, p, 3)
v, p = draw(0.5, 3.0, 70);     add("S2B DBD_logFC DBD_specific", "S2B_Four_Quadrant", S2B[80:150], G, "DBD_logFC", v, p, 3)
v, p = draw(0.3, 2.0, 50);     add("S2B DBD_logFC Shared_IRI", "S2B_Four_Quadrant", S2B[150:200], G, "DBD_logFC", v, p, 3)
# Tables S3C and S4A: SD
v, p = draw(0.1, 0.2, 16);     add("S3C SD", "S3C_ssGSEA_Scores", S3C, ["Pathway", "Group"], "SD", v, p, 3)
v, p = draw(0.05, 0.15, 24);   add("S4A SD", "S4A_PCD_Scores", S4A, ["PCD_Type", "Group"], "SD", v, p, 3)
# Table S4B: row by row
for r in S4B:
    for low, high, col, d in [(0.5, 2.5, "DCD_Post_logFC", 3), (0.3, 2.0, "DBD_Post_logFC", 3),
                              (0.001, 0.04, "Interaction_FDR", 5)]:
        v, p = draw(low, high)
        add(f"S4B {col}", "S4B_PCD_Key_Genes", [r], ["PCD_Type", "Gene"], col, [v], p, d)
# Table S5: row by row, Proportion (plus the shift for the cell type and Post group), then SD
POST_SHIFT = {
    "Neutrophils": (0.15, 0.05), "M1_Macrophages": (0.02, 0.12), "M2_Macrophages": (0.08, -0.02),
    "CD8_T_cells": (0.03, 0.06), "CD4_memory_T": (0.02, 0.04), "Tregs": (0.01, 0.02),
    "Plasma_cells": (0.01, 0.08), "B_cells_naive": (0.0, 0.02), "NK_cells": (0.02, 0.03),
    "Monocytes": (0.05, 0.04), "DC_resting": (0.01, 0.02), "DC_activated": (0.02, 0.03),
    "Mast_cells": (0.01, 0.01), "Eosinophils": (0.0, 0.01), "T_helper": (0.01, 0.03),
}
for r in S5:
    shift = {"DCD_Post": POST_SHIFT[r["Cell_Type"]][0],
             "DBD_Post": POST_SHIFT[r["Cell_Type"]][1]}.get(r["Group"], 0.0)
    v, p = draw(0.01, 0.10)
    blk = "S5 Proportion, no shift" if shift == 0.0 else "S5 Proportion, with shift"
    add(blk, "S5_CIBERSORTx", [r], ["Cell_Type", "Group"], "Proportion", [v], p, 4, [shift])
    v, p = draw(0.01, 0.03)
    add("S5 SD", "S5_CIBERSORTx", [r], ["Cell_Type", "Group"], "SD", [v], p, 4)
# Table S6A: Correlation (80), then P_value (80)
v, p = draw(-0.6, 0.6, 80);    add("S6A Correlation", "S6A_WGCNA_Modules", S6A, ["Module", "Trait"], "Correlation", v, p, 3)
v, p = draw(0.001, 0.05, 80);  add("S6A P_value", "S6A_WGCNA_Modules", S6A, ["Module", "Trait"], "P_value", v, p, 5)
# one draw that no published cell matches
skipped, skipped_pos = draw(0.0, 1.0)
# Table S9: LASSO_Coef
v, p = draw(0.05, 0.35, 19);   add("S9 LASSO_Coef", "S9_PGD_Signature_Genes", S9, ["Gene_Set", "Gene"], "LASSO_Coef", v, p, 4)

# ----------------------------------------------------------------------------- compare
tally = OrderedDict()
replaced, out = [], []
for blk, sh, row, label, col, p, g, d, pub in cells:
    ok = abs(pub - g) <= 0.5 * 10.0 ** -d + 1e-12
    diff = pub - g
    out.append({"sheet": sh, "sheet_row": row, "row_label": label, "column": col, "draw": p,
                "published": repr(pub), "generated": repr(g),
                "diff": "0" if diff == 0 else f"{diff:.2e}"})
    t = tally.setdefault(blk, [0, 0, p, p])
    t[2], t[3] = min(t[2], p), max(t[3], p)
    if ok:
        t[0] += 1
    else:
        t[1] += 1
        replaced.append((sh, row, label, col, pub, round(g, d)))

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0]))
    w.writeheader()
    w.writerows(out)

print(f"{'block':30s} {'draws':>11s} {'reproduced':>10s} {'differ':>6s}")
for blk, (n_ok, n_bad, lo, hi) in tally.items():
    print(f"{blk:30s} {lo:>5d}-{hi:<5d} {n_ok:>10d} {n_bad:>6d}")
print(f"draw {skipped_pos[0]}: {float(skipped)!r} is not matched by any published cell")

# The only cells allowed to differ: 12 S6A Correlation cells holding two-decimal values
EXPECTED_REPLACED = {3, 9, 15, 21, 23, 27, 36, 42, 69, 70, 77, 78}
bad = [c for c in replaced if not (c[0] == "S6A_WGCNA_Modules" and c[3] == "Correlation"
                                   and c[1] in EXPECTED_REPLACED)]
print(f"{len(replaced)} S6A Correlation cells hold other values than the stream "
      f"(listed under 'Not explained'):")
for sh, row, label, col, pub, gen in replaced:
    print(f"  row {row} {label}: published {pub}, stream {gen}")
n_claimed = len(cells) - len(replaced)
n_ok = sum(t[0] for t in tally.values())
if bad or n_ok != n_claimed:
    print(f"MISMATCH in {len(bad)} claimed cells")
    sys.exit(1)
print(f"{n_ok} of {n_claimed} claimed cells reproduced at their printed precision "
      f"(NumPy RandomState(42), draws 0-{pos - 1}).")
