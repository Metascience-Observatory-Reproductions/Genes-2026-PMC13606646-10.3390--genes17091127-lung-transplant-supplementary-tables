"""Transcribe every sheet of the paper's supplementary workbook into data/<sheet>.csv.

Reads sources/genes-4488398-supplementary.xlsx (Supplementary Materials of Ji et al. 2026,
https://www.mdpi.com/article/10.3390/genes17091127/s1). Row 1 of each sheet is its title and
row 2 its header; every later row is written as it is, with the paper's column names. The extra
first column `sheet_row` is the row number in the workbook, so each value can be found again.
S8_Feature_Pool has a free layout and is written cell by cell. Numbers are written with repr(),
the value stored in the file.

It also writes <repository name>.csv: every cell of the 15 columns that contain generated values,
one row per cell (sheet, sheet_row, row label, column, value).
"""

import csv
from pathlib import Path

import openpyxl

HERE = Path(__file__).resolve().parent
SRC = HERE / "sources" / "genes-4488398-supplementary.xlsx"
OUT = HERE / "data"


def text(v):
    if v is None:
        return ""
    if isinstance(v, float):
        return repr(v)
    return str(v)


def main():
    OUT.mkdir(exist_ok=True)
    wb = openpyxl.load_workbook(SRC, data_only=True)
    for ws in wb:
        rows = list(ws.iter_rows(values_only=True))
        path = OUT / f"{ws.title}.csv"
        with open(path, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            if ws.title == "S8_Feature_Pool":
                w.writerow(["sheet_row", "column", "value"])
                for i, row in enumerate(rows, start=1):
                    for j, v in enumerate(row):
                        if v is not None:
                            w.writerow([i, openpyxl.utils.get_column_letter(j + 1), text(v)])
                continue
            header = [h for h in rows[1] if h is not None]
            w.writerow(["sheet_row"] + header)
            for i, row in enumerate(rows[2:], start=3):
                cells = [text(v) for v in row[: len(header)]]
                if not any(cells):
                    continue
                w.writerow([i] + cells)
        print(f"{path.name}: written")
    write_columns(wb)


GENERATED_COLUMNS = [
    ("S2A_Interaction_Genes", ["Gene"], ["Interaction_logFC", "FDR"]),
    ("S2B_Four_Quadrant", ["Gene"], ["DCD_logFC", "DBD_logFC"]),
    ("S3C_ssGSEA_Scores", ["Pathway", "Group"], ["SD"]),
    ("S4A_PCD_Scores", ["PCD_Type", "Group"], ["SD"]),
    ("S4B_PCD_Key_Genes", ["PCD_Type", "Gene"], ["DCD_Post_logFC", "DBD_Post_logFC", "Interaction_FDR"]),
    ("S5_CIBERSORTx", ["Cell_Type", "Group"], ["Proportion", "SD"]),
    ("S6A_WGCNA_Modules", ["Module", "Trait"], ["Correlation", "P_value"]),
    ("S9_PGD_Signature_Genes", ["Gene_Set", "Gene"], ["LASSO_Coef"]),
]


def write_columns(wb):
    path = HERE / f"{HERE.name}.csv"
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["sheet", "sheet_row", "row_label", "column", "value"])
        for name, labels, cols in GENERATED_COLUMNS:
            rows = list(wb[name].iter_rows(values_only=True))
            header = list(rows[1])
            for col in cols:
                for i, row in enumerate(rows[2:], start=3):
                    if row[header.index(col)] is None:
                        continue
                    label = " ".join(str(row[header.index(c)]) for c in labels)
                    w.writerow([name, i, label, col, text(row[header.index(col)])])
    print(f"{path.name}: written")


if __name__ == "__main__":
    main()
