"""Print the README's comparison tables from compare.csv and figure_comparison.csv.

Shows the first and last row of each generated column (published value and generated value
rounded to the printed decimals). The full comparison is compare.csv.
"""

import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")))


def dec(s):
    return len(s.split(".")[1]) if "." in s else 0


# one group per sheet column, in draw order
groups = {}
for r in sorted(rows, key=lambda r: int(r["draw"])):
    groups.setdefault((r["sheet"], r["column"]), []).append(r)
runs = list(groups.items())

print("| sheet | column | sheet row | row | draw | published | generated |")
print("|---|---|---|---|---|---|---|")
for (sheet, col), rr in runs:
    show = [rr[0], rr[-1]] if len(rr) > 1 else rr
    for r in show:
        d = dec(r["published"])
        g = f"{float(r['generated']):.{max(d, 1)}f}"
        print(f"| {sheet} | {col} | {r['sheet_row']} | {r['row_label']} | {r['draw']} | "
              f"{r['published']} | {g} |")

print()
fc = list(csv.DictReader(open(HERE / "figure_comparison.csv", encoding="utf-8")))
print("| panel | group | workbook values (reproduced) | agreement with the figure | tolerance |")
print("|---|---|---|---|---|")
for r in fc:
    if r["printed_labels_compared"]:
        agree = (f"{r['labels_equal_to_file']} of {r['printed_labels_compared']} printed cell "
                 "labels equal the workbook value")
    else:
        agree = f"{r['file_values_on_a_plotted_dot']} of {r['file_values']} on a dot of the group's colour"
        if r["plotted_dot_blobs"]:
            agree += (f"; {r['plotted_blobs_outside_file_range']} of {r['plotted_dot_blobs']} "
                      "plotted dot blobs outside the workbook values' range")
    print(f"| {r['panel']} | {r['group']} | {r['file_values']} ({r['reproduced_cells']}) | "
          f"{agree} | {r['tolerance']} |")
