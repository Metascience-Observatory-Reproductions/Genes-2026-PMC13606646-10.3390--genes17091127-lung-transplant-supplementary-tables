"""Compare the supplementary workbook's values with the published Figures 1B, 1C, 5A and 6A.

Reads the article PDF (sources/genes17091127.pdf, from the publisher's open-access site), the
transcribed sheets in data/, the figure labels transcribed in figure_5a_printed.csv and
figure_6a_printed.csv, and compare.csv (written by replay.py). Writes overlays/figure_*.png and
figure_comparison.csv.

Figures 1B and 1C are scatter plots in a raster image. Their axes are calibrated from two
labelled ticks per axis (pixel positions measured on the image, constants below). Each
workbook value is drawn at its own position; a value "has a plotted dot" when a pixel of the
dot colour of its category lies within MATCH_PX pixels of that position.
Figures 5A and 6A are heat maps with the value printed in each cell. They are replotted from the
workbook next to the published panel, and the printed labels are compared with the workbook
values rounded to two decimals.
"""

import csv
from pathlib import Path

import fitz
import matplotlib
import numpy as np
from scipy import ndimage

matplotlib.use("Agg")
import matplotlib.patheffects as pe  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "genes17091127.pdf"
OUT = HERE / "overlays"
MATCH_PX = 6          # a dot's radius is about 4-5 px in the 2214 x 1582 px Figure 1 image

# Figure 1 image (2214 x 1582 px, PDF page 5). Pixel centres of labelled tick marks:
# panel B: x tick "-4" at 970.0 px and "6" at 2091.5 px; y tick "10" at 135.5 px and "0" at 640.5 px
B_X = ((-4.0, 970.0), (6.0, 2091.5))
B_Y = ((10.0, 135.5), (0.0, 640.5))
# panel C: x tick "-4" at 149.5 px and "4" at 561.0 px; y tick "4" at 940.0 px and "-4" at 1462.0 px
C_X = ((-4.0, 149.5), (4.0, 561.0))
C_Y = ((4.0, 940.0), (-4.0, 1462.0))
B_CROP = (789, 60, 2214, 735)     # left, top, right, bottom in image pixels
C_CROP = (30, 879, 680, 1535)


def axis(cal):
    (v0, p0), (v1, p1) = cal
    return lambda v: p0 + (np.asarray(v, float) - v0) * (p1 - p0) / (v1 - v0)


def read(name):
    with open(HERE / name, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def figure_images():
    doc = fitz.open(PDF)
    imgs = {}
    for page in doc:
        for info in page.get_images(full=True):
            pix = fitz.Pixmap(doc, info[0])
            if pix.n - pix.alpha > 3:
                pix = fitz.Pixmap(fitz.csRGB, pix)
            arr = np.frombuffer(pix.samples, np.uint8).reshape(pix.h, pix.w, pix.n)[:, :, :3]
            imgs[(pix.w, pix.h)] = arr.copy()
    return imgs


def colour_masks(a):
    r, g, b = (a[:, :, i].astype(int) for i in range(3))
    return {
        "red": (r > 180) & (r - g > 60) & (r - b > 60),
        "blue": (b > 170) & (b - r > 60) & (g > 100),
        "green": (g > 150) & (g - r > 50) & (g - b > 30),
        "grey": (abs(r - g) < 12) & (abs(g - b) < 14) & (r < 238) & (r > 120),
    }


def near(mask, px, py, rad):
    h, w = mask.shape
    x0, x1 = max(int(px - rad), 0), min(int(px + rad) + 1, w)
    y0, y1 = max(int(py - rad), 0), min(int(py + rad) + 1, h)
    if x0 >= x1 or y0 >= y1:
        return False
    yy, xx = np.mgrid[y0:y1, x0:x1]
    disk = (xx - px) ** 2 + (yy - py) ** 2 <= rad ** 2
    return bool((mask[y0:y1, x0:x1] & disk).any())


def scatter_panel(img, crop, xcal, ycal, pts, colour_of, title_fig, fname, xlab, ylab, rows,
                  exclude=None):
    """pts: list of (x, y, category, reproduced)."""
    masks = colour_masks(img)
    fx, fy = axis(xcal), axis(ycal)
    left, top, right, bottom = crop
    stats = {}
    placed = []
    for x, y, cat, rep in pts:
        px, py = float(fx(x)), float(fy(y))
        inside = left <= px <= right and top <= py <= bottom
        hit = inside and near(masks[colour_of[cat]], px, py, MATCH_PX)
        s = stats.setdefault(cat, [0, 0, 0])
        s[0] += 1
        s[1] += hit
        s[2] += rep
        placed.append((px, py, rep))
    # plotted dots of each category colour, and how many lie outside the file values' range
    sub = (slice(top, bottom), slice(left, right))
    dots = {}
    for cat, col in colour_of.items():
        lab, n = ndimage.label(masks[col][sub])
        cents = ndimage.center_of_mass(masks[col][sub], lab, range(1, n + 1))
        sizes = ndimage.sum(masks[col][sub], lab, range(1, n + 1))
        boxes = ndimage.find_objects(lab)
        # keep dot-shaped blobs (one dot or a few touching dots); drop text glyphs and lines
        cents = [(cx + left, cy + top) for (cy, cx), s, bb in zip(cents, sizes, boxes)
                 if s >= 20 and min(bb[0].stop - bb[0].start, bb[1].stop - bb[1].start) >= 6
                 and s >= 0.5 * (bb[0].stop - bb[0].start) * (bb[1].stop - bb[1].start)]
        inv_x = axis(((xcal[0][1], xcal[0][0]), (xcal[1][1], xcal[1][0])))
        inv_y = axis(((ycal[0][1], ycal[0][0]), (ycal[1][1], ycal[1][0])))
        dots_xy = [(float(inv_x(cx)), float(inv_y(cy))) for cx, cy in cents]
        if exclude:   # the panel's legend markers are dots too
            dots_xy = [(x, y) for x, y in dots_xy if not exclude(x, y)]
        # dots further than the tolerance outside the box spanned by this category's file values
        fx_ = [x for x, y, c, rep in pts if c == cat]
        fy_ = [y for x, y, c, rep in pts if c == cat]
        tx = abs(MATCH_PX * (xcal[1][0] - xcal[0][0]) / (xcal[1][1] - xcal[0][1]))
        ty = abs(MATCH_PX * (ycal[1][0] - ycal[0][0]) / (ycal[1][1] - ycal[0][1]))
        outside = sum(1 for x, y in dots_xy
                      if not (min(fx_) - tx <= x <= max(fx_) + tx
                              and min(fy_) - ty <= y <= max(fy_) + ty))
        dots[cat] = (len(dots_xy), None, outside)
    n_tot = sum(s[0] for s in stats.values())
    n_hit = sum(s[1] for s in stats.values())
    for cat, (n, hit, rep) in stats.items():
        rows.append({"panel": title_fig, "group": cat, "file_values": n, "reproduced_cells": rep,
                     "file_values_on_a_plotted_dot": hit,
                     "plotted_dot_blobs": dots[cat][0] if colour_of[cat] != "grey" else "",
                     "plotted_blobs_outside_file_range":
                         dots[cat][2] if colour_of[cat] != "grey" else "",
                     "file_x_range": f"{min(p[0] for p in pts if p[2] == cat):.2f} to "
                                     f"{max(p[0] for p in pts if p[2] == cat):.2f}",
                     "file_y_range": f"{min(p[1] for p in pts if p[2] == cat):.2f} to "
                                     f"{max(p[1] for p in pts if p[2] == cat):.2f}",
                     "tolerance": f"{MATCH_PX} px",
                     "printed_labels_compared": "", "labels_equal_to_file": ""})

    crop_img = img[top:bottom, left:right]
    h, w = crop_img.shape[:2]
    fig, axs = plt.subplots(1, 2, figsize=(2 * w / 110, h / 110 + 0.9), dpi=110)
    for ax in axs:
        ax.imshow(crop_img, extent=(left, right, bottom, top))
        ax.set_xlim(left, right)
        ax.set_ylim(bottom, top)
        ax.axis("off")
    axs[0].set_title(f"{title_fig} as published", fontsize=11)
    xs = [p[0] for p in placed]
    ys = [p[1] for p in placed]
    axs[1].scatter(xs, ys, s=9, marker="x", c="red", linewidths=0.9,
                   path_effects=[pe.withStroke(linewidth=1.8, foreground="black")],
                   label=f"workbook value, reproduced by RandomState(42) ({n_tot})")
    axs[1].legend(loc="upper center", bbox_to_anchor=(0.5, 0.0), fontsize=8, framealpha=0.9)
    axs[1].set_title(f"{title_fig}: {n_hit} of {n_tot} workbook values on a plotted dot "
                     f"(±{MATCH_PX} px)\nworkbook values drawn at ({xlab}, {ylab})", fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / fname, dpi=110)
    plt.close(fig)
    return n_hit, n_tot


def heatmap_panel(img, crop, title_fig, fname, data, row_names, col_names, rep_mask, printed,
                  cmap, vmin, vmax, fmt, file_label, cbar_label, vertical=False):
    left, top, right, bottom = crop
    crop_img = img[top:bottom, left:right]
    h, w = crop_img.shape[:2]
    if vertical:   # a wide panel: published on top, replot below
        fig, axs = plt.subplots(2, 1, figsize=(w / 260 + 1.5, 2 * h / 260 + 2.5), dpi=110,
                                gridspec_kw={"height_ratios": [1, 1.15]})
    else:
        fig, axs = plt.subplots(1, 2, figsize=(2 * w / 130 + 1.5, h / 130 + 1.2), dpi=110,
                                gridspec_kw={"width_ratios": [1, 1.1]})
    axs[0].imshow(crop_img)
    axs[0].axis("off")
    axs[0].set_title(f"{title_fig} as published", fontsize=11)
    ax = axs[1]
    im = ax.imshow(data, cmap=cmap, vmin=vmin, vmax=vmax, aspect="auto")
    for i in range(data.shape[0]):
        for j in range(data.shape[1]):
            if np.isnan(data[i, j]):
                continue
            col = "red" if rep_mask[i, j] else "blue"
            ax.text(j, i, fmt.format(data[i, j]), ha="center", va="center", fontsize=8,
                    color=col, fontweight="bold",
                    path_effects=[pe.withStroke(linewidth=2, foreground="white")])
    ax.set_xticks(range(len(col_names)))
    ax.set_xticklabels(col_names, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(len(row_names)))
    ax.set_yticklabels(row_names, fontsize=8)
    fig.colorbar(im, ax=ax, fraction=0.04, label=cbar_label)
    n_cmp, n_eq = printed
    ax.set_title(f"replotted from {file_label}: {n_eq} of {n_cmp} printed labels\n"
                 f"equal the workbook value (2 decimals). Red text: reproduced by "
                 f"RandomState(42); blue: other values", fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / fname, dpi=110)
    plt.close(fig)


def main():
    OUT.mkdir(exist_ok=True)
    imgs = figure_images()
    fig1, fig5, fig6 = imgs[(2214, 1582)], imgs[(3365, 2276)], imgs[(3668, 1954)]
    cmp_rows = read("compare.csv")
    rep_exact = {}   # cell -> reproduced at its printed precision (as replay.py decides)
    for r in cmp_rows:
        dec = len(r["published"].split(".")[1]) if "." in r["published"] else 0
        ok = abs(float(r["published"]) - float(r["generated"])) <= 0.5 * 10.0 ** -dec + 1e-12
        rep_exact[(r["sheet"], int(r["sheet_row"]), r["column"])] = ok
    rows = []

    # ---- Figure 1B: volcano, x = Interaction_logFC, y = -log10(FDR) (the axis says P value)
    s2a = read("data/S2A_Interaction_Genes.csv")
    pts = [(float(r["Interaction_logFC"]), -np.log10(float(r["FDR"])), r["Category"],
            rep_exact[("S2A_Interaction_Genes", int(r["sheet_row"]), "Interaction_logFC")]
            and rep_exact[("S2A_Interaction_Genes", int(r["sheet_row"]), "FDR")]) for r in s2a]
    scatter_panel(fig1, B_CROP, B_X, B_Y, pts,
                  {"DCD_specific": "red", "DBD_specific": "blue", "Shared_IRI": "grey"},
                  "Fig. 1B", "figure_1b_overlay.png", "Interaction_logFC", "-log10 FDR", rows,
                  exclude=lambda x, y: x > 4.5 and y > 8.5)   # legend, top right of panel B

    # ---- Figure 1C: four-quadrant scatter, x = DBD_logFC, y = DCD_logFC
    s2b = read("data/S2B_Four_Quadrant.csv")
    cat = {r["Gene"]: r["Category"] for r in s2a}
    pts = [(float(r["DBD_logFC"]), float(r["DCD_logFC"]), cat[r["Gene"]],
            rep_exact[("S2B_Four_Quadrant", int(r["sheet_row"]), "DCD_logFC")]
            and rep_exact[("S2B_Four_Quadrant", int(r["sheet_row"]), "DBD_logFC")]) for r in s2b]
    scatter_panel(fig1, C_CROP, C_X, C_Y, pts,
                  {"DCD_specific": "red", "DBD_specific": "blue", "Shared_IRI": "green"},
                  "Fig. 1C", "figure_1c_overlay.png", "DBD_logFC", "DCD_logFC", rows)

    # ---- Figure 5A: heat map of Proportion, 15 cell types x 4 groups
    s5 = read("data/S5_CIBERSORTx.csv")
    groups = ["DCD_Pre", "DCD_Post", "DBD_Pre", "DBD_Post"]
    cells5 = list(dict.fromkeys(r["Cell_Type"] for r in s5))
    data = np.full((len(cells5), 4), np.nan)
    repm = np.zeros_like(data, bool)
    for r in s5:
        i, j = cells5.index(r["Cell_Type"]), groups.index(r["Group"])
        data[i, j] = float(r["Proportion"])
        repm[i, j] = rep_exact[("S5_CIBERSORTx", int(r["sheet_row"]), "Proportion")]
    printed5 = read("figure_5a_printed.csv")
    n_cmp = n_eq = 0
    for p in printed5:
        if not p["workbook_cell_type"]:
            continue
        for g in groups:
            n_cmp += 1
            n_eq += abs(round(data[cells5.index(p["workbook_cell_type"]), groups.index(g)], 2)
                        - float(p[g])) < 1e-9
    rows.append({"panel": "Fig. 5A", "group": "Proportion (12 cell types named in both)",
                 "file_values": int(np.isfinite(data).sum()), "reproduced_cells": int(repm.sum()),
                 "file_values_on_a_plotted_dot": "", "plotted_dot_blobs": "",
                 "tolerance": "2 decimals",
                 "plotted_blobs_outside_file_range": "", "file_x_range": "", "file_y_range": "",
                 "printed_labels_compared": n_cmp, "labels_equal_to_file": n_eq})
    w5, h5 = fig5.shape[1], fig5.shape[0]
    heatmap_panel(fig5, (0, 0, w5, int(h5 * 0.42)), "Fig. 5A", "figure_5a_overlay.png", data,
                  cells5, groups, repm, (n_cmp, n_eq), "YlGnBu", 0.0, 0.2, "{:.4f}",
                  "Table S5 Proportion", "Proportion", vertical=True)

    # ---- Figure 6A: module-trait heat map
    s6 = read("data/S6A_WGCNA_Modules.csv")
    mods = list(dict.fromkeys(r["Module"] for r in s6))
    traits = list(dict.fromkeys(r["Trait"] for r in s6))
    data = np.full((len(mods), len(traits)), np.nan)
    repm = np.zeros_like(data, bool)
    for r in s6:
        i, j = mods.index(r["Module"]), traits.index(r["Trait"])
        data[i, j] = float(r["Correlation"])
        repm[i, j] = rep_exact[("S6A_WGCNA_Modules", int(r["sheet_row"]), "Correlation")]
    printed6 = read("figure_6a_printed.csv")
    trait_map = {"Neutrophil": "neutrophils", "M1 Mac": "M1_macro", "OXPHOS": "OXPHOS",
                 "Glycolysis": "glycolysis", "Ferroptosis": "ferroptosis",
                 "Pyroptosis": "pyroptosis"}
    n_cmp = n_eq = 0
    for p in printed6:
        if not p["workbook_module"]:
            continue
        for ft, wt in trait_map.items():
            n_cmp += 1
            n_eq += abs(data[mods.index(p["workbook_module"]), traits.index(wt)]
                        - float(p[ft])) <= 0.005 + 1e-9
    rows.append({"panel": "Fig. 6A", "group": "Correlation (7 modules x 6 traits named in both)",
                 "file_values": int(np.isfinite(data).sum()), "reproduced_cells": int(repm.sum()),
                 "file_values_on_a_plotted_dot": "", "plotted_dot_blobs": "",
                 "tolerance": "±0.005",
                 "plotted_blobs_outside_file_range": "", "file_x_range": "", "file_y_range": "",
                 "printed_labels_compared": n_cmp, "labels_equal_to_file": n_eq})
    w6, h6 = fig6.shape[1], fig6.shape[0]
    heatmap_panel(fig6, (0, 0, int(w6 * 0.305), h6), "Fig. 6A", "figure_6a_overlay.png", data,
                  mods, traits, repm, (n_cmp, n_eq), "RdBu_r", -0.8, 0.8, "{:.3f}",
                  "Table S6A Correlation", "Correlation")

    with open(HERE / "figure_comparison.csv", "w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
