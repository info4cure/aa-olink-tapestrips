"""Render the IJD baseline figure and graphical abstract from frozen statistics."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import sys

root = Path(sys.argv[1]).resolve()
out = root / "results/figures"
with (root / "results/tables/S2_MaxLOD.tsv").open(encoding="utf-8") as file:
    rows = list(csv.DictReader(file, delimiter="\t"))
levels = [
    sum(sum(r[f"{g}_consistently_detected"] == "True" for g in ("AA", "HC")) == n
        for r in rows) for n in (2, 1, 0)
]
assert sum(levels) == 92
n_aa, n_hc = (int(rows[0][f"{g}_total"]) for g in ("AA", "HC"))
colours = ["#146c63", "#6db3a0", "#dce5e7"]
ink = "#14262c"
plt.rcParams.update({"font.family":"DejaVu Sans","svg.fonttype":"none"})

def export(fig, name, directory=out):
    for ext in ("svg","pdf","png","tiff"):
        options = {"pil_kwargs":{"compression":"tiff_lzw"}} if ext == "tiff" else {}
        fig.savefig(directory / f"{name}.{ext}", dpi=300, facecolor="white", **options)
    plt.close(fig)

from collections import Counter
from matplotlib.lines import Line2D

aa_color, hc_color = "#b74740", "#654e95"
muted = "#56646d"
categories = {
    (True, True): ("Both groups", "#245e98"),
    (True, False): ("AA only", "#b74740"),
    (False, True): ("HC only", "#7b65a8"),
    (False, False): ("Neither group", "#a1abb2"),
}
highlighted = {
    "VEGFA": "VEGFA", "IL-1 alpha": "IL-1α", "IL8": "CXCL8",
    "GDNF": "GDNF", "uPA": "uPA", "CCL11": "CCL11",
}
def points(row):
    return tuple(100 * int(row[f"{group}_above_MaxLOD"]) / int(row[f"{group}_total"])
                 for group in ("AA", "HC"))

def category(row):
    return tuple(row[f"{group}_consistently_detected"] == "True" for group in ("AA", "HC"))

assert set(highlighted) <= {r["assay"] for r in rows}
assert all(category(r) == tuple(value > 75 for value in points(r)) for r in rows)
display = [r for r in rows if any(category(r)) or r["assay"] in highlighted]
assert len(display) == 24
fig = plt.figure(figsize=(9.0, 7.15))
grid = fig.add_gridspec(1, 2, left=.085, right=.90, top=.885, bottom=.125,
                        width_ratios=(1.03, 1.27), wspace=.52)
left, right = grid.subplots()
fig.text(.087, .959, "Detectability of inflammatory proteins in scalp tape strips",
         fontsize=15, fontweight="semibold", color=ink)
fig.text(.087, .932, f"Baseline  ·  Alopecia areata (AA), n = {n_aa}  ·  Healthy controls (HC), n = {n_hc}",
         fontsize=9, color=muted)
left.set_title("(a)   All 92 assays", loc="left", fontsize=11, fontweight="semibold", pad=10)
right.set_title("(b)   Detection by marker", loc="left", fontsize=11, fontweight="semibold", pad=10)
left.set_aspect("equal", adjustable="box", anchor="N")
left.set(xlim=(-4, 104), ylim=(-4, 104), xlabel="AA profiles above MaxLOD (%)",
         ylabel="HC profiles above MaxLOD (%)", xticks=[0,25,50,75,100], yticks=[0,25,50,75,100])
left.axvspan(75, 104, color="#fbf0ee", zorder=0)
left.axhspan(75, 104, color="#f0ebf7", zorder=0, alpha=.68)
left.fill_between([75, 104], 75, 104, color="#e1edf8", zorder=0)
left.plot([0, 100], [0, 100], color="#73818b", lw=.85, ls=":", zorder=1)
for draw in (left.axhline, left.axvline):
    draw(75, color="#647478", lw=.75, ls="--", zorder=1)
overlap = Counter((points(r), category(r)) for r in rows)
for ((x, y), state), n in overlap.items():
    left.scatter(x, y, s=22*n, color=categories[state][1], alpha=.82,
                 edgecolors="white", linewidths=.5, zorder=3)
by_assay = {r["assay"]: r for r in rows}
offsets = {"IL-1 alpha":(-10, -20), "VEGFA":(-18, -6), "IL8":(-12, -13),
           "GDNF":(9,-10), "uPA":(8,-11), "CCL11":(4,11)}
for name, label in highlighted.items():
    r = by_assay[name]
    x, y = points(r)
    dx, dy = offsets[name]
    left.scatter(x, y, s=51, facecolor="none", edgecolor=ink, linewidth=.85, zorder=4)
    left.annotate(label, (x, y), xytext=(dx, dy), textcoords="offset points",
                  ha="right" if dx < 0 else "left", va="center", color=ink,
                  fontsize=7.6, fontweight="semibold", zorder=5,
                  bbox={"facecolor":"white","edgecolor":"none","pad":.23,"alpha":.88},
                  arrowprops={"arrowstyle":"-","color":muted,"lw":.48,"shrinkB":3})
legend = [
    Line2D([], [], marker="o", markersize=5, linestyle="none", color=colour,
           label=f"{name} ({sum(category(r) == state for r in rows)})")
    for state, (name, colour) in categories.items()
]
left.legend(handles=legend, title="Consistently detected", loc="upper left",
            bbox_to_anchor=(0, -.20), ncol=2, borderaxespad=0, frameon=False,
            title_fontsize=8, fontsize=7.5, handletextpad=.4, columnspacing=.9)
left.text(0, -.50, "Larger circles indicate overlapping assays.",
          transform=left.transAxes, fontsize=7.5, color=muted)

# Retain a common ordering within each section, from larger to smaller AA–HC differences.
display.sort(key=lambda r: (not any(category(r)), points(r)[1] - points(r)[0], r["assay"]))
section_start = next(i for i, r in enumerate(display) if not any(category(r)))
right.set(xlim=(-3, 104), ylim=(len(display)-.4, -.7), xticks=[0,25,50,75,100],
          xlabel="Profiles above MaxLOD (%)")
right.axvline(75, color="#647478", lw=.75, ls="--", zorder=1)
right.xaxis.grid(True, color="#dfe7ea", lw=.55, zorder=0)
right.set_axisbelow(True)
right.axhspan(section_start-.5, len(display)-.4, color="#f1f3f5", zorder=0)
labels = []
for i, r in enumerate(display):
    aa, hc = points(r)
    label = highlighted.get(r["assay"], r["assay"])
    labels.append(label)
    right.hlines(i, min(aa,hc), max(aa,hc), color="#9aabb3", lw=.9, zorder=2)
    right.scatter(hc, i, facecolors="white", edgecolors=hc_color, linewidths=1.1, s=33, zorder=4)
    right.scatter(aa, i, c=aa_color, marker="D", linewidths=.25, edgecolors="white", s=18, zorder=5)
    delta = aa - hc
    value = f"{delta:+.0f}" if abs(delta) >= .5 else "0"
    right.text(1.035, i, value.replace("-", "−"), transform=right.get_yaxis_transform(),
               ha="left", va="center", color=ink if label in highlighted.values() else muted,
               fontsize=7.7, clip_on=False)
right.set_yticks(range(len(labels)), labels)
for item in right.get_yticklabels():
    if item.get_text() in highlighted.values():
        item.set_fontweight("bold")
right.text(1.035, 1.004, "Δ pp", transform=right.transAxes, color=muted,
           fontsize=7.5, clip_on=False)
right.legend(handles=[
    Line2D([], [], marker="D", color=aa_color, linestyle="none", markersize=5, label="AA"),
    Line2D([], [], marker="o", markerfacecolor="white", markeredgecolor=hc_color,
           linestyle="none", markersize=5, label="HC"),
], loc="upper left", bbox_to_anchor=(0,-.076), frameon=False, ncol=2, fontsize=8)
for panel in (left, right):
    panel.tick_params(axis="both", labelsize=7.5, length=0, pad=4, colors=ink)
    panel.xaxis.label.set_size(8.5)
    panel.yaxis.label.set_size(8.5)
    for name in ("top", "right"):
        panel.spines[name].set_visible(False)
    for name in ("bottom", "left"):
        panel.spines[name].set_color("#adbabe")
export(fig, "Figure_1_IJD_detectability")
