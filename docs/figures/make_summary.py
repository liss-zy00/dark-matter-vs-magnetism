"""Summary figure for the README: share of the dark-matter gap that each version of the idea explains."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROWS = [  # medians quoted in docs/RESULTS.md, outer disk
    ("Measured field, regular part, fading outward", 0.4),
    ("Measured field, regular part, held constant", 0.7),
    ("Massive photon, field scale as measured", 3.1),
    ("Massive photon, scale set by galaxy size", 4.9),
    ("What the data need", 100.0),
]
plt.rcParams["font.family"] = "DejaVu Sans"
fig, ax = plt.subplots(figsize=(9, 3.4), dpi=160)
names, vals = zip(*ROWS)
ax.barh(range(len(ROWS)), vals, height=0.5, color=["#257de0"] * 4 + ["#c9c9c9"])
for i, v in enumerate(vals):
    ax.text(v + 1, i, f"{v:g} %", va="center", color="#191919", fontsize=10)
ax.set_yticks(range(len(ROWS)), names, fontsize=10, color="#191919")
ax.invert_yaxis()
ax.set_xlim(0, 112)
ax.set_xticks([0, 25, 50, 75, 100], ["0", "25", "50", "75", "100 %"], color="#666666", fontsize=9)
ax.grid(axis="x", color="#e6e6e6", lw=0.8)
ax.set_axisbelow(True)
ax.tick_params(length=0)
for s in ax.spines.values():
    s.set_visible(False)
fig.subplots_adjust(left=0.36, right=0.98, top=0.78, bottom=0.1)
fig.text(0.015, 0.92, "Magnetism explains almost none of the missing pull in galaxies", fontsize=13, color="#191919", weight="bold")
fig.text(0.015, 0.84, "Median share of the outer-disk gap explained, SPARC galaxies", fontsize=10, color="#666666")
fig.savefig("docs/figures/summary.png", facecolor="white")
