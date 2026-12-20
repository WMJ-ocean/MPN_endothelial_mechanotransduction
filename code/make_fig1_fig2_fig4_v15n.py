# -*- coding: utf-8 -*-
"""v15n figures: Fig1 (cohort overview), Fig2 (deduplicated BH FDR annotations), Fig4 (A/B/C)."""
import os, csv, math, shutil
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

BASE = r"E:/WorkBuddy/2026-10-14-23-35-01/outputs/pv_hotspot/MPN_mechano_YAP"
RES = os.path.join(BASE, "03_results/step1_endo_score")
FIG = os.path.join(BASE, "04_figs")

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 11,
    "axes.titlesize": 12, "axes.labelsize": 11,
    "figure.dpi": 300, "savefig.dpi": 300,
    "axes.spines.top": False, "axes.spines.right": False,
})
DISEASE_COLORS = {"MF": "#C0392B", "Healthy": "#27AE60", "PostTX": "#2980B9"}
DISPLAY = {"MF": "MF", "Healthy": "Remission", "PostTX": "PostTX"}
ORDER = ["MF", "Healthy", "PostTX"]
GENESETS = ["Hippo_core", "YAP_TAZ_target", "Mechanosensor", "Endo_junction"]
GS_LABEL = {"Hippo_core": "Hippo core", "YAP_TAZ_target": "YAP/TAZ targets",
            "Mechanosensor": "Mechanosensor", "Endo_junction": "Endothelial junction"}
SUB_COLORS = {"Sinusoidal": "#1F77B4", "Arterial": "#D62728",
              "Arteriolar": "#FF7F0E", "Other": "#7F7F7F"}
SUB_ORDER = ["Sinusoidal", "Arterial", "Arteriolar", "Other"]

def load(path):
    return list(csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"))

endo_scores = load(os.path.join(RES, "endo_scores.tsv"))
umap_endo = {r["cell"]: r for r in load(os.path.join(RES, "umap_endo_cells.tsv"))}
drift = {r["cell"]: r for r in load(os.path.join(RES, "01_global_drift_endo.tsv"))}
umap_all = load(os.path.join(RES, "umap_all_cells.tsv"))

# merged endo table
rows = []
for r in endo_scores:
    c = r["cell"]; u = umap_endo[c]; d = drift[c]
    rows.append({
        "cell": c, "x": float(u["UMAP1"]), "y": float(u["UMAP2"]),
        "disease": r["disease"], "subtype": r["endo_subtype"],
        "lib": float(d["libsize"]), "meanexp": float(d["meanexp"]),
        **{f"ssg_{g}": float(r[f"ssg_{g}"]) for g in GENESETS},
        **{f"aucell_{g}": float(r[f"aucell_{g}"]) for g in GENESETS},
        **{f"ucell_{g}": float(r[f"ucell_{g}"]) for g in GENESETS},
    })
N = len(rows)
print("endo cells:", N)

def rgb_save(fig, name):
    p = os.path.join(FIG, name)
    fig.savefig(p, bbox_inches="tight")
    # RGB copy
    from PIL import Image
    im = Image.open(p).convert("RGB")
    im.save(p.replace(".png", "_rgb.png"))
    return p

# =================== FIG 1: cohort overview ===================
fig = plt.figure(figsize=(14, 8.2))
gs = GridSpec(2, 12, figure=fig, hspace=0.35, wspace=1.1)
axA = fig.add_subplot(gs[0, 0:4]); axB = fig.add_subplot(gs[0, 4:8]); axC = fig.add_subplot(gs[0, 8:12])
axes_bottom = [fig.add_subplot(gs[1, i*3:(i+1)*3]) for i in range(4)]

# A: disease
for d in ORDER:
    sub = [r for r in rows if r["disease"] == d]
    axA.scatter([r["x"] for r in sub], [r["y"] for r in sub], s=5, alpha=0.6,
                color=DISEASE_COLORS[d], label=f"{DISPLAY[d]} ({len(sub):,})", rasterized=True)
axA.set_title("A. Disease group", fontweight="bold", loc="left")
axA.legend(fontsize=8, loc="upper left", frameon=True, framealpha=0.9, edgecolor="none", markerscale=2)
axA.set_xticks([]); axA.set_yticks([])

# B: subtype
for s in SUB_ORDER:
    sub = [r for r in rows if r["subtype"] == s]
    if sub:
        axB.scatter([r["x"] for r in sub], [r["y"] for r in sub], s=5, alpha=0.6,
                    color=SUB_COLORS[s], label=f"{s} ({len(sub):,})", rasterized=True)
axB.set_title("B. Annotated subtype", fontweight="bold", loc="left")
axB.legend(fontsize=8, loc="upper left", frameon=True, framealpha=0.9, edgecolor="none", markerscale=2)
axB.set_xticks([]); axB.set_yticks([])

# C: log10 library size
sc = axC.scatter([r["x"] for r in rows], [r["y"] for r in rows],
                 c=[math.log10(r["lib"]) for r in rows], cmap="viridis", s=5, alpha=0.6, rasterized=True)
axC.set_title("C. log10 library size", fontweight="bold", loc="left")
axC.set_xticks([]); axC.set_yticks([])
cb = fig.colorbar(sc, ax=axC, fraction=0.046, pad=0.04); cb.set_label("log10(library size)", fontsize=9)

# D-G: GSVA scores
letters = ["D", "E", "F", "G"]
for ax, gs_name, L in zip(axes_bottom, GENESETS, letters):
    vals = [r[f"ssg_{gs_name}"] for r in rows]
    sc = ax.scatter([r["x"] for r in rows], [r["y"] for r in rows], c=vals,
                    cmap="RdBu_r", s=4, alpha=0.65, vmin=-1.2, vmax=1.2, rasterized=True)
    ax.set_title(f"{L}. {GS_LABEL[gs_name]}", fontweight="bold", loc="left")
    ax.set_xticks([]); ax.set_yticks([])
    cb = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.04); cb.set_label("GSVA score", fontsize=8)
    cb.ax.tick_params(labelsize=7)

fig.suptitle("BM endothelial cells — cohort overview and per-cell GSVA scores", fontsize=13, fontweight="bold", y=0.98)
p = rgb_save(fig, "Fig1.png")
plt.close(fig)
print("Fig1 ->", p)

# =================== FIG 2: FDR annotated ===================
test = load(os.path.join(RES, "MF_vs_Control_test.tsv"))
fdr = {}
for r in test:
    if r["group"] == "MF_vs_Control":
        fdr[(r["method"], r["geneset"])] = float(r["fdr"])

SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
def fmt_fdr(x):
    if x >= 0.01:
        return f"{x:.2f}"
    m, e = f"{x:.1e}".split("e")
    e = int(e)
    if m.endswith(".0"):
        m = m[:-2]
    return f"{m}×10{str(e).translate(SUP)}"
def stars(x):
    return "***" if x < 0.001 else "**" if x < 0.01 else "*" if x < 0.05 else "ns"

methods = [("ssg_", "GSVA", "ssg"), ("aucell_", "AUCell", "aucell"), ("ucell_", "UCell", "ucell")]
dlt = {(r["method"], r["geneset"]): float(r["delta_median"]) for r in test if r["group"] == "MF_vs_Control"}
fig2, axes = plt.subplots(4, 3, figsize=(11, 13))
for i, gs_name in enumerate(GENESETS):
    for j, (prefix, mname, mkey) in enumerate(methods):
        ax = axes[i, j]
        col = f"{prefix}{gs_name}"
        data = [[float(r[col]) for r in rows if r["disease"] == d] for d in ORDER]
        bp = ax.boxplot(data, tick_labels=[DISPLAY[d] for d in ORDER], patch_artist=True,
                        widths=0.6, showfliers=False, medianprops=dict(color="black", linewidth=1.5))
        for patch, d in zip(bp["boxes"], ORDER):
            patch.set_facecolor(DISEASE_COLORS[d]); patch.set_alpha(0.75)
        for k, d in enumerate(ORDER):
            y = np.array(data[k])
            ax.scatter(np.random.normal(k + 1, 0.04, size=len(y)), y, s=3, color=DISEASE_COLORS[d], alpha=0.25, zorder=3)
        if j == 0:
            ax.set_ylabel(GS_LABEL[gs_name], fontweight="bold")
        if i == 0:
            ax.set_title(mname, fontweight="bold")
        ax.set_xticklabels([DISPLAY[d] for d in ORDER], rotation=20, fontsize=9)
        ax.annotate(("↓ MF" if dlt[(mkey, gs_name)] < 0 else "↑ MF"),
                    xy=(0.03, 0.94), xycoords="axes fraction",
                    fontsize=9, color="#444444", ha="left", va="top",
                    bbox=dict(boxstyle="round", fc="white", ec="none", alpha=0.8))
        f = fdr[(mkey, gs_name)]
        ax.annotate(f"{stars(f)} FDR {fmt_fdr(f)}",
                    xy=(0.97, 0.94), xycoords="axes fraction",
                    fontsize=8, color="#444444", ha="right", va="top",
                    bbox=dict(boxstyle="round", fc="white", ec="none", alpha=0.8))
        ax.axhline(0, color="gray", lw=0.6, ls="--")
fig2.suptitle("Disease-group distributions by scoring method — method-dependent directional conflict",
              fontsize=13, fontweight="bold", y=0.995)
fig2.tight_layout(rect=[0, 0, 1, 0.98])
p = rgb_save(fig2, "Fig2.png")
plt.close(fig2)
print("Fig2 ->", p)

# =================== FIG 4: A/B/C ===================
endo_drift = load(os.path.join(RES, "01_global_drift_endo.tsv"))
lib = {d: [float(r["libsize"]) for r in endo_drift if r["group"] == d] for d in ORDER}
mexp = {d: [float(r["meanexp"]) for r in endo_drift if r["group"] == d] for d in ORDER}
pooled_lib = sorted(lib["Healthy"] + lib["PostTX"])
pooled_med = float(np.median(pooled_lib))
pooled_mexp = float(np.median(mexp["Healthy"] + mexp["PostTX"]))
print("pooled lib median", pooled_med, "pooled meanexp median", round(pooled_mexp, 4))

fig4 = plt.figure(figsize=(16, 5.4))
gsp = GridSpec(1, 3, figure=fig4, width_ratios=[1.0, 1.45, 0.9], wspace=0.32)
axA = fig4.add_subplot(gsp[0]); axB = fig4.add_subplot(gsp[1]); axC = fig4.add_subplot(gsp[2])

# A
data = [lib[d] for d in ORDER]
bp = axA.boxplot(data, tick_labels=[DISPLAY[d] for d in ORDER], patch_artist=True, widths=0.6, showfliers=False)
for patch, d in zip(bp["boxes"], ORDER):
    patch.set_facecolor(DISEASE_COLORS[d]); patch.set_alpha(0.75)
for k, d in enumerate(ORDER):
    y = np.array(lib[d])
    axA.scatter(np.random.normal(k + 1, 0.04, size=len(y)), y, s=3, color=DISEASE_COLORS[d], alpha=0.2, zorder=3)
medians = [float(np.median(lib[d])) for d in ORDER]
for k, m in enumerate(medians):
    ytop_k = max(lib[ORDER[k]]) * 1.01
    axA.annotate(f"median {int(round(m)):,}", xy=(k + 1, ytop_k), ha="center", va="bottom", fontsize=8.5, color="#333")
axA.axhline(pooled_med, color="#555555", ls="--", lw=1.1)
axA.set_xlim(0.45, 4.05)
axA.annotate(f"pooled\ncontrol\n{int(pooled_med):,}", xy=(3.52, pooled_med), ha="left", va="center",
             fontsize=8.5, color="#333",
             bbox=dict(boxstyle="round", fc="white", ec="none", alpha=0.9))
axA.set_ylim(top=max(max(lib[d]) for d in ORDER) * 1.13)
axA.set_ylabel("library size (total counts)")
axA.set_title("A. Endothelial library size", fontweight="bold")
axA.set_xticklabels([DISPLAY[d] for d in ORDER], rotation=15)

# B: per-lineage library size
lineages = ["MSCs", "Endothelial-cells", "OLCs", "Pericytes"]
lin_lab = ["MSCs", "Endothelial", "OLCs", "Pericytes"]
by = {}
for lin in lineages:
    for d in ORDER:
        by[(lin, d)] = [float(r["total_counts"]) for r in umap_all
                        if r["cell_annotation"] == lin and r["disease"] == d]
offsets = {"MF": -0.25, "Healthy": 0.0, "PostTX": 0.25}
for xi, lin in enumerate(lineages):
    for d in ORDER:
        vals = by[(lin, d)]
        if not vals:
            continue
        pos = xi + 1 + offsets[d]
        bp = axB.boxplot([vals], positions=[pos], widths=0.22, patch_artist=True, showfliers=False,
                         medianprops=dict(color="black", linewidth=1.2))
        bp["boxes"][0].set_facecolor(DISEASE_COLORS[d]); bp["boxes"][0].set_alpha(0.8)
    mf_med = float(np.median(by[(lin, "MF")]))
    pool = sorted(by[(lin, "Healthy")] + by[(lin, "PostTX")])
    ratio = float(np.median(pool)) / mf_med
    ytop = max(max(by[(lin, d)]) for d in ORDER) * 1.06
    axB.annotate(f"{ratio:.2f}×", xy=(xi + 1, ytop), ha="center", fontsize=9.5, color="#333", fontweight="bold")
axB.set_xticks(range(1, len(lineages) + 1))
axB.set_xticklabels(lin_lab)
axB.set_ylabel("library size (total counts)")
axB.set_title("B. Per-lineage library size (all stromal cells)", fontweight="bold")
from matplotlib.patches import Patch
axB.legend(handles=[Patch(facecolor=DISEASE_COLORS[d], label=DISPLAY[d]) for d in ORDER],
           fontsize=8, frameon=False, loc="upper right")
axB.set_ylim(top=max(max(by[(lin, d)]) for lin in lineages for d in ORDER) * 1.14)

# C: mean log-expression
data = [mexp[d] for d in ORDER]
bp = axC.boxplot(data, tick_labels=[DISPLAY[d] for d in ORDER], patch_artist=True, widths=0.6, showfliers=False)
for patch, d in zip(bp["boxes"], ORDER):
    patch.set_facecolor(DISEASE_COLORS[d]); patch.set_alpha(0.75)
for k, d in enumerate(ORDER):
    y = np.array(mexp[d])
    axC.scatter(np.random.normal(k + 1, 0.04, size=len(y)), y, s=3, color=DISEASE_COLORS[d], alpha=0.2, zorder=3)
med_m = [float(np.median(mexp[d])) for d in ORDER]
for k, m in enumerate(med_m):
    ytop_k = max(mexp[ORDER[k]]) * 1.005
    axC.annotate(f"median {m:.3f}", xy=(k + 1, ytop_k), ha="center", va="bottom", fontsize=8.5, color="#333")
axC.set_ylim(top=max(max(mexp[d]) for d in ORDER) * 1.22)
axC.set_ylabel("mean log-expression per cell")
axC.set_title("C. Mean log-expression", fontweight="bold")
axC.set_xticklabels([DISPLAY[d] for d in ORDER], rotation=15)

fig4.suptitle("Global transcriptional offset", fontsize=13, fontweight="bold", y=1.0)
fig4.tight_layout(rect=[0, 0, 1, 0.96])
p = rgb_save(fig4, "Fig4.png")
plt.close(fig4)
print("Fig4 ->", p)
print("medians lib:", [int(round(m)) for m in medians], "meanexp:", [round(m, 3) for m in med_m])
