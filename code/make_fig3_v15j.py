# -*- coding: utf-8 -*-
"""v15j Fig. 3 (pure matplotlib): A cell-type specificity heatmap + B GSVA vs AUCell scatter.
Replaces the legacy pandas/seaborn script; x-axis label is GSVA (not GSVA / ssGSEA)."""
import os, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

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
DISEASE_LABEL = {"MF": "MF", "Healthy": "Remission", "PostTX": "PostTX"}
ORDER = ["MF", "Healthy", "PostTX"]
GENESETS = ["Hippo_core", "YAP_TAZ_target", "Mechanosensor", "Endo_junction"]
GS_LABEL = {"Hippo_core": "Hippo core", "YAP_TAZ_target": "YAP/TAZ targets",
            "Mechanosensor": "Mechanosensor", "Endo_junction": "Endothelial junction"}
CELLTYPES = ["Endothelial-cells", "MSCs", "OLCs", "Pericytes"]

def load(path):
    return list(csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"))

spec = load(os.path.join(RES, "specificity_meanexp.tsv"))
endo = load(os.path.join(RES, "endo_scores.tsv"))

# ---------- A: heatmap ----------
mat = np.full((len(GENESETS), len(CELLTYPES)), np.nan)
for r in spec:
    if r["geneset"] in GENESETS and r["celltype"] in CELLTYPES:
        mat[GENESETS.index(r["geneset"]), CELLTYPES.index(r["celltype"])] = float(r["mean_logexp"])

fig3a, ax = plt.subplots(figsize=(8, 4.2))
im = ax.imshow(mat, cmap="YlGnBu", aspect="auto")
ax.set_xticks(range(len(CELLTYPES))); ax.set_xticklabels(CELLTYPES, rotation=20, ha="right")
ax.set_yticks(range(len(GENESETS))); ax.set_yticklabels([GS_LABEL[g] for g in GENESETS])
for i in range(mat.shape[0]):
    for j in range(mat.shape[1]):
        v = mat[i, j]
        ax.text(j, i, f"{v:.3f}", ha="center", va="center", fontsize=10,
                color="white" if v > np.nanmax(mat) * 0.6 else "black")
cb = fig3a.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
cb.set_label("mean log-expression")
ax.set_title("A. Mean log-expression by cell type (endothelial restriction)", fontweight="bold")
ax.set_xlabel(""); ax.set_ylabel("")
fig3a.tight_layout()
pA = os.path.join(FIG, "_Fig3A_v15j.png")
fig3a.savefig(pA, bbox_inches="tight", dpi=300)
plt.close(fig3a)

# ---------- B: GSVA vs AUCell scatter ----------
fig3b, axes = plt.subplots(2, 2, figsize=(9, 8))
for ax, gs in zip(axes.flat, GENESETS):
    x = np.array([float(r[f"ssg_{gs}"]) for r in endo])
    y = np.array([float(r[f"aucell_{gs}"]) for r in endo])
    dis = np.array([r["disease"] for r in endo])
    for d in ORDER:
        m = dis == d
        ax.scatter(x[m], y[m], s=4, alpha=0.4, color=DISEASE_COLORS[d],
                   label=DISEASE_LABEL[d], rasterized=True)
    ax.set_title(GS_LABEL[gs], fontweight="bold")
    ax.set_xlabel("GSVA"); ax.set_ylabel("AUCell")
    if gs == "Hippo_core":
        ax.legend(fontsize=8, loc="upper right", frameon=False)
fig3b.suptitle("B. GSVA vs AUCell per-cell scores — systematic directional divergence",
               fontsize=12, fontweight="bold", y=0.98)
fig3b.tight_layout(rect=[0, 0, 1, 0.96])
pB = os.path.join(FIG, "_Fig3B_v15j.png")
fig3b.savefig(pB, bbox_inches="tight", dpi=300)
plt.close(fig3b)

# ---------- combine A + B ----------
imA = Image.open(pA); imB = Image.open(pB)
w = max(imA.width, imB.width); h = imA.height + imB.height + 20
canvas = Image.new("RGB", (w, h), "white")
canvas.paste(imA, ((w - imA.width) // 2, 0))
canvas.paste(imB, ((w - imB.width) // 2, imA.height + 20))
out = os.path.join(FIG, "Fig3.png")
canvas.save(out, dpi=(300, 300))
os.remove(pA); os.remove(pB)
print("Fig3 ->", out, canvas.size)
