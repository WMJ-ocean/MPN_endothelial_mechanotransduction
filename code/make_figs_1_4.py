# -*- coding: utf-8 -*-
"""Generate Fig1-Fig4 for MPN endothelial mechanotransduction manuscript.
Style aligned with Fig5. Data: GSE241825 main cohort only (no validation data needed)."""
import os, numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import seaborn as sns

BASE = "C:/Users/Hero/WorkBuddy/2026-10-14-23-35-01/outputs/pv_hotspot/MPN_mechano_YAP"
RES  = os.path.join(BASE, "03_results/step1_endo_score")
FIG  = os.path.join(BASE, "04_figs")
os.makedirs(FIG, exist_ok=True)

# ---- style ----
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 11,
    "axes.titlesize": 12, "axes.labelsize": 11,
    "figure.dpi": 300, "savefig.dpi": 300,
    "axes.spines.top": False, "axes.spines.right": False,
})
DISEASE_COLORS = {"MF": "#C0392B", "Healthy": "#27AE60", "PostTX": "#2980B9"}
ORDER = ["MF", "Healthy", "PostTX"]
GENESETS = ["Hippo_core", "YAP_TAZ_target", "Mechanosensor", "Endo_junction"]
GS_LABEL = {"Hippo_core": "Hippo core", "YAP_TAZ_target": "YAP/TAZ targets",
            "Mechanosensor": "Mechanosensor", "Endo_junction": "Endothelial junction"}

# ---- load ----
endo_scores = pd.read_csv(os.path.join(RES, "endo_scores.tsv"), sep="\t")
umap_endo   = pd.read_csv(os.path.join(RES, "umap_endo_cells.tsv"), sep="\t")
umap_all    = pd.read_csv(os.path.join(RES, "umap_all_cells.tsv"), sep="\t")
spec        = pd.read_csv(os.path.join(RES, "specificity_meanexp.tsv"), sep="\t")

endo = endo_scores.merge(umap_endo[["cell","UMAP1","UMAP2"]], on="cell", how="left")
# endo libsize from total_counts in umap_all (disease already in umap_endo)
endo_lib = umap_endo.merge(umap_all[["cell","total_counts"]], on="cell", how="left")

# =================== FIG 1: UMAP colored by 4 ssGSEA scores ===================
fig1, axes = plt.subplots(2, 2, figsize=(9, 8))
for ax, gs in zip(axes.flat, GENESETS):
    col = f"ssg_{gs}"
    sc = ax.scatter(endo["UMAP1"], endo["UMAP2"], c=endo[col], cmap="RdBu_r",
                    s=5, alpha=0.65, vmin=-1.2, vmax=1.2)
    ax.set_title(GS_LABEL[gs], fontweight="bold")
    ax.set_xticks([]); ax.set_yticks([])
    cb = fig1.colorbar(sc, ax=ax, fraction=0.046, pad=0.04)
    cb.set_label("ssGSEA score", fontsize=9)
fig1.suptitle("BM endothelial cells — mechanotransduction gene-set scores (ssGSEA)",
              fontsize=13, fontweight="bold", y=0.98)
fig1.tight_layout(rect=[0, 0, 1, 0.96])
fig1.savefig(os.path.join(FIG, "Fig1.png"), bbox_inches="tight")
plt.close(fig1)

# =================== FIG 2: 3 methods x 4 genesets boxplots ===================
methods = [("ssg_", "GSVA / ssGSEA"), ("aucell_", "AUCell"), ("ucell_", "UCell")]
fig2, axes = plt.subplots(4, 3, figsize=(11, 13))
for i, gs in enumerate(GENESETS):
    for j, (prefix, mname) in enumerate(methods):
        ax = axes[i, j]
        col = f"{prefix}{gs}"
        data = [endo[endo["disease"] == d][col].dropna().values for d in ORDER]
        bp = ax.boxplot(data, tick_labels=ORDER, patch_artist=True,
                        widths=0.6, showfliers=False, medianprops=dict(color="black", linewidth=1.5))
        for patch, d in zip(bp["boxes"], ORDER):
            patch.set_facecolor(DISEASE_COLORS[d]); patch.set_alpha(0.75)
        for k, d in enumerate(ORDER):
            y = data[k]
            ax.scatter(np.random.normal(k+1, 0.04, size=len(y)), y, s=3, color=DISEASE_COLORS[d], alpha=0.25, zorder=3)
        if j == 0:
            ax.set_ylabel(GS_LABEL[gs], fontweight="bold")
        if i == 0:
            ax.set_title(mname, fontweight="bold")
        ax.set_xticklabels(ORDER, rotation=20, fontsize=9)
        # annotate MF median direction vs Healthy
        m_mf = np.median(data[0]); m_h = np.median(data[1])
        ax.annotate(("↓ MF" if m_mf < m_h else "↑ MF"),
                    xy=(0.03, 0.94), xycoords="axes fraction",
                    fontsize=9, color="#444444", ha="left", va="top",
                    bbox=dict(boxstyle="round", fc="white", ec="none", alpha=0.8))
        ax.axhline(0, color="gray", lw=0.6, ls="--")
fig2.suptitle("Disease-group distributions by scoring method — method-dependent directional conflict",
              fontsize=13, fontweight="bold", y=0.995)
fig2.tight_layout(rect=[0, 0, 1, 0.98])
fig2.savefig(os.path.join(FIG, "Fig2.png"), bbox_inches="tight")
plt.close(fig2)

# =================== FIG 3A: cell-type specificity heatmap ===================
pivot = spec.pivot(index="geneset", columns="celltype", values="mean_logexp")
pivot = pivot.reindex(GENESETS)
pivot = pivot.rename(index=GS_LABEL)
fig3a, ax = plt.subplots(figsize=(8, 4.2))
sns.heatmap(pivot, annot=True, fmt=".3f", cmap="YlGnBu", ax=ax,
            cbar_kws={"label": "mean log-expression"}, linewidths=0.5)
ax.set_title("A. Mean log-expression by cell type (endothelial restriction)", fontweight="bold")
ax.set_xlabel(""); ax.set_ylabel("")
fig3a.tight_layout()
fig3a.savefig(os.path.join(FIG, "_Fig3A.png"), bbox_inches="tight")
plt.close(fig3a)

# =================== FIG 3B: GSVA vs AUCell scatter (2x2) ===================
fig3b, axes = plt.subplots(2, 2, figsize=(9, 8))
for ax, gs in zip(axes.flat, GENESETS):
    x = endo[f"ssg_{gs}"]; y = endo[f"aucell_{gs}"]
    for d in ORDER:
        m = endo["disease"] == d
        ax.scatter(x[m], y[m], s=4, alpha=0.4, color=DISEASE_COLORS[d], label=d, rasterized=True)
    ax.set_title(GS_LABEL[gs], fontweight="bold")
    ax.set_xlabel("GSVA / ssGSEA"); ax.set_ylabel("AUCell")
    if gs == "Hippo_core":
        ax.legend(fontsize=8, loc="upper right", frameon=False)
fig3b.suptitle("B. GSVA vs AUCell per-cell scores — systematic directional divergence",
               fontsize=12, fontweight="bold", y=0.98)
fig3b.tight_layout(rect=[0, 0, 1, 0.96])
fig3b.savefig(os.path.join(FIG, "_Fig3B.png"), bbox_inches="tight")
plt.close(fig3b)

# combine 3A + 3B into Fig3
from PIL import Image
imA = Image.open(os.path.join(FIG, "_Fig3A.png"))
imB = Image.open(os.path.join(FIG, "_Fig3B.png"))
w = max(imA.width, imB.width); h = imA.height + imB.height + 20
canvas = Image.new("RGB", (w, h), "white")
canvas.paste(imA, ((w-imA.width)//2, 0))
canvas.paste(imB, ((w-imB.width)//2, imA.height + 20))
canvas.save(os.path.join(FIG, "Fig3.png"))
os.remove(os.path.join(FIG, "_Fig3A.png")); os.remove(os.path.join(FIG, "_Fig3B.png"))

# =================== FIG 4A: endothelial library size by disease ===================
fig4a, ax = plt.subplots(figsize=(5.5, 5))
data = [endo_lib[endo_lib["disease"] == d]["total_counts"].dropna().values for d in ORDER]
bp = ax.boxplot(data, tick_labels=ORDER, patch_artist=True, widths=0.6, showfliers=False)
for patch, d in zip(bp["boxes"], ORDER):
    patch.set_facecolor(DISEASE_COLORS[d]); patch.set_alpha(0.75)
for k, d in enumerate(ORDER):
    y = data[k]
    ax.scatter(np.random.normal(k+1, 0.04, size=len(y)), y, s=3, color=DISEASE_COLORS[d], alpha=0.2, zorder=3)
medians = [np.median(y) for y in data]
for k, m in enumerate(medians):
    ax.annotate(f"median {int(m):,}", xy=(k+1, m), textcoords="offset points",
                xytext=(0, 8), ha="center", fontsize=9, color="#333")
ax.set_ylabel("library size (total counts)")
ax.set_title("A. Endothelial library size by disease group", fontweight="bold")
ax.set_xticklabels(ORDER, rotation=15)

# =================== FIG 4B: UMAP all stromal cells by total counts ===================
fig4b, ax = plt.subplots(figsize=(6, 5))
tc = umap_all["total_counts"]
sc = ax.scatter(umap_all["UMAP1"], umap_all["UMAP2"], c=np.log10(tc), cmap="viridis",
                s=4, alpha=0.6)
ax.set_title("B. All stromal cells — total counts", fontweight="bold")
ax.set_xticks([]); ax.set_yticks([])
cb = fig4b.colorbar(sc, ax=ax, fraction=0.046, pad=0.04); cb.set_label("log10(total counts)")

fig4 = plt.figure(figsize=(12, 5.2))
from matplotlib.gridspec import GridSpec
gsp = GridSpec(1, 2, figure=fig4, width_ratios=[1, 1.1])
axA = fig4.add_subplot(gsp[0]); axB = fig4.add_subplot(gsp[1])
# redraw 4A into axA
for patch, d in zip(axA.boxplot(data, tick_labels=ORDER, patch_artist=True, widths=0.6, showfliers=False)["boxes"], ORDER):
    patch.set_facecolor(DISEASE_COLORS[d]); patch.set_alpha(0.75)
for k, d in enumerate(ORDER):
    y = data[k]
    axA.scatter(np.random.normal(k+1, 0.04, size=len(y)), y, s=3, color=DISEASE_COLORS[d], alpha=0.2, zorder=3)
for k, m in enumerate(medians):
    ytop = np.max(data[k]) * 1.04
    axA.annotate(f"median {int(m):,}", xy=(k+1, ytop), ha="center", fontsize=9, color="#333")
axA.set_ylim(top=np.max([np.max(d) for d in data]) * 1.15)
axA.set_ylabel("library size (total counts)"); axA.set_title("A. Endothelial library size", fontweight="bold")
axA.set_xticklabels(ORDER, rotation=15)
sc = axB.scatter(umap_all["UMAP1"], umap_all["UMAP2"], c=np.log10(tc), cmap="viridis", s=4, alpha=0.6)
axB.set_title("B. All stromal cells — total counts", fontweight="bold")
axB.set_xticks([]); axB.set_yticks([])
cb = fig4.colorbar(sc, ax=axB, fraction=0.046, pad=0.04, shrink=0.85); cb.set_label("log10(total counts)")
fig4.suptitle("Global transcriptional offset", fontsize=13, fontweight="bold", y=0.99)
fig4.tight_layout(rect=[0, 0, 1, 0.97])
fig4.savefig(os.path.join(FIG, "Fig4.png"), bbox_inches="tight")
plt.close(fig4)

print("DONE: Fig1-4 written to", FIG)
print("endo cells:", len(endo), "| all cells:", len(umap_all))
print("libsize medians MF/Healthy/PostTX:", [int(m) for m in medians])
