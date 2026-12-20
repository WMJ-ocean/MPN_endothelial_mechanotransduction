#!/usr/bin/env python3
"""Fig 5: four-method direction comparison for endothelial YAP/TAZ-target / junction signal.
Top row: 1x4 boxplots (GSVA, AUCell, UCell, VIPER aREA) of per-cell score, MF vs Control.
Bottom: (A) VIPER NES vs library size, (B) AUCell YAP/TAZ vs library size -- opposite slopes;
(C) signed Cliff's delta per method (direction summary); (D) mechanism note.
"""
import pandas as pd, numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

BASE = "E:/WorkBuddy/2026-10-14-23-35-01/outputs/pv_hotspot/MPN_mechano_YAP"
SCORE = f"{BASE}/03_results/step1_endo_score/endo_scores.tsv"
VIP   = f"{BASE}/03_results/step1_endo_score/03_viper_cells.tsv"
OUT   = f"{BASE}/04_figs/Fig5_four_method_direction.png"

# 负号统一用 U+2212（与图注、正文一致）；原先 :+.2f 给出的是 ASCII 连字符
def signed(v, nd=2):
    return f"{v:+.{nd}f}".replace("-", "\u2212")

sc = pd.read_csv(SCORE, sep="\t")
vp = pd.read_csv(VIP, sep="\t")
# libsize lives only in the viper file; merge by cell
sc = sc.merge(vp[["cell", "libsize"]], on="cell", how="left")
# group
sc["grp"] = np.where(sc["disease"] == "MF", "MF", "Control")

METHODS = [
    ("GSVA (value-weighted)",  "ssg_YAP_TAZ_target",   sc),
    ("AUCell (detected-rank)", "aucell_YAP_TAZ_target", sc),
    ("UCell (detected-rank)",   "ucell_YAP_TAZ_target",  sc),
    ("VIPER aREA (full-rank)",  "viper_complex",        vp),
]
COL = {"MF": "#C0392B", "Control": "#2C5F8A"}  # red=MF, blue=control

def cliff(a, b):
    a = np.asarray(a); b = np.asarray(b)
    gt = (a[:, None] > b[None, :]).sum()
    eq = (a[:, None] == b[None, :]).sum()
    return (2 * gt + eq) / (len(a) * len(b)) - 1

rows = []
for name, col, df in METHODS:
    mf = df.loc[df["grp"] == "MF", col].values
    ct = df.loc[df["grp"] == "Control", col].values
    _, p = stats.mannwhitneyu(mf, ct, alternative="two-sided")
    d  = np.median(mf) - np.median(ct)
    cd = cliff(mf, ct)
    rows.append((name, d, cd, p, "+" if d > 0 else "-"))
res = pd.DataFrame(rows, columns=["method", "delta", "cliff", "p", "sign"])
# FDR 必须与正文/Table 2 同源，不在此处另算 BH：
#  - GSVA/AUCell/UCell 取 MF_vs_Control_test.tsv（BH 族为 gene-set × method × contrast 的 36 个检验）
#  - VIPER aREA 取 03e_viper_regulon_filtered.tsv 的 viper_complex_full.raw_fdr
# 原先对 4 个 YAP/TAZ 检验单独做 BH，图上得到 1.0e-11 / 3.7e-12，而正文写的是 4.2e-11 / 1.6e-11。
_fd = pd.read_csv(f"{BASE}/03_results/step1_endo_score/MF_vs_Control_test.tsv", sep="\t")
_fd = _fd[(_fd["group"] == "MF_vs_Control") & (_fd["geneset"] == "YAP_TAZ_target")].set_index("method")["fdr"]
_vg = pd.read_csv(f"{BASE}/03_results/step1_endo_score/03e_viper_regulon_filtered.tsv", sep="\t").set_index("score")
FDR_SRC = {
    "GSVA (value-weighted)":  float(_fd["ssg"]),
    "AUCell (detected-rank)": float(_fd["aucell"]),
    "UCell (detected-rank)":  float(_fd["ucell"]),
    "VIPER aREA (full-rank)": float(_vg.loc["viper_complex_full", "raw_fdr"]),
}
res["fdr"] = res["method"].map(FDR_SRC)
assert res["fdr"].notna().all()

# ---------- figure ----------
fig = plt.figure(figsize=(14.5, 10.5))
gs = GridSpec(2, 4, height_ratios=[2.1, 1.35], hspace=0.42, wspace=0.34)
axb = [fig.add_subplot(gs[0, i]) for i in range(4)]
ax_s1, ax_s2, ax_s3, ax_s4 = [fig.add_subplot(gs[1, i]) for i in range(4)]

SHORT = {"GSVA (value-weighted)": "GSVA", "AUCell (detected-rank)": "AUCell",
         "UCell (detected-rank)": "UCell", "VIPER aREA (full-rank)": "VIPER aREA"}
# top: boxplots
for ax, (name, col, df) in zip(axb, METHODS):
    data = [df.loc[df["grp"] == g, col].values for g in ["Control", "MF"]]
    bp = ax.boxplot(data, tick_labels=["Control", "MF"], patch_artist=True,
                    widths=0.6, medianprops=dict(color="black", lw=1.5),
                    flierprops=dict(marker=".", ms=2, alpha=0.3))
    for patch, g in zip(bp["boxes"], ["Control", "MF"]):
        patch.set_facecolor(COL[g]); patch.set_alpha(0.75)
    r = res.loc[res["method"] == name].iloc[0]
    arrow = "▲ MF higher" if r["sign"] == "+" else "▼ MF lower"
    ax.set_title(f"{SHORT[name]}\n{arrow}  (FDR={r['fdr']:.1e})", fontsize=10, fontweight="bold")
    ax.tick_params(labelsize=8.5)
    ax.set_xticklabels(["Control", "MF"], fontsize=9)

axb[0].set_ylabel("per-cell YAP/TAZ-target score", fontsize=9.5)
fig.suptitle("Fig. 5  Four scoring paradigms split on direction for MF endothelium\n"
             "(YAP/TAZ-target program; all four highly significant, but directions disagree)",
             fontsize=12, fontweight="bold")

# bottom A: VIPER vs libsize
ax_s1.scatter(vp["libsize"], vp["viper_complex"], c=vp["grp"].map(COL), s=9, alpha=0.35)
m, b = np.polyfit(vp["libsize"], vp["viper_complex"], 1)
xs = np.linspace(vp["libsize"].min(), vp["libsize"].max(), 50)
ax_s1.plot(xs, m * xs + b, "k--", lw=1.2)
rho = stats.spearmanr(vp["libsize"], vp["viper_complex"]).statistic
ax_s1.set_title(f"VIPER aREA  vs  library size\nSpearman ρ = {signed(rho)}", fontsize=9.5)
ax_s1.set_xlabel("library size", fontsize=9); ax_s1.set_ylabel("NES", fontsize=9)
ax_s1.tick_params(labelsize=8.5); ax_s1.set_xticks(np.linspace(vp["libsize"].min(), vp["libsize"].max(), 5))
ax_s1.ticklabel_format(axis="x", style="sci", scilimits=(3,3))

# bottom B: AUCell vs libsize
ax_s2.scatter(sc["libsize"], sc["aucell_YAP_TAZ_target"], c=sc["grp"].map(COL), s=9, alpha=0.35)
m2, b2 = np.polyfit(sc["libsize"], sc["aucell_YAP_TAZ_target"], 1)
ax_s2.plot(xs, m2 * xs + b2, "k--", lw=1.2)
rho2 = stats.spearmanr(sc["libsize"], sc["aucell_YAP_TAZ_target"]).statistic
ax_s2.set_title(f"AUCell  vs  library size\nSpearman ρ = {signed(rho2)}", fontsize=9.5)
ax_s2.set_xlabel("library size", fontsize=9); ax_s2.set_ylabel("AUC", fontsize=9)
ax_s2.tick_params(labelsize=8.5); ax_s2.set_xticks(np.linspace(sc["libsize"].min(), sc["libsize"].max(), 5))
ax_s2.ticklabel_format(axis="x", style="sci", scilimits=(3,3))

# bottom C: Cliff's delta per method
ax_s3.axvline(0, color="gray", lw=0.8)
cols = ["#C0392B" if d > 0 else "#2C5F8A" for d in res["cliff"]]
ax_s3.barh([SHORT[x] for x in res["method"]], res["cliff"], color=cols, alpha=0.85)
ax_s3.set_xlabel("Cliff's δ  (MF − Control)", fontsize=9)
ax_s3.set_title("Direction summary (effect size)", fontsize=9.5)
ax_s3.tick_params(labelsize=8.5)
ax_s3.set_xlim(-0.6, 0.6)

# bottom D: mechanism text
ax_s4.axis("off")
txt = ("MECHANISM\n"
       "MF endothelium shows a ~2× global drop in\n"
       "transcript abundance vs pooled controls\n"
       "(library size 3,896 vs 8,286).\n\n"
       "• Value-weighted (GSVA) & full-rank (VIPER)\n"
       "   → MF LOWER\n"
       "• Detected-gene rank (AUCell / UCell) → MF HIGHER\n\n"
       "Opposite signs are the SAME depth shift seen\n"
       "through different backgrounds. After library-size\n"
       "residualization all four methods lose significance,\n"
       "so no robust endothelium-autonomous YAP/TAZ\n"
       "remodeling is supported by this cohort.")
ax_s4.text(0.03, 0.99, txt, va="top", ha="left", fontsize=8.6, family="monospace",
           bbox=dict(boxstyle="round", fc="#F4F6F8", ec="#888", pad=0.6))

# legend
from matplotlib.patches import Patch
leg = [Patch(facecolor=COL["MF"], label="MF"), Patch(facecolor=COL["Control"], label="Control")]
fig.legend(handles=leg, loc="lower center", ncol=2, fontsize=8.5, frameon=False,
           bbox_to_anchor=(0.5, 0.005))

plt.savefig(OUT, dpi=300, bbox_inches="tight")
print("WROTE", OUT)
print(res.to_string(index=False))
print("VIPER rho=%.3f  AUCell rho=%.3f" % (rho, rho2))
