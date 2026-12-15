#!/usr/bin/env python3
"""
Membrane gene panel analysis: soleus vs tibialis anterior (TA), RR-23 spaceflight mice.

Question
    Do calcium-handling genes, mechanosensitive channels and excitability channels
    (Na+, K+, Cl-) change in the same way in soleus and tibialis anterior after
    38 days of spaceflight (flight vs habitat ground control)?

Input (NASA OSDR / GeneLab processed tables, one per muscle):
    soleus  = OSD-770 (GLDS-673)  ..._differential_expression_GLbulkRNAseq.csv
    TA      = OSD-576 (GLDS-570)  ..._differential_expression_GLbulkRNAseq.csv

Usage
    python membrane_panel_analysis.py SOLEUS_CSV TA_CSV [OUTPUT_DIR]

Everything the analysis does is in this file; the gene panels are defined once,
below, before any results are looked at.
"""
import os
import re
import sys

import logging

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)   # silence missing-font warnings
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
from scipy.stats import fisher_exact, norm, spearmanr

# ----------------------------------------------------------------------------
# 0. Settings
# ----------------------------------------------------------------------------
SOL_FILE = sys.argv[1] if len(sys.argv) > 1 else "GLDS-673_rna_seq_differential_expression_GLbulkRNAseq.csv"
TA_FILE = sys.argv[2] if len(sys.argv) > 2 else "GLDS-570_rna_seq_differential_expression_GLbulkRNAseq.csv"
OUT = sys.argv[3] if len(sys.argv) > 3 else "results"
os.makedirs(OUT, exist_ok=True)

ALPHA = 0.05          # adjusted p-value (Benjamini-Hochberg, from NASA's DESeq2 output)
STRICT_LFC = 1.5      # |log2 fold change| used by the TA preprint (strict version)
MIN_MEAN = 10         # gene counts as "expressed" if its mean normalised count >= 10 in any group

# NASA column names: "Log2fc_(A)v(B)" is log2(A / B). We use Space Flight vs Ground Control.
L = "Log2fc_(Space Flight)v(Ground Control)"
P = "Adj.p.value_(Space Flight)v(Ground Control)"
S = "Stat_(Space Flight)v(Ground Control)"
P_CTL = "Adj.p.value_(Ground Control)v(Vivarium Control)"   # housing control check
MEANS = ["Group.Mean_(Space Flight)", "Group.Mean_(Ground Control)", "Group.Mean_(Vivarium Control)"]

# Colours: blue = soleus, orange = tibialis anterior (same everywhere).
BLUE, ORANGE, INK, GREY = "#257de0", "#f47230", "#191919", "#9c9c9c"
INK2, GRID = "#666666", "#e7e7e7"
plt.rcParams.update({
    "font.family": ["Arial", "Helvetica", "DejaVu Sans"],
    "axes.edgecolor": "#c2c2c2", "axes.labelcolor": INK2, "xtick.color": INK2,
    "ytick.color": INK2, "text.color": INK, "axes.spines.top": False,
    "axes.spines.right": False,
})

# ----------------------------------------------------------------------------
# 1. Gene panels (mouse gene symbols). Fixed in advance.
#    Based on standard gene-family nomenclature (HGNC / MGI / IUPHAR families).
#    Check them against IUPHAR/BPS Guide to Pharmacology before you cite them.
# ----------------------------------------------------------------------------
CALCIUM = {
    "Atp2a1", "Atp2a2", "Atp2a3", "Pln", "Sln", "Ryr1", "Ryr2", "Ryr3", "Casq1", "Casq2",
    "Cacna1s", "Cacnb1", "Cacng1", "Cacna2d1", "Stac3", "Jph1", "Jph2", "Trdn", "Jsrp1",
    "Stim1", "Stim2", "Orai1", "Orai2", "Orai3", "Atp2b1", "Atp2b4", "Slc8a1", "Slc8a3",
}
MECHANO = {
    "Piezo1", "Piezo2", "Trpv1", "Trpv2", "Trpv4", "Trpc1", "Trpc3", "Trpc6", "Trpa1", "Trpm7",
    "Tmem63a", "Tmem63b", "Kcnk2", "Kcnk4", "Kcnk10", "Pkd2", "Asic1", "Asic2", "Asic3",
}
CHLORIDE = {"Clcn1", "Clcn2", "Clcnka", "Clcnkb"}
# Na+ alpha/beta subunits, voltage-gated and other K+ channel families, HCN channels
EXCIT_REGEX = re.compile(
    r"^(Scn\d+[ab]|Kcn[a-h]\d+|Kcnab\d|Kcnj\d+|Kcnma1|Kcnmb\d|Kcnn\d|Kcnq\d|Kcns\d|Kcnt\d|Kcnu1|Kcnk\d+|Hcn\d)$"
)

CATS = ["Calcium handling", "Mechanosensitive channels", "Excitability channels"]


def category(sym):
    """Each gene is assigned to at most one panel (mechanosensitive takes priority)."""
    if sym in MECHANO:
        return CATS[1]
    if sym in CALCIUM:
        return CATS[0]
    if sym in CHLORIDE or EXCIT_REGEX.match(sym):
        return CATS[2]
    return None


# ----------------------------------------------------------------------------
# 2. Load the two NASA tables
# ----------------------------------------------------------------------------
def load(path):
    d = pd.read_csv(path, low_memory=False)
    keep = ["ENSEMBL", "SYMBOL", L, P, S, P_CTL] + MEANS
    d = d[keep].copy()
    d.columns = ["ensembl", "gene", "l2fc", "padj", "stat", "padj_ctl", "m_flt", "m_gc", "m_viv"]
    d = d.dropna(subset=["gene"])
    d["maxmean"] = d[["m_flt", "m_gc", "m_viv"]].max(axis=1)
    d = d.sort_values("maxmean", ascending=False).drop_duplicates("gene")   # keep highest-expressed duplicate
    d["expressed"] = d["maxmean"] >= MIN_MEAN
    d["sig"] = d["padj"] < ALPHA                        # NaN -> False
    d["sig_strict"] = d["sig"] & (d["l2fc"].abs() > STRICT_LFC)
    d["category"] = d["gene"].map(category)
    return d.set_index("gene")


sol = load(SOL_FILE)
ta = load(TA_FILE)
log = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    log.append(s)


say("=== INPUT ===")
for name, d in [("Soleus (OSD-770)", sol), ("Tibialis anterior (OSD-576)", ta)]:
    say(f"{name}: {len(d)} genes | expressed (mean>={MIN_MEAN}): {int(d.expressed.sum())} | "
        f"padj<{ALPHA}: {int(d.sig.sum())} | strict (|log2FC|>{STRICT_LFC}): {int(d.sig_strict.sum())} | "
        f"padj missing: {int(d.padj.isna().sum())}")

# ----------------------------------------------------------------------------
# 3. Per-muscle panel statistics (counts + Fisher enrichment vs all other expressed genes)
# ----------------------------------------------------------------------------
rows = []
for muscle, d in [("Soleus", sol), ("Tibialis anterior", ta)]:
    bg = d[d.expressed & d.padj.notna()]
    for cat in CATS:
        inn = bg[bg.category == cat]
        out = bg[bg.category != cat]
        a, b = int(inn.sig.sum()), int((~inn.sig).sum())
        c, dd = int(out.sig.sum()), int((~out.sig).sum())
        orr, p = fisher_exact([[a, b], [c, dd]])
        rows.append({
            "muscle": muscle, "category": cat,
            "genes_in_panel_expressed": len(inn),
            "sig_padj<0.05": a, "sig_up": int((inn.sig & (inn.l2fc > 0)).sum()),
            "sig_down": int((inn.sig & (inn.l2fc < 0)).sum()),
            "sig_strict(|log2FC|>1.5)": int(inn.sig_strict.sum()),
            "share_sig_in_panel": round(a / max(len(inn), 1), 3),
            "share_sig_all_other_genes": round(c / max(len(out), 1), 3),
            "fisher_odds_ratio": round(orr, 2), "fisher_p": p, "fisher_p_bonferroni_x6": min(p * 6, 1.0),
        })
cat_stats = pd.DataFrame(rows)
cat_stats.to_csv(f"{OUT}/panel_summary_by_muscle.csv", index=False)
say("\n=== PANEL SUMMARY (relaxed = padj<0.05) ===")
say(cat_stats.round(4).to_string(index=False))

# ----------------------------------------------------------------------------
# 4. Gene-level table: both muscles side by side
# ----------------------------------------------------------------------------
cols = ["category", "l2fc", "padj", "stat", "padj_ctl", "expressed", "sig", "sig_strict", "maxmean"]
panel_genes = sorted({g for g in set(sol.index) | set(ta.index)
                      if category(g) is not None})
t = pd.DataFrame(index=panel_genes)
t["category"] = [category(g) for g in t.index]
for tag, d in [("sol", sol), ("ta", ta)]:
    sub = d.reindex(panel_genes)
    for c in ["l2fc", "padj", "stat", "padj_ctl", "maxmean"]:
        t[f"{c}_{tag}"] = sub[c]
    t[f"expressed_{tag}"] = sub["expressed"].fillna(False).astype(bool)
    t[f"sig_{tag}"] = sub["sig"].fillna(False).astype(bool)
    t[f"sig_strict_{tag}"] = sub["sig_strict"].fillna(False).astype(bool)
t["expressed_either"] = t.expressed_sol | t.expressed_ta
t["expressed_both"] = t.expressed_sol & t.expressed_ta
t["housing_flag_sol"] = t.padj_ctl_sol < ALPHA      # GC vs vivarium also differs -> interpret with caution
t["housing_flag_ta"] = t.padj_ctl_ta < ALPHA

# Exploratory test of whether the flight effect differs between muscles.
# SE of log2FC is recovered from the Wald statistic (SE = |log2FC / stat|).
# CAUTION: both muscles come from the SAME animals, so the two estimates are not independent;
# treat these p-values as a rough guide only.
se_sol = (t.l2fc_sol / t.stat_sol).abs()
se_ta = (t.l2fc_ta / t.stat_ta).abs()
z = (t.l2fc_sol - t.l2fc_ta) / np.sqrt(se_sol ** 2 + se_ta ** 2)
t["diff_z"] = z
t["diff_p"] = 2 * norm.sf(z.abs())


def bh(p):
    p = pd.Series(p)
    ok = p.notna()
    q = pd.Series(np.nan, index=p.index)
    pv = p[ok].values
    order = np.argsort(pv)
    ranked = pv[order] * len(pv) / (np.arange(len(pv)) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(ranked)
    out[order] = np.minimum(ranked, 1)
    q[ok] = out
    return q.values


mask = t.expressed_both
t["diff_padj"] = np.nan
t.loc[mask, "diff_padj"] = bh(t.loc[mask, "diff_p"])


def pattern(r):
    if not r.expressed_either:
        return "not expressed"
    if r.sig_sol and r.sig_ta:
        return "both muscles"
    if r.sig_sol:
        return "soleus only"
    if r.sig_ta:
        return "TA only"
    return "neither"


t["pattern"] = t.apply(pattern, axis=1)
out_cols = ["category", "pattern", "l2fc_sol", "padj_sol", "l2fc_ta", "padj_ta", "diff_z", "diff_padj",
            "sig_strict_sol", "sig_strict_ta", "housing_flag_sol", "housing_flag_ta",
            "expressed_sol", "expressed_ta", "maxmean_sol", "maxmean_ta"]
res = t[out_cols].sort_values(["category", "l2fc_sol"], ascending=[True, False])
res.round(5).to_csv(f"{OUT}/panel_gene_results.csv", index_label="gene")

# ----------------------------------------------------------------------------
# 5. Muscle-versus-muscle summary
# ----------------------------------------------------------------------------
say("\n=== PATTERN COUNTS (expressed genes in panels) ===")
pc = t[t.expressed_either].groupby(["category", "pattern"]).size().unstack(fill_value=0)
say(pc.to_string())

both = t[t.expressed_both & t.l2fc_sol.notna() & t.l2fc_ta.notna()]
rho, rp = spearmanr(both.l2fc_sol, both.l2fc_ta)
say(f"\nSpearman correlation of log2FC, soleus vs TA, all panel genes expressed in both (n={len(both)}): "
    f"rho={rho:.2f}, p={rp:.3g}")
for cat in CATS:
    b = both[both.category == cat]
    if len(b) > 3:
        r2, p2 = spearmanr(b.l2fc_sol, b.l2fc_ta)
        say(f"  {cat}: n={len(b)}, rho={r2:.2f}, p={p2:.3g}")
either_sig = both[both.sig_sol | both.sig_ta]
same_dir = int((np.sign(either_sig.l2fc_sol) == np.sign(either_sig.l2fc_ta)).sum())
say(f"Genes significant in at least one muscle: {len(either_sig)}; same direction in both muscles: {same_dir}")
dd = res[(res.diff_padj < ALPHA)]
say(f"Genes whose flight effect differs between muscles (exploratory, BH-adj p<{ALPHA}): {len(dd)}")
if len(dd):
    say(dd[["category", "l2fc_sol", "l2fc_ta", "diff_padj"]].round(4).to_string())

say("\n=== HOUSING CHECK (ground control vs vivarium control also significant) ===")
for tag, nm in [("sol", "soleus"), ("ta", "TA")]:
    fl = t[t[f"sig_{tag}"] & t[f"housing_flag_{tag}"]]
    say(f"{nm}: {len(fl)} of {int(t[f'sig_{tag}'].sum())} significant panel genes also differ GC vs VIV: "
        f"{', '.join(fl.index) if len(fl) else '-'}")

# sanity check against the TA preprint's headline genes
say("\n=== SANITY CHECK (TA preprint reports Nmrk2 down, Pnmt up) ===")
for g in ["Nmrk2", "Pnmt"]:
    if g in ta.index:
        say(f"TA {g}: log2FC={ta.loc[g, 'l2fc']:.2f}, padj={ta.loc[g, 'padj']:.2g}")

# ----------------------------------------------------------------------------
# 6. Figures
# ----------------------------------------------------------------------------
# --- Figure 1: heatmap of log2FC for panel genes that are significant in at least one muscle
h = t[(t.sig_sol | t.sig_ta) & t.expressed_either].copy()
h["cat_i"] = h.category.map({c: i for i, c in enumerate(CATS)})
h = h.sort_values(["cat_i", "l2fc_sol"], ascending=[True, False])
cmap = LinearSegmentedColormap.from_list("div", ["#1757ac", "#6aabf1", "#efefef", "#f4a3a4", "#ec4647"])
lim = 1.5
norm_ = TwoSlopeNorm(vmin=-lim, vcenter=0, vmax=lim)
n = len(h)
fig, ax = plt.subplots(figsize=(5.6, 1.4 + 0.27 * n + 0.5 * len(CATS)))
vals = h[["l2fc_sol", "l2fc_ta"]].values
ypos, labels, cat_breaks, last = [], [], [], None
y = 0
for i, (g, r) in enumerate(h.iterrows()):
    if r.category != last:
        if last is not None:
            y += 0.7
        cat_breaks.append((y - 0.5, r.category))
        last = r.category
    ypos.append(y)
    labels.append(g)
    y += 1
for (g, r), yy in zip(h.iterrows(), ypos):
    for j, (tag, v) in enumerate([("sol", r.l2fc_sol), ("ta", r.l2fc_ta)]):
        if np.isnan(v) or not r[f"expressed_{tag}"]:
            ax.add_patch(plt.Rectangle((j - 0.5, yy - 0.5), 1, 1, facecolor="white", edgecolor="#c2c2c2",
                                       hatch="////", linewidth=0.5))
            continue
        ax.add_patch(plt.Rectangle((j - 0.5, yy - 0.5), 1, 1, facecolor=cmap(norm_(np.clip(v, -lim, lim))),
                                   edgecolor="white", linewidth=1.5))
        star = "*" if r[f"sig_{tag}"] else ""
        dark = abs(v) > 0.95
        ax.text(j, yy, f"{v:+.2f}{star}", ha="center", va="center", fontsize=7.5,
                color="white" if dark else INK)
ax.set_xlim(-0.5, 1.5)
ax.set_ylim(max(ypos) + 0.8, -0.8)
ax.set_xticks([0, 1])
ax.set_xticklabels(["Soleus", "Tibialis\nanterior"], fontsize=9)
ax.xaxis.tick_top()
ax.set_yticks(ypos)
ax.set_yticklabels(labels, fontsize=8, style="italic")
for yb, nm in cat_breaks:
    ax.text(1.62, yb + 0.5, nm, fontsize=8, color=INK2, va="top", ha="left", fontweight="bold")
    ax.plot([-0.5, 1.5], [yb, yb], color="#c2c2c2", lw=0.6, clip_on=False)
for s in ax.spines.values():
    s.set_visible(False)
ax.tick_params(length=0)
sm = plt.cm.ScalarMappable(norm=norm_, cmap=cmap)
cb = fig.colorbar(sm, ax=ax, orientation="horizontal", fraction=0.025, pad=0.03, aspect=30)
cb.set_label("log2 fold change, flight vs ground control", fontsize=8, color=INK2)
cb.outline.set_visible(False)
cb.ax.tick_params(labelsize=7, length=0)
ax.text(-0.19, 1.0 + 0.085, "Membrane-gene changes after spaceflight, by muscle", transform=ax.transAxes,
        fontsize=11, fontweight="bold", ha="left")
ax.text(-0.19, 1.0 + 0.05, "* adjusted p < 0.05. Hatched = not expressed. Only genes significant in at least one muscle.",
        transform=ax.transAxes, fontsize=7.5, color=INK2, ha="left")
fig.savefig(f"{OUT}/fig1_heatmap.png", dpi=200, bbox_inches="tight", facecolor="white")
plt.close(fig)

# --- Figure 2: scatter soleus vs TA log2FC, coloured by which muscle is significant
fig, ax = plt.subplots(figsize=(6.2, 5.6))
sc = t[t.expressed_both & t.l2fc_sol.notna() & t.l2fc_ta.notna()]
mk = {CATS[0]: "o", CATS[1]: "s", CATS[2]: "^"}
colour = {"neither": "#c9c9c9", "soleus only": BLUE, "TA only": ORANGE, "both muscles": INK}
lim2 = max(1.0, np.nanmax(np.abs(sc[["l2fc_sol", "l2fc_ta"]].values)) * 1.1)
ax.axhline(0, color="#c2c2c2", lw=0.8)
ax.axvline(0, color="#c2c2c2", lw=0.8)
ax.plot([-lim2, lim2], [-lim2, lim2], color=GRID, lw=1, ls="--", zorder=0)
for pat in ["neither", "TA only", "soleus only", "both muscles"]:
    for cat in CATS:
        s_ = sc[(sc.pattern == pat) & (sc.category == cat)]
        ax.scatter(s_.l2fc_ta, s_.l2fc_sol, marker=mk[cat], s=34 if pat != "neither" else 22,
                   color=colour[pat], edgecolor="white", linewidth=0.8, zorder=3 if pat != "neither" else 2)
lab = sc[((sc.pattern == "both muscles") | (sc.pattern == "TA only") | (sc.l2fc_sol.abs() > 1.4)
          | (sc.l2fc_ta.abs() > 0.9) | sc.index.isin(["Atp2a1", "Atp2a2"])) & (sc.pattern != "neither")]
for g, r in lab.iterrows():
    ax.annotate(g, (r.l2fc_ta, r.l2fc_sol), xytext=(4, 3), textcoords="offset points", fontsize=7,
                color=INK, style="italic")
ax.set_xlim(-lim2, lim2)
ax.set_ylim(-lim2, lim2)
ax.set_xlabel("Tibialis anterior: log2 fold change (flight vs ground control)", fontsize=8.5)
ax.set_ylabel("Soleus: log2 fold change (flight vs ground control)", fontsize=8.5)
ax.grid(color=GRID, lw=0.5)
ax.set_axisbelow(True)
handles = [Line2D([], [], marker="o", ls="", color=colour[k], label=k) for k in colour]
handles += [Line2D([], [], marker=mk[c], ls="", color=INK2, label=c, markerfacecolor="none") for c in CATS]
ax.legend(handles=handles, fontsize=7.5, frameon=False, loc="lower right", title="Significant (padj<0.05) in:\nshape = panel",
          title_fontsize=7.5)
ax.set_title("Do soleus and tibialis anterior respond alike?", loc="left", fontsize=11, fontweight="bold")
fig.text(0.125, 0.005, f"Panel genes expressed in both muscles (n={len(sc)}). Dashed line = identical response. "
         f"Spearman rho = {rho:.2f}.", fontsize=7.5, color=INK2)
fig.savefig(f"{OUT}/fig2_scatter.png", dpi=200, bbox_inches="tight", facecolor="white")
plt.close(fig)

# --- Figure 3: how many panel genes change, per category and muscle
fig, ax = plt.subplots(figsize=(6.2, 3.6))
w = 0.36
for j, (muscle, colr) in enumerate([("Soleus", BLUE), ("Tibialis anterior", ORANGE)]):
    sub = cat_stats[cat_stats.muscle == muscle].set_index("category").loc[CATS]
    x = np.arange(len(CATS)) + (j - 0.5) * w
    bars = ax.bar(x, sub["sig_padj<0.05"], width=w - 0.03, color=colr, zorder=3)
    for xi, (k, nn) in zip(x, zip(sub["sig_padj<0.05"], sub["genes_in_panel_expressed"])):
        ax.text(xi, k + 0.4, f"{k}/{nn}", ha="center", va="bottom", fontsize=8, color=INK)
ax.set_xticks(np.arange(len(CATS)))
ax.set_xticklabels(CATS, fontsize=8.5)
ax.set_ylim(0, cat_stats["sig_padj<0.05"].max() * 1.3)
ax.set_ylabel("Genes with padj < 0.05", fontsize=8.5)
ax.grid(axis="y", color=GRID, lw=0.5)
ax.set_axisbelow(True)
ax.set_title("Panel genes changed by spaceflight", loc="left", fontsize=11, fontweight="bold")
ax.legend(handles=[Line2D([], [], marker="s", ls="", color=BLUE, label="Soleus"),
                   Line2D([], [], marker="s", ls="", color=ORANGE, label="Tibialis anterior")],
          frameon=False, fontsize=8, loc="upper left")
fig.text(0.125, -0.02, "Labels: significant genes / expressed genes in the panel.", fontsize=7.5, color=INK2)
fig.savefig(f"{OUT}/fig3_counts.png", dpi=200, bbox_inches="tight", facecolor="white")
plt.close(fig)

with open(f"{OUT}/analysis_log.txt", "w") as f:
    f.write("\n".join(log))
print(f"\nDone. Files written to: {OUT}/")
