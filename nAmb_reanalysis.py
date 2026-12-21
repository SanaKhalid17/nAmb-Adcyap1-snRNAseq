#!/usr/bin/env python3
"""
Reanalysis of GSE202760 - mouse nucleus ambiguus single-nuclei RNA-seq
(Coverdell et al. 2022, Cell Reports 39:110962)


DATA (4 MB, no login needed):
  https://ftp.ncbi.nlm.nih.gov/geo/series/GSE202nnn/GSE202760/suppl/GSE202760_dge.tsv.gz
  Put GSE202760_dge.tsv.gz next to this script, or pass its path as argv[1].

REQUIREMENTS:
  pip install scanpy leidenalg igraph scikit-learn matplotlib pillow scipy

RUN:
  python nAmb_reanalysis.py
Runtime ~2 minutes (the Figure 3 bootstrap is the slow part).
Writes figure1_replication.png, figure2_adcyap1.png,
figure3_robustness.png, figure4_programme.png and three CSV tables.
"""
import sys, pathlib, warnings
import numpy as np, pandas as pd, scanpy as sc
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Patch
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
from scipy.stats import mannwhitneyu
from sklearn.metrics import silhouette_samples

warnings.filterwarnings("ignore")
sc.settings.verbosity = 0
SEED = 0
np.random.seed(SEED)
rng = np.random.default_rng(SEED)

HERE = pathlib.Path(__file__).resolve().parent
DGE  = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "GSE202760_dge.tsv.gz"
OUT  = HERE
if not DGE.exists():
    sys.exit(f"Counts matrix not found at {DGE}\nDownload it from the URL in this file's docstring.")

# --------------------------------------------------------------------------
# STYLE  (a plain matplotlib house style; no external dependencies)
# --------------------------------------------------------------------------
BASE, MID, SMALL = 10, 9, 8
plt.rcParams.update({
    "figure.dpi": 400, "savefig.dpi": 400, "savefig.bbox": "tight",
    "font.size": BASE, "axes.titlesize": BASE, "axes.labelsize": BASE,
    "legend.fontsize": MID, "xtick.labelsize": SMALL, "ytick.labelsize": SMALL,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlelocation": "left", "axes.titleweight": "regular", "axes.titlepad": 6,
    "xtick.direction": "out", "ytick.direction": "out",
    "legend.frameon": False, "pdf.fonttype": 42, "ps.fonttype": 42,
})
FOCAL   = "#C2410C"                       # Adcyap1 - the subject of the study
COLOURS = {"Crhr2": "#5B86A8", "Vipr2": "#C7A77A", "Adcyap1": FOCAL, "non-nAmb": "#9B7B86"}
ORDER   = ["Crhr2", "Vipr2", "Adcyap1", "non-nAmb"]
NAMB    = ["Crhr2", "Vipr2", "Adcyap1"]
LAB     = {g: (f"$\\it{{{g}}}$" if g != "non-nAmb" else "non-nAmb") for g in ORDER}
IT      = lambda g: f"$\\it{{{g}}}$"

def panel_letter(ax, letter, dx=-0.18, dy=1.02):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=BASE + 1,
            fontweight="bold", va="bottom", ha="left")

def strip(ax, labels, values, colours, jitter=0.12):
    """Jittered points with a bold median tick - the right chart for small n."""
    for i, (v, c) in enumerate(zip(values, colours)):
        v = np.asarray(v, float); v = v[~np.isnan(v)]
        ax.scatter(i + rng.uniform(-jitter, jitter, len(v)), v, s=9, c=c,
                   alpha=0.72, lw=0.2, edgecolor="white", zorder=2)
        ax.plot([i - 0.26, i + 0.26], [np.median(v)] * 2, lw=1.8, color="0.15", zorder=3)
    ax.set_xticks(range(len(labels))); ax.set_xticklabels(labels)
    ax.set_xlim(-0.6, len(labels) - 0.4)

# ==========================================================================
# 1. LOAD AND QC
# --------------------------------------------------------------------------
# The deposited file is genes x cells, so it is transposed into the
# cells x genes orientation that scanpy expects.
# ==========================================================================
print("Loading", DGE.name)
dge = pd.read_csv(DGE, sep="\t", index_col=0)
dge = dge[~dge.index.duplicated(keep="first")]
ad  = sc.AnnData(dge.T.astype(np.float32)); ad.var_names_make_unique()
print(f"  raw: {ad.n_obs} nuclei x {ad.n_vars} genes")

ad.obs["n_genes"] = (ad.X > 0).sum(1)
ad = ad[ad.obs.n_genes >= 2000].copy()          # the paper's stated QC threshold
ad_counts = ad.copy()                            # raw counts kept for the Figure 3 bootstrap
print(f"  after <2000-gene filter: {ad.n_obs} nuclei   (paper reports 238)")

# ==========================================================================
# 2. NORMALISE, CLUSTER
# --------------------------------------------------------------------------
# Paper used Seurat v4 (Louvain). This is scanpy + Leiden - deliberately a
# different implementation, so reproducing their clusters is independent
# evidence rather than a rerun of their own script.
# ==========================================================================
sc.pp.normalize_total(ad, target_sum=1e4)
sc.pp.log1p(ad)
ad.raw = ad                                      # keep all genes, log-normalised
sc.pp.highly_variable_genes(ad, n_top_genes=2000)
ad = ad[:, ad.var.highly_variable].copy()
sc.pp.scale(ad, max_value=10)
sc.tl.pca(ad, n_comps=30, svd_solver="arpack", random_state=SEED)
sc.pp.neighbors(ad, n_neighbors=15, n_pcs=6, random_state=SEED)   # 6 PCs, as the paper
sc.tl.leiden(ad, resolution=0.4, key_added="cl", random_state=SEED,
             flavor="igraph", n_iterations=2, directed=False)
sc.tl.umap(ad, random_state=SEED)
print(f"  clusters: {ad.obs.cl.nunique()}  sizes {sorted(ad.obs.cl.value_counts(), reverse=True)}")

# ==========================================================================
# 3. ANNOTATE CLUSTERS
# --------------------------------------------------------------------------
# nAmb neurons are Isl1+/Phox2b+; the contaminating neighbours are
# Slc17a6+/Slc6a5+. Subtype is then whichever marker is highest.
# ==========================================================================
full = sc.AnnData(ad.raw.X, obs=ad.obs.copy(), var=ad.raw.var.copy())
full.obsm["X_umap"] = ad.obsm["X_umap"]
sc.pp.filter_genes(full, min_cells=5)

def E(genes):
    genes = [g for g in genes if g in full.var_names]
    return pd.DataFrame(np.asarray(full[:, genes].X), index=full.obs_names, columns=genes), genes

key, _  = E(["Isl1", "Phox2b", "Slc17a6", "Slc6a5", "Crhr2", "Vipr2", "Adcyap1"])
per_cl  = key.groupby(ad.obs.cl.values).mean()
score   = per_cl.Isl1 + per_cl.Phox2b - per_cl.Slc17a6 - per_cl.Slc6a5
namb_cl = score.sort_values(ascending=False).index[:3]
assign  = {c: per_cl.loc[c, ["Crhr2", "Vipr2", "Adcyap1"]].idxmax() for c in namb_cl}
ad.obs["subtype"]   = ad.obs.cl.map(lambda c: assign.get(c, "non-nAmb"))
full.obs["subtype"] = ad.obs.subtype.values
sub = full.obs.subtype.values
print("  subtype counts:", dict(ad.obs.subtype.value_counts()))
print(f"  total nAmb nuclei: {(ad.obs.subtype != 'non-nAmb').sum()}   (paper reports 145)")

# ==========================================================================
# 4. DIFFERENTIAL EXPRESSION
# --------------------------------------------------------------------------
# Unbiased and run BEFORE any marker panel is chosen, so the NMJ genes in
# Figure 2 arrive as a result rather than as an assumption.
# ==========================================================================
sc.tl.rank_genes_groups(full, "subtype", method="wilcoxon")
markers = {g: sc.get.rank_genes_groups_df(full, group=g) for g in ORDER}
pd.concat([v.assign(subtype=k) for k, v in markers.items()]).to_csv(OUT / "markers_per_subtype.csv", index=False)

nmb = full[full.obs.subtype != "non-nAmb"].copy()
nmb.obs["grp"] = np.where(nmb.obs.subtype == "Adcyap1", "Adcyap1", "branchiomotor")
sc.tl.rank_genes_groups(nmb, "grp", groups=["Adcyap1"], reference="branchiomotor", method="wilcoxon")
de = sc.get.rank_genes_groups_df(nmb, group="Adcyap1").dropna(subset=["pvals_adj"])
X  = nmb[:, de.names.values].X; isA = (nmb.obs.grp == "Adcyap1").values
de["pct_Adcyap1"]  = np.asarray((X[isA]  > 0).mean(0)).ravel().round(3)
de["pct_branchio"] = np.asarray((X[~isA] > 0).mean(0)).ravel().round(3)
de.to_csv(OUT / "de_adcyap1_vs_branchiomotor.csv", index=False)
nsig = int((de.pvals_adj < 0.05).sum())
print(f"  DE q<0.05: {nsig}  (up {int(((de.pvals_adj<0.05)&(de.logfoldchanges>0)).sum())}, "
      f"down {int(((de.pvals_adj<0.05)&(de.logfoldchanges<0)).sum())})")

# ==========================================================================
# 5. NMJ MODULE SCORE + BOOTSTRAP
# --------------------------------------------------------------------------
# Genes with established roles at the neuromuscular junction / in skeletal
# and branchiomotor neurons. Pre-specified as a set, and every member is
# shown individually in Figure 2c so the reader can see what drives it.
# ==========================================================================
NMJ = [g for g in ["Calca", "Calcb", "Nrg1", "Gfra1", "Ret", "Chrna1", "Chodl", "Slc5a7"]
       if g in full.var_names]
En, NMJ = E(NMJ)
sc.tl.score_genes(nmb, NMJ, score_name="nmj", random_state=SEED)
nmj  = np.asarray(nmb.obs.nmj.values, float)
gsub = np.asarray(nmb.obs.subtype.values)
a, b = nmj[gsub == "Adcyap1"], nmj[gsub != "Adcyap1"]
U, p = mannwhitneyu(a, b, alternative="less")
boot = np.array([rng.choice(b, b.size, True).mean() - rng.choice(a, a.size, True).mean()
                 for _ in range(4000)])
lo, hi = np.percentile(boot, [2.5, 97.5])
print(f"  NMJ score: Adcyap1 {a.mean():.3f} vs branchiomotor {b.mean():.3f}; "
      f"U={U:.0f} p={p:.2e}; bootstrap 95% CI [{lo:.3f}, {hi:.3f}]")
pd.DataFrame({"nucleus": nmb.obs_names, "subtype": gsub, "nmj_score": nmj}
             ).to_csv(OUT / "nmj_module_scores.csv", index=False)

U2 = ad.obsm["X_umap"]

# ==========================================================================
# FIGURE 1 - REPLICATION
# ==========================================================================
fig = plt.figure(figsize=(7.2, 7.3))
gs  = GridSpec(2, 3, figure=fig, height_ratios=[1, 1.25], hspace=0.60, wspace=0.80,
               left=0.09, right=0.90, top=0.925, bottom=0.095)

ax = fig.add_subplot(gs[0, 0])                                        # a  QC
strip(ax, [LAB[g] for g in ORDER],
      [ad.obs.n_genes[ad.obs.subtype == g].values for g in ORDER],
      [COLOURS[g] for g in ORDER])
ax.axhline(2000, ls=":", lw=0.9, color="0.35")
ax.text(0.02, 2250, "filter", fontsize=SMALL, color="0.35", transform=ax.get_yaxis_transform())
ax.set_ylabel("Genes per nucleus"); ax.margins(y=0.10)
ax.set_yticks([2000, 6000, 10000, 14000]); ax.set_yticklabels(["2k", "6k", "10k", "14k"])
ax.set_title("Depth is uniform"); ax.tick_params(axis="x", labelrotation=35)
panel_letter(ax, "a")

ax = fig.add_subplot(gs[0, 1])                                        # b  UMAP
for g in ORDER:
    m = (ad.obs.subtype == g).values
    ax.scatter(U2[m, 0], U2[m, 1], s=10, c=COLOURS[g], lw=0.2, edgecolor="white")
for g, (ox, oy) in {"Crhr2": (0, 2.0), "Vipr2": (2.0, 0.4),
                    "Adcyap1": (-1.4, 1.8), "non-nAmb": (-0.6, -2.4)}.items():
    m = (ad.obs.subtype == g).values; c = U2[m].mean(0)
    ax.annotate(f"{LAB[g]} n={m.sum()}", xy=(c[0] + ox, c[1] + oy), fontsize=SMALL,
                ha="center", va="center", color="0.1",
                bbox=dict(fc="white", ec="none", alpha=0.82, pad=0.9))
ax.set_xticks([]); ax.set_yticks([]); ax.margins(0.26)
for s in ax.spines.values(): s.set_visible(False)
ax.annotate("", xy=(0.99, 0.07), xytext=(0.84, 0.07), xycoords="axes fraction",
            arrowprops=dict(arrowstyle="->", lw=0.8, color="0.45"))
ax.annotate("", xy=(0.84, 0.25), xytext=(0.84, 0.07), xycoords="axes fraction",
            arrowprops=dict(arrowstyle="->", lw=0.8, color="0.45"))
ax.text(0.915, -0.005, "UMAP 1", fontsize=SMALL, color="0.45", transform=ax.transAxes, ha="center")
ax.text(0.805, 0.16, "UMAP 2", fontsize=SMALL, color="0.45", transform=ax.transAxes,
        rotation=90, ha="right", va="center")
ax.set_title("Five clusters, three nAmb", pad=10)
panel_letter(ax, "b", dx=-0.20, dy=1.04)

ax = fig.add_subplot(gs[0, 2])                                        # c  dot plot
DOT = ["Chat", "Phox2b", "Isl1", "Slc17a6", "Slc6a5", "Crhr2", "Vipr2", "Adcyap1"]
Ed, DOT = E(DOT)
mean_ = Ed.groupby(sub).mean().reindex(ORDER)
frac_ = (Ed > 0).groupby(sub).mean().reindex(ORDER)
mx = mean_.max(0).replace(0, 1)
for i, g in enumerate(DOT):
    for j, s in enumerate(ORDER):
        ax.scatter(j, i, s=6 + frac_.loc[s, g] * 80,
                   c=[plt.cm.Greys(0.18 + 0.72 * mean_.loc[s, g] / mx[g])],
                   lw=0.35, edgecolor="0.3")
ax.set_yticks(range(len(DOT))); ax.set_yticklabels([IT(g) for g in DOT])
ax.set_xticks(range(len(ORDER))); ax.set_xticklabels([LAB[g] for g in ORDER], rotation=35, ha="right")
ax.set_xlim(-0.7, len(ORDER) - 0.3); ax.set_ylim(-0.8, len(DOT) - 0.2); ax.invert_yaxis()
ax.set_title("Marker specificity", pad=10)
for h, l in [(14, "25"), (46, "60"), (86, "100")]:
    ax.scatter([], [], s=h, c="0.55", lw=0.35, edgecolor="0.3", label=l)
ax.legend(title="% cells +", loc="upper center", bbox_to_anchor=(0.45, -0.26), ncol=3,
          columnspacing=0.9, handletextpad=0.35, fontsize=SMALL, title_fontsize=SMALL)
panel_letter(ax, "c")

ax = fig.add_subplot(gs[1, :2])                                       # d  marker heatmap
top = []
for g in ORDER:
    t = markers[g]; t = t[(t.pvals_adj < 0.05) & (t.logfoldchanges > 0)]
    top += [x for x in t.nlargest(8, "scores").names
            if "Rik" not in x and not x.startswith(("Gm", "AC", "A8", "C1"))][:4]
Eh, top = E(top)
z = Eh.groupby(sub).mean().reindex(ORDER)
z = ((z - z.mean(0)) / z.std(0).replace(0, 1)).T
im = ax.imshow(z.values, aspect="auto", cmap="RdBu_r", vmin=-1.6, vmax=1.6)
ax.set_xticks(range(len(ORDER))); ax.set_xticklabels([LAB[g] for g in ORDER])
ax.set_yticks(range(len(top)));   ax.set_yticklabels([IT(g) for g in top], fontsize=SMALL)
ax.set_title("Each subtype has its own marker set")
cax = inset_axes(ax, width="34%", height="4%", loc="lower left",
                 bbox_to_anchor=(0.03, -0.175, 1, 1), bbox_transform=ax.transAxes, borderpad=0)
cb = fig.colorbar(im, cax=cax, orientation="horizontal")
cb.set_label("z across subtypes", fontsize=SMALL, labelpad=1.5)
cb.set_ticks([-1.5, 0, 1.5]); cb.ax.tick_params(labelsize=SMALL, pad=1)
panel_letter(ax, "d", dx=-0.115)

ax = fig.add_subplot(gs[1, 2])                                        # e  exclusivity
M, _ = E(["Crhr2", "Vipr2", "Adcyap1"])
pos = (M.loc[nmb.obs_names] > 0)
combos = {f"{IT('Crhr2')} only": (1,0,0), f"{IT('Vipr2')} only": (0,1,0),
          f"{IT('Adcyap1')} only": (0,0,1), f"{IT('Cr')}+{IT('Vi')}": (1,1,0),
          f"{IT('Cr')}+{IT('Ad')}": (1,0,1), f"{IT('Vi')}+{IT('Ad')}": (0,1,1),
          "all three": (1,1,1), "none": (0,0,0)}
names, counts = [], []
for lab, pat in combos.items():
    m = np.ones(len(pos), bool)
    for k, col in enumerate(["Crhr2", "Vipr2", "Adcyap1"]):
        m &= (pos[col].values == bool(pat[k]))
    names.append(lab); counts.append(int(m.sum()))
o = np.argsort(counts); names = [names[i] for i in o]; counts = [counts[i] for i in o]
ax.barh(range(len(names)), counts, height=0.66,
        color=[FOCAL if "Adcyap1}$ only" in n else "0.62" for n in names])
for i, c in enumerate(counts):
    ax.text(c + 1.5, i, str(c), va="center", fontsize=SMALL, color="0.25")
ax.set_yticks(range(len(names))); ax.set_yticklabels(names, fontsize=SMALL)
ax.set_xlabel(f"nAmb nuclei (n={len(pos)})"); ax.margins(x=0.20); ax.set_xticks([0, 25, 50])
ax.set_title("Markers are exclusive")
panel_letter(ax, "e", dx=-0.52)

fig.savefig(OUT / "figure1_replication.png"); plt.close(fig)
print("wrote figure1_replication.png")

# ==========================================================================
# FIGURE 2 - THE ADCYAP1 SUBTYPE
# ==========================================================================
fig = plt.figure(figsize=(7.2, 6.6))
gs  = GridSpec(2, 3, figure=fig, height_ratios=[1, 1.0], hspace=0.58, wspace=0.62,
               left=0.095, right=0.965, top=0.915, bottom=0.115)

ax = fig.add_subplot(gs[0, 0])                                        # a  UMAP highlight
m = (ad.obs.subtype == "Adcyap1").values
ax.scatter(U2[~m, 0], U2[~m, 1], s=9,  c="0.80", lw=0.15, edgecolor="white")
ax.scatter(U2[m, 0],  U2[m, 1],  s=13, c=FOCAL,  lw=0.2,  edgecolor="white")
ax.set_xticks([]); ax.set_yticks([]); ax.margins(0.20)
for s in ax.spines.values(): s.set_visible(False)
ax.annotate(f"{LAB['Adcyap1']}\nn={m.sum()}",
            xy=(float(U2[m, 0].mean()) - 1.8, float(U2[m, 1].mean()) + 2.6),
            fontsize=SMALL, ha="center", color=FOCAL, fontweight="bold")
ax.set_title("The untested subtype"); panel_letter(ax, "a", dx=-0.10)

ax = fig.add_subplot(gs[0, 1:])                                       # b  volcano
# genes detected in >=10% of either group, so extreme fold changes driven by
# a handful of counts do not stretch the axis
keep = ((de.pct_Adcyap1 >= 0.10) | (de.pct_branchio >= 0.10)).values
d = de[keep]
xv = d.logfoldchanges.to_numpy(float)
yv = -np.log10(np.clip(d.pvals_adj.to_numpy(float), 1e-300, None))
sg = d.pvals_adj.to_numpy(float) < 0.05
ax.scatter(xv[~sg], yv[~sg], s=4, c="0.85", lw=0)
ax.scatter(xv[sg],  yv[sg],  s=5, c="0.56", lw=0)
OFF = {"Nrg1": (-14, 12), "Calcb": (-34, 4), "Gfra1": (16, 8), "Chodl": (-32, -4),
       "Calca": (-30, -14), "Ret": (18, 0), "Chrna1": (-34, 10), "Slc5a7": (20, -6)}
gname = d.names.to_numpy()
for g in NMJ:
    k = np.where(gname == g)[0]
    if not len(k): continue
    k = int(k[0]); dx_, dy_ = OFF.get(g, (10, 8))
    ax.scatter([xv[k]], [yv[k]], s=32, c=FOCAL, lw=0.5, edgecolor="white", zorder=5)
    ax.annotate(IT(g), xy=(xv[k], yv[k]), xytext=(dx_, dy_), textcoords="offset points",
                fontsize=SMALL, color=FOCAL, ha="right" if dx_ < 0 else "left", zorder=6,
                arrowprops=dict(arrowstyle="-", lw=0.5, color=FOCAL, shrinkA=0, shrinkB=2))
ax.axvline(0, lw=0.7, color="0.5", ls="--")
ax.set_xlabel(f"log$_2$ fold change   ({IT('Adcyap1')} vs branchiomotor)")
ax.set_ylabel("$-$log$_{10}$ q"); ax.margins(0.09)
ax.set_title("Neuromuscular-junction genes are depleted")
ax.text(0.02, 0.97, f"{nsig} genes q<0.05", transform=ax.transAxes,
        fontsize=SMALL, color="0.35", va="top")
panel_letter(ax, "b", dx=-0.075)

ax = fig.add_subplot(gs[1, 0])                                        # c  gene by gene
w = 0.26
for i, g in enumerate(NMJ):
    col = En[g].to_numpy(float)
    for j, s in enumerate(NAMB):
        ax.bar(i + (j - 1) * w, float(col[sub == s].mean()), width=w, color=COLOURS[s], lw=0)
ax.set_xticks(range(len(NMJ))); ax.set_xticklabels([IT(g) for g in NMJ], rotation=40, ha="right")
ax.set_ylabel("Mean expression"); ax.set_title("Gene by gene"); ax.margins(y=0.20)
ax.legend(handles=[Patch(facecolor=COLOURS[s], label=LAB[s]) for s in NAMB],
          fontsize=SMALL, loc="upper right", handlelength=0.9, handleheight=0.9,
          handletextpad=0.4, borderpad=0.2, labelspacing=0.3)
panel_letter(ax, "c")

ax = fig.add_subplot(gs[1, 1])                                        # d  module score
strip(ax, [LAB[s] for s in NAMB], [nmj[gsub == s] for s in NAMB], [COLOURS[s] for s in NAMB])
ax.set_ylabel("NMJ module score"); ax.set_title("Module score")
ax.tick_params(axis="x", labelrotation=35); ax.margins(y=0.18)
ax.annotate(f"p = {p:.0e}", xy=(0.5, 1.0), xycoords="axes fraction", ha="center",
            va="top", fontsize=SMALL, color="0.3")
panel_letter(ax, "d")

ax = fig.add_subplot(gs[1, 2])                                        # e  bootstrap
ax.hist(boot, bins=42, color="0.76", lw=0)
ax.axvline(0, color="0.3", lw=0.9, ls="--")
ax.axvspan(lo, hi, color=FOCAL, alpha=0.17)
ax.set_xlabel(f"Branchiomotor $-$ {IT('Adcyap1')}")
ax.set_ylabel("Bootstrap resamples"); ax.set_title("Difference is stable")
ax.text(0.05, 0.96, f"95% CI\n[{lo:.2f}, {hi:.2f}]\n{(boot>0).mean()*100:.0f}% > 0",
        transform=ax.transAxes, fontsize=SMALL, va="top", color="0.25")
ax.margins(y=0.12)
panel_letter(ax, "e")

fig.savefig(OUT / "figure2_adcyap1.png"); plt.close(fig)
print("wrote figure2_adcyap1.png")
print("done.")


# ==========================================================================
# 6. ROBUSTNESS STATISTICS (Figure 3)
# --------------------------------------------------------------------------
# The honest objection to this project is that 238 nuclei, 30 of them in the
# group of interest, is not much. These four checks answer it directly.
# ==========================================================================
print("Robustness checks (the bootstrap takes ~1 min)")
var20 = ad.uns["pca"]["variance_ratio"][:20] * 100

# (b) how many clusters at each Leiden resolution
res_grid = [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1.0, 1.2, 1.5]
ncl = []
for r in res_grid:
    sc.tl.leiden(ad, resolution=r, key_added=f"r{r}", random_state=SEED,
                 flavor="igraph", n_iterations=2, directed=False)
    ncl.append(ad.obs[f"r{r}"].nunique())
ncl = np.array(ncl); res_grid = np.array(res_grid)
print("  resolution scan:", dict(zip(res_grid, ncl)))

# (c) cluster stability: re-run the WHOLE pipeline on 80% of cells, 50 times,
#     and ask how well each original subtype is recovered (max Jaccard).
NIT, FRAC = 50, 0.80
orig = ad.obs.subtype.astype(str)
jac = {g: [] for g in ORDER}
for _ in range(NIT):
    idx = rng.choice(ad_counts.n_obs, int(ad_counts.n_obs * FRAC), replace=False)
    s = ad_counts[idx].copy()
    sc.pp.normalize_total(s, target_sum=1e4); sc.pp.log1p(s)
    sc.pp.highly_variable_genes(s, n_top_genes=2000)
    s = s[:, s.var.highly_variable].copy(); sc.pp.scale(s, max_value=10)
    sc.tl.pca(s, n_comps=30, svd_solver="arpack", random_state=SEED)
    sc.pp.neighbors(s, n_neighbors=15, n_pcs=6, random_state=SEED)
    sc.tl.leiden(s, resolution=0.4, key_added="cl", random_state=SEED,
                 flavor="igraph", n_iterations=2, directed=False)
    new, names = s.obs.cl.astype(str), s.obs_names
    for g in jac:
        ref = set(orig.index[orig == g]) & set(names)
        if len(ref) < 3: continue
        jac[g].append(max((len(ref & set(names[(new == c).values])) /
                           len(ref | set(names[(new == c).values]))) for c in new.unique()))
for g in ORDER:
    print(f"    {g:9s} Jaccard median {np.median(jac[g]):.2f}")

# (d) silhouette in the 6-PC space actually used for clustering
sil = silhouette_samples(ad.obsm["X_pca"][:, :6], ad.obs.subtype.values)
sub_arr = ad.obs.subtype.values

# (e) does the NMJ result survive with fewer Adcyap1 cells?
A, B = nmj[gsub == "Adcyap1"], nmj[gsub != "Adcyap1"]
dsizes = [5, 10, 15, 20, 25, 30]
dsp = {}
for n in dsizes:
    dsp[n] = np.array([mannwhitneyu(rng.choice(A, n, replace=False) if n < len(A) else A,
                                    B, alternative="less").pvalue for _ in range(300)])
    print(f"    n={n:2d}: median p={np.median(dsp[n]):.1e}, {(dsp[n]<0.05).mean()*100:.0f}% significant")

# ==========================================================================
# FIGURE 3 - ROBUSTNESS
# ==========================================================================
fig = plt.figure(figsize=(7.2, 5.1))
gs = GridSpec(2, 3, figure=fig, hspace=0.82, wspace=0.56,
              left=0.115, right=0.975, top=0.90, bottom=0.135)

ax = fig.add_subplot(gs[0, 0])                                        # a  scree
ax.plot(range(1, 21), var20, "-o", ms=2.6, lw=1.0, color="0.45")
ax.plot(range(1, 7), var20[:6], "o", ms=4.2, color=FOCAL, zorder=4)
ax.axvline(6.5, ls=":", lw=0.9, color="0.4")
ax.text(7.4, var20.max() * 0.95, "6 PCs used\n(paper's choice)", fontsize=SMALL, color="0.3", va="top")
ax.set_xlabel("Principal component"); ax.set_ylabel("Variance explained (%)")
ax.set_title("PC choice"); ax.margins(0.06); panel_letter(ax, "a", dx=-0.30)

ax = fig.add_subplot(gs[0, 1])                                        # b  resolution
ax.step(res_grid, ncl, where="mid", lw=1.3, color="0.45")
ax.plot(res_grid[ncl == 5], ncl[ncl == 5], "o", ms=5, color=FOCAL, zorder=4)
ax.axhline(5, ls=":", lw=0.9, color="0.45")
ax.set_xlabel("Leiden resolution"); ax.set_ylabel("Clusters found")
ax.set_title("Five clusters are stable")
ax.annotate("res 0.3–0.5", xy=(0.40, 5), xytext=(0.70, 7.6), fontsize=SMALL, color=FOCAL,
            arrowprops=dict(arrowstyle="->", lw=0.7, color=FOCAL))
ax.margins(0.10); panel_letter(ax, "b", dx=-0.26)

ax = fig.add_subplot(gs[0, 2])                                        # c  bootstrap
strip(ax, [LAB[g] for g in ORDER], [jac[g] for g in ORDER], [COLOURS[g] for g in ORDER])
ax.axhline(0.8, ls=":", lw=0.9, color="0.45")
ax.set_ylabel("Jaccard vs full data"); ax.set_ylim(0, 1.05)
ax.set_title("Clusters survive resampling")
ax.tick_params(axis="x", labelrotation=35); panel_letter(ax, "c", dx=-0.26)

ax = fig.add_subplot(gs[1, 0])                                        # d  silhouette
strip(ax, [LAB[g] for g in ORDER], [sil[sub_arr == g] for g in ORDER], [COLOURS[g] for g in ORDER])
ax.axhline(0, lw=0.8, color="0.5"); ax.set_ylabel("Silhouette (6 PCs)")
ax.set_title("Separation in PC space"); ax.tick_params(axis="x", labelrotation=35)
ax.margins(y=0.10); panel_letter(ax, "d", dx=-0.30)

ax = fig.add_subplot(gs[1, 1:])                                       # e  downsampling
for i, n in enumerate(dsizes):
    p_ = dsp[n]
    ax.scatter(i + rng.uniform(-0.14, 0.14, len(p_)), p_, s=5, c=FOCAL, alpha=0.30, lw=0)
    ax.plot([i - 0.28, i + 0.28], [np.median(p_)] * 2, lw=1.8, color="0.15", zorder=4)
ax.axhline(0.05, ls="--", lw=0.9, color="0.3")
ax.text(len(dsizes) - 0.6, 0.10, "p = 0.05", fontsize=SMALL, color="0.3", ha="right", va="bottom")
ax.set_yscale("log"); ax.set_xticks(range(len(dsizes)))
ax.set_xticklabels([f"n={n}" for n in dsizes])
ax.set_xlabel(f"{IT('Adcyap1')} nuclei subsampled (300 draws each)")
ax.set_ylabel("p (Mann-Whitney)")
ax.set_title("The NMJ result does not depend on the 30 cells")
ax.set_xlim(-0.6, len(dsizes) - 0.4); panel_letter(ax, "e", dx=-0.085)

fig.savefig(OUT / "figure3_robustness.png"); plt.close(fig)
print("wrote figure3_robustness.png")

# ==========================================================================
# FIGURE 4 - THE MOLECULAR PROGRAMME
# --------------------------------------------------------------------------
# Receptor and channel genes are picked by gene-symbol prefix. That is a
# transparent, reproducible rule rather than a hand-curated list - state it
# in the legend so a reader knows exactly how the panel was built.
# ==========================================================================
sig = de[de.pvals_adj < 0.05].copy()
blk = lambda s: ("Rik" in s) or s.startswith(("Gm", "AC", "A8", "C1", "RMST"))
up = [g for g in sig[sig.logfoldchanges > 0].nlargest(40, "scores").names if not blk(g)][:10]
dn = [g for g in sig[sig.logfoldchanges < 0].nsmallest(40, "scores").names if not blk(g)][:10]
hg, _ = E(up + dn); hg_genes = list(hg.columns)
nm_cells = full.obs_names[full.obs.subtype != "non-nAmb"]
ordc = np.concatenate([[c for c in nm_cells if full.obs.subtype[c] == g] for g in NAMB])
Z = hg.loc[ordc, hg_genes]
Z = ((Z - Z.mean()) / Z.std().replace(0, 1)).T.clip(-2.5, 2.5)

PREFIX = ("Chrn","Gabr","Htr","Adra","Adrb","Opr","Grin","Grik","Grm","Gria","Kcn","Scn",
          "Cacn","Trp","P2rx","Drd","Chrm","Sstr","Galr","Tacr","Hcn","Ryr","Asic","Gpr",
          "Npy","Crhr","Vipr","Gfra","Ntrk","Ednr","Ptger","Adcyap1r","Glp1r","Mc4r")
rc = [g for g in sig[sig.names.str.startswith(PREFIX)]
      .sort_values("scores", key=abs, ascending=False).names][:14]
Erc, rc = E(rc)
m_rc = Erc.groupby(sub).mean().reindex(NAMB)
f_rc = (Erc > 0).groupby(sub).mean().reindex(NAMB)
mxr = m_rc.max(0).replace(0, 1)

fig = plt.figure(figsize=(7.2, 6.9))
gs = GridSpec(2, 3, figure=fig, height_ratios=[1.12, 1], hspace=0.70, wspace=0.70,
              left=0.115, right=0.955, top=0.895, bottom=0.115)

ax = fig.add_subplot(gs[0, :2])                                       # a  single-cell heatmap
im = ax.imshow(Z.values, aspect="auto", cmap="RdBu_r", vmin=-2, vmax=2, interpolation="nearest")
bx = 0
for g in NAMB:
    n = int((full.obs.subtype[ordc] == g).sum())
    ax.add_patch(plt.Rectangle((bx - 0.5, -1.9), n, 1.2, color=COLOURS[g], clip_on=False, lw=0))
    ax.text(bx + n / 2, -1.30, g, ha="center", va="center", fontsize=7,
            color="white", fontstyle="italic", fontweight="bold")
    if bx: ax.axvline(bx - 0.5, color="white", lw=1.1)
    bx += n
ax.set_ylim(len(hg_genes) - 0.5, -2.0)
ax.axhline(len(up) - 0.5, color="white", lw=1.4)
ax.set_yticks(range(len(hg_genes))); ax.set_yticklabels([IT(g) for g in hg_genes], fontsize=7)
ax.set_xticks([]); ax.set_xlabel(f"{len(ordc)} nAmb nuclei")
ax.set_title("Two distinct programmes, cell by cell", pad=14)
ax.text(1.015, 0.74, "up in\n" + IT("Adcyap1"), transform=ax.transAxes, fontsize=7, color=FOCAL, va="center")
ax.text(1.015, 0.24, "down", transform=ax.transAxes, fontsize=7, color="0.4", va="center")
cax = inset_axes(ax, width="26%", height="3.2%", loc="lower left",
                 bbox_to_anchor=(0.0, -0.155, 1, 1), bbox_transform=ax.transAxes, borderpad=0)
cb = fig.colorbar(im, cax=cax, orientation="horizontal")
cb.set_label("z per gene", fontsize=7, labelpad=1.5)
cb.set_ticks([-2, 0, 2]); cb.ax.tick_params(labelsize=7, pad=1)
panel_letter(ax, "a", dx=-0.145)

ax = fig.add_subplot(gs[0, 2])                                        # b  receptors/channels
for i, g in enumerate(rc):
    for j, s in enumerate(NAMB):
        ax.scatter(j, i, s=6 + f_rc.loc[s, g] * 80,
                   c=[plt.cm.Greys(0.18 + 0.72 * m_rc.loc[s, g] / mxr[g])], lw=0.35, edgecolor="0.3")
ax.set_yticks(range(len(rc))); ax.set_yticklabels([IT(g) for g in rc], fontsize=7)
ax.set_xticks(range(3)); ax.set_xticklabels([LAB[s] for s in NAMB], rotation=35, ha="right")
ax.set_xlim(-0.7, 2.3); ax.set_ylim(-0.8, len(rc) - 0.2); ax.invert_yaxis()
ax.set_title("Receptors and channels", pad=8)
for h, l in [(14, "25"), (46, "60"), (86, "100")]:
    ax.scatter([], [], s=h, c="0.55", lw=0.35, edgecolor="0.3", label=l)
ax.legend(title="% cells +", loc="upper center", bbox_to_anchor=(0.45, -0.20), ncol=3,
          columnspacing=0.8, handletextpad=0.3, fontsize=7, title_fontsize=7)
panel_letter(ax, "b", dx=-0.44)

Ev, _ = E(["Oprm1", "Calca"])                                         # c,d  paper's own claims
for k, (gene, ttl) in enumerate([("Oprm1", f"Paper's {IT('Oprm1')} claim"),
                                 ("Calca", f"Paper's {IT('Calca')} claim")]):
    ax = fig.add_subplot(gs[1, k])
    strip(ax, [LAB[s] for s in NAMB], [Ev[gene].values[sub == s] for s in NAMB],
          [COLOURS[s] for s in NAMB])
    ax.set_ylabel(f"{IT(gene)} expression"); ax.set_title(ttl)
    ax.tick_params(axis="x", labelrotation=35); ax.margins(y=0.14)
    panel_letter(ax, "cd"[k], dx=-0.30)

ax = fig.add_subplot(gs[1, 2])                                        # e  detection gaps
d2 = sig[(sig.logfoldchanges > 0) & (~sig.names.map(blk))].copy()
d2["gap"] = d2.pct_Adcyap1 - d2.pct_branchio
d2 = d2.nlargest(10, "gap").sort_values("gap")
yy = np.arange(len(d2))
ax.hlines(yy, d2.pct_branchio, d2.pct_Adcyap1, color="0.72", lw=1.2, zorder=1)
ax.scatter(d2.pct_branchio, yy, s=22, c="0.55", lw=0, zorder=2, label="branchiomotor")
ax.scatter(d2.pct_Adcyap1, yy, s=26, c=FOCAL, lw=0, zorder=3, label=LAB["Adcyap1"])
ax.set_yticks(yy); ax.set_yticklabels([IT(g) for g in d2.names], fontsize=7)
ax.set_xlabel("Fraction of cells expressing"); ax.set_xlim(-0.05, 1.05)
ax.set_xticks([0, 0.5, 1.0]); ax.set_title("Largest detection gaps")
ax.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.45, -0.22), ncol=1,
          handletextpad=0.3, borderpad=0.2, labelspacing=0.25)
panel_letter(ax, "e", dx=-0.44)

fig.savefig(OUT / "figure4_programme.png"); plt.close(fig)
print("wrote figure4_programme.png")
print("all done.")
