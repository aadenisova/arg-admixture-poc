"""Figures with captions. usage: 05_figures.py resultsdir figdir [simdir]"""
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, sys, os, glob
sys.path.insert(0, os.path.dirname(__file__)); from common import *
res, fig = sys.argv[1:3]; simdir = sys.argv[3] if len(sys.argv) > 3 else "results/sim"; os.makedirs(fig, exist_ok=True)
cfg = load_cfg(); pops = cfg["pops"]; M = pd.read_csv(f"{res}/metrics.csv")
col = {"ARG (tsinfer+tsdate GNN)": "#56B4E9", "ARG + admixture HMM": "#0072B2", "Relate GNN": "#8DA0CB", "Window PCA-kNN": "#E69F00", "FLARE": "#009E73", "RFMix": "#CC79A7", "Global EM (ADMIXTURE-like)": "#999999"}
pc = ["#D55E00", "#0072B2", "#009E73", "#F0E442"]
import textwrap
def cap(f, text, y=-0.30): f.text(0.01, y, "\n".join(textwrap.wrap(text, 150)), ha="left", va="top", fontsize=8, color="#333")
L = M[M.site_acc.notna()]; meths = [m for m in col if m in set(L.method)]; scs = list(dict.fromkeys(L.scenario))
def bars(metric, ylabel, fname, title, caption, ylim=None, log=False):
    f, ax = plt.subplots(figsize=(1.6 * len(scs) + 2, 4)); w = 0.8 / max(len(meths), 1)
    for i, m in enumerate(meths):
        g = L[L.method == m].groupby("scenario")[metric]; mu = g.mean().reindex(scs); sd = g.std().reindex(scs).fillna(0)
        ax.bar(np.arange(len(scs)) + i * w, mu, w, yerr=sd, color=col[m], label=m, capsize=2)
    ax.set_xticks(np.arange(len(scs)) + 0.4 - w / 2); ax.set_xticklabels([s.replace("_", "\n") for s in scs], fontsize=7)
    ax.set_ylabel(ylabel); ax.set_title(title, fontsize=10, pad=34); ax.legend(fontsize=7, frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3)
    if log: ax.set_yscale("log"); ax.axhline(1, color="#888", lw=0.8, ls="--")
    if ylim: ax.set_ylim(*ylim)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    cap(f, caption); f.savefig(f"{fig}/{fname}", dpi=200, bbox_inches="tight"); plt.close(f)
bars("site_acc", "per-site accuracy", "fig2_accuracy.png", "Local ancestry accuracy vs truth",
     "Fig 2. Fraction of sites assigned to the true source population. Bars: mean over replicates; whiskers: SD. Admixture T generations ago (T10 vs T50: older admixture = shorter tracts). ARG+HMM = GNN probabilities from the ARG smoothed with an admixture-aware HMM (T given, proportions estimated).", (0.5, 1.02))
bars("switch_ratio", "inferred / true ancestry switches", "fig3_switches.png", "Fragmentation of ancestry tracts (1.0 = ideal)",
     "Fig 3. Ancestry-switch points per haplotype in the inference relative to the truth (log scale; dashed line = 1.0 = ideal). >1: spurious fragmentation; <1: missed short tracts. Raw ARG-GNN and PCA-kNN fragment tracts heavily; HMM smoothing (ARG+HMM) and FLARE restore realistic tract structure.", log=True)
bars("global_rmse", "RMSE of global ancestry", "fig4_global.png", "Global ancestry error",
     "Fig 4. RMSE between inferred and true per-individual ancestry proportions (LAI methods: mean of local calls). Global-EM baseline plotted if present.")
# runtime
f, ax = plt.subplots(figsize=(5, 3.5)); t = L.groupby("method").secs.mean().reindex(meths); ax.barh(t.index, t.values, color=[col[m] for m in t.index]); ax.set_xscale("log"); ax.set_xlabel("seconds per scenario (log)")
cap(f, "Fig 5. Wall-clock time per scenario/replicate (ARG time = tsinfer+tsdate incl. reference)."); f.savefig(f"{fig}/fig5_runtime.png", dpi=200, bbox_inches="tight"); plt.close(f)
# example haplotypes: truth vs methods
sc = scs[0]; fs = sorted(glob.glob(f"{simdir}/{sc}_rep0.npz"))
if fs:
    S = np.load(fs[0], allow_pickle=True); pos = S["pos"] / 1e6; hs = [0, 1, 2]
    rows = [("truth", S["truth"])] + [(m, np.load(f"{simdir}/{sc}_rep0_{s}.npz")["calls"]) for m, s in [("ARG GNN", "arg"), ("ARG+HMM", "archmm"), ("PCA-kNN", "pcaknn"), ("FLARE", "flare")] if os.path.exists(f"{simdir}/{sc}_rep0_{s}.npz")]
    f, axs = plt.subplots(len(rows), 1, figsize=(9, 1.0 * len(rows) + 1.2), sharex=True)
    for ax, (n, C) in zip(np.atleast_1d(axs), rows):
        for k, h in enumerate(hs):
            for kk in range(len(pops)):
                ax.scatter(pos[C[h] == kk], np.full((C[h] == kk).sum(), k), c=pc[kk], s=2, marker="|", linewidths=3)
        ax.set_ylabel(n, rotation=0, ha="right", va="center"); ax.set_yticks([]); [ax.spines[s].set_visible(False) for s in ("top", "right", "left")]
    np.atleast_1d(axs)[-1].set_xlabel("position (Mb)"); [axs[0].scatter([], [], c=pc[i], label=p, marker="s") for i, p in enumerate(pops)]; axs[0].legend(ncol=3, fontsize=7, frameon=False, loc="upper right")
    cap(f, f"Fig 6. Example haplotypes (scenario {sc}, replicate 0). Rows: truth and methods; colour = assigned source population."); f.savefig(f"{fig}/fig6_karyogram.png", dpi=200, bbox_inches="tight"); plt.close(f)
