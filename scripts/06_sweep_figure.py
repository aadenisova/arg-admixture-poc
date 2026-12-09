"""Window-size sweep figure. usage: 06_sweep_figure.py results_dir"""
import pandas as pd, numpy as np, glob, re, sys, textwrap, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
res = sys.argv[1]; D = pd.read_csv(f"{res}/window_sweep.csv"); M = pd.read_csv(f"{res}/metrics.csv")
fl = M[M.method == "FLARE"].groupby("scenario").site_acc.mean()
maj = {}
for f in glob.glob(f"{res}/sim/*_rep[0-9].npz"):
    if "reference" in f: continue
    T = np.load(f, allow_pickle=True)["truth"]; maj.setdefault(re.sub(r"_rep\d+$", "", f.split("/")[-1][:-4]), []).append(np.bincount(T.ravel()).max() / T.size)
scs = list(dict.fromkeys(M.scenario)); f, axs = plt.subplots(1, len(scs), figsize=(3.1 * len(scs), 3.6), sharey=True)
for ax, s in zip(axs, scs):
    d = D[D.scenario == s].groupby("window_kb")[["acc_gnn", "acc_hmm"]].agg(["mean", "std"])
    ax.errorbar(d.index, d[("acc_hmm", "mean")], d[("acc_hmm", "std")], color="#0072B2", marker="o", capsize=2, label="ARG + HMM")
    ax.errorbar(d.index, d[("acc_gnn", "mean")], d[("acc_gnn", "std")], color="#56B4E9", marker="o", capsize=2, label="ARG-GNN (raw)")
    ax.axhline(fl[s], color="#009E73", label="FLARE"); ax.axhline(np.mean(maj[s]), color="#888", ls=":", label="majority-class (oracle)")
    ax.set_xscale("log"); ax.set_xticks([50, 250, 500, 2000]); ax.set_xticklabels(["50", "250", "500", "2000"]); ax.minorticks_off(); ax.set_title(s.replace("_", " "), fontsize=8); ax.set_xlabel("GNN window (kb)")
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
axs[0].set_ylabel("per-site accuracy"); axs[0].legend(fontsize=6.5, frameon=False, loc="lower right")
f.text(0.01, -0.04, "\n".join(textwrap.wrap("Fig 7. Close populations (CEU/FIN/TSI): effect of the GNN window size on ARG-based local ancestry. Mean ± SD over 3 replicates. Windows of 50 kb contain too few informative SNPs to separate these populations; ≥500 kb brings ARG+HMM to FLARE level. NOTE: the best window was read off the same simulations it is scored on (optimistic); it must be confirmed on held-out replicates. Dotted: accuracy of always predicting the most frequent true ancestry (needs the truth, reference level only).", 200)), fontsize=7.5, va="top", color="#333")
f.savefig(f"{res}/figures/fig7_window_sweep.png", dpi=200, bbox_inches="tight")
