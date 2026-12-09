"""Collect metrics for all scenario/replicate/method -> results/metrics.csv (+ tracts.csv)
usage: 04_metrics.py simdir outdir"""
import numpy as np, pandas as pd, glob, os, sys
sys.path.insert(0, os.path.dirname(__file__)); from common import *
simdir, outdir = sys.argv[1:3]; cfg = load_cfg(); K = len(cfg["pops"]); os.makedirs(outdir, exist_ok=True)
def tracts(row, pos):
    ch = np.where(np.diff(row) != 0)[0] + 1; b = np.r_[0, ch, len(row)]
    return [(pos[min(e, len(pos)) - 1] - pos[s], int(row[s])) for s, e in zip(b[:-1], b[1:])]
rows, trs = [], []
for f in sorted(x for x in glob.glob(f"{simdir}/*_rep*.npz") if __import__("re").search(r"_rep\d+\.npz$", x)):
    name = os.path.basename(f)[:-4]; S = np.load(f, allow_pickle=True); T, pos = S["truth"], S["pos"]
    sc, rep = name.rsplit("_rep", 1); glob_true = S["global_true"]
    mt = np.mean([len(tracts(r, pos)) - 1 for r in T])
    for m, suf in [("ARG (tsinfer+tsdate GNN)", "arg"), ("ARG tsinfer-only GNN", "arg_nodate"), ("Relate GNN", "relate"), ("ARG + admixture HMM", "archmm"), ("Window PCA-kNN", "pcaknn"), ("FLARE", "flare"), ("RFMix", "rfmix")]:
        p = f"{simdir}/{name}_{suf}.npz"
        if not os.path.exists(p): continue
        D = np.load(p, allow_pickle=True); C = D["calls"]
        acc = (C == T).mean(); per = [(C[T == k] == k).mean() if (T == k).any() else np.nan for k in range(K)]
        sw_true = np.mean([len(tracts(r, pos)) - 1 for r in T]); sw_inf = np.mean([len(tracts(r, pos)) - 1 for r in C])
        # global ancestry from calls
        gl = np.array([[(C[2*i:2*i+2] == k).mean() for k in range(K)] for i in range(len(C)//2)])
        rmse = np.sqrt(((gl - glob_true) ** 2).mean())
        rows.append(dict(scenario=sc, rep=int(rep), method=m, site_acc=acc, **{f"recall_{cfg['pops'][k]}": per[k] for k in range(K)},
                         switches_true=sw_true, switches_inf=sw_inf, switch_ratio=sw_inf / max(sw_true, 1e-9),
                         mean_tract_true_Mb=np.mean([a for r in T for a, _ in tracts(r, pos)]) / 1e6,
                         mean_tract_inf_Mb=np.mean([a for r in C for a, _ in tracts(r, pos)]) / 1e6,
                         global_rmse=rmse, secs=float(D["secs"]) if "secs" in D else np.nan))
    g = f"{simdir}/{name}_globalEM.npz"
    if os.path.exists(g):
        D = np.load(g); rows.append(dict(scenario=sc, rep=int(rep), method="Global EM (ADMIXTURE-like)", global_rmse=np.sqrt(((D["Q"] - glob_true) ** 2).mean()), secs=float(D["secs"])))
pd.DataFrame(rows).to_csv(f"{outdir}/metrics.csv", index=False); print(pd.DataFrame(rows).groupby(["scenario", "method"])[["site_acc", "global_rmse", "switch_ratio"]].mean().round(3))
