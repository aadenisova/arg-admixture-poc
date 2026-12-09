"""Diagnostic: does the GNN window size limit ARG-LAI on close populations?
Re-infers the ARG (tsinfer only; GNN needs topology, not dates), computes GNN at several window sizes, applies the same admixture-aware HMM,
writes per-window-size accuracy to <prefix>_sweep.csv.   usage: 02d_window_sweep.py sim.npz reference.npz prefix T [W_kb,...]"""
import numpy as np, tsinfer, sys, os, warnings, time
sys.path.insert(0, os.path.dirname(__file__)); from common import *
warnings.filterwarnings("ignore")
sim, ref, out, T = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
Ws = [int(x) for x in (sys.argv[5] if len(sys.argv) > 5 else "50,250,500,1000,2000").split(",")]
cfg = load_cfg(); pops = cfg["pops"]; K = len(pops)
S = np.load(sim, allow_pickle=True); R = np.load(ref, allow_pickle=True)
pos = S["pos"]; truth = S["truth"]; X = np.vstack([R["hap"], S["hap"]]); nref = len(R["hap"]); nadm = len(S["hap"])
with tsinfer.SampleData(sequence_length=int(pos[-1]) + 1) as sd:
    pid = {p: sd.add_population(metadata={"name": p}) for p in pops}; ap = sd.add_population(metadata={"name": "admixed"})
    for p in R["pop"]: sd.add_individual(ploidy=1, population=pid[str(p)])
    for _ in range(nadm): sd.add_individual(ploidy=1, population=ap)
    for j in range(len(pos)): sd.add_site(float(pos[j]), X[:, j].tolist(), ["0", "1"])
ts = tsinfer.infer(sd, recombination_rate=cfg["recomb_cM_per_Mb"] * 1e-8, num_threads=2).simplify()
smp = ts.samples(); ref_sets = [[int(smp[i]) for i in np.where(R["pop"] == p)[0]] for p in pops]; adm = [int(u) for u in smp[nref:]]
cm = cm_map(pos, cfg["recomb_cM_per_Mb"], cfg["map_file"]) / 100.0; L = ts.sequence_length

def hmm(lp_w, wcm, pi, beta=0.5, eps=0.02):
    W_, K_ = lp_w.shape; logE = beta * np.log(lp_w + eps)
    def A(d):
        pj = 1 - np.exp(-T * d); M = pj * np.tile(pi, (K_, 1)); np.fill_diagonal(M, 0); np.fill_diagonal(M, 1 - M.sum(1)); return np.log(np.clip(M, 1e-300, None))
    cache = {}; la = np.zeros((W_, K_)); lb = np.zeros((W_, K_)); la[0] = np.log(pi) + logE[0]; As = [None]
    for w in range(1, W_):
        d = round(float(wcm[w] - wcm[w - 1]), 9); cache.setdefault(d, A(d)); As.append(cache[d])
        la[w] = logE[w] + np.logaddexp.reduce(la[w - 1][:, None] + As[w], axis=0); la[w] -= la[w].max()
    for w in range(W_ - 2, -1, -1):
        lb[w] = np.logaddexp.reduce(As[w + 1] + (logE[w + 1] + lb[w + 1])[None, :], axis=1); lb[w] -= lb[w].max()
    return (la + lb).argmax(1)

rows = []
for Wkb in Ws:
    t0 = time.time(); W = Wkb * 1000; edges = list(range(0, int(L), W)); wid = (pos // W).astype(int); uw = np.unique(wid)
    P = np.zeros((nadm, len(uw), K))
    for i, u in enumerate(uw):
        sub = ts.keep_intervals([[u * W, min((u + 1) * W, L)]], simplify=False)
        P[:, i, :] = sub.genealogical_nearest_neighbours(adm, ref_sets)
    wcm = np.array([cm[wid == u].mean() for u in uw]); pi = np.clip(P.mean((0, 1)), 1e-3, None); pi /= pi.sum()
    cg = np.zeros(truth.shape, np.int8); ch = np.zeros(truth.shape, np.int8)
    for h in range(nadm):
        cw = hmm(P[h], wcm, pi); ig = P[h].argmax(1)
        for i, u in enumerate(uw): cg[h, wid == u] = ig[i]; ch[h, wid == u] = cw[i]
    rows.append(dict(window_kb=Wkb, acc_gnn=(cg == truth).mean(), acc_hmm=(ch == truth).mean(), secs=time.time() - t0))
    print(rows[-1], flush=True)
import pandas as pd; pd.DataFrame(rows).to_csv(out + "_sweep.csv", index=False)
