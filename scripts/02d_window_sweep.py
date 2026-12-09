"""Diagnostic: does the GNN window size limit ARG-LAI on close populations?
Re-infers the ARG (tsinfer only; GNN needs topology, not dates), computes GNN at several window sizes, applies the same admixture-aware HMM,
writes per-window-size accuracy to <prefix>_sweep.csv, plus a 'multi' row = multi-scale ensemble (emission = mean over scales of log GNN prob on a 100 kb grid).   usage: 02d_window_sweep.py sim.npz reference.npz prefix T [W_kb,...]"""
import numpy as np, tsinfer, sys, os, warnings, time
sys.path.insert(0, os.path.dirname(__file__)); from common import *
warnings.filterwarnings("ignore")
sim, ref, out, T = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
Ws = [int(x) for x in (sys.argv[5] if len(sys.argv) > 5 else "50,100,200,250,500,1000,2000").split(",")]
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

def hmm_post(logE, wcm, pi):
    W_, K_ = logE.shape
    def A(d):
        pj = 1 - np.exp(-T * d); M = pj * np.tile(pi, (K_, 1)); np.fill_diagonal(M, 0); np.fill_diagonal(M, 1 - M.sum(1)); return np.log(np.clip(M, 1e-300, None))
    cache = {}; la = np.zeros((W_, K_)); lb = np.zeros((W_, K_)); la[0] = np.log(pi) + logE[0]; As = [None]
    for w in range(1, W_):
        d = round(float(wcm[w] - wcm[w - 1]), 9); cache.setdefault(d, A(d)); As.append(cache[d])
        la[w] = logE[w] + np.logaddexp.reduce(la[w - 1][:, None] + As[w], axis=0); la[w] -= la[w].max()
    for w in range(W_ - 2, -1, -1):
        lb[w] = np.logaddexp.reduce(As[w + 1] + (logE[w + 1] + lb[w + 1])[None, :], axis=1); lb[w] -= lb[w].max()
    return (la + lb).argmax(1)
BETA, EPS = 0.5, 0.02
def gnn_full(W):
    """GNN for ALL windows of size W covering the chromosome -> [nadm, nwin, K]"""
    n = int(np.ceil(L / W)); P = np.zeros((nadm, n, K))
    for u in range(n):
        sub = ts.keep_intervals([[u * W, min((u + 1) * W, L)]], simplify=False)
        P[:, u, :] = sub.genealogical_nearest_neighbours(adm, ref_sets)
    return P
def score(P_sites_idx, uw_map):  # unused helper placeholder
    pass
rows = []; PW = {}
for Wkb in Ws:
    t0 = time.time(); W = Wkb * 1000; PW[Wkb] = gnn_full(W); P = PW[Wkb]
    wid = (pos // W).astype(int); uw = np.unique(wid)
    wcm = np.array([cm[wid == u].mean() for u in uw]); Pw = P[:, uw, :]; pi = np.clip(Pw.mean((0, 1)), 1e-3, None); pi /= pi.sum()
    cg = np.zeros(truth.shape, np.int8); ch = np.zeros(truth.shape, np.int8)
    for h in range(nadm):
        cw = hmm_post(BETA * np.log(Pw[h] + EPS), wcm, pi); ig = Pw[h].argmax(1)
        for i, u in enumerate(uw): cg[h, wid == u] = ig[i]; ch[h, wid == u] = cw[i]
    rows.append(dict(window_kb=str(Wkb), acc_gnn=(cg == truth).mean(), acc_hmm=(ch == truth).mean(), secs=time.time() - t0)); print(rows[-1], flush=True)
# multi-scale ensemble on a 100 kb grid (scales >= 100 kb)
MS = [w for w in Ws if w >= 100]; W0 = 100000; wid0 = (pos // W0).astype(int); uw0 = np.unique(wid0)
centers = (uw0 + 0.5) * W0; wcm0 = np.array([cm[wid0 == u].mean() for u in uw0])
logE = np.zeros((nadm, len(uw0), K))
for Wkb in MS:
    idx = np.minimum((centers // (Wkb * 1000)).astype(int), PW[Wkb].shape[1] - 1); logE += BETA * np.log(PW[Wkb][:, idx, :] + EPS) / len(MS)
pi = np.clip(np.exp(logE).mean((0, 1)), 1e-3, None); pi /= pi.sum(); ch = np.zeros(truth.shape, np.int8)
for h in range(nadm):
    cw = hmm_post(logE[h], wcm0, pi)
    for i, u in enumerate(uw0): ch[h, wid0 == u] = cw[i]
rows.append(dict(window_kb="multi", acc_gnn=np.nan, acc_hmm=(ch == truth).mean(), secs=np.nan)); print(rows[-1], flush=True)
import pandas as pd; pd.DataFrame(rows).to_csv(out + "_sweep.csv", index=False)
np.savez_compressed(out + "_archmm_multi.npz", calls=ch, secs=np.nan)
