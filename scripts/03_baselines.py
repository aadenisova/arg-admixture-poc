"""Traditional baselines on same inputs: (a) windowed PCA+kNN LAI, (b) supervised-admixture-like global ancestry (EM, numpy).
FLARE / RFMix / ADMIXTURE binaries: see scripts/03b_flare_admixture.sh (server).
usage: 03_baselines.py sim.npz reference.npz out_prefix"""
import numpy as np, sys, os, time
sys.path.insert(0, os.path.dirname(__file__)); from common import *
from sklearn.decomposition import PCA
from sklearn.neighbors import KNeighborsClassifier
sim, ref, out = sys.argv[1:4]; cfg = load_cfg(); pops = cfg["pops"]
S = np.load(sim, allow_pickle=True); R = np.load(ref, allow_pickle=True)
Xr, Xa = R["hap"].astype(np.float32), S["hap"].astype(np.float32); yr = np.array([pops.index(p) for p in R["pop"]])
win = cfg.get("knn_window_snps", 100); t0 = time.time()
calls = np.zeros(Xa.shape, np.int8)
for lo in range(0, Xr.shape[1], win):
    hi = min(lo + win, Xr.shape[1]); A, B = Xr[:, lo:hi], Xa[:, lo:hi]
    mu = A.mean(0); k = min(10, hi - lo - 1)
    pca = PCA(k).fit(A - mu); knn = KNeighborsClassifier(5).fit(pca.transform(A - mu), yr)
    calls[:, lo:hi] = knn.predict(pca.transform(B - mu))[:, None]
np.savez_compressed(out + "_pcaknn.npz", calls=calls, secs=time.time() - t0)
# supervised global ancestry (ADMIXTURE-like, allele freqs fixed from reference, EM for Q per diploid individual)
t0 = time.time(); eps = 1e-3
F = np.vstack([np.clip(Xr[yr == k].mean(0), eps, 1 - eps) for k in range(len(pops))])  # K x M
Q = []
for i in range(0, len(Xa), 2):
    g = Xa[i] + Xa[i + 1]; q = np.ones(len(pops)) / len(pops)
    for _ in range(200):
        pk = q[:, None] * F; pa = pk.sum(0)
        pr = q[:, None] * (1 - F); pn = pr.sum(0)
        resp = g * (pk / pa) + (2 - g) * (pr / pn); q = resp.sum(1) / resp.sum()
    Q.append(q)
np.savez_compressed(out + "_globalEM.npz", Q=np.array(Q), secs=time.time() - t0)
