"""ARG-GNN + admixture-aware HMM smoothing  (the proposed 'improved' ARG-LAI).
Input : <prefix>_arg.npz  (probs[n_hap, n_site, K] = GNN of each admixed haplotype w.r.t. reference pops, per site/window)
Model : hidden state = source population k along the haplotype.
        emission  ~ (GNN prob + eps)^beta           (beta tempers over-confident GNN)
        transition between adjacent *windows* separated by d Morgans:
             P(k -> j) = (1 - exp(-T d)) * pi_j  for j != k     (single-pulse admixture T gens ago, proportions pi)
        pi = mean GNN over all admixed haplotypes (estimated from the data; no truth used), T from scenario name or cfg.
Output: <prefix>_archmm.npz  (calls, secs)
usage: 02c_arg_hmm.py out_prefix T"""
import numpy as np, sys, os, time
sys.path.insert(0, os.path.dirname(__file__)); from common import *


def forward_backward(logE, logA_fn, pi):
    """logE[W,K]; logA_fn(w)->[K,K] log transition w-1 -> w. returns posterior [W,K]."""
    W, K = logE.shape
    la = np.zeros((W, K)); lb = np.zeros((W, K))
    la[0] = np.log(pi) + logE[0]
    As = [None] + [logA_fn(w) for w in range(1, W)]
    for w in range(1, W):
        la[w] = logE[w] + np.logaddexp.reduce(la[w - 1][:, None] + As[w], axis=0)
        la[w] -= la[w].max()
    for w in range(W - 2, -1, -1):
        lb[w] = np.logaddexp.reduce(As[w + 1] + (logE[w + 1] + lb[w + 1])[None, :], axis=1)
        lb[w] -= lb[w].max()
    lp = la + lb
    lp -= np.logaddexp.reduce(lp, axis=1, keepdims=True)
    return np.exp(lp)


def main(prefix, T, beta=0.5, eps=0.02):
    cfg = load_cfg()
    D = np.load(prefix + "_arg.npz", allow_pickle=True)
    probs = D["probs"].astype(np.float64)               # H x S x K
    S = np.load(prefix + ".npz", allow_pickle=True); pos = S["pos"]
    cm = cm_map(pos, cfg["recomb_cM_per_Mb"], cfg["map_file"]) / 100.0   # Morgans
    # collapse sites -> unique windows (probs are constant inside an ARG window)
    key = np.r_[True, (np.diff(probs[0], axis=0) != 0).any(1)] if False else None
    W = int(cfg.get("arg_window_kb", 50) * 1000)
    wid = (pos // W).astype(int); uw, first = np.unique(wid, return_index=True)
    wp = probs[:, first, :]                              # H x Wn x K
    wcm = np.array([cm[wid == u].mean() for u in uw])
    K = probs.shape[2]
    pi = wp.mean((0, 1)); pi = np.clip(pi, 1e-3, None); pi /= pi.sum()
    t0 = time.time(); calls_w = np.zeros(wp.shape[:2], np.int8)
    def logA_fn_factory(d):
        pj = 1 - np.exp(-T * d)
        A = pj * pi[None, :] * np.ones((K, 1)); A[np.arange(K), np.arange(K)] = 0
        A[np.arange(K), np.arange(K)] = 1 - A.sum(1)
        return np.log(np.clip(A, 1e-300, None))
    cache = {}
    for h in range(wp.shape[0]):
        logE = beta * np.log(wp[h] + eps)
        def fn(w, _c=cache):
            d = round(float(wcm[w] - wcm[w - 1]), 9)
            if d not in _c: _c[d] = logA_fn_factory(d)
            return _c[d]
        calls_w[h] = forward_backward(logE, fn, pi).argmax(1)
    calls = np.zeros(probs.shape[:2], np.int8)
    for i, u in enumerate(uw): calls[:, wid == u] = calls_w[:, i][:, None]
    secs = float(D["secs"]) + (time.time() - t0)
    np.savez_compressed(prefix + "_archmm.npz", calls=calls, secs=secs)


if __name__ == "__main__":
    main(sys.argv[1], float(sys.argv[2]))
