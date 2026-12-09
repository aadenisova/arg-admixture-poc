"""Shared helpers. Panel format (npz): hap[n_hap, n_site] uint8, pos[n_site] int, pop[n_hap] str, ind[n_hap] str."""
import numpy as np, yaml, os
def load_cfg(p=None):
    p = p or os.environ.get("ARGPOC_CFG") or os.path.join(os.path.dirname(__file__), "..", "config.yaml")
    return yaml.safe_load(open(p))
def load_panel(path):
    d = np.load(path, allow_pickle=True)
    return d["hap"], d["pos"], d["pop"], d["ind"]
def cm_map(pos, rate_cM_per_Mb=1.0, map_file=None):
    """Genetic position (cM) per site. Uniform rate unless a PLINK-format map (chr id cM bp) is given."""
    if map_file and os.path.exists(map_file):
        m = np.loadtxt(map_file, usecols=(2, 3))
        return np.interp(pos, m[:, 1], m[:, 0])
    return (pos - pos[0]) / 1e6 * rate_cM_per_Mb
