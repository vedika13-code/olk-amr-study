"""Step 4 - First comparison of lesion and healthy communities (genus level).

Lesion samples (Nanopore, bacterial reads only) are rarefied to 3,000 reads by
subsampling their genus read counts without replacement (100 repeats per sample, mean
taken), to match the healthy cohort's depth. Because rarefaction is random, the test is
repeated over 20 seeds and the p-value range is reported. Healthy genus names use
GTDB-style suffixes (e.g. Klebsiella_724518), so genera are matched on the part before
the first underscore.

Input : data/processed/sequencing_samples.json, data/processed/healthy_cohort.json
Output: reports/04_lesion_vs_healthy.json (aggregate only)
"""
import json
import re
import statistics as st
from pathlib import Path

import numpy as np
from scipy.stats import mannwhitneyu

ROOT = Path(__file__).resolve().parents[1]
DEPTH, REPS, SEED, N_SEEDS = 3000, 100, 1, 20
GENERA = ["Pseudomonas", "Klebsiella", "Enterobacter", "Escherichia", "Acinetobacter", "Staphylococcus", "Streptococcus"]


def rarefied(counts, rng):
    """Mean Shannon and richness over REPS draws of DEPTH reads without replacement."""
    c = np.array(list(counts.values()), dtype=np.int64)
    sh, ri = [], []
    for _ in range(REPS):
        d = rng.multivariate_hypergeometric(c, DEPTH)
        p = d[d > 0] / DEPTH
        sh.append(float(-(p * np.log(p)).sum()))
        ri.append(int((d > 0).sum()))
    return st.mean(sh), st.mean(ri)


def summary(v):
    q = st.quantiles(v, n=4)
    return {"median": round(q[1], 2), "q1": round(q[0], 2), "q3": round(q[2], 2), "n": len(v)}


def main():
    seq = [s for s in json.loads((ROOT / "data/processed/sequencing_samples.json").read_text()) if s["qc"] == "pass"]
    H = json.loads((ROOT / "data/processed/healthy_cohort.json").read_text())
    hs = [a["Genus|Shannon"] for a in H["alpha"].values()]
    hr = [a["Genus|Richness"] for a in H["alpha"].values()]
    p_sh, p_ri = [], []
    for k in range(N_SEEDS):
        rng = np.random.default_rng(SEED + k)
        Lk = [rarefied(s["genus_bacterial_counts"], rng) for s in seq]
        if k == 0:
            ls, lr = [a for a, _ in Lk], [b for _, b in Lk]
        p_sh.append(mannwhitneyu([a for a, _ in Lk], hs).pvalue)
        p_ri.append(mannwhitneyu([b for _, b in Lk], hr).pvalue)
    base = lambda g: re.split(r"_", g)[0]
    gen = {}
    for g in GENERA:
        hv = [sum(v for k, v in s.items() if base(k) == g) for s in H["comp"].values()]
        lv = [s["genus_bacterial"].get(g, 0) / 100 for s in seq]
        gen[g] = {"healthy_mean_pct": round(100 * st.mean(hv), 1), "healthy_n_over_1pct": sum(x > 0.01 for x in hv),
                  "lesion_mean_pct": round(100 * st.mean(lv), 1), "lesion_n_over_1pct": sum(x > 0.01 for x in lv)}
    rep = {"lesion_samples": len(seq), "healthy_samples": len(hs),
           "shannon": {"lesion": summary(ls), "healthy": summary(hs),
                       "mann_whitney_p_range_over_seeds": [round(min(p_sh), 3), round(max(p_sh), 3)]},
           "richness": {"lesion": summary(lr), "healthy": summary(hr),
                        "mann_whitney_p_range_over_seeds": [round(min(p_ri), 3), round(max(p_ri), 3)]},
           "seeds": N_SEEDS, "draws_per_sample": REPS,
           "genera": gen}
    (ROOT / "reports/04_lesion_vs_healthy.json").write_text(json.dumps(rep, indent=2))
    print(json.dumps(rep, indent=2))


if __name__ == "__main__":
    main()
