"""Step 4 - First comparison of lesion and healthy communities (genus level).

Lesion samples (Nanopore, unrarefied) are rarefied to 3,000 reads by multinomial
subsampling of their genus proportions (20 repeats, mean taken), to match the healthy
cohort's depth. Healthy genus names use GTDB-style suffixes (e.g. Klebsiella_724518),
so genera are matched on the part before the first underscore.

Input : data/processed/sequencing_samples.json, data/processed/healthy_cohort.json
Output: reports/04_lesion_vs_healthy.json (aggregate only)
"""
import json
import math
import random
import re
import statistics as st
from pathlib import Path

from scipy.stats import mannwhitneyu

ROOT = Path(__file__).resolve().parents[1]
DEPTH, REPS, SEED = 3000, 20, 1
GENERA = ["Pseudomonas", "Klebsiella", "Enterobacter", "Escherichia", "Acinetobacter", "Staphylococcus", "Streptococcus"]


def rarefied(gen, rng):
    names, w = list(gen), list(gen.values())
    sh, ri = [], []
    for _ in range(REPS):
        c = {}
        for g in rng.choices(names, weights=w, k=DEPTH):
            c[g] = c.get(g, 0) + 1
        sh.append(-sum(v / DEPTH * math.log(v / DEPTH) for v in c.values()))
        ri.append(len(c))
    return st.mean(sh), st.mean(ri)


def summary(v):
    q = st.quantiles(v, n=4)
    return {"median": round(q[1], 2), "q1": round(q[0], 2), "q3": round(q[2], 2), "n": len(v)}


def main():
    seq = [s for s in json.loads((ROOT / "data/processed/sequencing_samples.json").read_text()) if s["qc"] == "pass"]
    H = json.loads((ROOT / "data/processed/healthy_cohort.json").read_text())
    rng = random.Random(SEED)
    L = [rarefied(s["genus"], rng) for s in seq]
    ls, lr = [a for a, _ in L], [b for _, b in L]
    hs = [a["Genus|Shannon"] for a in H["alpha"].values()]
    hr = [a["Genus|Richness"] for a in H["alpha"].values()]
    base = lambda g: re.split(r"_", g)[0]
    gen = {}
    for g in GENERA:
        hv = [sum(v for k, v in s.items() if base(k) == g) for s in H["comp"].values()]
        lv = [s["genus"].get(g, 0) / 100 for s in seq]
        gen[g] = {"healthy_mean_pct": round(100 * st.mean(hv), 1), "healthy_n_over_1pct": sum(x > 0.01 for x in hv),
                  "lesion_mean_pct": round(100 * st.mean(lv), 1), "lesion_n_over_1pct": sum(x > 0.01 for x in lv)}
    rep = {"lesion_samples": len(seq), "healthy_samples": len(hs),
           "shannon": {"lesion": summary(ls), "healthy": summary(hs), "mann_whitney_p": round(mannwhitneyu(ls, hs).pvalue, 3)},
           "richness": {"lesion": summary(lr), "healthy": summary(hr), "mann_whitney_p": round(mannwhitneyu(lr, hr).pvalue, 3)},
           "genera": gen}
    (ROOT / "reports/04_lesion_vs_healthy.json").write_text(json.dumps(rep, indent=2))
    print(json.dumps(rep, indent=2))


if __name__ == "__main__":
    main()
