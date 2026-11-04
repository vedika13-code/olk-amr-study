"""Step 10 - Where does cultured resistance sit in the lesion community?

Pairs each cultured isolate's susceptibility result with the share of reads its genus has in the
16S profile of the SAME lesion. Asks whether phenotypically resistant organisms are dominant or
minor members of the community, i.e. how much of the resistance found by culture a
sequencing-only study would see.

Input : data/processed/isolate_amr.csv (step 6), data/processed/sequencing_samples.json (step 2)
Output (aggregate):
        results/table6_resistance_in_community.csv   abundance of resistant vs susceptible isolates
        reports/10_resistance_in_community.json      headline numbers, exploratory test, sensitivity
Local only (isolate-level):
        data/derived/resistance_in_community.csv     one row per linked isolate

Rules
  * Isolates: identified organism (not uncertain), at least one susceptibility result after
    removing expected resistance, and a usable (QC-pass) sequencing sample for the same lesion.
  * "Resistant" = non-susceptible (R or I) to at least one tested agent; "susceptible" = none.
  * Abundance = the genus's % of bacterial reads in that lesion (primary, as in step 5).
    Sensitivity: Enterobacterales genera pooled (16S cannot separate them reliably).
  * Detected = >= 1% of reads (the step-5 threshold). Dominant = the largest genus in the sample.
  * Sensitivity: isolates with fewer than MIN_AGENTS agents tested excluded (as in step 9).
  * Exploratory only: one Mann-Whitney U test, reported with its effect size; no other tests.
"""
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

ROOT = Path(__file__).resolve().parents[1]
DETECT = 1.0
MIN_AGENTS = 3

_spec = importlib.util.spec_from_file_location("conc", ROOT / "src/05_culture_vs_sequencing.py")
conc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(conc)
ENTEROBACTERALES = conc.ENTEROBACTERALES


def share(profile, genus, pooled):
    if pooled and genus in ENTEROBACTERALES:
        return sum(v for g, v in profile.items() if g in ENTEROBACTERALES)
    return profile.get(genus, 0.0)


def dominant(profile, pooled):
    merged = {}
    for g, v in profile.items():
        k = "Enterobacterales" if pooled and g in ENTEROBACTERALES else g
        merged[k] = merged.get(k, 0.0) + v
    return max(merged, key=merged.get)


def summary(d, col):
    out = []
    for label, grp in [("Resistant to >= 1 agent", d[d.resistant]), ("Fully susceptible", d[~d.resistant])]:
        v = grp[col]
        out.append({"isolates": label, "n": len(grp),
                    "median_pct_reads": round(float(v.median()), 2) if len(v) else None,
                    "q1": round(float(v.quantile(0.25)), 2) if len(v) else None,
                    "q3": round(float(v.quantile(0.75)), 2) if len(v) else None,
                    "detected_ge_1pct": int((v >= DETECT).sum()),
                    "not_detected": int((v == 0).sum()),
                    "dominant_in_sample": int(grp[col.replace("pct", "dominant")].sum())})
    return out


def test(d, col):
    a, b = d[d.resistant][col], d[~d.resistant][col]
    if len(a) == 0 or len(b) == 0:
        return None
    u, p = mannwhitneyu(a, b, alternative="two-sided")
    return {"U": float(u), "p": round(float(p), 3),
            "rank_biserial_r": round(float(1 - 2 * u / (len(a) * len(b))), 2),
            "n_resistant": len(a), "n_susceptible": len(b)}


def main():
    iso = pd.read_csv(ROOT / "data/processed/isolate_amr.csv")
    seq = {s["sample"]: s for s in json.loads((ROOT / "data/processed/sequencing_samples.json").read_text())
           if s["qc"] == "pass"}
    d = iso[iso.sequencing_sample.isin(seq.keys()) & ~iso.organism_uncertain.astype(bool)
            & iso.genus.notna() & (iso.agents_tested > 0)].copy()
    d["resistant"] = d.agents_ns > 0
    for pooled, tag in [(False, "genus"), (True, "pooled")]:
        d[f"{tag}_pct"] = [share(seq[s]["genus_bacterial"], g, pooled) for s, g in zip(d.sequencing_sample, d.genus)]
        dom = {s: dominant(seq[s]["genus_bacterial"], pooled) for s in d.sequencing_sample.unique()}
        d[f"{tag}_dominant"] = [(("Enterobacterales" if pooled and g in ENTEROBACTERALES else g) == dom[s])
                                for s, g in zip(d.sequencing_sample, d.genus)]
    d = d.sort_values(["sequencing_sample", "genus"], key=lambda c: c.map(lambda x: int(x[1:]) if str(x)[:1] == "C" and str(x)[1:].isdigit() else x))
    (ROOT / "data/derived").mkdir(parents=True, exist_ok=True)
    d[["isolate_id", "sequencing_sample", "organism", "genus", "agents_tested", "agents_ns", "resistant",
       "genus_pct", "genus_dominant", "pooled_pct", "pooled_dominant"]].to_csv(
        ROOT / "data/derived/resistance_in_community.csv", index=False)

    sens = d[d.agents_tested >= MIN_AGENTS]
    tables = []
    for name, frame, col in [("Primary (genus level)", d, "genus_pct"),
                             ("Enterobacterales pooled", d, "pooled_pct"),
                             (f">= {MIN_AGENTS} agents tested", sens, "genus_pct")]:
        for row in summary(frame, col):
            tables.append({"analysis": name, **row})
    T6 = pd.DataFrame(tables)
    T6.to_csv(ROOT / "results/table6_resistance_in_community.csv", index=False)

    # only lesions that grew at least one resistant isolate (others would be zero by construction)
    per_lesion = []
    for s, grp in d[d.resistant].groupby("sequencing_sample"):
        res_genera = set(grp.genus)
        per_lesion.append(sum(share(seq[s]["genus_bacterial"], g, False) for g in res_genera))
    per_lesion = np.array(per_lesion)
    res = d[d.resistant]
    rep = {
        "linked_isolates": len(d), "lesions": int(d.sequencing_sample.nunique()),
        "resistant_isolates": int(d.resistant.sum()),
        "resistant_by_genus": {k: int(v) for k, v in sorted(res.genus.value_counts().items(), key=lambda kv: (-kv[1], kv[0]))},
        "summary": tables,
        "test_primary": test(d, "genus_pct"),
        "test_pooled": test(d, "pooled_pct"),
        "test_min_agents": test(sens, "genus_pct"),
        "lesions_with_cultured_resistance": len(per_lesion),
        "resistant_genera_share_of_reads_in_those_lesions": {
            "median": round(float(np.median(per_lesion)), 2),
            "max": round(float(per_lesion.max()), 2),
            "lesions_zero": int((per_lesion == 0).sum()),
            "lesions_below_1pct": int((per_lesion < DETECT).sum())},
        "resistant_isolates_dominant_samples": sorted(res[res.genus_dominant].sequencing_sample.tolist()),
        "note": "Exploratory and descriptive; small numbers. Abundance is relative (% of bacterial reads).",
    }
    (ROOT / "reports/10_resistance_in_community.json").write_text(json.dumps(rep, indent=2))
    print(json.dumps({k: v for k, v in rep.items() if k != "summary"}, indent=2))
    print(T6.to_string(index=False))


if __name__ == "__main__":
    main()
