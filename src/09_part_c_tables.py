"""Step 9 - Part C: the 18 clinical patients, by lesion type (exploratory, descriptive).

Input : data/raw/clinical_18_patients.xlsx, data/processed/isolate_amr.csv (step 6),
        data/processed/sequencing_samples.json (step 2)
Output (aggregate):
        results/table4_clinical.csv        clinical characteristics by lesion type
        results/table5_amr_microbiome.csv  resistance and community features by lesion type
        reports/09_part_c.json             both pre-specified exploratory tests + sensitivity analysis
Local only (patient-level):
        data/derived/part_c_master.csv     one row per clinical patient

Pre-specified exploratory tests (set out in the paper framing before patient-level results were seen):
  1. Resistance burden, malignant vs non-malignant: Mann-Whitney U (two-sided).
  2. Any extended-spectrum cephalosporin non-susceptibility, malignant vs non-malignant: Fisher's exact.
Both are reported whatever their result. Sensitivity analysis: test 1 repeated without
clinical patients 3 and 4, whose results come from the merged antibiogram record 3.

Rules
  * Resistance burden is assessable only if >= MIN_AGENTS drugs were tested (after removing
    expected resistance); a burden from one or two drugs is not meaningful.
  * Shannon diversity: genus level, rarefied to 3,000 bacterial reads (100 draws), as in step 4.
  * Missing clinical values are shown as their own row, never dropped silently.
"""
import importlib.util
import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu

ROOT = Path(__file__).resolve().parents[1]
MIN_AGENTS = 3
GROUPS = ["Malignant", "Non-malignant"]
NON_ORAL = {"Pseudomonas", "Staphylococcus", "Acinetobacter", "Enterococcus", "Enterobacterales"}
MERGED_RECORD_PATIENTS = {3, 4}


def load(name, file):
    spec = importlib.util.spec_from_file_location(name, ROOT / "src" / file)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


step4 = load("step4", "04_lesion_vs_healthy.py")
step8 = load("step8", "08_part_b_figures.py")


def col(df, start):
    return next(c for c in df.columns if c.strip().lower().startswith(start.lower()))


def clean(v):
    if pd.isna(v) or str(v).strip() in ("", "nan"):
        return None
    s = re.sub(r"\s+", " ", str(v).strip()).rstrip(" (")
    return s[0].upper() + s[1:]


def wilson(k, n, z=1.96):
    if n == 0:
        return (None, None)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (round(100 * max(0, c - h), 1), round(100 * min(1, c + h), 1))


def median_iqr(v):
    v = pd.Series(v).dropna()
    if v.empty:
        return "—"
    return f"{v.median():.2f} [{v.quantile(.25):.2f}–{v.quantile(.75):.2f}]" if v.max() <= 1.0001 and v.min() >= 0 and v.dtype.kind == "f" \
        else f"{v.median():.1f} [{v.quantile(.25):.1f}–{v.quantile(.75):.1f}]"


def master():
    a = pd.read_excel(ROOT / "data/raw/clinical_18_patients.xlsx")
    M = pd.DataFrame({"clinical_record": a[col(a, "Record ID")].astype(int),
                      "group": a[col(a, "Lesion Type")].map(lambda s: "Malignant" if str(s).strip() == "Malignant" else "Non-malignant"),
                      "age": a[col(a, "Age")], "sex": a[col(a, "Gender")].map(clean),
                      "systemic": a[col(a, "Systemic Conditions")].map(clean).replace({"HT": "Hypertension"}),
                      "brushing": a[col(a, "Oral Hygiene")].map(clean), "mouthwash": a[col(a, "Mouthwash")].map(clean),
                      "smoking": a[col(a, "Smoking")].map(clean), "tobacco_chewing": a[col(a, "Tobacco chewing")].map(clean),
                      "alcohol": a[col(a, "Alcohol")].map(clean), "site": a[col(a, "Site of Lesions")].map(clean),
                      "n_lesions": a[col(a, "Number of OLK")].map(clean), "dysplasia": a[col(a, "Degree of Dysplasia")].map(clean),
                      "histopathology": a[col(a, "Histopathological grade")].map(clean)})
    M["sample"] = "C" + M.clinical_record.astype(str)

    A = pd.read_csv(ROOT / "data/processed/isolate_amr.csv")
    A = A[A.clinical_record.notna()].copy()
    A["clinical_record"] = A.clinical_record.astype(int)
    A["esc_ns"] = A.ns_categories.fillna("").str.contains("Extended-spectrum cephalosporins")
    g = A.groupby("clinical_record")
    amr = pd.DataFrame({"isolates_with_ast": g.size(), "agents_tested": g.agents_tested.sum(), "agents_ns": g.agents_ns.sum(),
                        "any_esc_ns": g.esc_ns.any(), "esc_ns_uncertain_only": g.apply(lambda d: d.esc_ns.any() and not (d.esc_ns & ~d.organism_uncertain).any(), include_groups=False),
                        "mdr_certain": g.apply(lambda d: ((d.mdr == "Yes") & ~d.organism_uncertain).any(), include_groups=False),
                        "non_oral_cultured": g.apply(lambda d: (d.group == "Non-oral").any(), include_groups=False)})
    amr["burden"] = np.where(amr.agents_tested >= MIN_AGENTS, amr.agents_ns / amr.agents_tested.replace(0, np.nan), np.nan)
    M = M.merge(amr, left_on="clinical_record", right_index=True, how="left")

    seq = {s["sample"]: s for s in json.loads((ROOT / "data/processed/sequencing_samples.json").read_text())}
    rng = np.random.default_rng(step4.SEED)
    sh, dom, non_oral_seq = [], [], []
    for s in M["sample"]:
        r = seq.get(s)
        if r is None or r["qc"] != "pass":
            sh.append(np.nan); dom.append(None); non_oral_seq.append(None)
            continue
        sh.append(round(step4.rarefied(r["genus_bacterial_counts"], rng)[0], 3))
        p = step8.merged_profile(r["genus_bacterial"])
        dom.append(max(p, key=p.get))
        non_oral_seq.append(any(p.get(g, 0) >= 10 for g in NON_ORAL))
    M["shannon"], M["dominant_genus"], M["non_oral_genus_10pct"] = sh, dom, non_oral_seq
    return M


def table4(M):
    rows = []
    n = {g: int((M.group == g).sum()) for g in GROUPS}

    def cat(var, label, order=None):
        vals = M[var].fillna("Not recorded")
        cats = order or sorted(set(vals) - {"Not recorded"}) + (["Not recorded"] if (vals == "Not recorded").any() else [])
        for c in cats:
            r = {"characteristic": label, "category": c}
            for g in GROUPS:
                r[f"{g} (n={n[g]})"] = int(((M.group == g) & (vals == c)).sum())
            r[f"All (n={len(M)})"] = int((vals == c).sum())
            rows.append(r)

    r = {"characteristic": "Age, years", "category": "median [IQR]"}
    for g in GROUPS:
        r[f"{g} (n={n[g]})"] = median_iqr(M.loc[M.group == g, "age"].astype(float))
    r[f"All (n={len(M)})"] = median_iqr(M.age.astype(float))
    rows.append(r)
    cat("sex", "Sex")
    cat("systemic", "Systemic condition")
    cat("smoking", "Smoking")
    cat("tobacco_chewing", "Tobacco chewing")
    cat("alcohol", "Alcohol", ["Never", "Rarely", "Weekly", "Daily", "Not recorded"])
    cat("brushing", "Tooth brushing")
    cat("mouthwash", "Mouthwash use", ["Never", "Occasionally", "Daily", "Not recorded"])
    cat("site", "Lesion site")
    cat("n_lesions", "Number of lesions")
    cat("dysplasia", "Degree of dysplasia")
    cat("histopathology", "Histopathology")
    return pd.DataFrame(rows)


def table5(M):
    rows = []
    n = {g: int((M.group == g).sum()) for g in GROUPS}

    def count_row(label, mask_fn, denom_fn):
        r = {"measure": label}
        for g in GROUPS + ["All"]:
            sub = M if g == "All" else M[M.group == g]
            d = sub[denom_fn(sub)]
            k = int(mask_fn(d).sum())
            lo, hi = wilson(k, len(d))
            key = f"All (n={len(M)})" if g == "All" else f"{g} (n={n[g]})"
            r[key] = f"{k}/{len(d)} ({100 * k / len(d):.0f}%; 95% CI {lo:.0f}–{hi:.0f})" if len(d) else "—"
        rows.append(r)

    def med_row(label, var):
        r = {"measure": label}
        for g in GROUPS + ["All"]:
            sub = M if g == "All" else M[M.group == g]
            key = f"All (n={len(M)})" if g == "All" else f"{g} (n={n[g]})"
            v = sub[var].dropna()
            r[key] = f"{median_iqr(v)} (n={len(v)})"
        rows.append(r)

    has_ast = lambda d: d.isolates_with_ast.fillna(0) > 0
    has_seq = lambda d: d.shannon.notna()
    count_row("Patients with susceptibility results", lambda d: d.isolates_with_ast.fillna(0) > 0, lambda d: d.index == d.index)
    med_row(f"Resistance burden, median [IQR] (>= {MIN_AGENTS} drugs tested)", "burden")
    count_row("Any non-susceptible result", lambda d: d.agents_ns > 0, has_ast)
    count_row("Any extended-spectrum cephalosporin non-susceptibility", lambda d: d.any_esc_ns.astype(bool), has_ast)
    count_row("MDR isolate (identified organism)", lambda d: d.mdr_certain.astype(bool), has_ast)
    count_row("Non-oral organism cultured", lambda d: d.non_oral_cultured.astype(bool), has_ast)
    med_row("Shannon diversity (genus, rarefied), median [IQR]", "shannon")
    count_row("Streptococcus the dominant genus", lambda d: d.dominant_genus == "Streptococcus", has_seq)
    count_row("Non-oral genus >= 10% of reads", lambda d: d.non_oral_genus_10pct.astype(bool), has_seq)
    return pd.DataFrame(rows)


def mwu(M):
    a = M.loc[M.group == "Malignant", "burden"].dropna()
    b = M.loc[M.group == "Non-malignant", "burden"].dropna()
    t = mannwhitneyu(a, b, alternative="two-sided")
    return {"malignant": {"n": len(a), "median": round(float(a.median()), 3), "n_zero": int((a == 0).sum())},
            "non_malignant": {"n": len(b), "median": round(float(b.median()), 3), "n_zero": int((b == 0).sum())},
            "U": float(t.statistic), "p": round(float(t.pvalue), 3),
            "rank_biserial_r": round(1 - 2 * float(t.statistic) / (len(a) * len(b)), 2)}


def main():
    M = master()
    (ROOT / "data/derived").mkdir(parents=True, exist_ok=True)
    M.to_csv(ROOT / "data/derived/part_c_master.csv", index=False)
    T4, T5 = table4(M), table5(M)
    (ROOT / "results").mkdir(exist_ok=True)
    T4.to_csv(ROOT / "results/table4_clinical.csv", index=False)
    T5.to_csv(ROOT / "results/table5_amr_microbiome.csv", index=False)

    ast = M[M.isolates_with_ast.fillna(0) > 0]
    tab = [[int(((ast.group == g) & ast.any_esc_ns.astype(bool)).sum()), int(((ast.group == g) & ~ast.any_esc_ns.astype(bool)).sum())]
           for g in GROUPS]
    f = fisher_exact(tab)
    rep = {
        "patients": len(M), "by_group": {g: int((M.group == g).sum()) for g in GROUPS},
        "patients_with_ast": len(ast), "burden_assessable": int(M.burden.notna().sum()),
        "burden_not_assessable_records": sorted(int(x) for x in M.loc[M.isolates_with_ast.fillna(0).gt(0) & M.burden.isna(), "clinical_record"]),
        "test1_burden_mann_whitney": mwu(M),
        "test1_sensitivity_without_merged_record_patients": mwu(M[~M.clinical_record.isin(MERGED_RECORD_PATIENTS)]),
        "test2_esc_ns_fisher": {"table_rows_malignant_nonmalignant_cols_ns_not": tab, "p": round(float(f.pvalue), 3),
                                "events": int(ast.any_esc_ns.astype(bool).sum()),
                                "events_from_uncertain_isolates_only": int(ast.esc_ns_uncertain_only.astype(bool).sum()),
                                "events_in_merged_record_patients": int(ast[ast.clinical_record.isin(MERGED_RECORD_PATIENTS)].any_esc_ns.astype(bool).sum())},
        "note": "Exploratory and hypothesis-generating; no adjustment for confounders (smoking and tobacco largely not recorded).",
    }
    (ROOT / "reports/09_part_c.json").write_text(json.dumps(rep, indent=2))
    print(json.dumps(rep, indent=2))
    pd.set_option("display.width", 200)
    print(T5.to_string(index=False))


if __name__ == "__main__":
    main()
