"""Step 7 - Part A results: organism table, antibiogram table and heatmap.

Input : data/processed/isolates.csv, data/processed/antibiogram_long.csv,
        config/expected_resistance.csv (via the rules in 06_amr_features.py)
Output (all aggregate, safe to commit):
        results/table1_organisms.csv     organisms isolated, by group
        results/table2_antibiogram.csv   % non-susceptible per organism group x drug
        results/figure1_antibiogram.png  heatmap of table 2 (300 dpi)
        results/figure1_antibiogram.pdf  same, vector, for the manuscript
        reports/07_part_a.json           headline numbers

Rules
  * Non-susceptible (NS) = R or I, laboratory calls as reported.
  * Expected (intrinsic) resistance pairs (EUCAST v1.2) are shown as "ER" and never
    counted, exactly as in step 6.
  * Isolates whose organism is uncertain (unlabelled, two-organism label, or
    unidentified placeholder) are left out of the antibiogram; they appear in Table 1.
  * Cells with fewer than MIN_N isolates tested show the count only, no percentage:
    a percentage on 1-4 isolates is not interpretable.
"""
import importlib.util
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results"
MIN_N = 5

_spec = importlib.util.spec_from_file_location("amr", ROOT / "src/06_amr_features.py")
amr = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(amr)

GROUP_ORDER = ["Enterobacterales", "Pseudomonas spp.", "Acinetobacter spp.", "Other Gram-negative",
               "Staphylococcus spp.", "Enterococcus spp.", "Oral streptococci", "Anaerobes"]
CLASS_ORDER = ["Penicillins", "Beta-lactam/beta-lactamase inhibitor", "Cephamycins",
               "Cephalosporins (3rd gen)", "Cephalosporins (4th gen)", "Monobactams", "Carbapenems",
               "Aminoglycosides", "Fluoroquinolones", "Folate pathway inhibitors", "Phenicols",
               "Tetracyclines", "Glycylcyclines", "Macrolides", "Lincosamides", "Glycopeptides",
               "Oxazolidinones"]
# sequential blue, light -> dark (reference palette steps 100 -> 700)
BLUES = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
INK, MUTED, GRID, EMPTY, ER_FILL = "#1f1f1f", "#6b6b6b", "#d9d9d6", "#f4f4f2", "#e4e4e0"


def org_group(r):
    if not r.labelled or r.kind == "bacterium_mixed" or r.genus in ("", "Unidentified") and r.gram == "Unknown":
        return None
    if r.genus in amr.ENTEROBACTERALES:
        return "Enterobacterales"
    if r.genus == "Pseudomonas":
        return "Pseudomonas spp."
    if r.genus == "Acinetobacter":
        return "Acinetobacter spp."
    if r.genus == "Staphylococcus":
        return "Staphylococcus spp."
    if r.genus == "Enterococcus":
        return "Enterococcus spp."
    if r.genus == "Streptococcus":
        return "Oral streptococci"
    if r.genus == "Parvimonas":
        return "Anaerobes"
    if r.gram == "Gram-negative":
        return "Other Gram-negative"
    return None


def table1(I):
    bact = I[I.kind.isin(["bacterium", "bacterium_mixed"])].copy()
    bact["group"] = [org_group(r) or "Organism not assignable" for r in bact.itertuples()]
    bact["organism_label"] = np.where(bact.labelled, bact.organism, "Unlabelled (results without an organism name)")
    n_bact = len(bact)
    rows = []
    for (grp, org), g in bact.groupby(["group", "organism_label"]):
        rows.append({"group": grp, "organism": org, "isolates": len(g),
                     "pct_of_bacterial_isolates": round(100 * len(g) / n_bact, 1),
                     "patients": g.record.nunique(),
                     "isolates_with_susceptibility_results": int((g.n_drugs_tested > 0).sum())})
    T = pd.DataFrame(rows)
    order = {g: i for i, g in enumerate(GROUP_ORDER + ["Organism not assignable"])}
    T["_g"] = T.group.map(order)
    T = T.sort_values(["_g", "isolates", "organism"], ascending=[True, False, True]).drop(columns="_g")
    totals = T.groupby("group", sort=False)[["isolates", "patients"]].sum()
    fungi = I[I.kind == "fungus"]
    return T, totals, n_bact, len(fungi), fungi.record.nunique()


def table2(I, L, exp):
    I = I.copy()
    I["group"] = [org_group(r) for r in I.itertuples()]
    keep = I[I.group.notna() & I.kind.eq("bacterium")].set_index("isolate_id")
    L = L[L.call.isin(["S", "I", "R"]) & L.count_in_resistance & L.isolate_id.isin(keep.index)].copy()
    L["group"] = L.isolate_id.map(keep.group)
    L["expected_r"] = [any((k, r.drug) in exp for k in amr.tags(keep.loc[r.isolate_id])) for r in L.itertuples()]
    rows = []
    for (grp, drug), g in L.groupby(["group", "drug"]):
        k = g[~g.expected_r]
        rows.append({"group": grp, "drug": drug, "drug_class": g.drug_class.iloc[0],
                     "tested": len(k), "non_susceptible": int(k.call.isin(["R", "I"]).sum()),
                     "pct_ns": round(100 * k.call.isin(["R", "I"]).mean(), 1) if len(k) else None,
                     "expected_resistance_results_excluded": int(g.expected_r.sum()),
                     "all_expected_resistant": bool(g.expected_r.all())})
    T = pd.DataFrame(rows)
    T["_g"] = T.group.map({g: i for i, g in enumerate(GROUP_ORDER)})
    T["_c"] = T.drug_class.map({c: i for i, c in enumerate(CLASS_ORDER)}).fillna(99)
    return T.sort_values(["_g", "_c", "drug"]).drop(columns=["_g", "_c"]), keep


def heatmap(T, n_iso, path_stem):
    # Figure shows only groups with >= MIN_N isolates tested, and only drugs with
    # >= MIN_N tested isolates (or an expected-resistance cell) in one of those groups.
    # Everything else stays in Table 2.
    groups = [g for g in GROUP_ORDER if n_iso.get(g, 0) >= MIN_N]
    S = T[T.group.isin(groups)]
    drugs = (S[(S.tested >= MIN_N)].assign(_c=lambda d: d.drug_class.map({c: i for i, c in enumerate(CLASS_ORDER)}))
             .sort_values(["_c", "drug"]).drug.drop_duplicates().tolist())
    cmap = LinearSegmentedColormap.from_list("seq", BLUES)
    cw, ch = 0.62, 0.66
    fig_w, fig_h = 2.6 + cw * len(drugs), 2.6 + ch * len(groups)
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    ax.set_xlim(0, len(drugs))
    ax.set_ylim(len(groups), 0)
    idx = T.set_index(["group", "drug"])
    for yi, grp in enumerate(groups):
        for xi, drug in enumerate(drugs):
            if (grp, drug) not in idx.index:
                ax.add_patch(Rectangle((xi + .04, yi + .04), .92, .92, facecolor="white", edgecolor=GRID, lw=.6))
                continue
            r = idx.loc[(grp, drug)]
            if r.all_expected_resistant:
                ax.add_patch(Rectangle((xi, yi), 1, 1, facecolor=ER_FILL, edgecolor="white", lw=2, hatch="////"))
                ax.text(xi + .5, yi + .5, "ER", ha="center", va="center", fontsize=7, color=MUTED)
            elif r.tested < MIN_N:
                ax.add_patch(Rectangle((xi, yi), 1, 1, facecolor=EMPTY, edgecolor="white", lw=2))
                ax.text(xi + .5, yi + .5, f"n={int(r.tested)}", ha="center", va="center", fontsize=6.5, color=MUTED)
            else:
                v = r.pct_ns / 100
                ax.add_patch(Rectangle((xi, yi), 1, 1, facecolor=cmap(v), edgecolor="white", lw=2))
                tc = "white" if v > 0.45 else INK
                ax.text(xi + .5, yi + .42, f"{r.pct_ns:.0f}", ha="center", va="center", fontsize=8.5,
                        color=tc, fontweight="bold")
                ax.text(xi + .5, yi + .74, f"n={int(r.tested)}", ha="center", va="center", fontsize=6, color=tc)
    ax.set_xticks(np.arange(len(drugs)) + .5)
    short = {"Trimethoprim-sulfamethoxazole": "Co-trimoxazole"}
    ax.set_xticklabels([short.get(d, d) for d in drugs], rotation=60, ha="right", fontsize=8, color=INK)
    ax.set_yticks(np.arange(len(groups)) + .5)
    ax.set_yticklabels([f"{g}  (n={n_iso[g]})" for g in groups], fontsize=8.5, color=INK)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_title("Most Enterobacterales resist third-generation cephalosporins; carbapenems and\n"
                 "aminoglycosides remain active against all Gram-negative isolates",
                 loc="left", fontsize=10.5, color=INK, pad=14, fontweight="bold")
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0, 100))
    cb = fig.colorbar(sm, ax=ax, orientation="horizontal", fraction=0.05, pad=0.42, aspect=35, shrink=0.6)
    cb.set_label("% of isolates non-susceptible (R or I)", fontsize=8, color=INK)
    cb.ax.tick_params(labelsize=7, colors=MUTED, length=0)
    cb.outline.set_visible(False)
    left_out = [g for g in GROUP_ORDER if 0 < n_iso.get(g, 0) < MIN_N]
    fig.text(0.01, -0.02,
             f"Cell: % non-susceptible (bold) and isolates tested (n). Grey with n only: fewer than {MIN_N} tested. "
             "ER: expected (intrinsic) resistance, excluded (EUCAST v1.2).\nWhite: not tested. "
             f"Shown: groups and drugs with at least {MIN_N} isolates tested; not shown here ({', '.join(left_out)}) "
             "are in Table 2.\nLaboratory interpretations as reported; isolates with uncertain identity excluded.",
             fontsize=6.5, color=MUTED, va="top")
    fig.savefig(f"{path_stem}.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(f"{path_stem}.pdf", bbox_inches="tight", facecolor="white",
                metadata={"CreationDate": None, "ModDate": None})  # no timestamp: identical file on every run
    plt.close(fig)
    return drugs, groups


def main():
    OUT.mkdir(exist_ok=True)
    I = pd.read_csv(ROOT / "data/processed/isolates.csv").fillna({"organism": "", "genus": "", "gram": "", "group": ""})
    L = pd.read_csv(ROOT / "data/processed/antibiogram_long.csv")
    E = pd.read_csv(ROOT / "config/expected_resistance.csv", comment="#").dropna(subset=["drug"])
    exp = set(zip(E.applies_to, E.drug))

    T1, totals, n_bact, n_fungi, fungi_patients = table1(I)
    T1.to_csv(OUT / "table1_organisms.csv", index=False)
    T2, keep = table2(I, L, exp)
    T2.to_csv(OUT / "table2_antibiogram.csv", index=False)
    n_iso = keep[keep.index.isin(L[L.call.isin(["S", "I", "R"])].isolate_id)].group.value_counts().to_dict()
    drugs, groups = heatmap(T2, n_iso, OUT / "figure1_antibiogram")

    def cell(g, d):
        r = T2[(T2.group == g) & (T2.drug == d)]
        return None if r.empty else {"tested": int(r.tested.iloc[0]), "pct_ns": r.pct_ns.iloc[0]}

    rep = {"bacterial_isolates": n_bact, "fungal_isolates": n_fungi, "fungal_patients": int(fungi_patients),
           "isolates_by_group": {g: int(v) for g, v in totals.isolates.items()},
           "isolates_in_antibiogram_by_group": {g: int(n_iso[g]) for g in groups},
           "heatmap_drugs": len(drugs), "min_n_for_percentage": MIN_N,
           "key_cells": {f"Enterobacterales|{d}": cell("Enterobacterales", d)
                         for d in ["Cefotaxime", "Ceftazidime", "Cefepime", "Meropenem", "Amikacin", "Gentamicin"]}
           | {f"Pseudomonas spp.|{d}": cell("Pseudomonas spp.", d)
              for d in ["Ceftazidime", "Piperacillin-tazobactam", "Meropenem", "Amikacin", "Levofloxacin", "Aztreonam"]}}
    (ROOT / "reports/07_part_a.json").write_text(json.dumps(rep, indent=2))
    print(json.dumps(rep, indent=2))


if __name__ == "__main__":
    main()
