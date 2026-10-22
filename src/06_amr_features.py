"""Step 6a - AMR features per isolate and per patient.

Input : data/processed/antibiogram_long.csv, data/processed/isolates.csv
        config/expected_resistance.csv (EUCAST Expected Resistant Phenotypes v1.2, 2023)
Output: data/processed/isolate_amr.csv   one row per bacterial isolate with results
        data/processed/patient_amr.csv   one row per antibiogram record (+ linkage)
        reports/06_amr_features.json     aggregate results (no patient-level rows)

Definitions
  * Non-susceptible (NS) = R or I.
  * Expected (intrinsic) resistance pairs are removed before any count. An S result on an
    expected-R pair is counted as a QC flag (EUCAST: "any other result is unexpected").
  * Categories approximate Magiorakos et al. 2012 (Clin Microbiol Infect 18:268): the
    study's drug classes, with 3rd/4th-generation cephalosporins merged into one
    "extended-spectrum cephalosporins" category.
  * MDR = NS to >= 1 agent in >= 3 categories. "Not assessable" when fewer than 3
    categories were tested after removing expected resistance.
  * S. aureus with cefoxitin R (MRSA) is MDR by definition (Magiorakos 2012).
    Cefoxitin R in coagulase-negative staphylococci is flagged as methicillin resistance.
  * Resistance burden = NS agents / tested agents (counted drugs, expected R removed).
  * Isolates with no organism name, or a two-organism label, have no organism-specific
    expected-R rules applied and are flagged.
"""
import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from linkage import UNMATCHED_ANTIBIOGRAM_RECORDS  # noqa: E402

ENTEROBACTERALES = {"Enterobacter", "Klebsiella", "Citrobacter", "Escherichia", "Morganella", "Proteus"}
NONFERMENTER = {"Pseudomonas", "Acinetobacter"}
OTHER_GN = {"Neisseria", "Moraxella"}
CATEGORY = {"Cephalosporins (3rd gen)": "Extended-spectrum cephalosporins",
            "Cephalosporins (4th gen)": "Extended-spectrum cephalosporins"}


def tags(iso):
    t = {iso.organism}
    if iso.genus in ENTEROBACTERALES:
        t.add("ENTEROBACTERALES")
    if iso.genus in NONFERMENTER or iso.organism.startswith("Non-fermenting"):
        t.add("NONFERMENTER")
    if iso.genus in OTHER_GN:
        t.add("OTHER_GN")
    if iso.gram == "Gram-positive":
        t.add("GRAM_POSITIVE")
    if iso.genus == "Streptococcus":
        t.add("STREPTOCOCCUS")
    return t


def clinical_and_sample(record, genus):
    """Antibiogram record -> (clinical record, sequencing sample). Record 3 is split by organism."""
    if record in UNMATCHED_ANTIBIOGRAM_RECORDS:
        return None, None
    if record <= 2:
        return record, f"C{record}"
    if record == 3:
        n = 3 if genus == "Streptococcus" else 4
        return n, f"C{n}"
    if record <= 17:
        return record + 1, f"C{record + 1}"
    return None, f"C{record}"


def main():
    L = pd.read_csv(ROOT / "data/processed/antibiogram_long.csv")
    I = pd.read_csv(ROOT / "data/processed/isolates.csv").fillna({"organism": "", "genus": "", "gram": "", "group": ""})
    E = pd.read_csv(ROOT / "config/expected_resistance.csv", comment="#").dropna(subset=["drug"])
    exp = set(zip(E.applies_to, E.drug))

    L = L[L.call.isin(["S", "I", "R"]) & L.count_in_resistance]
    L["category"] = L.drug_class.map(lambda c: CATEGORY.get(c, c))
    rows, unexpected_s = [], 0
    for iso in I.itertuples():
        d = L[L.isolate_id == iso.isolate_id]
        if d.empty or iso.kind not in ("bacterium", "bacterium_mixed"):
            continue
        uncertain = (not iso.labelled) or iso.kind == "bacterium_mixed"
        t = set() if uncertain else tags(iso)
        is_exp = d.drug.map(lambda x: any((k, x) in exp for k in t))
        unexpected_s += int(((d.call == "S") & is_exp).sum())
        k = d[~is_exp]
        ns = k[k.call.isin(["R", "I"])]
        cats_tested, cats_ns = set(k.category), set(ns.category)
        mrsa = iso.organism == "Staphylococcus aureus" and ((k.drug == "Cefoxitin") & (k.call == "R")).any()
        mr_cons = iso.organism.startswith("Coagulase-negative") and ((k.drug == "Cefoxitin") & (k.call == "R")).any()
        if mrsa or len(cats_ns) >= 3:
            mdr = "Yes"
        elif len(cats_tested) < 3:
            mdr = "Not assessable"
        else:
            mdr = "No"
        clin, sample = clinical_and_sample(iso.record, iso.genus)
        rows.append({"isolate_id": iso.isolate_id, "record": iso.record, "clinical_record": clin,
                     "sequencing_sample": sample, "organism": iso.organism if iso.labelled else "(unlabelled)",
                     "genus": iso.genus, "gram": iso.gram, "group": iso.group, "organism_uncertain": uncertain,
                     "agents_tested": len(k), "agents_ns": len(ns),
                     "burden": round(len(ns) / len(k), 3) if len(k) else None,
                     "categories_tested": len(cats_tested), "categories_ns": len(cats_ns),
                     "ns_categories": "; ".join(sorted(cats_ns)), "expected_r_removed": int(is_exp.sum()),
                     "mdr": mdr, "mrsa": mrsa, "methicillin_resistant_cons": mr_cons})
    A = pd.DataFrame(rows)
    A.to_csv(ROOT / "data/processed/isolate_amr.csv", index=False)

    # patient level (per antibiogram record; record 3 split into clinical 3 and 4)
    P = []
    for (rec, clin), g in A.groupby(["record", A.clinical_record.fillna(-1)]):
        P.append({"record": rec, "clinical_record": None if clin == -1 else int(clin),
                  "sequencing_sample": g.sequencing_sample.iloc[0],
                  "isolates_with_ast": len(g), "any_mdr": "Yes" if (g.mdr == "Yes").any() else
                  ("No" if (g.mdr == "No").any() else "Not assessable"),
                  "pooled_burden": round(g.agents_ns.sum() / g.agents_tested.sum(), 3),
                  "max_burden": g.burden.max(),
                  "ns_categories_union": len({c for s in g.ns_categories for c in s.split("; ") if c}),
                  "any_non_oral_organism": bool((g.group == "Non-oral").any()),
                  "mdr_identified": bool(((g.mdr == "Yes") & ~g.organism_uncertain).any())})
    PA = pd.DataFrame(P)
    PA.to_csv(ROOT / "data/processed/patient_amr.csv", index=False)

    # aggregate report
    def pct(a, b):
        return round(100 * a / b, 1) if b else None

    ident = A[~A.organism_uncertain]
    assess = A[A.mdr != "Not assessable"]
    by_org = {}
    for org, g in ident.groupby("organism"):
        ga = g[g.mdr != "Not assessable"]
        by_org[org] = {"isolates": len(g), "mdr_assessable": len(ga), "mdr": int((ga.mdr == "Yes").sum()),
                       "median_burden": round(g.burden.median(), 2)}
    Lk = L.merge(A[["isolate_id", "organism_uncertain"]], on="isolate_id")
    Lk = Lk[~Lk.organism_uncertain]
    # remove expected-R pairs again for the class table
    I_idx = I.set_index("isolate_id")
    Lk = Lk[~Lk.apply(lambda r: any((k, r.drug) in exp for k in tags(I_idx.loc[r.isolate_id])), axis=1)]
    cls = {}
    for (gram, cat), g in Lk.groupby(["gram", "category"]):
        cls.setdefault(gram, {})[cat] = {"tests": len(g), "pct_ns": pct(g.call.isin(["R", "I"]).sum(), len(g))}
    pa = PA[PA.any_mdr != "Not assessable"]
    rep = {
        "isolates_with_results": len(A),
        "isolates_organism_uncertain": int(A.organism_uncertain.sum()),
        "expected_r_results_removed": int(A.expected_r_removed.sum()),
        "unexpected_S_on_expected_R_pairs": unexpected_s,
        "mdr": {"assessable": len(assess), "yes": int((assess.mdr == "Yes").sum()),
                "pct": pct((assess.mdr == "Yes").sum(), len(assess)),
                "not_assessable": int((A.mdr == "Not assessable").sum())},
        "mdr_identified_only": {"assessable": len(assess[~assess.organism_uncertain]),
                                "yes": int(((assess.mdr == "Yes") & ~assess.organism_uncertain).sum()),
                                "pct": pct(((assess.mdr == "Yes") & ~assess.organism_uncertain).sum(),
                                           len(assess[~assess.organism_uncertain]))},
        "mrsa": int(A.mrsa.sum()), "methicillin_resistant_cons": int(A.methicillin_resistant_cons.sum()),
        "burden_isolate": {"median": round(A.burden.median(), 3), "q1": round(A.burden.quantile(.25), 3),
                           "q3": round(A.burden.quantile(.75), 3), "isolates_burden_zero": int((A.burden == 0).sum())},
        "mdr_by_group": {grp: {"assessable": int((g.mdr != "Not assessable").sum()), "mdr": int((g.mdr == "Yes").sum())}
                         for grp, g in A.groupby("group")},
        "by_organism": by_org,
        "pct_ns_by_gram_and_category": cls,
        "patients": {"records_with_ast": int(PA.record.nunique()), "patient_units": len(PA),
                     "assessable": len(pa), "any_mdr": int((pa.any_mdr == "Yes").sum()),
                     "pct_any_mdr": pct((pa.any_mdr == "Yes").sum(), len(pa)),
                     "any_mdr_identified_only": int(pa.mdr_identified.sum()),
                     "pct_any_mdr_identified_only": pct(pa.mdr_identified.sum(), len(pa)),
                     "linked_clinical": int(PA.clinical_record.notna().sum()),
                     "linked_clinical_any_mdr": int((PA.clinical_record.notna() & (PA.any_mdr == "Yes")).sum()),
                     "linked_clinical_any_mdr_identified_only": int((PA.clinical_record.notna() & PA.mdr_identified).sum())},
    }
    (ROOT / "reports/06_amr_features.json").write_text(json.dumps(rep, indent=2))
    print(json.dumps(rep, indent=2))


if __name__ == "__main__":
    main()
