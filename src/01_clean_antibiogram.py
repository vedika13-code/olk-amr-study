"""Step 1 - Clean and reshape the antibiogram (pipeline Steps 3a and 6).

Input : data/raw/antibiogram_60_patients.xlsx  (wide sheet, one block of rows per patient)
Output: data/processed/antibiogram_long.csv     one row per isolate x drug
        data/processed/isolates.csv             one row per isolate
        data/processed/patients_antibiogram.csv one row per antibiogram record
        reports/01_antibiogram_qc.json          aggregate QC counts (no patient data)

Sheet layout (decoded):
  * A patient block starts on a row whose first column holds the record number.
  * Each isolate is a pair of rows: a zone-diameter row (mm, integers) followed by an
    interpretation row (S / R).  The organism name sits on the zone row.
  * A zone/interpretation pair with no organism name continues the previous isolate's
    record and is kept as a separate, flagged isolate ("unlabelled").
  * The header row is repeated 8 times; repeated header rows also carry sub-headers
    ("A", "HLG") for the Enterococcus panel.
  * Non-antibiotic markers: "Tax OP" = optochin disc (identification), "NLF" =
    non-lactose fermenter (identification note).
"""
import json
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw/antibiogram_60_patients.xlsx"
OUT = ROOT / "data/processed"
REP = ROOT / "reports"

DRUGS = pd.read_csv(ROOT / "config/drug_classes.csv").fillna("")
ORGS = pd.read_csv(ROOT / "config/organism_names.csv").fillna("")

# Non-standard interpretation codes found in the sheet -> (clean call, flag)
CALL_FIX = {"S": ("S", ""), "R": ("R", ""), "s": ("S", "lower-case s"),
            "MS": ("I", "MS read as intermediate"), "*S": ("S", "asterisk in source"),
            "*": ("", "asterisk only, no call"), "`": ("", "stray character"),
            "--": ("", "dash"), "NLF": ("", "NLF identification note")}


def norm_organism(raw):
    t = re.sub(r"\s+", " ", str(raw).strip().lower())
    for _, r in ORGS.iterrows():
        if re.search(r["pattern"], t):
            return r
    return None


def counts(series):
    """Value counts as a dict sorted by count (high to low), then by name, so the
    output is identical whichever pandas version breaks ties."""
    return {str(k): int(v) for k, v in sorted(series.value_counts().items(), key=lambda kv: (-kv[1], str(kv[0])))}


def main():
    b = pd.read_excel(RAW, header=None)
    hdr = [str(x).strip() for x in b.iloc[0]]
    drug_cols = list(range(5, b.shape[1]))
    dmap = {r.raw_header.strip(): r for r in DRUGS.itertuples()}
    unmapped_headers = sorted({hdr[j] for j in drug_cols if hdr[j] not in dmap})

    patients, isolates, long_rows, qc = {}, [], [], {
        "header_rows_skipped": 0, "zone_rows": 0, "call_rows": 0,
        "nonstandard_calls": {}, "implausible_zones": 0, "unmatched_organism_strings": [],
        "call_conflicts_same_drug": 0}
    pid, cur = None, None

    def new_isolate(name_raw, col_kind, labelled=True):
        org = norm_organism(name_raw) if labelled else None
        iso = {"isolate_id": f"AB{pid:02d}-{sum(i['record'] == pid for i in isolates) + 1}",
               "record": pid, "raw_name": str(name_raw).strip() if labelled else "",
               "culture": col_kind, "labelled": labelled,
               "organism": org["organism"] if org is not None else ("(unlabelled, follows previous)" if not labelled else "UNMATCHED"),
               "genus": org["genus"] if org is not None else "", "gram": org["gram"] if org is not None else "",
               "group": org["group"] if org is not None else "", "kind": org["kind"] if org is not None else "bacterium",
               "dtest_positive": False, "no_ast_note": False, "zones": {}, "calls": {}}
        if labelled and org is None:
            qc["unmatched_organism_strings"].append(str(name_raw).strip())
        isolates.append(iso)
        return iso

    for i in range(1, len(b)):
        r = b.iloc[i]
        if str(r[1]).strip() == "Gender":
            qc["header_rows_skipped"] += 1
            continue
        if pd.notna(r[0]):
            pid = int(r[0])
            patients[pid] = {"record": pid,
                             "sex": None if pd.isna(r[1]) else str(r[1]).strip(),
                             "age": None if pd.isna(r[2]) else int(r[2])}
            cur = None
        vals = {j: r[j] for j in drug_cols if pd.notna(r[j])}
        is_zone = any(isinstance(v, (int, float)) for v in vals.values())
        is_call = any(isinstance(v, str) for v in vals.values())

        # organism cells (aerobic col 3, anaerobic col 4)
        for col, kind in ((3, "aerobic"), (4, "anaerobic")):
            if pd.isna(r[col]) or str(r[col]).strip() in ("-", "--", ""):
                continue
            org = norm_organism(r[col])
            if org is not None and org["kind"] == "note_dtest" and cur is not None:
                cur["dtest_positive"] = True
            elif org is not None and org["kind"] == "note_no_ast":
                if cur is not None:
                    cur["no_ast_note"] = True
            elif org is not None and org["kind"] == "no_growth":
                patients[pid]["no_growth"] = True
            else:
                cur = new_isolate(r[col], kind)

        # Cells are read by type: numbers are zone diameters, text is an S/I/R call.
        # Some rows mix both (e.g. an optochin "R" on the zone row), so both are taken
        # from every row. A new zone row after a pure call row = a new, unlabelled isolate.
        if is_zone:
            qc["zone_rows"] += 1
            if cur is None or cur.get("closed"):
                cur = new_isolate("", "aerobic", labelled=False)
            for j, v in vals.items():
                if isinstance(v, (int, float)):
                    if not 6 <= v <= 60:
                        qc["implausible_zones"] += 1
                        continue
                    cur["zones"][j] = int(v)
        if is_call:
            if not is_zone:
                qc["call_rows"] += 1
            if cur is None:
                cur = new_isolate("", "aerobic", labelled=False)
            for j, v in vals.items():
                if not isinstance(v, str):
                    continue
                s = v.strip()
                if hdr[j] in ("Ampicillin", "Hi") and s in ("A", "HLG"):
                    continue  # sub-header text
                call, flag = CALL_FIX.get(s, ("", f"unrecognised '{s}'"))
                if flag:
                    qc["nonstandard_calls"][s] = qc["nonstandard_calls"].get(s, 0) + 1
                if j in cur["calls"]:
                    qc["repeat_calls_same_column"] = qc.get("repeat_calls_same_column", 0) + 1
                if j in cur["calls"] and cur["calls"][j][0] and call and cur["calls"][j][0] != call:
                    qc["call_conflicts_same_drug"] += 1
                    call, flag = ("R" if "R" in (call, cur["calls"][j][0]) else call), "conflicting repeat call"
                cur["calls"][j] = (call, flag)
            if not is_zone:
                cur["closed"] = True

    # long format, merging duplicate drug columns per isolate
    for iso in isolates:
        per_drug = {}
        for j in sorted(set(iso["zones"]) | set(iso["calls"])):
            d = dmap.get(hdr[j])
            if d is None:
                continue
            call, flag = iso["calls"].get(j, ("", "zone without call"))
            row = {"isolate_id": iso["isolate_id"], "record": iso["record"],
                   "organism": iso["organism"], "genus": iso["genus"], "gram": iso["gram"],
                   "group": iso["group"], "raw_header": hdr[j], "drug": d.drug,
                   "drug_class": d.drug_class, "count_in_resistance": d.count_in_resistance == "yes",
                   "zone_mm": iso["zones"].get(j), "call": call, "flag": flag}
            if iso["dtest_positive"] and d.drug == "Clindamycin" and call == "S":
                row["call"], row["flag"] = "R", "D-test positive: inducible clindamycin resistance"
            key = d.drug
            if key in per_drug:
                prev = per_drug[key]
                if prev["call"] and row["call"] and prev["call"] != row["call"]:
                    qc["call_conflicts_same_drug"] += 1
                    prev["flag"] = (prev["flag"] + "; conflicting duplicate column").strip("; ")
                    prev["call"] = "R" if "R" in (prev["call"], row["call"]) else prev["call"]
                elif not prev["call"]:
                    per_drug[key] = row
                continue
            per_drug[key] = row
        long_rows.extend(per_drug.values())
        iso["n_drugs_tested"] = sum(1 for x in per_drug.values() if x["call"])

    OUT.mkdir(parents=True, exist_ok=True)
    REP.mkdir(parents=True, exist_ok=True)
    long = pd.DataFrame(long_rows)
    long.to_csv(OUT / "antibiogram_long.csv", index=False)
    iso_df = pd.DataFrame([{k: v for k, v in i.items() if k not in ("zones", "calls", "closed")} for i in isolates])
    iso_df.to_csv(OUT / "isolates.csv", index=False)
    pat = pd.DataFrame(patients.values())
    pat.to_csv(OUT / "patients_antibiogram.csv", index=False)

    tested = long[long.call != ""]
    counted = tested[tested.count_in_resistance]
    bact = iso_df[iso_df.kind.isin(["bacterium", "bacterium_mixed"])]
    summary = {
        "records": len(pat),
        "records_missing_age": int(pat.age.isna().sum()),
        "records_missing_sex": int(pat.sex.isna().sum()),
        "records_no_growth": int(pat.get("no_growth", pd.Series(dtype=bool)).fillna(False).sum()),
        "isolates_total": len(iso_df),
        "isolates_bacterial": len(bact),
        "isolates_fungal": int((iso_df.kind == "fungus").sum()),
        "isolates_unlabelled": int((~iso_df.labelled).sum()),
        "isolates_mixed_label": int((iso_df.kind == "bacterium_mixed").sum()),
        "bacterial_isolates_with_AST": int((bact.n_drugs_tested > 0).sum()),
        "isolates_dtest_positive": int(iso_df.dtest_positive.sum()),
        "rows_long": len(long), "calls_total": len(tested),
        "calls_counted_for_resistance": len(counted),
        "calls_R_counted": int((counted.call == "R").sum()),
        "calls_I_counted": int((counted.call == "I").sum()),
        "pct_R_counted": round(100 * (counted.call == "R").mean(), 1),
        "distinct_drugs": int(long.drug.nunique()),
        "distinct_classes_counted": int(counted.drug_class.nunique()),
        "unmapped_headers": unmapped_headers,
        "isolates_by_organism": counts(bact.organism),
        "isolates_by_group": counts(bact.group),
        **qc,
    }
    (REP / "01_antibiogram_qc.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
