"""Step 5 - Culture vs sequencing concordance, by a fixed rule.

Replaces the earlier hand-judged verdicts (git history before 2026-10-23).

Culture genera per sequencing sample come from two sources, merged:
  * antibiogram isolates (all isolates, with or without AST), mapped to samples with
    linkage.sample_for_antibiogram_record
  * for C1-C18, the clinical sheet's culture text, which also records growth amount
    (H = heavy, M/Mod = moderate, Sc = scanty)
Fungi are excluded (16S cannot detect them). Unlabelled and unidentified isolates are
excluded. The two-organism label (E. cloacae + S. dysgalactiae) counts as both genera.

Rule: a cultured genus is DETECTED when its share of bacterial reads is >= threshold
(primary 1%; also 0.1% and 5%). Lactobacillus also matches Limosilactobacillus (renamed
genus of L. fermentum). A secondary, order-level match counts any Enterobacterales genus
for an Enterobacterales isolate, since 16S often cannot separate them.

Reverse check: clinically notable genera at >= 10% in sequencing with no matching
culture (Pseudomonas, Staphylococcus, Acinetobacter, Enterococcus, Enterobacterales).

Input : data/processed/sequencing_samples.json, data/processed/isolates.csv,
        data/raw/clinical_18_patients.xlsx, config/organism_names.csv
Output: data/derived/concordance_by_genus.csv (local)
        reports/05_culture_vs_sequencing.json (aggregate)
"""
import json
import re
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from linkage import sample_for_antibiogram_record  # noqa: E402

THRESHOLDS = (0.1, 1.0, 5.0)
PRIMARY = 1.0
ENTEROBACTERALES = {"Enterobacter", "Klebsiella", "Citrobacter", "Escherichia", "Salmonella", "Shigella",
                    "Cronobacter", "Serratia", "Raoultella", "Kluyvera", "Leclercia", "Morganella",
                    "Proteus", "Providencia", "Hafnia", "Pantoea"}
NOTABLE = {"Pseudomonas", "Staphylococcus", "Acinetobacter", "Enterococcus"}
ALIASES = {"Lactobacillus": {"Lactobacillus", "Limosilactobacillus"}}
ORGS = pd.read_csv(ROOT / "config/organism_names.csv").fillna("")


def org_for(text):
    t = re.sub(r"\s+", " ", text.strip().lower())
    for _, r in ORGS.iterrows():
        if re.search(r["pattern"], t):
            return r
    return None


def clinical_culture():
    """{sample: {genus: growth}} from the clinical sheet (C1-C18)."""
    a = pd.read_excel(ROOT / "data/raw/clinical_18_patients.xlsx")
    out, unmatched = {}, []
    for _, r in a.iterrows():
        s = f"C{int(r['Record ID'])}"
        for col in ("If Aerobic yes", "If anaerobic culture, yes"):
            if pd.isna(r[col]):
                continue
            for tok in str(r[col]).split(","):
                tok = tok.strip()
                if not tok:
                    continue
                m = re.match(r"(?i)^(h|sc|mod|m)\s*-\s*|^(sc)\s+", tok)
                growth = {"h": "heavy", "sc": "scanty", "mod": "moderate", "m": "moderate"}.get(
                    (m.group(1) or m.group(2)).lower(), "") if m else ""
                name = tok[m.end():] if m else tok
                o = org_for(name)
                if o is None:
                    unmatched.append(tok)
                    continue
                if o["kind"] != "bacterium" or not o["genus"] or o["genus"] == "Unidentified":
                    continue
                out.setdefault(s, {})[o["genus"]] = growth or out.get(s, {}).get(o["genus"], "")
    return out, unmatched


def detected(genus, prof, thr):
    names = ALIASES.get(genus, {genus})
    return sum(prof.get(n, 0) for n in names) >= thr


def counts(series):
    """Value counts as a dict sorted by count (high to low), then by name, so the
    output is identical whichever pandas version breaks ties."""
    return {str(k): int(v) for k, v in sorted(series.value_counts().items(), key=lambda kv: (-kv[1], str(kv[0])))}


def main():
    seq = {s["sample"]: s for s in json.loads((ROOT / "data/processed/sequencing_samples.json").read_text())}
    usable = {k: v for k, v in seq.items() if v["qc"] == "pass"}
    iso = pd.read_csv(ROOT / "data/processed/isolates.csv").fillna("")

    culture = {}
    for r in iso.itertuples():
        if not r.labelled or r.kind not in ("bacterium", "bacterium_mixed"):
            continue
        genera = ["Enterobacter", "Streptococcus"] if r.kind == "bacterium_mixed" else [r.genus]
        for g in genera:
            if not g or g == "Unidentified":
                continue
            _, s = sample_for_antibiogram_record(int(r.record), g)
            if s:
                culture.setdefault(s, {}).setdefault(g, "")
    clin, unmatched = clinical_culture()
    for s, gs in clin.items():
        for g, growth in gs.items():
            culture.setdefault(s, {})[g] = growth or culture.get(s, {}).get(g, "")

    rows = []
    for s, gs in culture.items():
        if s not in usable:
            continue
        prof = usable[s]["genus_bacterial"]
        for g, growth in gs.items():
            row = {"sample": s, "run": usable[s]["date"], "genus": g, "growth": growth or "not recorded",
                   "seq_pct": round(sum(prof.get(n, 0) for n in ALIASES.get(g, {g})), 3),
                   "order_level_pct": round(sum(v for k, v in prof.items() if k in ENTEROBACTERALES), 3)
                   if g in ENTEROBACTERALES else None}
            for t in THRESHOLDS:
                row[f"detected_{t}"] = detected(g, prof, t)
            row["detected_order_level_1.0"] = (row["order_level_pct"] or 0) >= 1.0 if g in ENTEROBACTERALES else row["detected_1.0"]
            rows.append(row)
    D = pd.DataFrame(rows).sort_values(["sample", "genus"])
    (ROOT / "data/derived").mkdir(parents=True, exist_ok=True)
    D.to_csv(ROOT / "data/derived/concordance_by_genus.csv", index=False)

    def rate(df, col):
        return {"n": len(df), "detected": int(df[col].sum()),
                "pct": round(100 * df[col].mean(), 1) if len(df) else None}

    key = f"detected_{PRIMARY}"
    samples = D.groupby("sample")[key].agg(["sum", "count"])
    sample_class = samples.apply(lambda r: "all" if r["sum"] == r["count"] else ("none" if r["sum"] == 0 else "some"), axis=1)
    run_of = {s: usable[s]["date"] for s in samples.index}

    reverse = []
    for s, v in usable.items():
        cultured = set(culture.get(s, {}))
        for g, pct in v["genus_bacterial"].items():
            notable = g in NOTABLE or g in ENTEROBACTERALES
            if notable and pct >= 10:
                matched = g in cultured or (g in ENTEROBACTERALES and cultured & ENTEROBACTERALES)
                if not matched:
                    reverse.append({"sample": s, "run": v["date"], "genus": g, "pct": round(pct, 1)})

    rep = {
        "rule": f"cultured genus detected if >= {PRIMARY}% of bacterial reads (also 0.1% and 5%)",
        "usable_samples": len(usable),
        "samples_with_cultured_bacterial_genus": int(len(samples)),
        "usable_samples_without_cultured_bacterial_genus": sorted(set(usable) - set(samples.index)),
        "culture_genus_pairs": len(D),
        "detection_by_threshold": {str(t): rate(D, f"detected_{t}") for t in THRESHOLDS},
        "detection_order_level_1pct": rate(D, "detected_order_level_1.0"),
        "detection_1pct_by_run": {run: rate(g, key) for run, g in D.groupby("run")},
        "detection_1pct_by_growth": {gr: rate(g, key) for gr, g in D.groupby("growth")},
        "detection_1pct_by_genus": {gen: rate(g, key) for gen, g in D.groupby("genus")},
        "samples_all_some_none_1pct": counts(sample_class),
        "samples_all_some_none_1pct_by_run": {run: counts(sample_class[[s for s in sample_class.index if run_of[s] == run]])
                                              for run in sorted(set(run_of.values()))},
        "notable_genera_10pct_not_cultured": reverse,
        "clinical_culture_tokens_unmatched": unmatched,
    }
    (ROOT / "reports/05_culture_vs_sequencing.json").write_text(json.dumps(rep, indent=2))
    print(json.dumps(rep, indent=2))


if __name__ == "__main__":
    main()
