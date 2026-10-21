"""Step 5 - Culture vs sequencing agreement (summary).

The per-sample verdicts were judged by hand (organism-by-organism comparison of the
culture result with the sample's genus profile, weighting heavy-growth organisms) and are
stored locally in data/derived/crosscheck_verdicts.csv (not committed: patient-level).
Verdicts: Match, Partial, Mismatch, Inconclusive, Failed QC, Duplicate.

Output: reports/05_culture_vs_sequencing.json (counts by sequencing run)
"""
import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def main():
    v = pd.read_csv(ROOT / "data/derived/crosscheck_verdicts.csv")
    seq = {s["sample"]: s for s in json.loads((ROOT / "data/processed/sequencing_samples.json").read_text())}
    v["run"] = v["sample"].map(lambda s: seq[s]["date"])
    usable = v[~v.verdict.isin(["Failed QC", "Duplicate"])]
    rep = {"usable_samples": len(usable),
           "overall": usable.verdict.value_counts().to_dict(),
           "by_run": {run: g.verdict.value_counts().to_dict() for run, g in usable.groupby("run")}}
    (ROOT / "reports/05_culture_vs_sequencing.json").write_text(json.dumps(rep, indent=2))
    print(json.dumps(rep, indent=2))


if __name__ == "__main__":
    main()
