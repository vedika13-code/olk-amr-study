"""Step 3 - Rebuild the healthy reference cohort from its HTML report.

No abundance table is available, so values are recovered from the report's embedded
htmlwidgets (R plotly) figures:
  * genus composition bar charts (figures 6, 9, 12, 15, 18): relative abundance of the
    top 40 genera + "Other taxa" for every sample, rarefied to 3,000 reads
  * alpha-diversity scatter plots: Richness / Shannon / Inverse Simpson at ASV, genus
    and species level for every sample

Input : data/raw/reference/healthy_oral_microbiome_india_report.html
Output: data/processed/healthy_cohort.json   {"comp": {sample: {genus: frac}}, "alpha": {...}}
        reports/03_healthy_qc.json
"""
import collections
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "data/raw/reference/healthy_oral_microbiome_india_report.html"
COMPOSITION_FIGS = (6, 9, 12, 15, 18)


def widgets(text):
    return [json.loads(b)["x"] for b in
            re.findall(r'<script type="application/json"[^>]*>(.*?)</script>', text, flags=re.S)]


def main():
    W = widgets(SRC.read_text(encoding="utf-8", errors="ignore"))
    comp = collections.defaultdict(dict)
    for k in COMPOSITION_FIGS:
        for tr in W[k]["data"]:
            for h in tr.get("text") or []:
                m = re.search(r"SAMPLE: (\S+)<br />Abundance: ([\d.]+)<br />Genus: ([^<]+)", h)
                if m:
                    comp[m.group(1)][m.group(3).strip()] = float(m.group(2))
    alpha = collections.defaultdict(dict)
    for x in W:
        for tr in x.get("data") or []:
            if not isinstance(tr, dict):
                continue
            tx = tr.get("text")
            tx = [tx] if isinstance(tx, str) else (tx if isinstance(tx, list) else [])
            for h in tx:
                if not isinstance(h, str):
                    continue
                m = re.search(r"SampleID: (\S+) <br>.*?Metric: ([\w ]+?) <br>Taxonomic level: (\w+) <br>Value: ([\d.]+)", h)
                if m:
                    alpha[m.group(1)][f"{m.group(3)}|{m.group(2)}"] = float(m.group(4))
    (ROOT / "data/processed/healthy_cohort.json").write_text(json.dumps({"comp": comp, "alpha": alpha}))
    sums = [sum(v.values()) for v in comp.values()]
    rep = {"samples_with_composition": len(comp), "samples_with_alpha": len(alpha),
           "genera_reported": len({g for s in comp.values() for g in s}),
           "composition_sum_min": round(min(sums), 6), "composition_sum_max": round(max(sums), 6),
           "alpha_metrics": sorted({k for s in alpha.values() for k in s})}
    (ROOT / "reports/03_healthy_qc.json").write_text(json.dumps(rep, indent=2))
    print(json.dumps(rep, indent=2))


if __name__ == "__main__":
    main()
