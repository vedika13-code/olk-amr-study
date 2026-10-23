"""Step 8 - Part B results: lesion community composition and culture-sequencing agreement.

Input : data/processed/sequencing_samples.json (step 2), data/derived/concordance_by_genus.csv (step 5)
Output (aggregate unless stated):
        results/figure2_composition.png / .pdf   per-sample genus composition, by run
                                                  (one bar per de-identified sample code)
        results/figure2_summary_by_run.csv       mean % of each genus by run (the figure's table view)
        results/table3_concordance.csv           culture-genus detection by threshold, growth, run, genus
        reports/08_part_b.json                   headline numbers

Rules
  * Usable samples only (step 2 QC), bacterial reads only, genus level.
  * Enterobacterales genera are merged into one category: 16S cannot reliably separate
    Escherichia, Salmonella, Shigella, Klebsiella, Enterobacter and relatives.
  * The 8 genera with the highest mean share across all usable samples get a colour;
    everything else is "Other". Colours follow the validated reference palette, in fixed order.
  * 95% confidence intervals for proportions use the Wilson score method.
"""
import importlib.util
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results"
TOP_K = 8
LOW_READS = 10000
PALETTE = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
OTHER = "#c9c8c3"
INK, MUTED = "#1f1f1f", "#6b6b6b"
RUN_LABEL = {"2026-02-24": "February run (C1–C18, all clinical patients)", "2026-07-02": "July run"}

_spec = importlib.util.spec_from_file_location("conc", ROOT / "src/05_culture_vs_sequencing.py")
conc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(conc)
ENTEROBACTERALES = conc.ENTEROBACTERALES


def wilson(k, n, z=1.96):
    if n == 0:
        return (None, None)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (round(100 * max(0, c - h), 1), round(100 * min(1, c + h), 1))


def merged_profile(genus_pct):
    out = {}
    for g, v in genus_pct.items():
        k = "Enterobacterales" if g in ENTEROBACTERALES else g
        out[k] = out.get(k, 0) + v
    return out


def composition(seq):
    prof = {s["sample"]: merged_profile(s["genus_bacterial"]) for s in seq}
    df = pd.DataFrame(prof).T.fillna(0)
    top = df.mean().sort_values(ascending=False).index[:TOP_K].tolist()
    comp = df[top].copy()
    comp["Other"] = 100 - comp.sum(axis=1)
    comp["Other"] = comp["Other"].clip(lower=0)
    meta = pd.DataFrame({"sample": [s["sample"] for s in seq], "run": [s["date"] for s in seq],
                         "reads": [s["bacterial_reads"] for s in seq]}).set_index("sample")
    # dominant genus = the single largest genus in the full profile (not the pooled "Other")
    meta["dominant"] = df.idxmax(axis=1)
    meta["dom_share"] = df.max(axis=1)
    order_key = {g: i for i, g in enumerate(top)}
    meta["_k"] = meta.dominant.map(order_key).fillna(len(top))
    return comp, meta, top


def figure2(comp, meta, top, stem):
    runs = [r for r in RUN_LABEL if r in set(meta.run)]
    widths = [int((meta.run == r).sum()) for r in runs]
    fig, axes = plt.subplots(1, len(runs), figsize=(1.9 + 0.34 * sum(widths), 5.6), sharey=True,
                             gridspec_kw={"width_ratios": widths, "wspace": 0.06})
    cats = top + ["Other"]
    colours = dict(zip(top, PALETTE)) | {"Other": OTHER}
    for ax, run in zip(axes, runs):
        m = meta[meta.run == run].sort_values(["_k", "dominant", "dom_share"], ascending=[True, True, False])
        bottom = [0.0] * len(m)
        for c in cats:
            vals = comp.loc[m.index, c].tolist()
            ax.bar(range(len(m)), vals, bottom=bottom, width=0.86, color=colours[c],
                   edgecolor="white", linewidth=1.2)
            bottom = [b + v for b, v in zip(bottom, vals)]
        # direct label where the dominant genus is hidden inside grey "Other"
        # (written inside the grey Other segment, which is the top of the stack)
        for xi, (s, row) in enumerate(m.iterrows()):
            if row.dominant not in top:
                y_mid = 100 - comp.loc[s, "Other"] / 2
                ax.text(xi, y_mid, f"{row.dominant} {row.dom_share:.0f}%", rotation=90, ha="center", va="center",
                        fontsize=7, color=INK, fontstyle="italic")
        labels = [f"{s}*" if r < LOW_READS else s for s, r in zip(m.index, m.reads)]
        ax.set_xticks(range(len(m)))
        ax.set_xticklabels(labels, rotation=90, fontsize=8, color=INK)
        ax.set_xlim(-0.6, len(m) - 0.4)
        ax.set_ylim(0, 100)
        ax.set_title(f"{RUN_LABEL[run]}  (n={len(m)})", fontsize=9, color=INK, loc="left")
        ax.tick_params(length=0)
        ax.grid(axis="y", color="#e6e6e3", linewidth=0.6)
        ax.set_axisbelow(True)
        for s in ax.spines.values():
            s.set_visible(False)
    axes[0].set_ylabel("% of bacterial reads", fontsize=9, color=INK)
    axes[0].tick_params(axis="y", labelsize=8, colors=MUTED)
    handles = [Patch(facecolor=colours[c], label=("Enterobacterales†" if c == "Enterobacterales" else c)) for c in cats]
    fig.legend(handles=handles, loc="lower center", ncol=len(cats), frameon=False, fontsize=8,
               bbox_to_anchor=(0.5, -0.02), handlelength=1.2, columnspacing=1.2)
    n_strep = int((meta.dominant == "Streptococcus").sum())
    n_pseudo = int((meta.dominant == "Pseudomonas").sum())
    fig.suptitle(f"Streptococcus dominates {n_strep} of {len(meta)} lesion samples; "
                 f"{n_pseudo} are dominated by Pseudomonas", x=0.06, ha="left", fontsize=10.5,
                 fontweight="bold", color=INK, y=0.99)
    fig.text(0.06, -0.10, "Genus level, bacterial reads only; samples sorted by dominant genus. Italic label in a grey "
             "segment: that sample's dominant genus, which falls within Other.\n"
             f"* fewer than {LOW_READS:,} reads. † Enterobacterales genera merged (not separable by 16S).\n"
             f"Top {TOP_K} genera by mean share coloured; all others grouped as Other. "
             "Nanopore reads classified with Kraken2 (general genome database).",
             fontsize=6.8, color=MUTED, va="top")
    fig.savefig(f"{stem}.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(f"{stem}.pdf", bbox_inches="tight", facecolor="white",
                metadata={"CreationDate": None, "ModDate": None})  # no timestamp: identical file on every run
    plt.close(fig)
    return n_strep, n_pseudo


def table3(D):
    rows = []

    def add(section, label, df, col):
        k, n = int(df[col].sum()), len(df)
        lo, hi = wilson(k, n)
        rows.append({"section": section, "subgroup": label, "culture_genus_pairs": n, "detected": k,
                     "pct": round(100 * k / n, 1) if n else None, "ci95_low": lo, "ci95_high": hi})

    for t in conc.THRESHOLDS:
        add("Threshold", f">= {t}% of bacterial reads", D, f"detected_{t}")
    key = f"detected_{conc.PRIMARY}"
    for g in ["heavy", "moderate", "scanty", "not recorded"]:
        sub = D[D.growth == g]
        if len(sub):
            add("Growth amount (>= 1%)", g, sub, key)
    for run in sorted(D.run.unique()):
        add("Sequencing run (>= 1%)", RUN_LABEL.get(run, run), D[D.run == run], key)
    counts = D.genus.value_counts()
    for g in counts[counts >= 2].index.sort_values():
        add("Cultured genus (>= 1%)", g, D[D.genus == g], key)
    rest = D[D.genus.isin(counts[counts < 2].index)]
    if len(rest):
        add("Cultured genus (>= 1%)", "Other genera (1 pair each)", rest, key)
    return pd.DataFrame(rows)


def main():
    OUT.mkdir(exist_ok=True)
    seq = [s for s in json.loads((ROOT / "data/processed/sequencing_samples.json").read_text()) if s["qc"] == "pass"]
    comp, meta, top = composition(seq)
    n_strep, n_pseudo = figure2(comp, meta, top, OUT / "figure2_composition")
    summ = comp[top + ["Other"]].join(meta.run).groupby("run").mean().round(1).T
    summ.columns = [RUN_LABEL.get(c, c) for c in summ.columns]
    summ.insert(0, "All usable samples", comp[top + ["Other"]].mean().round(1))
    summ.index.name = "genus"
    summ.to_csv(OUT / "figure2_summary_by_run.csv")

    D = pd.read_csv(ROOT / "data/derived/concordance_by_genus.csv")
    T3 = table3(D)
    T3.to_csv(OUT / "table3_concordance.csv", index=False)

    rep = {"usable_samples": len(meta), "by_run": meta.run.value_counts().sort_index().to_dict(),
           "top_genera_coloured": top,
           "dominant_genus_counts": {k: int(v) for k, v in sorted(meta.dominant.value_counts().items(), key=lambda kv: (-kv[1], kv[0]))},
           "streptococcus_dominant": n_strep, "pseudomonas_dominant": n_pseudo,
           "pseudomonas_dominant_samples": sorted(meta[meta.dominant == "Pseudomonas"].index, key=lambda s: int(s[1:])),
           "mean_pct_all_samples": summ["All usable samples"].to_dict(),
           "concordance": T3.to_dict(orient="records")}
    (ROOT / "reports/08_part_b.json").write_text(json.dumps(rep, indent=2))
    print(json.dumps({k: v for k, v in rep.items() if k != "concordance"}, indent=2))
    print(T3.to_string(index=False))


if __name__ == "__main__":
    main()
