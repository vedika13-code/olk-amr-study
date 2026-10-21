# Analysis log

One entry per step: what was done, inputs, decisions, results, open issues. Results are aggregate only; patient-level outputs stay in `data/` (not committed). Newest steps at the bottom.

---

## Step 0 — Data inventory (2026-10-21)

**Inputs received**

| File | Content |
|---|---|
| Clinical sheet | 18 patients × 35 fields: demographics, systemic history, habits, lesion details, histopathology, smear and culture |
| Antibiogram sheet | 60 records; per isolate, zone diameters (mm) and S/R calls for up to ~40 antibiotics |
| Nanopore 16S reports | 39 HTML files, `C1`–`C45` (ONT wf-metagenomics v2.13.0), two runs: 2026-02-24 and 2026-07-02 |
| Healthy cohort report | V3–V4 16S analysis of the Healthy Oral Microbiome India cohort (University of Zurich), 176 biological samples |

**Clinical subset:** 10 malignant, 8 non-malignant. None of the 18 report antibiotics or topical steroids in the previous 6 months, or recent infection. Smoking, tobacco, alcohol, dysplasia grade and hygiene fields are blank for roughly a third to a half of patients.

**Decisions**
- Study reframed into Parts A/B/C (see README). The original clustering and ML steps (MCA, Gower, PAM, UMAP, explainable ML) are dropped: 18 linked patients cannot support stable clusters or a non-overfitted model.
- Answers from supervisor: no re-sequencing of failed samples, no further reports, no identity for antibiogram record 18, no July sample sheet, no healthy abundance table.

---

## Step A — Record linkage (2026-10-21) → `src/linkage.py`

**Problem:** the three sources use independent numbering, and the antibiogram drifts from the clinical sheet after record 2.

**Method:** compared age, sex and cultured organisms across sources; used distinctive organisms in the sequencing data as a third anchor.

**Findings**
- Sequencing `C<n>` = clinical record *n* for n ≤ 18. Confirmed by C4 (31% *Neisseria* = clinical #4 *Neisseria*), C7 (99% *Pseudomonas* = clinical #7 *Pseudomonas*), C14 (29% *Parvimonas* = clinical #14 *Parvimonas micra*).
- Antibiogram record 3 holds the organisms of clinical patients 3 and 4 together; from there on **antibiogram n = clinical n + 1** (verified by age, sex and organism for clinical 4–18).
- Antibiogram record 18 (female, NFGNB) matches no clinical or sequencing record → kept in Part A, excluded from linked analyses.
- From 19 on, sequencing and antibiogram numbers line up (C25, C36, C37, C45 match on distinctive organisms).

---

## Step 2 — Sequencing extraction and QC (2026-10-21) → `src/02_extract_sequencing.py`

**Method:** parsed each report's read summary, diversity indices and genus/species abundance tables. QC threshold 3,000 reads (the healthy cohort's rarefaction depth). Duplicate detection by identical genus table + read count.

**Results** (`reports/02_sequencing_qc.json`)

| Run | Reports | Pass | Fail (< 3,000 reads) | Duplicate |
|---|---|---|---|---|
| 2026-02-24 | 18 (C1–C18) | 18 | 0 | 0 |
| 2026-07-02 | 21 | 14 | 6 (C19, C21, C22, C31, C32, C44) | 1 (C28 = copy of C25) |
| **Total** | **39** | **32** | **6** | **1** |

- Failed samples had 194–1,174 reads; C22 and C32 show "100% *Gemella*", a low-input artefact.
- Barcodes run in C-number order in both runs. The July run used barcodes 08 and 17, but no reports exist for them (probably the real C28 and C38). C26, C27, C34, C40 and C43 were not seen on either run.
- *Escherichia* / *Salmonella* / *Shigella* calls cannot be separated by 16S → report as Enterobacteriaceae.
- Species-level calls such as *N. gonorrhoeae*, *S. agalactiae* and *S. pneumoniae* likely reflect database limits for oral relatives → report at genus level.

---

## Step 5 — Culture vs sequencing agreement (2026-10-21) → `src/05_culture_vs_sequencing.py`

**Method:** for each usable sample, compared the cultured organisms (corrected linkage) with its genus profile, weighting heavy-growth organisms. Verdicts recorded by hand in `data/derived/crosscheck_verdicts.csv` (local).

**Results** (`reports/05_culture_vs_sequencing.json`)

| Run | Match | Partial | Mismatch | Inconclusive |
|---|---|---|---|---|
| February (n = 18) | 13 | 2 | 3 | 0 |
| July (n = 14) | 5 | 2 | 5 | 2 |
| **Total (n = 32)** | **18** | **4** | **8** | **2** |

- February mismatches involve scanty-growth organisms or probable contaminants (coagulase-negative staphylococci).
- July mismatches include distinctive organisms (*Pseudomonas* in sequencing but not culture, and the reverse; *Staphylococcus* dominance not seen in culture). With no July sample sheet these cannot be resolved → July samples used in Part B only, with a February-only sensitivity analysis.
- Inconclusive: one culture with no growth; one with only *Candida* (16S cannot detect fungi).

---

## Step 3 — Healthy reference cohort rebuilt from its report (2026-10-21) → `src/03_extract_healthy_cohort.py`

**Problem:** no abundance table is available.

**Method:** the report's interactive figures embed per-sample values. Extracted from the genus composition bar charts (top 40 genera + "Other taxa", rarefied to 3,000 reads) and from the alpha-diversity scatter plots (Richness, Shannon, Inverse Simpson at ASV, genus and species level).

**Results** (`reports/03_healthy_qc.json`): 176 / 176 samples recovered for both composition and diversity; each sample's composition sums to 1.0.

**Limitation:** only the top 40 genera per sample, with GTDB-style names (e.g. `Klebsiella_724518`) → matched to lesion genera on the name before the first underscore.

---

## Step 4 — First lesion vs healthy comparison (2026-10-21) → `src/04_lesion_vs_healthy.py`

**Method:** lesion genus profiles rarefied to 3,000 reads by multinomial subsampling (20 repeats, seed 1) to match the healthy depth; Mann–Whitney U tests.

**Results** (`reports/04_lesion_vs_healthy.json`)

| Measure (genus level) | Lesions (n = 32), median [IQR] | Healthy (n = 176), median [IQR] | p |
|---|---|---|---|
| Shannon | 1.51 [1.00–1.95] | 1.79 [1.37–2.19] | 0.08 |
| Richness | 24.5 [16.0–32.8] | 20.5 [14.0–27.8] | 0.05 |

| Genus | Healthy mean % (samples > 1%) | Lesion mean % (samples > 1%) |
|---|---|---|
| *Staphylococcus* | 9.9 (63/176) | 4.6 (4/32) |
| *Acinetobacter* | 8.1 (52/176) | 0.0 (0/32) |
| *Klebsiella* | 6.2 (42/176) | 0.5 (2/32) |
| *Pseudomonas* | 3.6 (19/176) | 10.1 (4/32) |

**Interpretation**
- Healthy mouths in this cohort carry organisms we had labelled non-oral, several at higher levels than the lesions. Part B therefore cannot claim lesions are invaded by non-oral organisms relative to healthy mouths.
- Diversity differences are small. The richness p-value sits on the 0.05 line and moved from 0.047 to 0.051 between rarefaction draws, so it should not be reported as significant. Platform (Illumina V3–V4 vs Nanopore), primers and reference database differ and likely drive part of any contrast.
- Decision: Part B leads with the lesion description and culture–sequencing agreement; the healthy comparison is context.

---

## Step 1 — Antibiogram cleaning and reshaping (2026-10-21) → `src/01_clean_antibiogram.py`

Pipeline Steps 3a and 6.

**Sheet layout decoded**
- Each isolate = a zone-diameter row (mm) followed by an S/R row; the organism name sits on the zone row. Some rows mix zones and calls, so cells are read by type, not by row.
- Header row repeated 8 times (7 repeats skipped); repeats carry sub-headers `A` and `HLG` for the *Enterococcus* panel.
- Duplicate drug columns come from separate panels (Gram-negative, *Pseudomonas*, *Streptococcus*, *Staphylococcus*, *Enterococcus*) laid side by side. They are merged to one drug per isolate.
- Non-antibiotic markers: **Tax OP** = optochin (Taxo P) disc, an identification test; **NLF** = non-lactose fermenter note.
- Organism-column annotations: **No AST** (no susceptibility test), **no growth**, **D ZONE – positive** (inducible clindamycin resistance → clindamycin recorded as R for that isolate).

**Cleaning rules** (`config/drug_classes.csv`, `config/organism_names.csv`)

| Source value | Treated as |
|---|---|
| `s` | S |
| `MS` | I (intermediate) |
| `*S` | S, flagged |
| `*`, `` ` ``, `--`, `NLF` | no call |
| Zone outside 6–60 mm (one value of 250) | excluded as a typo |
| Two different calls for the same drug in one isolate | R, flagged (conservative) |
| Unnamed zone/call pair after a completed isolate | new isolate, flagged "unlabelled" |
| `Hi` (HLG) and `G` columns | kept, excluded from resistance counts (`G` meaning unconfirmed) |

**Reconciliation:** 649 raw S/R entries = 604 kept + 38 merged duplicate-panel columns + 6 repeated calls for the same isolate and column (to within 1).

**Results** (`reports/01_antibiogram_qc.json`)

| Item | Count |
|---|---|
| Antibiogram records | 60 (age missing 15, sex missing 4, no growth 1) |
| Isolates | 92 (88 bacterial, 4 fungal) |
| Bacterial isolates with susceptibility results | 76 |
| Unlabelled isolates (results without organism name) | 5 |
| Isolates labelled with two organisms | 1 (*E. cloacae* + *S. dysgalactiae*, one result set) |
| Distinct antibiotics / classes counted | 35 / 17 |
| Calls counted for resistance | 573 (79 R = 13.8%, 1 I) |
| Same-drug conflicts resolved to R | 2 |

| Organism (bacterial isolates) | n |
|---|---|
| *Streptococcus mitis/oralis* | 21 |
| *Pseudomonas aeruginosa* | 15 |
| Viridans streptococci (alpha-haemolytic) | 6 |
| *Enterobacter* sp. | 5 |
| Unlabelled | 5 |
| *Klebsiella* sp. / *Neisseria* sp. | 4 each |
| *Enterococcus* sp. | 3 |
| Others (≤ 2 each) | 25 |

**Open issues**
- Meaning of column `G` (11 entries) to confirm with the microbiology lab.
- The 5 unlabelled isolates and the 1 mixed-label isolate are excluded from organism-specific resistance tables, but kept in patient-level resistance burden.

**Next:** Step 6a — AMR features per isolate and patient (MDR flag per Magiorakos 2012, excluding intrinsic resistance; resistance burden; class-resistance profile).
