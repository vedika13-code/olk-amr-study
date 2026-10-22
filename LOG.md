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


---

## Step 6a — AMR features per isolate and patient (2026-10-22) → `src/06_amr_features.py`

**Method**
- Expected (intrinsic) resistance removed before counting, using **EUCAST Expected Resistant Phenotypes v1.2 (January 2023)**, Tables 1–4, read from the official PDF (`config/expected_resistance.csv`, rule numbers cited per row). Genus-level IDs take the rule of their reference complex (e.g. *Enterobacter* sp. → *E. cloacae* complex); *Enterococcus* sp. takes only rules common to *E. faecalis* and *E. faecium*.
- Non-susceptible (NS) = R or I. Categories approximate Magiorakos et al. 2012, with 3rd/4th-generation cephalosporins merged into "extended-spectrum cephalosporins".
- **MDR** = NS in ≥ 3 categories; *S. aureus* with cefoxitin R (MRSA) is MDR by definition; "not assessable" if fewer than 3 categories were tested.
- **Resistance burden** = NS agents ÷ tested agents, per isolate; per patient, pooled across isolates.
- Isolates with no organism name (unlabelled) or a two-organism label get no organism-specific exclusions and are flagged "organism uncertain".
- Antibiogram record 3 (merged clinical 3 + 4) is split by organism: *Streptococcus* → clinical 3, others → clinical 4.

**Results** (`reports/06_amr_features.json`)

| Measure | All isolates | Identified organisms only |
|---|---|---|
| Bacterial isolates with results | 76 | 72 |
| MDR assessable | 70 | 66 |
| **MDR** | **6 (8.6%)** | **4 (6.1%)** |
| Expected-R results removed | 19 | |
| Isolate burden, median [IQR] | 0.00 [0.00–0.16]; 48 isolates with zero NS | |

- MDR isolates (identified): methicillin-resistant coagulase-negative *Staphylococcus*, MRSA, *E. coli*, *Morganella morganii*. The two uncertain MDR isolates are one unlabelled isolate (record 3, assigned to clinical 4) and the two-organism isolate (record 1). The latter reaches MDR only through an erythromycin R that would be expected resistance for *Enterobacter*, so it is likely not MDR.
- No MDR among 13 assessable *P. aeruginosa* isolates or 22 assessable oral streptococci.

**Gram-negative resistance by category** (expected resistance removed)

| Category | Tests | % NS |
|---|---|---|
| Extended-spectrum cephalosporins | 76 | 40.8 |
| Monobactams (aztreonam) | 13 | 23.1 |
| Phenicols | 18 | 16.7 |
| Tetracyclines | 17 | 5.9 |
| Fluoroquinolones | 36 | 5.6 |
| Folate pathway inhibitors | 21 | 4.8 |
| Beta-lactam/beta-lactamase inhibitors | 65 | 3.1 |
| Aminoglycosides | 64 | 0.0 |
| Carbapenems | 64 | 0.0 |

- **Main signal:** 15 of 17 Enterobacterales isolates are NS to cefotaxime and/or ceftazidime, while all 9 tested on cefepime are S and all Gram-negative carbapenem results are S (62/62). This pattern fits AmpC (chromosomal in *Enterobacter*, *Citrobacter*, *K. aerogenes*, *Morganella*) or ESBL production; it cannot be confirmed without phenotypic ESBL/AmpC tests.
- Gram-positive categories have ≤ 6 tests each except glycopeptides (31), phenicols (28) and extended-spectrum cephalosporins (28, all S); percentages on ≤ 6 tests are not interpretable.

**Patient level**

| | Patient units* | MDR assessable | Any MDR | Any MDR, identified only |
|---|---|---|---|---|
| All antibiogram records with results | 53 | 48 | 6 (12.5%) | 4 (8.3%) |
| Linked to clinical sheet | 16 | | 3 | 1 |

\*52 records with results; record 3 counts as two units after the split. Clinical 6 and 10 have no susceptibility results.

**Data-quality findings**
- **9 S results on expected-R pairs**: *S. mitis/oralis* with amikacin, tobramycin, aztreonam and ceftazidime; *P. aeruginosa* with vancomycin, cefotaxime, tetracycline and minocycline; *M. morganii* with amoxicillin-clavulanate. Gram-negative drugs on a streptococcus row and vancomycin on a *Pseudomonas* row suggest some results were entered against the wrong isolate. To raise with the microbiology lab.

**Decisions**
- **MDR is too rare for Part C** (1 certain MDR patient among 16 linked) → Part C uses resistance burden and extended-spectrum cephalosporin NS instead. 7 of the 16 linked patients have any NS result (median pooled burden 0.00, IQR 0.00–0.14).
- Part A reports MDR both ways (all isolates and identified only).
