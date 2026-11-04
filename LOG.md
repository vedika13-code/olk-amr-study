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

> **Revised 2026-10-23** (see "Revisions" below): QC cutoff now applied to bacterial genus-assigned reads; C42 fails; 31 usable samples.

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

> **Superseded 2026-10-23:** hand verdicts replaced by a fixed detection rule (see "Revisions" below). Kept here as a record.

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

> **Superseded 2026-10-23:** rarefaction redone without replacement over 20 seeds (see "Revisions" below).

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
| Distinct antimicrobial agents / classes counted | 32 / 17 (the report's "distinct_drugs": 35 also includes optochin, the HLG screen and column G) |
| Calls counted for resistance | 573 (79 R = 13.8%, 1 I); includes 1 antibacterial result recorded on a *Candida albicans* isolate, which step 6 excludes, so the bacterial total is 572 (553 non-intrinsic + 19 expected-resistant) |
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
- ~~Meaning of column `G` (11 entries) to confirm with the microbiology lab.~~ **Resolved 2026-10-23:** `G` appears only on Enterobacterales isolates and every call is S, so excluding it cannot change any result.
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

- **Main signal:** 15 of 17 Enterobacterales isolates are NS to cefotaxime and/or ceftazidime, while all 9 tested on cefepime are S and all Gram-negative carbapenem results are S (64/64). This pattern fits AmpC (chromosomal in *Enterobacter*, *Citrobacter*, *K. aerogenes*, *Morganella*) or ESBL production; it cannot be confirmed without phenotypic ESBL/AmpC tests.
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

---

# Revisions — 2026-10-23

Triggered by a critical review of the proposal. All results below replace the corresponding earlier numbers.

## Unknowns and how they are handled

The laboratory and supervisor could not supply the following. Each is handled so the analysis does not depend on it, and each becomes a stated limitation.

| Unknown | What the data shows | Handling in the paper |
|---|---|---|
| Diagnosis and lesion site for 42 of 60 patients | Only the 18 clinical records have them (10 malignant, 8 non-malignant) | Part A pooled as "patients with oral potentially malignant disorders or oral cancer"; any split by diagnosis only within the 18 |
| Swab method and sampling site | Not recorded | "Lesion swab, as recorded by the laboratory"; limitation |
| Susceptibility standard (CLSI / EUCAST) and version | Not recorded. Some *Klebsiella* ceftazidime calls are R despite 28–30 mm zones, consistent with ESBL-based overriding of zone readings | Laboratory S/R calls used as reported; no re-interpretation from zones (disc contents also unknown) |
| Sequencing method | **From the reports:** ONT wf-metagenomics v2.13.0, Kraken2 against the general **Standard-8** genome database (not a 16S database), no read-length filter (min_len 0, max_len none), no read-quality filter, no host removal; identical settings in all 39 reports. Amplicon region and kit not recorded | Genus level only, no species names; bacteria-only profiles; February run as the main analysis; no negative controls documented → limitation |
| Verification of record linkage | Internal checks (age, sex, distinctive organisms) are the verification | Linkage method and confidence described in methods |
| Column `G` | Only on Enterobacterales; all S | Footnote; immaterial |
| Ethics scope, authorship, target journal | — | **Must be confirmed by the supervisor before submission**; does not block analysis |

## Step 2 (revised) — Bacteria-only profiles and QC

**Changes**
- Each report's genus rows carry their lineage, so profiles are now restricted to Bacteria and renormalised (`genus_bacterial`, with read counts). Non-bacterial reads in usable samples are negligible: 641 of 1,857,744 (human, viral, unclassified).
- QC cutoff applied to **reads assigned to a bacterial genus** (≥ 3,000), so every usable sample can be rarefied to the healthy cohort's depth. **C42 now fails** (3,020 total reads, 2,763 bacterial genus reads).
- Samples with < 10,000 reads are flagged as low-input: C8, C12, C24, C30.

| Run | Reports | Pass | Fail | Duplicate |
|---|---|---|---|---|
| 2026-02-24 | 18 | 18 | 0 | 0 |
| 2026-07-02 | 21 | 13 | 7 (C19, C21, C22, C31, C32, C42, C44) | 1 (C28) |
| **Total** | **39** | **31** | **7** | **1** |

## Step 4 (revised) — Lesion vs healthy diversity

**Method change:** rarefaction now subsamples each lesion sample's genus read counts **without replacement** (multivariate hypergeometric, 100 draws per sample, mean taken), the standard approach. Because the result is random, the Mann–Whitney test is repeated over 20 seeds and the p-value range reported.

| Measure (genus level) | Lesions (n = 31), median [IQR] | Healthy (n = 176), median [IQR] | p (range over 20 seeds) |
|---|---|---|---|
| Shannon | 1.52 [1.04–1.95] | 1.79 [1.37–2.19] | 0.117–0.124 |
| Richness | 24.6 [17.9–32.4] | 20.5 [14.0–27.8] | 0.035–0.043 |

**Interpretation:** with correct rarefaction the result is stable across seeds. Shannon diversity does not differ. Lesions show slightly higher genus richness, but richness is the measure most sensitive to platform, primers and classifier (Nanopore + Kraken2 genome database vs Illumina V3–V4 + GTDB), so it cannot be read biologically. The earlier statement "richness not significant" (p 0.047–0.051, sampling with replacement) is withdrawn. Decision unchanged: the healthy comparison is context or supplementary only.

## Step 5 (revised) — Rule-based culture vs sequencing concordance

**Rule:** a cultured genus is *detected* if it makes up ≥ 1% of the sample's bacterial reads (sensitivity thresholds 0.1% and 5%). Culture genera come from the antibiogram isolates (mapped with `linkage.sample_for_antibiogram_record`) and, for C1–C18, the clinical sheet's culture text, which also records growth amount. Fungi, unlabelled and unidentified isolates are excluded; the two-organism isolate counts as both genera. *Lactobacillus* also matches *Limosilactobacillus*.

**Results** (`reports/05_culture_vs_sequencing.json`; 29 of 31 usable samples have a cultured bacterial genus; C29 had no growth and C35 only *Candida*)

| Threshold | Culture–genus pairs detected (n = 45) |
|---|---|
| ≥ 0.1% | 28 (62.2%) |
| **≥ 1%** | **26 (57.8%)** |
| ≥ 5% | 23 (51.1%) |
| ≥ 1%, Enterobacterales matched at order level | 27 (60.0%) |

| Subgroup (≥ 1%) | Detected |
|---|---|
| February run | 19/30 (63.3%) |
| July run | 7/15 (46.7%) |
| Heavy growth | 8/10 (80%) |
| Scanty growth | 1/7 (14%) |
| *Streptococcus* | 16/17 |
| *Neisseria* | 4/5 |
| *Pseudomonas* | 3/9 |
| *Acinetobacter*, *Enterobacter*, *Enterococcus* | 0/2 each |

| Samples (≥ 1%) | All cultured genera detected | Some | None |
|---|---|---|---|
| February | 11 | 5 | 2 |
| July | 4 | 3 | 4 |

**Notable genera at ≥ 10% in sequencing but not cultured:** C18 *Enterococcus* 44%, C25 *Escherichia*/*Salmonella* 15% each (Enterobacteriaceae), C33 *Staphylococcus* 64%, C41 *Pseudomonas* 85%.

**Findings**
- Detection tracks growth amount (heavy 80% vs scanty 14%), which supports both the linkage and the rule.
- Oral commensals (*Streptococcus*, *Neisseria*) agree well; cultured *Pseudomonas* is usually not detected (3/9). Possible reasons: different swabs for culture and sequencing, culture selecting a minor population, or sample-labelling errors.
- **Data-quality note:** C7's *Pseudomonas* was recorded as scanty growth but is 99% of reads, while C14's was recorded as heavy but is 0.01%. The growth labels of these two may be transposed; this cannot be checked.
- **Agreement with the earlier hand verdicts:** every hand "Mismatch" is "none" (6) or "some" (1) under the rule; 14 of 18 hand "Match" samples are "all", the other 4 "some" (minor organisms missed). The rule reproduces the earlier picture and is now reproducible.

## Data-quality register

| # | Issue | Where | Status |
|---|---|---|---|
| 1 | Antibiogram record 3 merges clinical 3 and 4; numbering shifted by one for clinical 4–18 | Antibiogram sheet | Corrected in linkage |
| 2 | Antibiogram record 18 matches no other record | Antibiogram sheet | Excluded from linked analyses |
| 3 | 9 S results on EUCAST expected-R pairs (e.g. Gram-negative drugs on *Streptococcus* rows, vancomycin on a *Pseudomonas* row) | Antibiogram sheet | Reported; results possibly entered against the wrong isolate |
| 4 | *Klebsiella* ceftazidime R with 28–30 mm zones | Antibiogram sheet | Consistent with ESBL override; noted |
| 5 | C28 report is a copy of C25; reports for July barcodes 08 and 17 missing | Sequencing | Excluded / unavailable |
| 6 | Possible transposed growth labels C7 / C14 | Clinical sheet | Noted; unverifiable |
| 7 | No negative controls documented; general genome database used for 16S | Sequencing | Limitation |
| 8 | Clinical patient 1: lesion type Malignant (verrucous carcinoma) but histopathology field reads proliferative verrucous leukoplakia | Clinical sheet | Reported as given; noted (added 2026-10-23, step 9) |
| 9 | Clinical patient 3: only result is teicoplanin R on *S. mitis* (very unusual) | Antibiogram sheet | Burden not assessable (< 3 drugs); noted (added 2026-10-23, step 9) |

---

## Step 7 — Part A tables and Figure 1 (2026-10-23) → `src/07_part_a_tables.py`

**Method:** organism table from all bacterial isolates; antibiogram as % non-susceptible (R or I) per organism group × drug. Expected resistance excluded (EUCAST v1.2), laboratory calls as reported, isolates with uncertain identity excluded. Heatmap shows only organism groups and drugs with ≥ 5 isolates tested; percentages are hidden for cells with < 5.

**Results** (`results/`, `reports/07_part_a.json`)
- Table 1: 88 bacterial isolates. Oral streptococci 30, *Pseudomonas* 17, Enterobacterales 17, other Gram-negative 7, not assignable 7, staphylococci 4, enterococci 3, *Acinetobacter* 2, anaerobes 1. Plus 4 fungal isolates from 4 patients.
- Heatmap groups: Enterobacterales (17 tested), *Pseudomonas* (16), oral streptococci (28); 19 drugs.
- Enterobacterales: cefotaxime 81% NS (13/16), ceftazidime 88% (15/17); cefepime 0/9, meropenem 0/14, amikacin 0/17, gentamicin 0/14.
- *Pseudomonas*: ceftazidime 1/16, aztreonam 3/12 (25%); piperacillin-tazobactam, meropenem, amikacin, levofloxacin and tobramycin all 0%.
- Gram-negative aminoglycoside and carbapenem tests: 0 of 128 non-susceptible.

**Decisions:** figure title states the finding; groups with < 5 tested isolates (*Acinetobacter*, other Gram-negative, staphylococci, enterococci) reported in Table 2 only. The paper will call this a pilot antibiogram, since guidance prefers ≥ 30 isolates per organism.

---

## Step 8 — Part B figure and concordance table (2026-10-23) → `src/08_part_b_figures.py`

**Method:** per-sample genus composition of the 31 usable samples (bacterial reads), Enterobacterales merged, top 8 genera by mean share coloured (palette validated for colour-blind safety), the rest grouped as Other; panels by run; samples sorted by dominant genus; where the dominant genus falls within Other it is labelled. Table 3 restates the step-5 concordance with Wilson 95% confidence intervals.

**Results** (`results/`, `reports/08_part_b.json`)
- Dominant genus: *Streptococcus* 18/31, *Pseudomonas* 4 (C7, C25, C41, C45), *Haemophilus* 2, one each for *Gemella*, *Neisseria*, Enterobacterales, *Parvimonas*, *Enterococcus*, *Staphylococcus*, *Ottowia*.
- Mean share: *Streptococcus* 33.7%, *Pseudomonas* 10.4%, *Gemella* 9.9%, *Haemophilus* 7.6%, Enterobacterales 4.7%, *Neisseria* 4.5%, *Granulicatella* 3.3%, *Veillonella* 2.7%, Other 23.1%.
- Concordance at ≥ 1%: 26/45, 57.8% (95% CI 43.3–71.0); heavy growth 8/10, 80.0% (49.0–94.3); scanty 1/7, 14.3% (2.6–51.3); February 19/30, 63.3% (45.5–78.1); July 7/15, 46.7% (24.8–69.9).

**Decisions:** a first draft sorted samples by the largest *displayed* segment, so the pooled "Other" ranked as dominant in 8 samples and *Streptococcus* dominance was under-counted (14 instead of 18). Fixed: the dominant genus is taken from the full profile. Figure 2 shows per-sample profiles under the laboratory's de-identified codes, with no clinical information.

---

## Step 9 — Part C tables and pre-specified tests (2026-10-23) → `src/09_part_c_tables.py`

**Method:** master table of the 18 clinical patients (clinical + step-6 resistance + step-2 sequencing). Resistance burden assessable only with ≥ 3 drugs tested. Shannon rarefied to 3,000 reads as in step 4. Two exploratory tests pre-specified in the paper framing: (1) burden by malignancy, Mann–Whitney; (2) any extended-spectrum cephalosporin non-susceptibility by malignancy, Fisher's exact. Sensitivity analysis for (1) excludes clinical 3 and 4 (merged antibiogram record).

**Results** (`results/table4_clinical.csv`, `results/table5_amr_microbiome.csv`, `reports/09_part_c.json`)
- 18 patients (10 malignant, 8 non-malignant); 16 with susceptibility results; burden assessable in 15 (clinical 3 excluded: 1 drug tested).
- Test 1: median burden 0.00 in both groups (malignant n = 9, 5 with zero; non-malignant n = 6, 4 with zero); U = 29.5, p = 0.79, rank-biserial r = −0.09. Sensitivity: p = 0.39.
- Test 2: 1/9 vs 1/7, p = 1.0. 2 events in total; one rests only on an uncertain isolate, one is in a merged-record patient.
- Descriptive only: Shannon median 1.6 malignant vs 2.0 non-malignant; non-oral genus ≥ 10% of reads in 2/10 malignant (C7 *Pseudomonas*, C18 *Enterococcus*) vs 0/8 non-malignant; MDR (identified organism) 1/9 vs 0/7.
- Missing data (Table 4): smoking not recorded for 6/18, tobacco chewing 14/18, alcohol 8/18, dysplasia 11/18, lesion site 8/18.

**Decisions:** both pre-specified tests reported as specified; no further tests run. The diversity and non-oral patterns are reported descriptively as hypotheses for a larger study. No confounder adjustment (data too incomplete).

**Also in this step:** scripts 07 and 08 now write PDFs without a creation timestamp, so re-running them no longer changes the PDF files.

---

## Step 10 — Resistance within the lesion community (2026-11-04) → `src/10_resistance_in_community.py`

**Why:** a novelty check found one earlier study (Zeng et al. 2022, China) that cultured, tested susceptibility and sequenced the same oral cancer lesions, but analysed the two separately. Linking each resistant isolate to its abundance in the same lesion's sequencing is what our paired design adds.

**Method:** identified isolates with susceptibility results and a usable sequencing sample (30 isolates, 24 lesions). Resistant = non-susceptible to ≥ 1 agent after removing expected resistance. Abundance = the genus's % of bacterial reads in that lesion; detected = ≥ 1% (step-5 rule); dominant = largest genus. One exploratory Mann–Whitney test with rank-biserial r. Sensitivity: Enterobacterales pooled; isolates with < 3 agents tested excluded (step-9 rule).

**Results** (`results/table6_resistance_in_community.csv`, `reports/10_resistance_in_community.json`)
- Resistant isolates (n = 9): median 0.0% of reads (IQR 0.0–1.4); 3 detected at ≥ 1%, 5 not detected, 1 dominant.
- Fully susceptible isolates (n = 21): median 25.1% (0.0–38.1); 13 detected, 5 not detected, 10 dominant.
- Mann–Whitney p = 0.069, r = 0.42. Excluding < 3 agents tested: 0/8 resistant vs 10/20 susceptible dominant, p = 0.022, r = 0.56. Enterobacterales pooled: p = 0.22.
- Of the 9 lesions with cultured resistance, the resistant genera were < 1% of reads in 6 and undetected in 5.

**Decisions:** reported as exploratory and descriptive, with all three analyses, because the result depends on 9 isolates and on how Enterobacterales are counted. A first draft counted lesions without any resistance in the "0% of reads" total (20 of 24); corrected to the 9 lesions that grew a resistant isolate.

