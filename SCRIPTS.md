# What each file does, and what it means for the research

This is a plain-language guide to every script and configuration file in the repository. For *when* each step was run and how its results changed over time, see [LOG.md](LOG.md). All numbers below are aggregate; patient-level files stay in `data/` on your own machine.

---

## The big picture

The study has three raw ingredients that were never designed to be analysed together:

1. **A clinical spreadsheet** for 18 patients: who they are, their habits, their lesion and its histopathology, and what grew in culture.
2. **An antibiogram spreadsheet** for 60 patients: for each bacterium grown from a lesion swab, which antibiotics it resisted.
3. **39 Nanopore sequencing reports** (`C1`–`C45`): the full list of bacteria found by DNA sequencing in each lesion sample.

Plus a fourth, borrowed ingredient: **a report on 176 healthy Indian volunteers** from the University of Zurich, used as background.

The scripts turn these into clean, linked, checked tables, so that the paper's three parts can be built on them:

| Paper part | Question | Main scripts it relies on |
|---|---|---|
| **A** (n = 60) | Which bacteria grow on the lesions, and which antibiotics still work? | 01, 06, 07 |
| **B** (n = 31) | What does sequencing show, and does it agree with culture? | 02, 03, 04, 05, 08 |
| **C** (n = 18) | Do resistance or community features differ between malignant and non-malignant lesions? | 09, using 02, 04, 06, 08 via `linkage.py` |

### How the files flow

```
clinical_18_patients.xlsx ─────────────────────────────┐
                                                        ▼
antibiogram_60_patients.xlsx ─► 01 ─► isolates / long table ─► 06 ─► MDR, resistance burden
                                          │                         ▲
                                          │                   expected_resistance.csv
                                          ▼
sequencing C*.html ─► 02 ─► bacterial profiles ─► 05 ─► culture vs sequencing agreement
                                   │
healthy report.html ─► 03 ─────────┴──────────► 04 ─► lesion vs healthy diversity

linkage.py ─ used by 05 and 06 to know which antibiogram record, clinical record and
             sequencing sample belong to the same patient
```

Run order: `01 → 02 → 03 → 04 → 05 → 06 → 07 → 08 → 09`. Each script reads only files produced by earlier ones, plus the raw data and `config/`.

---

## `src/linkage.py` — matching the same patient across three spreadsheets

### The problem it solves
Each data source numbers patients on its own. If they lined up, antibiogram #7, clinical #7 and sequencing sample C7 would be the same person. They don't, and joining them on the number alone would silently pair patients with someone else's bacteria. Every linked result (all of Part C, and the culture-vs-sequencing check) would be wrong without anyone noticing.

### What we found, and what the file encodes
- **Sequencing `C<n>` is clinical record *n*** for patients 1–18. Proven by three samples with unmistakable organisms:
  - C4 is 31% *Neisseria*, and clinical #4 grew *Neisseria*.
  - C7 is 99% *Pseudomonas*, and clinical #7 grew *Pseudomonas*.
  - C14 is 29% *Parvimonas* (an anaerobe), and clinical #14 grew *Parvimonas micra*.
- **Antibiogram record 3 contains two patients merged into one** (clinical 3 and 4). Because of that, every later antibiogram record is shifted by one: **clinical patient *n* is antibiogram record *n* − 1** for patients 5–18. Checked patient by patient on age, sex and organisms.
- **Antibiogram record 18** (a female patient with an unidentified non-fermenting Gram-negative bacillus) matches no clinical or sequencing record.
- **From 19 onwards**, sequencing `C<n>` and antibiogram record *n* line up directly.

### The two functions
- `antibiogram_for_sample(n)`: given sequencing sample C*n*, returns its antibiogram record.
- `sample_for_antibiogram_record(record, genus)`: the reverse. It also splits the merged record 3 by organism: its *Streptococcus* goes to clinical patient 3 (who grew *S. mitis*), everything else to clinical patient 4.

### What it means for the research
This file is what makes Part C possible at all. It also has to be described in the paper's methods, because the linkage was **reconstructed by us** rather than supplied by the lab. That's a limitation, but a transparent one: the evidence for every rule is recorded above and in the LOG.

---

## `config/` — the reference tables the scripts use

These contain **no patient data**, only reference knowledge and naming rules, so they are safe in the repository.

### `config/drug_classes.csv` — what each antibiogram column is
The antibiogram sheet has 44 drug columns, with repeats and misspellings. This table maps each column header to:
- a **clean drug name**: "Imepenem" and "lmipenem" both become *Imipenem*; "Augmentin" and "A/clav" both become *Amoxicillin-clavulanate*.
- its **drug class** (e.g. carbapenems, aminoglycosides).
- whether it **counts toward resistance**. Three columns don't:
  - **Tax OP** is the *optochin* disc, a test that identifies *Streptococcus pneumoniae*. It isn't a treatment.
  - **Hi** is the high-level gentamicin (HLG) screen for *Enterococcus*. It's a special synergy test, reported separately.
  - **G** is unlabelled. It only ever appears on Enterobacterales isolates and every result is S, so leaving it out can't change any finding.

*Why it matters:* without this, the same drug would be counted twice or under two names, and identification tests would be mistaken for antibiotic resistance.

### `config/organism_names.csv` — what each organism spelling means
The sheets spell the same organism many ways: "PS. Aerugonisa", "Ps. Aerugonisa", "PS.aeruginosa"; "Nisseria"; "Strep para sanguinus". Each row is a search pattern and the clean organism it means, with its genus, Gram stain, and group:
- **Oral commensal:** normal mouth bacteria such as *Streptococcus mitis/oralis* and *Neisseria*.
- **Non-oral:** organisms not normally resident in the mouth, such as *Pseudomonas*, *Klebsiella*, *Enterobacter* and *Staphylococcus aureus*.
- **Fungus:** *Candida*, yeast.

It also recognises notes written in the organism column: "No AST" (no susceptibility test done), "no growth", and "D ZONE – positive" (see script 01).

*Why it matters:* the organism counts in Part A depend on this, and so does matching culture to sequencing in Part B.

### `config/expected_resistance.csv` — natural (intrinsic) resistance
Some bacteria resist certain antibiotics **naturally**. For example, *Pseudomonas aeruginosa* is always resistant to ampicillin, and *Enterobacter* always resists amoxicillin-clavulanate. Counting these as "resistance" would inflate every figure and wrongly label ordinary bacteria as multidrug-resistant.

This table lists every natural-resistance pair relevant to our drugs, taken from the official **EUCAST Expected Resistant Phenotypes v1.2 (January 2023)**, with the EUCAST rule number on each row. Some rows apply to groups rather than single species:
- all Enterobacterales are naturally resistant to penicillin, glycopeptides, macrolides, lincosamides and linezolid
- all Gram-positive bacteria are naturally resistant to aztreonam

*Why it matters:* this is what makes our MDR figures comparable with other published studies. The international MDR definition (Magiorakos et al. 2012) requires natural resistance to be excluded.

---

## `src/01_clean_antibiogram.py` — turning the antibiogram sheet into usable data

### What the raw sheet looks like
The antibiogram spreadsheet was laid out for people reading it, not for analysis:
- **Each bacterium takes two rows.** The first row holds the **zone diameters**: in disc-diffusion testing, an antibiotic disc is placed on a plate of bacteria and the clear ring around it is measured in mm, where a bigger ring means the drug works better. The second row holds the lab's verdict for each drug: **S** (susceptible, the drug works) or **R** (resistant).
- The **column headers repeat 8 times** down the sheet.
- **Different panels of drugs sit side by side.** Labs test different drug sets on different bacteria (one for Gram-negatives, one for *Pseudomonas*, one for streptococci, and so on), so the same drug appears in two or three columns.
- Some rows **mix zone sizes and verdicts**.
- There are stray values (`*`, a backtick, `--`, `MS`, a lower-case `s`) and one zone of 250 mm, which is physically impossible.

### What the script does, step by step
1. **Walks down the sheet patient by patient.** A new patient starts wherever the first column holds a record number.
2. **Recognises each bacterium** from the organism columns, using `organism_names.csv`.
3. **Reads each cell by its type:** numbers are zone sizes and text is a verdict. That handles rows mixing both, which a simpler row-by-row reader got wrong in an early draft.
4. **Cleans the verdicts:**
   - `s` → S
   - `MS` ("moderately sensitive") → I (intermediate)
   - `*S` → S, flagged
   - `*`, backtick, `--` and `NLF` → no result
5. **Rejects impossible zones** (anything outside 6–60 mm).
6. **Handles special notes:**
   - "D ZONE – positive" means a *Staphylococcus* has **inducible clindamycin resistance**: it looks susceptible on the plate but switches resistance on during treatment. The script records clindamycin as R for that isolate, which is how labs are meant to report it.
   - "No AST" and "no growth" are recorded on the isolate or patient, not counted as bacteria.
7. **Merges duplicate drug columns,** so each isolate has one result per drug. If the two columns disagree (it happened twice), the result is recorded as R and flagged. That's the conservative choice.
8. **Flags unlabelled isolates:** a block of results with no organism name above it, which happened 5 times. These are kept but marked.

### What it produces
- `data/processed/antibiogram_long.csv`: one row per isolate × drug, the standard "long" format for analysis.
- `data/processed/isolates.csv`: one row per isolate (organism, Gram stain, group, flags).
- `data/processed/patients_antibiogram.csv`: one row per antibiogram record (age, sex).
- `reports/01_antibiogram_qc.json`: the counts below.

### Key results
| | |
|---|---|
| Antibiogram records | 60 (15 missing age, 4 missing sex, 1 "no growth") |
| Isolates | 92: 88 bacterial, 4 fungal |
| Bacterial isolates with susceptibility results | 76 |
| Results counted toward resistance | 573, of which 79 R (13.8%) and 1 I |
| Most common organisms | *S. mitis/oralis* 21, *P. aeruginosa* 15, viridans streptococci 6, *Enterobacter* 5 |

**Reconciliation check:** the sheet holds 649 raw S/R entries. All are accounted for, to within one: 604 kept, 38 merged duplicate-panel columns, and 6 repeated entries for the same isolate and column.

### What it means for the research
This is the foundation of **Part A**. Every resistance figure in the paper traces back to this table. The cleaning decisions (MS = intermediate, conflicts resolved to R, D-test handling) must be stated in the methods. One more point belongs there: the lab's S/R verdicts are used **as reported**, because we don't know whether the lab followed CLSI or EUCAST rules, or which disc strengths it used.

---

## `src/02_extract_sequencing.py` — reading the 39 sequencing reports

### What the raw reports are
Each `C<n>.html` is an interactive web report from Oxford Nanopore's **wf-metagenomics** workflow. Inside are a table of how many reads (DNA fragments) were sequenced, the bacteria found at each taxonomic level from phylum down to species, and diversity scores.

### What the script does
1. **Extracts, for each report:** the run date, barcode, total reads, diversity scores, and the full genus and species tables.
2. **Keeps bacteria only.** Each table row records its lineage, so human reads, viral reads and unclassified reads are dropped. The percentages are then recalculated over bacterial reads only (`genus_bacterial`). Non-bacterial reads turned out to be negligible: 641 of about 1.86 million.
3. **Records the workflow settings printed in each report.** All 39 are identical:
   - classifier **Kraken2**
   - database **Standard-8**, a general genome database rather than a 16S-specific one
   - **no read-length filter, no read-quality filter, no human-read removal**
4. **Quality control:** a sample **fails** if fewer than 3,000 reads are assigned to a bacterial genus. 3,000 is the depth the healthy cohort was cut to, so every usable sample can be compared fairly.
5. **Flags low-input samples:** passed, but fewer than 10,000 reads.
6. **Detects duplicate files:** identical genus table and read count.

### What it produces
- `data/processed/sequencing_samples.json`: every sample's profile and QC status.
- `reports/02_sequencing_qc.json`: the counts below.

### Key results
| Run | Reports | Usable | Failed | Duplicate |
|---|---|---|---|---|
| February 2026 (C1–C18) | 18 | 18 | 0 | 0 |
| July 2026 | 21 | 13 | 7 (C19, C21, C22, C31, C32, C42, C44) | 1 (C28 is a copy of C25) |
| **Total** | **39** | **31** | **7** | **1** |

Low-input but usable: C8, C12, C24, C30.

### What it means for the research
This is the foundation of **Part B**, and it exposed three facts the paper must state:
1. **Genus level only.** A general genome database can't reliably tell oral species apart. That's why reports showed implausible species such as *Neisseria gonorrhoeae* or *Salmonella* in a mouth. Genus names are trustworthy; species names are not.
2. **No documented negative controls.** Labs normally sequence a blank sample alongside real ones, to spot contamination from reagents. None was supplied, so contamination in low-input samples can't be ruled out.
3. **The two runs differ in quality, and the clinical patients are all in the better one.** All 18 clinical patients are in the February run. The July run produced all 7 failures. Any comparison between those groups is partly a comparison between runs, which is why February is treated as the main analysis.

---

## `src/03_extract_healthy_cohort.py` — rebuilding the healthy reference group

### The problem it solves
We wanted to compare lesions with healthy mouths, using the University of Zurich analysis of 176 healthy Indian volunteers. Only the HTML report was available, not the underlying data table.

### What the script does
The report's interactive charts store their data inside the page. The script extracts it from:
- **Genus composition bar charts:** for every one of the 176 people, the share of each of the **top 40 genera** plus "other". These values are already cut to 3,000 reads per sample.
- **Diversity scatter plots:** each person's richness, Shannon and inverse Simpson scores at ASV, genus and species level.

It checks that every person's composition adds up to 100%, which it does for all 176.

### What it produces
- `data/processed/healthy_cohort.json`
- `reports/03_healthy_qc.json`: 176/176 samples recovered for both composition and diversity.

### What it means for the research
It made a healthy comparison possible without the raw data. The limits matter, though:
- only the top 40 genera are available
- the cohort was sequenced on a different platform (Illumina, V3–V4 region), with a different reference database whose genus names carry suffixes like `Klebsiella_724518`
- its "healthy" profile is unusual: about 10% *Staphylococcus* and 8% *Acinetobacter* on average

So this cohort serves as **context**, not a proper control group. Because the data comes from your mouthwash study, the paper also needs to credit it.

---

## `src/04_lesion_vs_healthy.py` — comparing lesion and healthy diversity

### Key terms
- **Diversity** describes how many kinds of bacteria are present and how evenly they're spread.
  - **Richness** is simply the number of different genera.
  - **Shannon diversity** also accounts for evenness: a sample with 20 genera where one makes up 95% scores lower than one with 20 evenly mixed genera.
- **Rarefaction:** diversity depends on how many reads you sequence, since more reads find more rare genera. Lesion samples had 3,500–370,000 reads, healthy ones exactly 3,000. To compare fairly, each lesion sample is randomly cut down to 3,000 reads.

### What the script does
1. For each of the 31 usable lesion samples, draws 3,000 reads at random from its genus read counts, **without replacement** (the standard method). It repeats this 100 times and averages the diversity scores.
2. Because the result depends on the random draws, it repeats the whole comparison with **20 different random seeds** and reports the range of p-values. That way a borderline result can't be reported just because one draw happened to cross 0.05.
3. Compares lesions and healthy volunteers with a **Mann–Whitney U test**, a test that doesn't assume normally distributed data.
4. Compares the average share of key genera (*Pseudomonas*, *Klebsiella*, *Staphylococcus* and others) in each group.

### Key results
| Genus level | Lesions (n = 31), median | Healthy (n = 176), median | p (20 seeds) |
|---|---|---|---|
| Shannon diversity | 1.52 | 1.79 | 0.12 |
| Richness | 24.6 | 20.5 | 0.035–0.043 |

Healthy mouths in this cohort carry *Staphylococcus* (mean 9.9%), *Acinetobacter* (8.1%) and *Klebsiella* (6.2%), all higher than in the lesions. *Pseudomonas* is higher in lesions (10.4% vs 3.6%), driven by a few dominated samples.

### What it means for the research
- **Shannon diversity doesn't differ.**
- Lesions show slightly **more** genera, but richness is the measure most distorted by differences in platform and database, so this can't be read as biology.
- We **cannot** claim that lesions are "invaded by non-oral bacteria" compared with healthy mouths, because the healthy cohort carries those genera too.

So the healthy comparison belongs in the supplementary material, with caveats. An early version of this script sampled the wrong way (with replacement) and gave unstable p-values; the LOG records that correction.

---

## `src/05_culture_vs_sequencing.py` — does sequencing find what culture grew?

### Why this is one of the paper's strongest parts
Culture and sequencing are two different ways of looking at the same lesion:
- **Culture** grows the bacteria that thrive on lab plates, and lets the lab test them against antibiotics.
- **Sequencing** detects DNA from everything, including bacteria that won't grow on a plate, but can't test resistance.

How often the two agree on the same samples is a methods result in its own right, and few studies of oral lesions have it.

### What the script does
1. **Builds the list of cultured genera for each sample** from two sources:
   - the antibiogram isolates, mapped to samples with `linkage.py`
   - for C1–C18, the clinical sheet's culture notes, which also record **growth amount**: H = heavy, M/Mod = moderate, Sc = scanty

   Fungi are left out because 16S sequencing can't detect them, and so are unlabelled or unidentified isolates.
2. **Applies a fixed rule:** a cultured genus counts as **detected** if it makes up at least **1%** of the sample's bacterial reads. As a sensitivity check, it also reports results at 0.1% and 5%.
3. **Order-level matching for gut-type bacteria:** 16S often can't tell *Enterobacter*, *Klebsiella*, *E. coli* and their relatives apart, so a looser match at the level of their order (Enterobacterales) is reported alongside.
4. **Reverse check:** lists clinically notable genera making up at least 10% of a sample that culture **didn't** grow.
5. Summarises everything by threshold, run, growth amount and genus.

This replaced an earlier version in which the verdicts were judged by hand. The rule gives the same overall picture, but is reproducible and free of personal judgement.

### What it produces
- `data/derived/concordance_by_genus.csv`: one row per sample × cultured genus (local only).
- `reports/05_culture_vs_sequencing.json`

### Key results
| | Detected |
|---|---|
| All cultured genera, at ≥ 1% | 26 of 45 (58%); 62% at 0.1%, 51% at 5% |
| Heavy growth vs scanty growth | **8 of 10 vs 1 of 7** |
| *Streptococcus* / *Neisseria* | 16 of 17 / 4 of 5 |
| *Pseudomonas* | 3 of 9 |
| February run vs July run | 63% vs 47% |

Found by sequencing but not by culture (≥ 10% of reads): C18 *Enterococcus* 44%, C25 Enterobacteriaceae, C33 *Staphylococcus* 64%, C41 *Pseudomonas* 85%.

### What it means for the research
- **The heavy-vs-scanty result is the key validation.** If our patient matching were wrong, growth amount would have no relationship to detection. Instead, organisms the lab saw in abundance are almost always detected. That supports both the matching and the method.
- **Normal mouth bacteria agree well; *Pseudomonas* usually doesn't.** Possible explanations are a separate swab for culture and sequencing, culture picking up a minor population, or sample-labelling errors. This is a genuine discussion point for the paper.
- One inconsistency is logged as a data-quality note: C7's *Pseudomonas* was recorded as scanty growth but is 99% of reads, while C14's was heavy but is 0.01%. The labels may have been swapped.

---

## `src/06_amr_features.py` — resistance scores per isolate and patient

### Key terms
- **Non-susceptible (NS):** R or I, meaning the drug can't be relied on.
- **MDR (multidrug-resistant):** non-susceptible to at least one drug in **at least 3 different antibiotic categories**, under the international definition of Magiorakos et al. (2012). *S. aureus* that is resistant to cefoxitin is **MRSA** and counts as MDR automatically.
- **Resistance burden:** the share of tested drugs that failed, after natural resistance is removed. 0 means every drug worked; 0.4 means 40% failed.

### What the script does
1. **Removes natural resistance** using `expected_resistance.csv` (EUCAST), before anything is counted. Rules are matched by species, genus or group. Where only the genus is known (e.g. *Enterobacter* sp.), the rule for its reference group is applied. For *Enterococcus* of unknown species, only the rules common to both main species are applied.
2. **Groups drugs into categories,** mostly by class. Third- and fourth-generation cephalosporins are merged into "extended-spectrum cephalosporins", as in the MDR definition.
3. **For each isolate**, calculates:
   - drugs tested and drugs failed
   - resistance burden
   - categories tested and categories failed
   - the MDR flag: Yes / No / Not assessable. It's "not assessable" when fewer than 3 categories were tested, so MDR was impossible to show.
4. **Flags uncertain organisms:** unlabelled isolates and the one isolate labelled with two organisms. Natural-resistance rules can't be applied to them, so results are reported both with and without them.
5. **Quality check:** counts S results for drugs an organism should naturally resist. EUCAST says any such result is unexpected and suggests a lab or recording error.
6. **For each patient**, combines their isolates into: any MDR, overall resistance burden, highest burden, and any non-oral organism. Each patient is linked to their clinical record and sequencing sample through `linkage.py`.

### What it produces
- `data/processed/isolate_amr.csv` and `data/processed/patient_amr.csv` (local only).
- `reports/06_amr_features.json`

### Key results
| | |
|---|---|
| MDR, identified organisms | **4 of 66 (6.1%):** MRSA, methicillin-resistant coagulase-negative *Staphylococcus*, *E. coli*, *Morganella* |
| MDR, including uncertain isolates | 6 of 70 (8.6%) |
| Isolates where every drug worked | 48 of 76 |
| *P. aeruginosa* / oral streptococci MDR | 0 of 13 / 0 of 22 |
| **Extended-spectrum cephalosporins, Gram-negatives** | 40.8% non-susceptible |
| **Enterobacterales resistant to cefotaxime or ceftazidime** | **15 of 17**, while all 9 tested on cefepime were susceptible |
| Carbapenems, Gram-negatives | 0% (64 of 64 susceptible) |
| Aminoglycosides, Gram-negatives | 0% |
| Unexpected S results on natural-resistance pairs | 9 |
| Clinical patients with results / with certain MDR | 16 of 18 / 1 |

### What it means for the research
- **The headline Part A finding:** resistance to cefotaxime and ceftazidime is common among Enterobacterales on these lesions, while cefepime, carbapenems and aminoglycosides still work. Clinically, ceftriaxone-type antibiotics would often fail against these organisms around surgery. The pattern fits AmpC or ESBL enzymes, but confirming which needs dedicated lab tests the data doesn't include.
- **MDR is rare**, and the organisms people worry about most in this setting (*Pseudomonas*, oral streptococci) weren't MDR.
- **For Part C,** only 1 of the 16 linked patients has a certain MDR isolate, so MDR can't be compared between malignant and non-malignant lesions. Part C uses resistance burden and cephalosporin resistance instead.
- **The 9 unexpected results** (e.g. results for Gram-negative drugs on *Streptococcus* rows, vancomycin on a *Pseudomonas* row) suggest some results were entered against the wrong isolate. They go in the paper's data-quality appendix.

---

## `src/07_part_a_tables.py` — Part A results: organism table, antibiogram, heatmap

This is the first script that produces **paper results** rather than preparing data. It builds Part A's two tables and its figure.

### What it does
1. **Table 1 — organisms isolated.** Every bacterial isolate from the 60 antibiogram records, grouped clinically: Enterobacterales, *Pseudomonas*, *Acinetobacter*, other Gram-negatives, staphylococci, enterococci, oral streptococci, anaerobes, and "organism not assignable" (unlabelled, two-organism label, placeholder). For each organism it gives the number of isolates, % of all 88 bacterial isolates, number of patients, and how many have susceptibility results.
2. **Table 2 — the antibiogram.** For each organism group × drug: isolates tested, number non-susceptible, % non-susceptible. It uses the same rules as step 6:
   - natural (expected) resistance is excluded using EUCAST v1.2
   - the lab's calls are used as reported
   - isolates with uncertain identity are left out
3. **Figure 1 — antibiogram heatmap.** Darker blue means a higher % of isolates the drug failed against. Each cell shows the % (bold) and the number tested (n). To stay readable and honest:
   - **Only groups with at least 5 tested isolates are drawn:** Enterobacterales (17), *Pseudomonas* (16), oral streptococci (28). The rest stay in Table 2, because a percentage from 1–4 isolates means little.
   - **Only drugs with at least 5 tested isolates in one of those groups get a column** (19 drugs).
   - Cells with fewer than 5 tested show only "n=…" in grey. **ER** (hatched) marks natural resistance, which isn't counted. White means not tested.
   - The colour scale is a single blue running from light to dark, so higher resistance always reads as darker, including in greyscale print.

### What it produces (all aggregate — safe to commit)
- `results/table1_organisms.csv`
- `results/table2_antibiogram.csv`
- `results/figure1_antibiogram.png` (300 dpi) and `.pdf` (vector, for the journal)
- `reports/07_part_a.json`

### Key results
| Drug | Enterobacterales (n=17) | *Pseudomonas* (n=16) |
|---|---|---|
| Cefotaxime | **81%** non-susceptible (13/16) | expected resistance |
| Ceftazidime | **88%** (15/17) | 6% (1/16) |
| Cefepime | 0% (0/9) | 0% (0/11) |
| Meropenem | 0% (0/14) | 0% (0/13) |
| Amikacin | 0% (0/17) | 0% (0/13) |
| Aztreonam | n=1 | 25% (3/12) |

Across all Gram-negative isolates, **0 of 128** aminoglycoside and carbapenem tests were non-susceptible.

### What it means for the research
- **This is Part A's headline:** among Enterobacterales on these lesions, third-generation cephalosporins (cefotaxime, ceftazidime) mostly fail. Cefepime, carbapenems and aminoglycosides still work.
- **The clinical message for antibiotic choice around biopsy or surgery:** a ceftriaxone-type cephalosporin would often fail against these organisms. The pattern (resistant to cefotaxime and ceftazidime, still susceptible to cefepime) is typical of AmpC enzymes, which *Enterobacter*, *Citrobacter*, *K. aerogenes* and *Morganella* carry naturally. ESBLs are the other possibility. The data has no confirmation tests, so the paper should describe the pattern, not name the enzyme.
- ***Pseudomonas* isolates were largely susceptible,** apart from aztreonam (25%).
- **The numbers are small:** standard guidance for a published antibiogram prefers at least 30 isolates per organism. The paper must call this a *pilot* antibiogram, and the n in each cell lets readers judge.

---

## `src/08_part_b_figures.py` — Part B results: lesion communities and culture–sequencing agreement

### What it does
1. **Figure 2 — what bacteria are in each lesion.** One bar per usable sample (31), each split into the share of its bacterial reads that belongs to each genus. The two sequencing runs are drawn as separate panels, so the run difference stays visible.
   - **The 8 genera with the highest average share get a colour;** everything else is grey "Other". More than 8 colours stop being distinguishable, especially for colour-blind readers. The 8 colours come from a palette validated for colour-blind safety.
   - **All Enterobacterales genera are merged into one colour,** because 16S sequencing can't reliably tell *E. coli*, *Klebsiella*, *Enterobacter*, *Salmonella* and their relatives apart.
   - **Samples are sorted by their dominant genus,** the single largest one. When that genus falls inside grey "Other", its name and share are written in italics inside the grey segment. That way a sample dominated by an uncoloured genus (e.g. C33, 64% *Staphylococcus*) isn't hidden.
   - **Low-input samples** (under 10,000 reads) are marked with *.
2. **Table 3 — does sequencing find what culture grew?** This is the step-5 comparison, laid out for the manuscript, with a 95% confidence interval for every percentage (Wilson method, which suits small numbers). It's broken down by detection threshold, growth amount, sequencing run, and cultured genus.
3. **Figure 2 summary table** (`figure2_summary_by_run.csv`): the average share of each genus overall and per run. It's the figure's numbers in table form, which journals and colour-blind readers both need.

### What it produces
- `results/figure2_composition.png` / `.pdf`. This shows **one bar per sample**, under the lab's de-identified codes (C1, C2…), with no clinical information. It's standard in microbiome papers, but it is per-sample data.
- `results/figure2_summary_by_run.csv`, `results/table3_concordance.csv`, `reports/08_part_b.json`: all aggregate.

### Key results
- ***Streptococcus* is the dominant genus in 18 of 31 lesion samples.** Four samples are dominated by *Pseudomonas* (C7, C25, C41, C45). The rest are dominated by *Haemophilus* (2), and by *Gemella*, *Neisseria*, Enterobacterales, *Parvimonas*, *Enterococcus*, *Staphylococcus* or *Ottowia* (1 each).
- **Average share across samples:** *Streptococcus* 33.7%, *Pseudomonas* 10.4%, *Gemella* 9.9%, *Haemophilus* 7.6%, Enterobacterales 4.7%, *Neisseria* 4.5%.

| Culture–sequencing agreement (cultured genus at ≥ 1% of reads) | Detected | % (95% CI) |
|---|---|---|
| All cultured genera | 26/45 | 58% (43–71) |
| Heavy growth | 8/10 | 80% (49–94) |
| Scanty growth | 1/7 | 14% (3–51) |
| February run | 19/30 | 63% (46–78) |
| July run | 7/15 | 47% (25–70) |
| *Streptococcus* | 16/17 | 94% (73–99) |
| *Pseudomonas* | 3/9 | 33% (12–65) |

### What it means for the research
- **Most lesions are dominated by ordinary oral bacteria,** as expected. The interesting minority are the lesions taken over by a single non-oral organism: *Pseudomonas* in 4, Enterobacterales in C36. These are the samples to compare with their resistance results and diagnoses in Part C.
- **The confidence intervals are wide,** because the numbers are small. The paper should present detection rates as estimates. For example, the heavy-vs-scanty difference is large (80% vs 14%), but its intervals (49–94% vs 3–51%) show how imprecise each estimate is.
- **Some dominant genera are likely artefacts.** *Ottowia* (C23) is an environmental genus not expected in the mouth, possibly contamination, and C23 is in the lower-quality July run. The figure shows it openly rather than hiding it, and the paper's limitations already cover contamination.

---

## `src/09_part_c_tables.py` — Part C: the 18 clinical patients by lesion type

### What it does
1. **Builds a master table, one row per clinical patient** (local only, never committed). For each patient it combines:
   - **Clinical fields:** age, sex, systemic conditions, smoking, tobacco, alcohol, hygiene, lesion site, number of lesions, dysplasia, histopathology.
   - **Resistance, from step 6:** isolates tested, resistance burden, any cephalosporin resistance, any MDR isolate, any non-oral organism cultured.
   - **Sequencing, from step 2:** Shannon diversity rarefied to 3,000 reads as in step 4, the dominant genus, and whether a non-oral genus makes up at least 10% of reads.

   Patients are linked through `linkage.py`. Clinical patients 3 and 4, who share one merged antibiogram record, are split by organism.
2. **Table 4 — clinical characteristics,** malignant (10) vs non-malignant (8). Every variable shows "Not recorded" as its own row, so readers see how much is missing rather than having it silently dropped.
3. **Table 5 — resistance and community features by lesion type.** Counts come with 95% confidence intervals, and continuous measures as median [IQR] with the number of patients behind each.
4. **Runs the two pre-specified exploratory tests,** chosen in the paper framing *before* any patient-level results were seen:
   - **Test 1:** resistance burden, malignant vs non-malignant (Mann–Whitney U).
   - **Test 2:** any extended-spectrum cephalosporin resistance, malignant vs non-malignant (Fisher's exact).

   Both are reported whatever the result. Dropping or swapping a test after seeing the data would be cherry-picking. A **sensitivity analysis** repeats Test 1 without patients 3 and 4, whose results come from the merged record.

### Two rules worth knowing
- **Resistance burden needs at least 3 drugs tested.** Clinical patient 3 had one drug tested (teicoplanin, R, on *S. mitis*), which would give a burden of 100% from a single result. That isn't meaningful, so patient 3's burden is marked not assessable.
- **No adjustment for confounders.** Smoking is missing for 6 of 18 patients and tobacco chewing for 14, so adjusting for them isn't possible. This is stated, not hidden.

### What it produces
- `results/table4_clinical.csv`, `results/table5_amr_microbiome.csv`, `reports/09_part_c.json`: aggregate.
- `data/derived/part_c_master.csv`: per patient, local only.

### Key results
| Measure | Malignant (n=10) | Non-malignant (n=8) |
|---|---|---|
| With susceptibility results | 9 | 7 |
| Resistance burden, median | 0.00 (n=9) | 0.00 (n=6) |
| Any non-susceptible result | 4/9 | 3/7 |
| Any cephalosporin resistance | 1/9 | 1/7 |
| MDR isolate (identified) | 1/9 | 0/7 |
| Shannon diversity, median | 1.6 | 2.0 |
| Non-oral genus ≥ 10% of reads | 2/10 | 0/8 |

- **Test 1:** p = 0.79 (sensitivity without patients 3 and 4: p = 0.39).
- **Test 2:** p = 1.0, on only 2 events. One comes only from an uncertain isolate, and one is in a merged-record patient.

### What it means for the research
- **No difference in resistance between malignant and non-malignant lesions was detected.** With 15–16 patients this is what you'd expect whether or not a real difference exists. The paper must say "no difference detected", never "no difference".
- **Test 2 can't inform anything:** 2 events, both weakly supported. The paper reports it, as pre-specified, and explains why it's uninformative.
- **Two descriptive patterns, for a future, larger study, not as findings:**
  - malignant lesions had lower median diversity (1.6 vs 2.0)
  - the only two lesions where a non-oral genus took over at least 10% of reads were malignant (C7 *Pseudomonas*, C18 *Enterococcus*)

  Neither was pre-specified, so neither may be tested or claimed now. That's the honest framing.
- **New data-quality items:**
  - patient 1 is recorded as malignant (verrucous carcinoma), but their histopathology entry reads proliferative verrucous leukoplakia
  - patient 3's only result is teicoplanin R on *S. mitis*, which is very unusual

---

## `src/10_resistance_in_community.py` — where cultured resistance sits in the lesion community

### What it does
1. **Pairs each cultured isolate with the sequencing of the same lesion.** For every identified isolate with susceptibility results whose lesion also has usable sequencing (30 isolates from 24 lesions), it looks up how much of that lesion's sequencing reads belong to the isolate's genus.
2. **Splits the isolates into two groups:** resistant (non-susceptible to at least one agent, after removing expected resistance) and fully susceptible.
3. **Compares how abundant the two groups are in their lesions:** median share of reads, how many are detected by sequencing at ≥ 1% (the step-5 rule), how many are not detected at all, and how many are the lesion's dominant genus.
4. **Runs one exploratory Mann–Whitney test,** with its effect size, and two sensitivity analyses: Enterobacterales pooled (16S cannot separate them), and isolates with fewer than 3 agents tested excluded (the same rule as step 9).

### Why it matters for the paper
Culture tells you which organisms are resistant but not whether they are a large or a tiny part of the community. Sequencing tells you the community but not resistance. Only a study that does both on the same lesion can ask: **would a sequencing-only study have seen the resistant organisms?** This is the element that distinguishes the paper from the closest earlier study (Zeng et al. 2022), which did both but analysed them separately.

### What it produces
- `results/table6_resistance_in_community.csv`, `reports/10_resistance_in_community.json`: aggregate.
- `data/derived/resistance_in_community.csv`: one row per isolate, local only.

### Key results
| Isolates | n | Median % of reads (IQR) | Detected ≥ 1% | Not detected | Dominant genus of its lesion |
|---|---|---|---|---|---|
| Resistant to ≥ 1 agent | 9 | 0.0 (0.0–1.4) | 3 | 5 | 1 |
| Fully susceptible | 21 | 25.1 (0.0–38.1) | 13 | 5 | 10 |

- **Exploratory test:** p = 0.069, rank-biserial r = 0.42.
- **Excluding isolates with fewer than 3 agents tested:** 0 of 8 resistant isolates dominated their lesion, against 10 of 20 susceptible ones; p = 0.022, r = 0.56. The one excluded isolate is the teicoplanin-only *S. mitis* result already flagged as a data-quality issue.
- **Enterobacterales pooled:** p = 0.22. One resistant *Klebsiella* (7% of reads as a genus) sits in a lesion dominated by Enterobacterales as a whole.
- **In 6 of the 9 lesions with cultured resistance,** the resistant genera made up less than 1% of reads; in 5 they were not detected at all.

### What it means for the research
- **On these lesions, resistance is mostly carried by minor community members.** A study that only sequenced would have missed most of the resistance that culture found, and a study that only cultured could not tell that these organisms are minor.
- **The numbers are small** (9 resistant isolates) and the result depends on how Enterobacterales are counted, so the paper reports it as exploratory and descriptive, with all three analyses shown.

---

## `reports/` — what's safe to share

One JSON file per script, holding **only overall counts and summaries**: no ages, no record-level rows. They're committed to the repository so the results can be checked without the patient data. Every number in the LOG and in the paper framing doc can be traced to one of these files.

## `data/` — what never leaves your machine

| Folder | Contents | Made by |
|---|---|---|
| `data/raw/` | The original spreadsheets and HTML reports | You (copied in) |
| `data/processed/` | Clean tables per isolate, patient and sample | Scripts 01, 02, 03, 06 |

And one folder that **is** committed: `results/` holds the paper's tables and figures (script 07 onwards), which are aggregate only.
| `data/derived/` | Per-sample and per-isolate comparison tables | Scripts 05, 09, 10 |

All of `data/` is excluded from git by `.gitignore`.

---

## What is not built yet

Scripts 01–06 prepare and check the data; 07 builds Part A, 08 Part B, 09 Part C, and 10 links resistance to community abundance. Still to do:
- Assembling the tables and figures into the manuscript, and writing the methods and results text
