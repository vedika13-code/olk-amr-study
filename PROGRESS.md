# Progress so far

A summary of what has been done on the OLK–AMR study, for co-authors joining the project. It covers the work and methods; the findings, with every number, are in [RESULTS.md](RESULTS.md), and the full decision trail is in [LOG.md](LOG.md).

**Project:** antimicrobial resistance and the oral microbiome in oral leukoplakia (OLK) and oral cancer, in a cohort of Indian patients.
**Status:** analysis pipeline complete; manuscript Methods and Results drafted; open questions with the lab and supervisor.
**Last updated:** 2026-10-26

---

## 1. Study design settled

The study is organised into three parts:

| Part | Question | Data used |
|---|---|---|
| A | Which bacteria are on the lesions, and how resistant are they? | Culture and antibiotic-susceptibility testing |
| B | What does the full bacterial community look like, and how does it compare with healthy mouths? | Nanopore 16S sequencing, plus a healthy Indian reference cohort |
| C | Do resistance or community features differ between precancerous and malignant lesions? (exploratory) | All of the above, linked to clinical and biopsy records |

The approach for each part was written down before the analysis started, including the primary comparisons and how they would be tested.

## 2. Data prepared

- **Antibiogram:** the lab spreadsheet was parsed into a clean, standard format:
  - drug and organism names mapped to standard names (config files in `config/`)
  - duplicate test panels merged
  - non-standard entries resolved
  - conflicting results handled by a fixed rule
- **Sequencing reports:** bacterial read counts and run settings were extracted from each Nanopore report. Each sample went through quality control (minimum read depth, duplicate detection, low-depth flags).
- **Healthy reference cohort:** composition and diversity values were extracted from the cohort's report so it can serve as a baseline.
- **Record linkage:** the IDs used by the antibiogram, sequencing and clinical sheets were reconciled into one mapping (`src/linkage.py`). Mismatches were documented.

## 3. Analysis pipeline built

Nine Python scripts, run in order. Each one writes a QC/summary report to `reports/`.

| Step | Script | What it does |
|---|---|---|
| 01 | `01_clean_antibiogram.py` | Cleans and standardises the antibiogram |
| 02 | `02_extract_sequencing.py` | Extracts sequencing results and applies QC |
| 03 | `03_extract_healthy_cohort.py` | Extracts the healthy reference cohort |
| 04 | `04_lesion_vs_healthy.py` | Compares diversity at equal sequencing depth (repeated rarefaction) |
| 05 | `05_culture_vs_sequencing.py` | Compares what culture and sequencing each detect, using a fixed rule |
| 06 | `06_amr_features.py` | Classifies resistance: removes intrinsic resistance (EUCAST), flags multidrug resistance (Magiorakos criteria), scores resistance burden |
| 07 | `07_part_a_tables.py` | Part A tables and figure |
| 08 | `08_part_b_figures.py` | Part B figure and table |
| 09 | `09_part_c_tables.py` | Part C tables and pre-specified tests |

**Standards and methods used:**
- EUCAST Expected Resistant Phenotypes v1.2.
- Magiorakos et al. 2012 multidrug-resistance definitions.
- Kraken2 genus-level classification.
- Rarefaction without replacement, across multiple random seeds.
- Wilson confidence intervals.
- Mann–Whitney and Fisher's exact tests.

Libraries: pandas, NumPy, SciPy, matplotlib (`requirements.txt`).

## 4. Checks and corrections

- **Reproducibility:** outputs are deterministic. Sorting is fixed, PDF timestamps are removed, and random seeds are set, so rerunning gives identical files.
- **Robustness:** statistical results are checked across random seeds and, where relevant, re-run with a sensitivity analysis.
- **Errors fixed:** errors found during the work were fixed in the code, not by hand. Examples are dropped test results from mixed-format rows, unstable p-values from sampling with replacement, and miscounted drug totals.
- **Data-quality register:** a list of issues in the source data (likely data-entry errors, mismatched records, a duplicated report). Each one is recorded with how it was handled.
- **Number check:** every figure in the manuscript draft was checked against the pipeline's own reports.

## 5. Documentation

| File | Content |
|---|---|
| `README.md` | Project overview, layout and how to run the pipeline |
| `SCRIPTS.md` | Plain-language guide to every script and config file |
| `LOG.md` | Step-by-step record of every decision, revision and check |
| `RESULTS.md` | All results, findings, data-quality register and limitations |
| `results/` | Paper tables (CSV) and figures (PNG/PDF) |

## 6. Writing

- Paper framing and critical review of the study design: done.
- Full manuscript draft (title, abstract, Introduction, Methods, Results, Discussion, Conclusion, declarations, references): done. Details marked in [square brackets] (institution, dates, protocol, ethics, funding, authorship, software versions) await the supervisor and lab.

## 7. Data governance

Patient-level data never leaves the study team's machines. This repository holds code, configuration and aggregate outputs only; `data/` is excluded by `.gitignore`.

## 8. Where to start

1. Read [RESULTS.md](RESULTS.md) for the findings at a glance.
2. Skim [SCRIPTS.md](SCRIPTS.md) to see what each step does.
3. Use [LOG.md](LOG.md) when you want the reasoning behind a specific number.

Comments and questions on any decision are welcome; the data-quality register and limitations in RESULTS.md are where input is most needed.

## 9. Next steps

- [ ] Confirm flagged data-entry issues with the microbiology lab
- [ ] Confirm sequencing protocol details (kit, controls) and lab testing guidelines
- [x] Draft Introduction and Discussion
- [ ] Supervisor review, ethics and authorship confirmation
- [ ] Target journal selection and submission
