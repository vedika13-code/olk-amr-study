# OLK–AMR study

Antimicrobial resistance and microbial community disruption in oral leukoplakia (OLK) and oral cancer: an integrated culture and 16S sequencing study from India.

- **Part A (n = 60):** resistance landscape from culture antibiograms
- **Part B (n = 31):** lesion bacterial communities from Nanopore 16S sequencing, with a 176-person healthy Indian cohort as context
- **Part C (n = 18):** exploratory link to malignancy in patients with clinical, antibiogram and sequencing data

What has been done so far (for co-authors): [PROGRESS.md](PROGRESS.md). All results and findings in one place: [RESULTS.md](RESULTS.md).

Every step, with its inputs, decisions and results, is recorded in [LOG.md](LOG.md). What each script and config file does, and what it means for the research, is explained in [SCRIPTS.md](SCRIPTS.md).

## Data confidentiality

This repository holds **code, configuration and aggregate results only**. Patient-level data, raw reports and per-patient outputs live in `data/` on the analyst's machine and are excluded by `.gitignore`. Do not commit them.

## Layout

```
config/   drug → class map, organism name map, EUCAST expected resistance (no patient data)
src/      one script per pipeline step, run in order
reports/  aggregate QC / results per step (JSON, no patient-level rows)
results/  paper tables and figures (aggregate only)
data/     local only — raw/, processed/, derived/
```

## Expected local files

```
data/raw/antibiogram_60_patients.xlsx
data/raw/clinical_18_patients.xlsx
data/raw/sequencing/C<n>.html                    # Nanopore wf-metagenomics reports
data/raw/reference/healthy_oral_microbiome_india_report.html
# data/derived/ is written by the scripts (e.g. concordance_by_genus.csv)
```

## Run

```bash
pip install -r requirements.txt
python src/01_clean_antibiogram.py
python src/02_extract_sequencing.py
python src/03_extract_healthy_cohort.py
python src/04_lesion_vs_healthy.py
python src/05_culture_vs_sequencing.py
python src/06_amr_features.py
python src/07_part_a_tables.py
python src/08_part_b_figures.py
python src/09_part_c_tables.py
python src/10_resistance_in_community.py
```
