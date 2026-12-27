# Deprivation–Brain–Disease and Genetic Analyses

**Preprint:** Ebneabbasi A, Warrier V, Montagnese M, Romero Garcia R, Bethlehem RAI, Rittman T. *Mapping the Health Burden of Neighbourhood Deprivation: Neurobiological Evidence Across the Life Span.* medRxiv (2026). [https://doi.org/10.64898/2026.08.29.26361714](https://doi.org/10.64898/2026.08.29.26361714) · [Preprint page](https://www.medrxiv.org/content/10.64898/2026.08.29.26361714v1) · [PDF](https://www.medrxiv.org/content/10.64898/2026.08.29.26361714v1.full.pdf)

<p>
  <a href="#system-requirements"><img src="https://img.shields.io/badge/System%20requirements-0969da?style=for-the-badge" alt="System requirements"></a>
  <a href="#installation-guide"><img src="https://img.shields.io/badge/Installation%20guide-8250df?style=for-the-badge" alt="Installation guide"></a>
  <a href="#data-availability"><img src="https://img.shields.io/badge/Data%20availability-1a7f37?style=for-the-badge" alt="Data availability"></a>
  <a href="#data-processing-and-provenance"><img src="https://img.shields.io/badge/Data%20processing%20and%20provenance-bf8700?style=for-the-badge" alt="Data processing and provenance"></a>
  <a href="#instructions-for-use"><img src="https://img.shields.io/badge/Instructions%20for%20use-cf222e?style=for-the-badge" alt="Instructions for use"></a>
  <a href="#reproduction-instructions"><img src="https://img.shields.io/badge/Reproduction%20instructions-0e8a7d?style=for-the-badge" alt="Reproduction instructions"></a>
  <a href="#citation"><img src="https://img.shields.io/badge/Citation-6e7781?style=for-the-badge" alt="Citation"></a>
  <a href="#license"><img src="https://img.shields.io/badge/License-24292f?style=for-the-badge" alt="License"></a>
</p>

---

## Overview

This repository contains code for analysing relationships between neighbourhood deprivation, brain phenotypes, and disease risk across three cohorts spanning the life span:

| Cohort | Sample | Age range |
|:---|:---|:---|
| HEALthy Brain and Child Development (HBCD) Study | n ~ 1000 | 0–4 weeks postnatal |
| Adolescent Brain Cognitive Development (ABCD) Study | n ~ 10,000 | 9–18 years |
| UK Biobank (UKB) | ~500,000 adults | 44–87 years |

The repository includes two main components:

1. **Deprivation–brain–disease analysis** in ABCD and UKB: mediation and total-effect models (`dep.py`), and the script that runs all of them (`run_dep.sh`)
2. **Genetic analysis** using KING and GENESIS (R and shell scripts)

---

## System requirements

These represent the tested configurations and are not strict requirements; other operating systems or software versions may also be compatible but have not been systematically tested.

### Operating systems

| Operating system | Version | Used for |
|:---|:---|:---|
| Linux (HPC cluster, SLURM workload manager) | Rocky Linux 8 | Genetic analysis |
| macOS | 26.6.2 | Deprivation–brain–disease analysis |

### Software dependencies and versions

| Software | Version | Used for |
|:---|:---|:---|
| Python | 3.11 | Mediation and total-effect analyses |
| statsmodels | 0.14.4 | Regression models (also needs NumPy and pandas) |
| Bash | 3.2 or later | `run_dep.sh` |
| R | 4.3.2 | Genetic analysis |
| SNPRelate | 1.34.1 | GDS conversion and LD pruning |
| KING | 2.3.2 | Pairwise relatedness (up to third degree) |
| GENESIS | 2.30.0 | Ancestry PCs, kinship, linear mixed models |
| PC-AiR | 0.8.0 | Ancestry principal components accounting for relatedness |
| PC-Relate | 1.0.0 | Ancestry-adjusted GRM |

> [!NOTE]
> PC-AiR and PC-Relate are run through the GENESIS package (`pcair()` and `pcrelate()`).

### Non-standard hardware

None required.

---

## Installation guide

### Instructions

```bash
git clone https://github.com/amir-ebneabbasi/Deprivation-Brain-Health.git
cd Deprivation-Brain-Health
pip install numpy pandas statsmodels==0.14.4
```

### Typical install time

> [!TIP]
> Installation typically takes about 10 minutes on a normal desktop computer with internet access (Python packages ~1–2 min, KING under 1 min, R/Bioconductor packages ~5–10 min). Only the Python packages are needed for the deprivation–brain–disease analysis.

---

## Data availability

> [!IMPORTANT]
> Participant-level data are controlled-access and cannot be redistributed by the authors. This repository therefore contains code only.

- **ABCD and HBCD:** available to eligible researchers through the [NIH Brain Development Cohorts Data Hub](https://www.nbdc-datahub.org/), subject to approval of a Data Use Certification and completion of the required training.
- **UK Biobank:** available to eligible researchers through the [UK Biobank access process](https://www.ukbiobank.ac.uk/use-our-data/apply-for-access/).

---

## Data processing and provenance

- **HBCD:** imaging and genetic data were processed by the HBCD Study, and preprocessed data were downloaded for the present analyses.
- **UKB genetic data:** processed by the UK Biobank team.
- **ABCD and UKB imaging:** processed using FreeSurfer (v6.0.1) workflows, as described at:
  - ABCD: [ucam-department-of-psychiatry/ABCD](https://github.com/ucam-department-of-psychiatry/ABCD)
  - UKB: [ucam-department-of-psychiatry/UKB](https://github.com/ucam-department-of-psychiatry/UKB)
- **ABCD genetic quality control:** followed the pipeline at [vwarrier/ABCD_geneticQC](https://github.com/vwarrier/ABCD_geneticQC).

---

## Instructions for use

This section explains how to run the software on your own data. The repository has two components: the [deprivation–brain–disease analysis](#deprivationbraindisease-analysis) and the [genetic analysis](#genetic-analysis). To repeat the analyses of the study, see [Reproduction instructions](#reproduction-instructions).

### Deprivation–brain–disease analysis

`dep.py` runs one type of analysis on one cohort at a time. The disease outcome is always binary.

| `--analysis` | Question |
|:---|:---|
| `mediation` | Does a regional brain phenotype mediate the association between deprivation and disease? |
| `total` | Is deprivation associated with disease, and how much does this change after adding extra covariates (for example lifestyle, or income and education)? |

#### Models

```text
# mediation
Brain phenotype (Mediator) ~ Deprivation (X) + Covariates                     # OLS
Disease (Y, 0/1)           ~ Deprivation (X) + Brain phenotype + Covariates   # logistic regression

# total
Disease (Y, 0/1)           ~ Deprivation (X) + Covariates                     # logistic regression
```

| Quantity | Analysis | Definition |
|:---|:---|:---|
| `a` | mediation | Coefficient of X in the mediator model |
| `b` | mediation | Coefficient of the mediator in the outcome model (log-odds) |
| `direct` | mediation | Coefficient of X in the outcome model, adjusted for the mediator (log-odds) |
| `indirect` | mediation | `a × b` |
| `total` | total | Coefficient of X in the outcome model without the mediator (log-odds) |
| `OR` | total | Odds ratio, `exp(total)` |

Standard errors are clustered by family when `--cluster-col` is given (used for ABCD).

#### Extra covariates and attenuation

With `--extra-covariates` (`total` only), `dep.py` fits the base model, then adds each extra covariate on its own, and then all of them together. All these models use the same participants (complete data on every covariate), so their estimates can be compared. Attenuation is the percentage change in the fitted coefficient of X:

```text
attenuation = 100 × (base − adjusted) / base
```

A positive value means that the association became weaker after adjustment.

#### Input files

Both files are given relative to `--data-dir`.

**1. Model list** (`--info-file`): one row per model.

| Column | Content |
|:---|:---|
| `X` | Name of the deprivation column in the data file |
| `Mediator` | Name of the brain-phenotype column in the data file (`mediation` only) |
| `Y` | Name of the binary disease column in the data file |

Example (illustrative names):

```csv
X,Mediator,Y
deprivation,brain_region_1,F32
deprivation,brain_region_2,G30
```

**2. Analysis data** (`--data-file`): one row per participant. All model variables must be numeric.

| Column(s) | Description |
|:---|:---|
| X, Mediator and Y columns | As named in the model list. Y is 1 = case, 0 = no diagnosis |
| Covariates | As named in `--covariates` and `--extra-covariates` |
| Diagnosis columns | Used to define controls, coded 0/1. ABCD: every column with `ksads` in its name. UKB: every ICD-10 column named `F##` or `G##` (for example `F32`, `G30`) |
| Family ID | As named in `--cluster-col` (optional) |

#### Cases and controls

- **Cases:** participants with `Y == 1` and a non-missing X.
- **Controls** (`--control-group`):
  - `no_disease` (default): participants with `0` in **every** diagnosis column. This control pool is shared across all models.
  - `not_y`: participants with `Y == 0`, whatever their other diagnoses.
- Participants with missing data on any variable of the model are removed. `N`, `N_CASES` and the number of controls are counted after this step.
- A model is not fitted (`error = too_few_cases`) unless it has more than `--min-cases` cases.

#### Monte Carlo procedure

Each model is fitted once. Confidence intervals and p-values then come from `--n-draws` simulated values:

1. `a` is drawn from a normal distribution with the estimate and standard error of the mediator model.
2. `b` and `direct` are drawn together from a bivariate normal distribution, with the estimates and covariance of the outcome model.
3. `indirect` is `a × b` in each draw.
4. In the `total` analysis, `total` is drawn from a normal distribution with its estimate and standard error.

For each quantity, the script reports the mean of the draws, a 95% percentile confidence interval, and a two-sided p-value. When extra covariates are used, the `total` output has no confidence intervals or odds ratios.

```text
p = min(1, 2 × (min(n_positive, n_negative) + 1) / (n_positive + n_negative + 1))
```

With 100,000 draws, the smallest possible p-value is about 0.00002.

#### Command-line options

| Option | Required | Description |
|:---|:---|:---|
| `--analysis` | yes | `mediation` or `total` |
| `--dataset` | yes | `abcd` or `ukb` (sets how diagnosis columns are found) |
| `--data-dir` | yes | Folder that contains the input files |
| `--info-file` | yes | Model list, relative to `--data-dir` |
| `--data-file` | yes | Analysis data, relative to `--data-dir` |
| `--output-file` | yes | Path of the results file (**not** relative to `--data-dir`) |
| `--covariates` | yes | Covariates in every model, separated by spaces |
| `--extra-covariates` | no | Extra covariates for the attenuation analysis (`total` only) |
| `--control-group` | no | `no_disease` (default) or `not_y` |
| `--cluster-col` | no | Family ID column for clustered standard errors |
| `--n-draws` | yes | Number of Monte Carlo draws per model |
| `--min-cases` | yes | A model needs more cases than this number |
| `--seed` | yes | Random seed (model *i* uses `seed + i`, starting from 0) |

#### Example

```bash
python dep.py \
  --analysis mediation \
  --dataset ukb \
  --data-dir path/to/project \
  --info-file info/mediation_50_imd.csv \
  --data-file data/Data_UKB_Imaging_Post_ComBat.csv \
  --output-file path/to/project/results/mc_mediation_ukb.csv \
  --covariates PC1 PC2 PC3 PC4 PC5 PC6 PC7 PC8 PC9 PC10 sex age age2 sex_age age2_sex SurfaceHoles eTIV income education \
  --n-draws 100000 \
  --min-cases 50 \
  --seed 1
```

#### Output

One CSV file with one row per model.

| Analysis | Columns |
|:---|:---|
| `mediation` | `X, Mediator, Y, a, b, direct, indirect`, then `*_ci_low`, `*_ci_high` and `*_p` for each of the four, then `N, N_CASES, N_CONTROLS, error` |
| `total` | `X, Y, total, total_ci_low, total_ci_high, total_p, OR, OR_ci_low, OR_ci_high, N, N_CASES, N_CONTROL, error` |
| `total` with extra covariates | `X, Y, total, total_p`, then `total_after_<covariate>`, `total_after_<covariate>_p` and `attenuation_after_<covariate>` for each extra covariate and for `all_extras`, then `N, N_CASES, N_CONTROL, error` |

`error` is empty when the model ran without problems.

> [!NOTE]
> Benjamini–Hochberg FDR correction is not applied by this script. Apply it to the results afterwards.

### Genetic analysis

The goal of this pipeline is to obtain ancestry principal components (PCs) and a genetic relationship matrix (GRM) to be used as covariates in downstream analyses.

<p>
  <img src="genetic_pipeline.svg" width="900" alt="Genetic analysis pipeline: plink_to_gds.R, ld_pruning.R, king.sh, king_to_matrix.R, pc_air.R, pc_relate.R, genesis.R">
</p>

Run the scripts in the order shown, from the folder containing your merged autosomal PLINK files, after adjusting the input and output paths in each script to match your data.

```bash
Rscript plink_to_gds.R
Rscript ld_pruning.R
bash king.sh
Rscript king_to_matrix.R
Rscript pc_air.R
Rscript pc_relate.R
Rscript genesis.R
```

#### `plink_to_gds.R`

Converts merged autosomal PLINK files (`BED/BIM/FAM`) to GDS format using `SNPRelate`.

**Output:** `genotype_autosomes.gds`

#### `ld_pruning.R`

Performs linkage disequilibrium (LD) pruning of the autosomal genotype data using `SNPRelate`. Correlation-based pruning is applied to reduce redundancy among highly correlated genetic variants.

The resulting independent SNP set is used for downstream PC-AiR and PC-Relate analyses.

**Output:** `pruned_snps.txt`

#### `king.sh`

Runs KING to estimate pairwise genetic relatedness up to third-degree relatives.

**Output:** `eur_king.kin0`

#### `king_to_matrix.R`

Converts KING relatedness estimates into a kinship matrix compatible with `GENESIS`.

**Output:** `eur_kinship_matrix.rds`

#### `pc_air.R`

Runs PC-AiR using LD-pruned SNPs and KING relatedness estimates to obtain ancestry principal components while accounting for related individuals.

**Output:** `pc.rds`

#### `pc_relate.R`

Runs PC-Relate using ancestry PCs and unrelated reference samples to estimate ancestry-adjusted genetic relatedness and construct a sparse genetic relationship matrix (GRM).

**Outputs:** `pcrelate.rds` and `pcrelate_sparse.rds`

#### `genesis.R`

Fits a linear mixed model using the PC-Relate GRM

**Outputs:** `kinship-adjusted estimates`

---

## Reproduction instructions

`run_dep.sh` runs all deprivation–brain–disease analyses with the settings of the study. It needs access to the cohort data (see [Data availability](#data-availability)).

### 1. Prepare the files

The brain measures in the `*_ComBat.csv` files are already harmonised with ComBat; this step is not part of `dep.py`. Place the files in one project folder:

```text
project/
├── data/
│   ├── Data_ABCD_ComBat.csv                 # ABCD
│   ├── Data_UKB_Imaging_Post_ComBat.csv     # UKB, mediation
│   └── Data_UKB.csv                         # UKB, total effects
├── info/
│   ├── mediation_abcd_50.csv                # model lists
│   ├── mediation_abcd_50_total.csv
│   ├── mediation_50_imd.csv
│   └── mediation_50_imd_total.csv
└── results/                                 # created by the script
```

### 2. Set the paths

At the top of `run_dep.sh`, set `SCRIPT_PATH` (location of `dep.py`) and `BASE_DIR` (the project folder).

### 3. Run

```bash
bash run_dep.sh
```

| Run | Analysis | Extra covariates | Output in `results/` |
|:---|:---|:---|:---|
| 1 | ABCD mediation | – | `mc_mediation_abcd.csv` |
| 2 | ABCD total effect | – | `mc_total_abcd.csv` |
| 3 | UKB mediation | – | `mc_mediation_ukb.csv` |
| 4 | UKB total effect | – | `mc_total_ukb.csv` |
| 5 | UKB total effect | Lifestyle | `mc_total_extra_ukb.csv` |
| 6 | ABCD total effect | Income and education | `mc_total_extra_abcd.csv` |
| 7 | UKB total effect | Income and education | `mc_total_extra_ukb_ses.csv` |

> [!IMPORTANT]
> A run is skipped if its output file already exists and is not empty. After changing the data or the settings, delete the old output file first.

### Settings

All runs use 100,000 draws, more than 50 cases, seed 1, and controls with no diagnosis (`no_disease`). ABCD standard errors are clustered by `family_id`.

| Covariates | Mediation | Total effect |
|:---|:---|:---|
| `PC1` … `PC10` (ancestry principal components) | ABCD, UKB | ABCD, UKB |
| `sex`, `age`, `age2`, `sex_age`, `age2_sex` | ABCD, UKB | ABCD, UKB |
| `SurfaceHoles` (FreeSurfer surface quality), `eTIV` (intracranial volume) | ABCD, UKB | – |
| `FD`, `FD_max` (head motion) | ABCD | – |
| `income`, `education` | ABCD, UKB | Extra covariates (runs 6 and 7) |
| `diet`, `sun`, `activity`, `sedentary`, `social`, `sleep`, `smoking`, `alcohol` (lifestyle) | – | Extra covariates (run 5) |

### Run time

All seven runs took about 20 seconds on simulated data (4,000 ABCD and 35,000 UKB participants, one brain region, two and three diseases). Run time increases with the number of participants and models.

---

## Citation

If you use this code, please cite:

```bibtex
@article{ebneabbasi2026deprivation,
  title   = {Mapping the Health Burden of Neighbourhood Deprivation: Neurobiological Evidence Across the Life Span},
  author  = {Ebneabbasi, Amir and Warrier, Varun and Montagnese, Marcella and Romero Garcia, Rafael and Bethlehem, Richard A.I. and Rittman, Timothy},
  journal = {medRxiv},
  year    = {2026},
  doi     = {10.64898/2026.08.29.26361714}
}
```

---

## License

This repository is released under the MIT License.
