# EGFR Bioactivity & Drug-Likeness Screening Pipeline

A reproducible cheminformatics and baseline machine-learning project that analyzes public **human EGFR (ChEMBL target ID: `CHEMBL203`) IC₅₀ bioactivity data**. The notebook combines data provenance checks, SQLite-based cleaning, RDKit molecular descriptors, statistical testing, visualization, and two baseline regression models for predicting pIC₅₀.

> **Current scope:** This is an exploratory baseline using four physicochemical descriptors (MW, LogP, HBD, HBA). The reported Random Forest test \(R^2\) is 0.228. This is a modest baseline, not a validated potency-prediction system or a model of EGFR binding.

## 1. Research context

EGFR (Epidermal Growth Factor Receptor) is a receptor tyrosine kinase involved in cell-growth signaling and is an established oncology drug target.

This project asks:

1. Do potent EGFR compounds differ from weak compounds in molecular weight (MW) and calculated lipophilicity (LogP)?
2. How do Active and Inactive compounds compare in Lipinski Rule-of-Five compliance?
3. How much of the variation in EGFR pIC₅₀ can be explained by four basic physicochemical descriptors?
4. Does a shallow Random Forest provide a stronger baseline than Linear Regression?

## 2. Dataset

- **Source:** ChEMBL downloaded bioactivity export.
- **Target:** Human EGFR.
- **Target ChEMBL ID:** `CHEMBL203`.
- **Activity endpoint:** `IC50`.
- **Input format:** Semicolon-delimited CSV (`;`).
- **Raw export size recorded in the notebook:** 26,600 rows and 49 columns.
- **Selected fields:** Molecule ChEMBL ID, SMILES, Standard Type, Standard Relation, Standard Value, Standard Units, Assay ChEMBL ID, and Document ChEMBL ID.

The notebook reports 26,600 loaded activity rows across 14,776 unique molecules.

## 3. Workflow

```text
ChEMBL EGFR IC50 CSV export
            |
            v
Select and normalize source columns
            |
            v
Archive raw CSV + SQLite raw_activities table
            |
            v
Write metadata and SHA-256 checksum
            |
            v
Verify archived data integrity
            |
            v
SQLite filtering and molecule-level aggregation
            |
            v
Calculate pIC50 and assign activity classes
            |
            v
RDKit SMILES parsing and descriptor calculation
            |
            v
Lipinski violation count and compliance flag
            |
            +----------------------------+
            |                            |
            v                            v
Statistical tests                 Baseline regression models
            |                            |
            v                            v
Exploratory plots                 Cross-validation and test metrics
            |                            |
            +-------------+--------------+
                          v
                  Interpretation
```

## 4. Data cleaning and pIC₅₀ calculation

The notebook preserves a standardized raw-data archive and performs filtering and aggregation in SQLite.

### Filtering criteria

Only records satisfying all of the following are retained:

- `standard_relation = '='` (exact measurements)
- `standard_units = 'nM'`
- `standard_value` is present, numeric, and greater than zero
- `canonical_smiles` is present and non-empty

The pIC₅₀ conversion is:

\[
pIC_{50} = 9 - \log_{10}(IC_{50}\text{ in nM})
\]

Multiple eligible measurements are aggregated by `molecule_chembl_id`. The notebook stores the mean pIC₅₀ and number of measurements per molecule (`n_measurements`).

### Activity classes

| Class | pIC₅₀ threshold | Approximate IC₅₀ range |
|---|---:|---:|
| Active | ≥ 6.0 | ≤ 1,000 nM |
| Intermediate | > 5.0 and < 6.0 | Between 1,000 and 10,000 nM |
| Inactive | ≤ 5.0 | ≥ 10,000 nM |

These are operational thresholds used in this project, not universal definitions of activity.

### Cleaned dataset summary

The notebook's SQL summary reports:

| Activity class | Molecules | Share | Mean pIC₅₀ |
|---|---:|---:|---:|
| Active | 8,029 | 74.1% | 7.51 |
| Intermediate | 1,867 | 17.2% | 5.49 |
| Inactive | 938 | 8.7% | 4.44 |
| **Total** | **10,834** | **100%** | — |

## 5. RDKit descriptors and Lipinski Rule of Five

RDKit parses each canonical SMILES and calculates four descriptors:

| Descriptor | RDKit function | Lipinski guideline |
|---|---|---:|
| Molecular weight (MW) | `Descriptors.MolWt` | ≤ 500 Da |
| Calculated LogP | `Crippen.MolLogP` | ≤ 5 |
| Hydrogen-bond donors (HBD) | `Lipinski.NumHDonors` | ≤ 5 |
| Hydrogen-bond acceptors (HBA) | `Lipinski.NumHAcceptors` | ≤ 10 |

The notebook counts the number of thresholds exceeded:

- `lipinski_violations`: integer from 0 to 4.
- `lipinski_compliant`: `True` when there are 0 or 1 violations.

All 10,834 cleaned molecules were successfully parsed in the recorded notebook run; no invalid SMILES were dropped at this stage.

### Recorded descriptor summary

| Descriptor | Mean | Median |
|---|---:|---:|
| MW | 480.67 | 480.37 |
| LogP | 4.58 | 4.53 |
| HBD | 2.20 | 2.00 |
| HBA | 7.05 | 7.00 |

Lipinski compliance in the notebook output:

| Activity class | Compliant compounds | Compliance |
|---|---:|---:|
| Active | 5,411 / 8,029 | 67.4% |
| Intermediate | 1,544 / 1,867 | 82.7% |
| Inactive | 838 / 938 | 89.3% |

Lipinski compliance is a broad oral drug-likeness guideline. It is not a direct measure of potency, safety, clinical success, or approval.

## 6. Statistical analysis

### Mann–Whitney U test: Active vs. Inactive

A two-sided Mann–Whitney U test compares the MW and LogP distributions of Active and Inactive compounds. The notebook reports U statistics, p-values, rank-biserial correlations, and group medians.

| Descriptor | Active median | Inactive median | p-value | Rank-biserial r |
|---|---:|---:|---:|---:|
| MW | 499.62 | 368.43 | 1.9063 × 10⁻¹⁶⁷ | -0.549 |
| LogP | 4.65 | 3.81 | 3.6459 × 10⁻⁷¹ | -0.355 |

Both comparisons are statistically significant at the notebook's 0.05 threshold. The negative rank-biserial values reflect the ordering of the groups in the calculation; the medians show that Active compounds have higher MW and LogP in this dataset.

### Chi-square test: Lipinski compliance vs. activity

The notebook tests the association between Active/Inactive class and Lipinski compliance.

| Activity class | Not compliant | Compliant |
|---|---:|---:|
| Active | 2,618 | 5,411 |
| Inactive | 100 | 838 |

- Chi-square statistic: **190.46**
- Degrees of freedom: **1**
- p-value: **2.5275 × 10⁻⁴³**
- Cramér's V: **0.146**

This indicates a statistically significant association in this dataset. The effect size should also be considered; statistical significance alone does not imply a strong relationship or causation.

## 7. Baseline machine-learning models

The notebook adds a simple regression baseline to assess whether broad physicochemical properties contain signal for EGFR pIC₅₀.

### Prediction task

- **Target (`y`):** Continuous `pIC50`.
- **Features (`X`):** `MW`, `LogP`, `HBD`, and `HBA`.
- **Split:** 80% training and 20% held-out test data.
- **Random state:** 42.
- **Cross-validation:** 5-fold shuffled `KFold` on the training data.

The regression dataset uses all activity classes (Active, Intermediate, and Inactive).

### Models

1. **Linear Regression:** `StandardScaler` and `LinearRegression` combined in a scikit-learn pipeline.
2. **Random Forest Regressor:** 150 trees, `max_depth=6`, `min_samples_leaf=10`, `random_state=42`.

### Recorded model performance

| Metric | Linear Regression | Random Forest |
|---|---:|---:|
| 5-fold CV R² (mean ± SD) | 0.106 ± 0.011 | 0.245 ± 0.009 |
| Held-out test R² | 0.104 | 0.228 |
| Test RMSE | 1.307 | 1.213 |
| Test MAE | 1.043 | 0.950 |

The Random Forest performs better than Linear Regression on the reported metrics. Its held-out test R² of 0.228 means it explains about 22.8% of the test-set variance in pIC₅₀ under this split and feature set. The result is a modest baseline, not evidence of strong predictive performance.

### Feature weights and importance

The notebook reports the following standardized Linear Regression coefficients and Random Forest impurity-based feature importances:

| Feature | Linear Regression coefficient | Random Forest importance |
|---|---:|---:|
| HBA | 0.298 | 0.150 |
| LogP | 0.292 | 0.203 |
| HBD | 0.130 | 0.130 |
| MW | -0.072 | 0.517 |

These values describe model-specific associations and importance within this fitted baseline. They do not establish that a descriptor causes higher EGFR potency.

### Model interpretation

- Random Forest outperforms Linear Regression on the notebook's cross-validation and held-out test metrics.
- The four descriptors capture broad physicochemical properties, not detailed molecular structure or target-specific binding interactions.
- The notebook's actual-versus-predicted trend indicates that both models tend to predict toward the middle of the pIC₅₀ range, underestimating some high-potency compounds and overestimating some low-potency compounds.
- The Random Forest relies most on MW according to its impurity-based feature importance, while HBA and LogP have the largest reported Linear Regression coefficients.

## 8. Visualizations

The notebook creates:

- pIC₅₀ distribution with Active and Inactive cutoff lines.
- MW by activity class with the 500 Da guideline.
- LogP by activity class with the LogP = 5 guideline.
- Lipinski violation counts by activity class.
- Actual vs. predicted pIC₅₀ rolling trends for both regression models.
- MAE and RMSE comparison between the models.

## 9. Repository structure

The notebook expects a local ChEMBL CSV export and uses a `data/` directory for generated artifacts. A suggested repository layout is:

```text
egfr-bioactivity-screening/
│
├── README.md
├── EGFR_Bioactivity_Drug_Likeness_Screening.ipynb
├── sql/
│   ├── sql01_clean_activities.sql       # optional if SQL is kept in notebook
│   └── sql02_summary_metrics.sql        # optional if SQL is kept in notebook
│
└── data/
    ├── raw_activities.csv
    ├── raw_activities.meta.json
    ├── chembl.db
    └── compounds_with_descriptors.csv
```

The notebook currently executes its SQL cleaning and summary queries from Python strings. It also contains local Windows-specific paths for the project directory, source CSV, and SQL directory. Update these paths to match your own computer before running the notebook. The SQL directory paths are checked in a cell, but the cleaning and summary SQL shown in the notebook are executed from in-notebook strings.

Do not commit large raw datasets or database files to GitHub unless you intend to distribute them and have checked the applicable data terms. Consider documenting how to obtain the ChEMBL export instead.

## 10. Installation

The notebook's package-install cell uses:

```bash
pip install rdkit chembl_webresource_client pandas scipy scikit-learn matplotlib seaborn
```

The workflow also uses Python's built-in `sqlite3`, plus `datetime`, `hashlib`, `json`, `math`, `pathlib`, and `platform`.

Jupyter Notebook or JupyterLab is needed to run the `.ipynb` file. The analysis uses the downloaded CSV export; a live ChEMBL API request is not required by the data-loading cells shown in this notebook.

## 11. How to run

1. Download the ChEMBL activity export for target `CHEMBL203` and endpoint `IC50`.
2. Place the CSV on your computer.
3. Open the notebook in Jupyter Notebook or JupyterLab.
4. Update the Windows-specific project and `SOURCE_CSV` paths to your local paths.
5. Confirm that the source CSV is semicolon-delimited, as expected by `pd.read_csv(..., sep=";")`.
6. Run notebook cells in order.
7. Confirm that the raw-data SHA-256 check passes.
8. Review the cleaned molecule counts, descriptor summary, statistical results, model metrics, and plots.

## 12. Data integrity and reproducibility

The notebook:

- Saves a standardized copy of the source records to `data/raw_activities.csv`.
- Stores the raw records in the `raw_activities` table in `data/chembl.db`.
- Writes `data/raw_activities.meta.json` with target ID, source path, timestamp, record counts, unique molecule count, and SHA-256 hash.
- Verifies the archived CSV hash before cleaning.
- Stores molecule-level cleaned data in `clean_activities`.
- Stores descriptor-enriched data in the `descriptors` SQLite table.
- Exports descriptor-enriched records to `data/compounds_with_descriptors.csv`.

The checksum detects changes to the archived CSV relative to the recorded hash. It does not verify the experimental accuracy of the original bioactivity measurements.

## 13. Limitations and next steps

### Current limitations

- Only one target (EGFR) and one endpoint (IC₅₀) are analyzed.
- Only exact measurements in nM are retained.
- Averaging pIC₅₀ across records may hide assay-specific differences and experimental variability.
- Only four broad physicochemical descriptors are used in the baseline models.
- The notebook uses a random train/test split and random K-fold cross-validation, not a scaffold-based split. Similar chemical scaffolds may therefore occur in both training and test sets.
- The notebook does not show external validation or a separate applicability-domain analysis.
- Random Forest feature importance is not a causal explanation.
- Predictions should not be interpreted as experimental potency measurements.

### Potential future improvements

These are proposed extensions, not completed parts of the current notebook:

1. Add RDKit Morgan fingerprints or other structure-based representations.
2. Use scaffold-aware train/test splitting to evaluate generalization to new chemical scaffolds.
3. Compare regression models with simple baselines and tune hyperparameters without using the held-out test set for model selection.
4. Evaluate uncertainty and applicability domain.
5. Investigate assay/document effects and replicate variability before molecule-level aggregation.
6. Perform external validation on a separately sourced dataset where endpoint and assay comparability can be justified.

## 14. Responsible interpretation

This project is a computational analysis of public bioactivity records. It is intended for educational, exploratory, and hypothesis-generating use. It does not demonstrate clinical efficacy, safety, or experimental EGFR inhibition and should not replace laboratory validation.

## Acknowledgements

- **ChEMBL** — public bioactivity data resource.
- **RDKit** — cheminformatics and molecular descriptor calculations.
- **pandas, SQLite, SciPy, scikit-learn, and Matplotlib** — data processing, statistical analysis, modeling, and visualization.

---

If you use or adapt this workflow, cite the relevant ChEMBL resource and the software used in your analysis.
