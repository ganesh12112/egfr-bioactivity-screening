# ```markdown

# \# EGFR Bioactivity \& Drug-Likeness Screening

# 

# An end-to-end, reproducible cheminformatics and statistical analysis pipeline evaluating physicochemical properties and Lipinski's Rule-of-Five compliance across small-molecule inhibitors of human \*\*Epidermal Growth Factor Receptor (EGFR, `CHEMBL203`)\*\*.

# 

# \---

# 

# \## 1. Biological Context \& Research Questions

# 

# \* \*\*Target:\*\* Human Epidermal Growth Factor Receptor (\*\*EGFR\*\*, ChEMBL ID: `CHEMBL203`), a receptor tyrosine kinase involved in cell proliferation signaling and frequently dysregulated in cancers such as non-small-cell lung cancer (NSCLC).

# \* \*\*Primary Question:\*\* Do potent EGFR inhibitors (\*\*Active\*\*, $\\text{pIC}\_{50} \\ge 6.0$) differ significantly from weak compounds (\*\*Inactive\*\*, $\\text{pIC}\_{50} \\le 5.0$) in Molecular Weight (\*\*MW\*\*) and lipophilicity (\*\*LogP\*\*)?

# \* \*\*Secondary Question:\*\* How does \*\*Lipinski's Rule-of-Five\*\* compliance ($\\le 1$ violation) compare across EGFR potency classes?

# 

# \---

# 

# \## 2. Dataset \& Pipeline Overview

# 

# \### Step 1: Data Extraction \& Integrity Provenance

# \* \*\*Source Data:\*\* Public ChEMBL bioactivity export for human EGFR (`CHEMBL203`, `IC50` endpoint), comprising \*\*26,600 raw records\*\* across \*\*14,776 unique molecules\*\*.

# \* \*\*Provenance Tracking:\*\* Saves an untouched raw archive (`data/raw\_activities.csv`), loads it into SQLite (`data/chembl.db`, table `raw\_activities`), and logs metadata alongside a \*\*SHA-256 checksum\*\* (`data/raw\_activities.meta.json`) to verify file integrity prior to downstream processing.

# 

# \### Step 2: SQL Standardization \& Potency Classification

# \* \*\*Filtering Rules:\*\* Retains only exact potency measurements (`standard\_relation = '='`) reported in nanomolar (`standard\_units = 'nM'`) with positive numeric values and valid SMILES strings.

# \* \*\*Potency Conversion \& Deduplication:\*\* Converts $\\text{IC}\_{50}$ (nM) to $\\text{pIC}\_{50}$ via $\\text{pIC}\_{50} = 9 - \\log\_{10}(\\text{IC}\_{50})$ and averages $\\text{pIC}\_{50}$ per unique `molecule\_chembl\_id`, yielding \*\*10,834 unique compounds\*\* in the `clean\_activities` table:

# &#x20; \* \*\*Active ($\\text{pIC}\_{50} \\ge 6.0$):\*\* 8,029 compounds (74.1%, mean $\\text{pIC}\_{50} = 7.51$)

# &#x20; \* \*\*Intermediate ($5.0 < \\text{pIC}\_{50} < 6.0$):\*\* 1,867 compounds (17.2%, mean $\\text{pIC}\_{50} = 5.49$)

# &#x20; \* \*\*Inactive ($\\text{pIC}\_{50} \\le 5.0$):\*\* 938 compounds (8.7%, mean $\\text{pIC}\_{50} = 4.44$)

# 

# \### Step 3: RDKit Descriptors \& Lipinski Rule-of-Five

# \* Computes four physicochemical descriptors from canonical SMILES using \*\*RDKit\*\*:

# &#x20; \* \*\*MW\*\* (`Descriptors.MolWt`, threshold $\\le 500\\text{ Da}$)

# &#x20; \* \*\*LogP\*\* (`Crippen.MolLogP`, threshold $\\le 5.0$)

# &#x20; \* \*\*HBD\*\* (`Lipinski.NumHDonors`, threshold $\\le 5$)

# &#x20; \* \*\*HBA\*\* (`Lipinski.NumHAcceptors`, threshold $\\le 10$)

# \* Records total violations (`0–4`) and flags compounds with $\\le 1$ violation as `lipinski\_compliant = True`, exporting results to `data/compounds\_with\_descriptors.csv` and the `descriptors` SQLite table.

# 

# \### Step 4: Statistical Testing \& Visualization

# \* \*\*Mann-Whitney U Tests (Two-Sided):\*\* Compares skewed `MW` and `LogP` distributions between Active ($n = 8,029$) and Inactive ($n = 938$) groups.

# \* \*\*Chi-Square Test of Independence:\*\* Evaluates the association between potency class (`Active` vs. `Inactive`) and Lipinski compliance.

# \* \*\*Summary Visuals:\*\* Generates a 2×2 panel displaying the $\\text{pIC}\_{50}$ distribution, `MW` and `LogP` boxplots against Lipinski cutoffs, and Lipinski violation counts by activity class.

# 

# \---

# 

# \## 3. Key Results

# 

# \### Median Descriptors \& Lipinski Compliance by Activity Class

# 

# | Activity Class | Compounds ($n$) | Median MW (Da) | Median LogP | Median HBD | Median HBA | Mean Violations | Lipinski Compliant ($\\le 1$ violation) |

# | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |

# | \*\*Active\*\* ($\\text{pIC}\_{50} \\ge 6.0$) | 8,029 | 499.62 | 4.65 | 2.0 | 7.0 | 0.95 | 67.4% (5,411) |

# | \*\*Intermediate\*\* ($5.0 < \\text{pIC}\_{50} < 6.0$) | 1,867 | 439.74 | 4.27 | 2.0 | 6.0 | 0.62 | 82.7% (1,544) |

# | \*\*Inactive\*\* ($\\text{pIC}\_{50} \\le 5.0$) | 938 | 368.43 | 3.81 | 2.0 | 5.0 | 0.41 | 89.3% (838) |

# 

# \### Hypothesis Test Summary (Active vs. Inactive)

# 

# | Comparison | Statistical Test | Test Statistic | $p$-value | Interpretation |

# | :--- | :--- | :---: | :---: | :--- |

# | \*\*Molecular Weight (MW)\*\* | Mann-Whitney U | $U = 5{,}834{,}750.0$ | $1.91 \\times 10^{-167}$ | Active EGFR inhibitors have significantly higher median MW (+131.19 Da). |

# | \*\*Lipophilicity (LogP)\*\* | Mann-Whitney U | $U = 5{,}103{,}773.0$ | $3.65 \\times 10^{-71}$ | Active EGFR inhibitors have significantly higher median LogP (+0.84 units). |

# | \*\*Lipinski Compliance\*\* | Chi-Square ($\\text{dof}=1$) | $\\chi^2 = 190.46$ | $2.53 \\times 10^{-43}$ | Active inhibitors show a lower compliance rate (67.4% vs. 89.3%), driven by higher MW and LogP. |

# 

# \---

# 

# \## 4. Repository Structure

# 

# ```text

# egfr-bioactivity-screening/

# ├── data/

# │   ├── raw\_activities.csv               # Standardized raw ChEMBL extract (untouched)

# │   ├── raw\_activities.meta.json         # Extraction metadata \& SHA-256 checksum

# │   ├── chembl.db                        # SQLite database (raw\_activities, clean\_activities, descriptors)

# │   └── compounds\_with\_descriptors.csv   # Final cleaned dataset with RDKit descriptors

# ├── notebooks/                           # Jupyter notebook implementing Steps 1–4

# ├── scripts/                             # Modular pipeline scripts

# └── README.md

# 

# ```

# 

# \---

# 

# \## 5. Setup \& Reproduction

# 

# \### Prerequisites

# 

# \* Python 3.9+

# \* Key dependencies: `rdkit`, `pandas`, `scipy`, `scikit-learn`, `matplotlib`, `seaborn`

# 

# \### Installation

# 

# ```bash

# pip install rdkit chembl\_webresource\_client pandas scipy scikit-learn matplotlib seaborn

# 

# ```

# 

# \### Running the Pipeline

# 

# 1\. Clone this repository:

# ```bash

# git clone \[https://github.com/ganesh12112/egfr-bioactivity-screening.git](https://github.com/ganesh12112/egfr-bioactivity-screening.git)

# cd egfr-bioactivity-screening

# 

# ```

# 

# 

# 2\. Update `SOURCE\_CSV` in Step 1 if re-running from a fresh ChEMBL `CHEMBL203` (`IC50`) semicolon-delimited export, or run Steps 2–4 directly against `data/raw\_activities.csv` and `data/chembl.db`.

# 3\. Launch Jupyter Notebook and execute cells sequentially from top to bottom.

# 

# \---

# 

# \## 6. Scope \& Limitations

# 

# \* \*\*Publication \& Assay Bias:\*\* ChEMBL literature data is heavily skewed toward potent analogs (`74.1%` Active vs. `8.7%` Inactive), reflecting medicinal chemistry SAR optimization rather than unbiased chemical library screening.

# \* \*\*Assay Heterogeneity:\*\* Records are aggregated across multiple biochemical and cellular `IC50` assays without separating wild-type EGFR from clinically relevant mutants (e.g., L858R, T790M).

# \* \*\*Lipinski Context:\*\* Lipinski's Rule-of-Five is a heuristic for passive oral absorption, not a measure of target potency or clinical safety; many approved kinase inhibitors fall near or slightly above the 500 Da threshold.

# 

# 

# 

# ```

# 

# ```

