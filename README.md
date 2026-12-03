# EGFR Bioactivity & Drug-Likeness Screening (`CHEMBL203`)

Reproducible cheminformatics and statistical screening pipeline for human Epidermal Growth Factor Receptor (**EGFR**, ChEMBL ID: `CHEMBL203`) $\text{IC}_{50}$ bioactivity records using **SQLite**, **SQL**, **RDKit**, **Python**, and **SciPy**.

## Research Questions
1. Do potent EGFR compounds (**Active**, $\text{pIC}_{50} \ge 6.0$) differ from weak compounds (**Inactive**, $\text{pIC}_{50} \le 5.0$) in Molecular Weight (**MW**) or lipophilicity (**LogP**)?
2. How do Active and Inactive EGFR compounds compare against **Lipinski's Rule of Five** ($\le 1$ violation across $\text{MW} \le 500$, $\text{LogP} \le 5$, $\text{HBD} \le 5$, $\text{HBA} \le 10$)?

## Key Results
- **Dataset Cleaning:** From `26,600` raw ChEMBL rows (`14,776` unique molecules), filtering to exact (`=`) nanomolar (`nM`) $\text{IC}_{50}$ measurements with positive values and valid SMILES yields **`10,834` unique molecules**:
  - **Active** ($\text{pIC}_{50} \ge 6.0$): `8,029` (`74.1%`, mean $\text{pIC}_{50} = 7.51$)
  - **Intermediate** ($5.0 < \text{pIC}_{50} < 6.0$): `1,867` (`17.2%`, mean $\text{pIC}_{50} = 5.49$)
  - **Inactive** ($\text{pIC}_{50} \le 5.0$): `938` (`8.7%`, mean $\text{pIC}_{50} = 4.44$)
- **Mann-Whitney U Test (Active vs. Inactive):**
  - **MW:** Active median `499.62` vs. Inactive median `368.43` ($U = 5{,}834{,}750.0$, $p = 1.9063 \times 10^{-167}$)
  - **LogP:** Active median `4.65` vs. Inactive median `3.81` ($U = 5{,}103{,}773.0$, $p = 3.6459 \times 10^{-71}$)
- **Chi-Square Test (Lipinski Compliance, $\le 1$ violation):** Active `67.4%` (`5,411 / 8,029`) vs. Inactive `89.3%` (`838 / 938`), $\chi^2 = 190.46$, $\text{dof} = 1$, $p = 2.5275 \times 10^{-43}$.

## Setup & Execution

### 1. Create Environment
```bash
conda env create -f environment.yml
conda activate egfr-screening