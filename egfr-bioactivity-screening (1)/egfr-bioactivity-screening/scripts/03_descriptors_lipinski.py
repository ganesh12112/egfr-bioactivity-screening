"""Step 3: Compute RDKit descriptors, Lipinski compliance, and export result tables."""

import argparse
import sqlite3
from pathlib import Path

import pandas as pd
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Lipinski


def calc_descriptors(smiles: str) -> pd.Series:
    mol = Chem.MolFromSmiles(smiles) if isinstance(smiles, str) else None
    if mol is None:
        return pd.Series({"MW": None, "LogP": None, "HBD": None, "HBA": None})
    return pd.Series(
        {
            "MW": Descriptors.MolWt(mol),
            "LogP": Crippen.MolLogP(mol),
            "HBD": Lipinski.NumHDonors(mol),
            "HBA": Lipinski.NumHAcceptors(mol),
        }
    )


def main(data_dir: Path, tables_dir: Path) -> None:
    tables_dir.mkdir(parents=True, exist_ok=True)
    db_path = data_dir / "chembl.db"
    out_csv = data_dir / "compounds_with_descriptors.csv"

    with sqlite3.connect(db_path) as conn:
        df = pd.read_sql("SELECT * FROM clean_activities", conn)

    n_before = len(df)
    desc_df = df["canonical_smiles"].apply(calc_descriptors)
    df = pd.concat([df, desc_df], axis=1).dropna(subset=["MW"]).reset_index(drop=True)
    n_dropped = n_before - len(df)

    df["lipinski_violations"] = (
        (df["MW"] > 500).astype(int)
        + (df["LogP"] > 5).astype(int)
        + (df["HBD"] > 5).astype(int)
        + (df["HBA"] > 10).astype(int)
    )
    df["lipinski_compliant"] = df["lipinski_violations"] <= 1

    with sqlite3.connect(db_path) as conn:
        df.to_sql("descriptors", conn, if_exists="replace", index=False)

    df.to_csv(out_csv, index=False)

    median_by_class = df.groupby("activity_class")[["MW", "LogP", "HBD", "HBA"]].median().round(2)
    compliance_by_class = (
        df.groupby("activity_class")
        .agg(
            n_compounds=("molecule_chembl_id", "count"),
            mean_violations=("lipinski_violations", lambda s: round(s.mean(), 2)),
            compliant_n=("lipinski_compliant", "sum"),
            compliant_pct=("lipinski_compliant", lambda s: round(s.mean() * 100, 1)),
        )
    )
    violation_counts = pd.crosstab(df["activity_class"], df["lipinski_violations"])
    violation_pct = (
        pd.crosstab(df["activity_class"], df["lipinski_violations"], normalize="index") * 100
    ).round(1)

    median_by_class.to_csv(tables_dir / "median_descriptors_by_class.csv")
    compliance_by_class.to_csv(tables_dir / "lipinski_compliance_summary.csv")
    violation_counts.to_csv(tables_dir / "lipinski_violation_counts.csv")
    violation_pct.to_csv(tables_dir / "lipinski_violation_pct.csv")

    print(f"Valid RDKit molecules: {len(df)} (dropped invalid SMILES: {n_dropped})")
    print("\n=== MEDIAN DESCRIPTORS BY ACTIVITY CLASS ===")
    print(median_by_class.to_string())
    print("\n=== LIPINSKI COMPLIANCE SUMMARY BY CLASS ===")
    print(compliance_by_class.to_string())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Compute RDKit descriptors and Lipinski flags.")
    parser.add_argument("--data-dir", type=Path, default=Path("data"), help="Project data directory.")
    parser.add_argument("--tables-dir", type=Path, default=Path("results/tables"), help="Output tables directory.")
    args = parser.parse_args()
    main(args.data_dir, args.tables_dir)