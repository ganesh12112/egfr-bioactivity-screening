"""Step 1: Load downloaded ChEMBL EGFR IC50 export, archive raw copy, and log provenance."""

import argparse
import datetime
import hashlib
import json
import sqlite3
from pathlib import Path

import pandas as pd

TARGET_ID = "CHEMBL203"
KEEP_COLS = [
    "Molecule ChEMBL ID",
    "Smiles",
    "Standard Type",
    "Standard Relation",
    "Standard Value",
    "Standard Units",
    "Assay ChEMBL ID",
    "Document ChEMBL ID",
]


def main(input_csv: Path, data_dir: Path) -> None:
    data_dir.mkdir(parents=True, exist_ok=True)
    db_path = data_dir / "chembl.db"
    raw_csv_path = data_dir / "raw_activities.csv"
    meta_path = data_dir / "raw_activities.meta.json"

    df_full = pd.read_csv(input_csv, sep=";", low_memory=False)
    df = df_full[KEEP_COLS].rename(
        columns={
            "Molecule ChEMBL ID": "molecule_chembl_id",
            "Smiles": "canonical_smiles",
            "Standard Type": "standard_type",
            "Standard Relation": "standard_relation",
            "Standard Value": "standard_value",
            "Standard Units": "standard_units",
            "Assay ChEMBL ID": "assay_chembl_id",
            "Document ChEMBL ID": "document_chembl_id",
        }
    )

    df["standard_relation"] = df["standard_relation"].astype(str).str.strip().str.strip("'")
    df["standard_units"] = df["standard_units"].astype(str).str.strip().str.strip("'")

    df.to_csv(raw_csv_path, index=False)

    with sqlite3.connect(db_path) as conn:
        df.to_sql("raw_activities", conn, if_exists="replace", index=False)

    meta = {
        "target_chembl_id": TARGET_ID,
        "source_file": str(input_csv),
        "saved_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "n_records": int(len(df)),
        "n_unique_molecules": int(df["molecule_chembl_id"].nunique()),
        "sha256_raw_csv": hashlib.sha256(raw_csv_path.read_bytes()).hexdigest(),
    }
    meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")

    print(f"Loaded {len(df)} rows across {df['molecule_chembl_id'].nunique()} unique molecules.")
    print(f"Saved {raw_csv_path}, table raw_activities in {db_path}, and {meta_path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Extract and archive ChEMBL EGFR IC50 CSV.")
    parser.add_argument("--input-csv", type=Path, required=True, help="Path to ChEMBL semicolon-delimited CSV.")
    parser.add_argument("--data-dir", type=Path, default=Path("data"), help="Output data directory.")
    args = parser.parse_args()
    main(args.input_csv, args.data_dir)