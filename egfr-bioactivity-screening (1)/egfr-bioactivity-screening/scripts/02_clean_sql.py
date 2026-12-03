"""Step 2: Verify SHA-256 of raw CSV, run sql/01_clean_activities.sql, and summarize classes."""

import argparse
import hashlib
import json
import math
import sqlite3
from pathlib import Path

import pandas as pd


def main(data_dir: Path, sql_dir: Path) -> None:
    db_path = data_dir / "chembl.db"
    raw_csv_path = data_dir / "raw_activities.csv"
    meta_path = data_dir / "raw_activities.meta.json"
    clean_sql_path = sql_dir / "01_clean_activities.sql"
    summary_sql_path = sql_dir / "02_summary_metrics.sql"

    if not (meta_path.exists() and raw_csv_path.exists() and db_path.exists()):
        raise FileNotFoundError("Missing raw_activities.csv, raw_activities.meta.json, or chembl.db. Run Step 1 first.")

    expected_hash = json.loads(meta_path.read_text(encoding="utf-8"))["sha256_raw_csv"]
    actual_hash = hashlib.sha256(raw_csv_path.read_bytes()).hexdigest()
    if expected_hash != actual_hash:
        raise ValueError("SHA-256 mismatch on data/raw_activities.csv.")
    print("SHA-256 integrity check passed.")

    clean_sql = clean_sql_path.read_text(encoding="utf-8")
    summary_sql = summary_sql_path.read_text(encoding="utf-8")

    with sqlite3.connect(db_path) as conn:
        conn.create_function("log10", 1, math.log10)
        raw_count = conn.execute("SELECT COUNT(*) FROM raw_activities").fetchone()[0]
        conn.executescript(clean_sql)
        summary_df = pd.read_sql(summary_sql, conn)

    print(f"Raw rows: {raw_count} -> Clean unique molecules: {summary_df['n_molecules'].sum()}")
    print(summary_df.to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Clean EGFR bioactivity data in SQLite using SQL files.")
    parser.add_argument("--data-dir", type=Path, default=Path("data"), help="Project data directory.")
    parser.add_argument("--sql-dir", type=Path, default=Path("sql"), help="SQL scripts directory.")
    args = parser.parse_args()
    main(args.data_dir, args.sql_dir)