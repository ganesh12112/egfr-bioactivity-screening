-- Step 2.1: Filter exact '=' nM IC50 records, deduplicate per molecule, and compute pIC50
DROP TABLE IF EXISTS clean_activities;

CREATE TABLE clean_activities AS
SELECT
    molecule_chembl_id,
    MAX(TRIM(canonical_smiles)) AS canonical_smiles,
    COUNT(*) AS n_measurements,
    AVG(9.0 - log10(CAST(standard_value AS REAL))) AS pIC50
FROM raw_activities
WHERE TRIM(standard_relation) = '='
  AND TRIM(standard_units) = 'nM'
  AND standard_value IS NOT NULL
  AND TRIM(CAST(standard_value AS TEXT)) != ''
  AND CAST(standard_value AS REAL) > 0
  AND canonical_smiles IS NOT NULL
  AND TRIM(CAST(canonical_smiles AS TEXT)) != ''
GROUP BY molecule_chembl_id;

-- Step 2.2: Classify potency into Active (>= 6.0), Intermediate (5.0 - 6.0), and Inactive (<= 5.0)
ALTER TABLE clean_activities ADD COLUMN activity_class TEXT;

UPDATE clean_activities
SET activity_class = CASE
    WHEN pIC50 >= 6.0 THEN 'Active'
    WHEN pIC50 <= 5.0 THEN 'Inactive'
    ELSE 'Intermediate'
END;