-- Step 2.3: Potency class distribution and pIC50 summary statistics
SELECT
    activity_class,
    COUNT(*) AS n_molecules,
    ROUND(COUNT(*) * 100.0 / (SELECT COUNT(*) FROM clean_activities), 1) AS pct,
    ROUND(AVG(pIC50), 2) AS mean_pIC50,
    ROUND(MIN(pIC50), 2) AS min_pIC50,
    ROUND(MAX(pIC50), 2) AS max_pIC50
FROM clean_activities
GROUP BY activity_class
ORDER BY n_molecules DESC;