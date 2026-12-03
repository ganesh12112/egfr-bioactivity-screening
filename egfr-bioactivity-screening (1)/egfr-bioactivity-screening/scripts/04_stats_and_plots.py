import argparse
import sqlite3
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from scipy.stats import chi2_contingency, mannwhitneyu


def main(data_dir: Path, results_dir: Path) -> None:
    fig_dir = results_dir / 'figures'
    tables_dir = results_dir / 'tables'
    fig_dir.mkdir(parents=True, exist_ok=True)
    tables_dir.mkdir(parents=True, exist_ok=True)

    db_path = data_dir / 'chembl.db'
    csv_path = data_dir / 'compounds_with_descriptors.csv'

    if db_path.exists():
        with sqlite3.connect(db_path) as conn:
            df = pd.read_sql('SELECT * FROM descriptors', conn)
    else:
        df = pd.read_csv(csv_path)

    active = df[df['activity_class'] == 'Active']
    inactive = df[df['activity_class'] == 'Inactive']

    mw_rows = []
    for col in ['MW', 'LogP']:
        u_stat, p_val = mannwhitneyu(active[col], inactive[col], alternative='two-sided')
        mw_rows.append({
            'descriptor': col,
            'active_median': round(float(active[col].median()), 2),
            'inactive_median': round(float(inactive[col].median()), 2),
            'mann_whitney_u': float(u_stat),
            'p_value': f'{p_val:.4e}',
        })

    mw_df = pd.DataFrame(mw_rows)
    mw_df.to_csv(tables_dir / 'mann_whitney_summary.csv', index=False)
    print(mw_df.to_string(index=False))

    subset = df[df['activity_class'].isin(['Active', 'Inactive'])].copy()
    subset['lipinski_compliant'] = subset['lipinski_compliant'].astype(bool)
    contingency = pd.crosstab(subset['activity_class'], subset['lipinski_compliant'])
    chi2_stat, chi2_p, dof, _ = chi2_contingency(contingency)

    chi2_df = pd.DataFrame([{
        'active_non_compliant': int(contingency.loc['Active', False]),
        'active_compliant': int(contingency.loc['Active', True]),
        'inactive_non_compliant': int(contingency.loc['Inactive', False]),
        'inactive_compliant': int(contingency.loc['Inactive', True]),
        'chi2_stat': round(float(chi2_stat), 2),
        'dof': int(dof),
        'p_value': f'{chi2_p:.4e}',
    }])
    chi2_df.to_csv(tables_dir / 'chi_square_lipinski_summary.csv', index=False)
    print(f'\nChi2 = {chi2_stat:.2f}, dof = {dof}, p-value = {chi2_p:.4e}')

    fig, axes = plt.subplots(2, 2, figsize=(12, 9))
    order = ['Active', 'Intermediate', 'Inactive']
    palette = {'Active': '#2a9d8f', 'Intermediate': '#e9c46a', 'Inactive': '#e76f51'}

    axes[0, 0].hist(df['pIC50'], bins=40, color='#457b9d', edgecolor='white', alpha=0.88)
    axes[0, 0].axvline(5.0, color='#e76f51', linestyle='--', linewidth=1.5, label='Inactive cutoff (5.0)')
    axes[0, 0].axvline(6.0, color='#2a9d8f', linestyle='--', linewidth=1.5, label='Active cutoff (6.0)')
    axes[0, 0].set_title('EGFR pIC50 Distribution')
    axes[0, 0].set_xlabel('pIC50')
    axes[0, 0].set_ylabel('Molecules')
    axes[0, 0].legend()

    mw_data = [df.loc[df['activity_class'] == c, 'MW'].dropna() for c in order]
    bp_mw = axes[0, 1].boxplot(mw_data, labels=order, patch_artist=True, showfliers=False)
    for patch, c in zip(bp_mw['boxes'], order):
        patch.set_facecolor(palette[c])
        patch.set_alpha(0.75)
    axes[0, 1].axhline(500, color='#1d3557', linestyle=':', linewidth=1.5, label='Lipinski MW = 500')
    axes[0, 1].set_title('Molecular Weight by Activity Class (outliers hidden)')
    axes[0, 1].set_ylabel('Molecular Weight')
    axes[0, 1].legend()

    logp_data = [df.loc[df['activity_class'] == c, 'LogP'].dropna() for c in order]
    bp_logp = axes[1, 0].boxplot(logp_data, labels=order, patch_artist=True, showfliers=False)
    for patch, c in zip(bp_logp['boxes'], order):
        patch.set_facecolor(palette[c])
        patch.set_alpha(0.75)
    axes[1, 0].axhline(5.0, color='#1d3557', linestyle=':', linewidth=1.5, label='Lipinski LogP = 5.0')
    axes[1, 0].set_title('LogP by Activity Class (outliers hidden)')
    axes[1, 0].set_ylabel('Crippen LogP')
    axes[1, 0].legend()

    viol_plot = pd.crosstab(df['lipinski_violations'], df['activity_class'])[order]
    viol_plot.plot(kind='bar', ax=axes[1, 1], color=[palette[c] for c in order], edgecolor='white')
    axes[1, 1].set_title('Lipinski Rule-of-Five Violations by Class')
    axes[1, 1].set_xlabel('Number of Violations')
    axes[1, 1].set_ylabel('Molecules')
    axes[1, 1].tick_params(axis='x', rotation=0)
    axes[1, 1].legend(title='Class')

    plt.tight_layout()
    fig_path = fig_dir / 'egfr_bioactivity_lipinski_summary.png'
    plt.savefig(fig_path, dpi=300)
    plt.close(fig)
    print(f'Saved figure to {fig_path}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Run statistical tests and generate summary plots.')
    parser.add_argument('--data-dir', type=Path, default=Path('data'))
    parser.add_argument('--results-dir', type=Path, default=Path('results'))
    args = parser.parse_args()
    main(args.data_dir, args.results_dir)
