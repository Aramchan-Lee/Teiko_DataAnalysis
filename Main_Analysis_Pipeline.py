"""
Clinical Trial Analysis Pipeline
Analyzes immune cell population data from clinical trials
"""

import sqlite3
import pandas as pd
from scipy import stats
import matplotlib.pyplot as plt

CSV_FILE = 'cell-count.csv'

# Part 1: Database Setup
print("="*60)
print("PART 1: Database Setup")
print("="*60)

df = pd.read_csv(CSV_FILE)
print(f"Loaded {len(df)} rows")

conn = sqlite3.connect('ClinicalTrial_Part1.db')

# Create samples table
samples_df = df[['sample', 'condition', 'treatment', 
                'time_from_treatment_start', 'response', 'sex', 'project']].copy()
samples_df.columns = ['sample_id', 'indication', 'treatment', 
                      'time_from_treatment_start', 'response', 'gender', 'project']
samples_df.to_sql('samples', conn, if_exists='replace', index=False)
print("Created samples table")

# Create cell_counts table
cell_populations = ['b_cell', 'cd8_t_cell', 'cd4_t_cell', 'nk_cell', 'monocyte']
cell_counts_data = []

for _, row in df.iterrows():
    for pop in cell_populations:
        cell_counts_data.append({
            'sample_id': row['sample'],
            'population': pop,
            'count': row[pop]
        })

cell_counts_df = pd.DataFrame(cell_counts_data)
cell_counts_df.to_sql('cell_counts', conn, if_exists='replace', index=False)
print(f"Created cell_counts table")
print(f"Database initialized: {len(samples_df)} samples, {len(cell_counts_df)} cell count records\n")

# Part 2: Calculate Frequencies
print("="*60)
print("PART 2: Frequency Calculation")
print("="*60)

freq_data = []
for sample_id in df['sample'].unique():
    sample_data = df[df['sample'] == sample_id].iloc[0]
    total = sum([sample_data[pop] for pop in cell_populations])
    
    for pop in cell_populations:
        count = sample_data[pop]
        percentage = round(100.0 * count / total, 2)
        freq_data.append({
            'sample': sample_id,
            'total_count': total,
            'population': pop,
            'count': count,
            'percentage': percentage
        })

freq_df = pd.DataFrame(freq_data)
freq_df.to_csv('FreqTable_Part2.csv', index=False)
print(f"Frequency table created: {len(freq_df)} rows")
print("\nSample:")
print(freq_df.head(10))
print(f"\nSaved to FreqTable_Part2.csv\n")

# Part 3: Statistical Analysis
print("="*60)
print("PART 3: Statistical Analysis")
print("="*60)

# Merge frequencies with sample metadata
samples_for_merge = df[['sample', 'condition', 'treatment', 'response', 'sex', 
                         'sample_type', 'time_from_treatment_start', 'project']].copy()
merged = freq_df.merge(samples_for_merge, left_on='sample', right_on='sample')

# Filter for melanoma + miraclib + PBMC
filtered = merged[
    (merged['condition'] == 'melanoma') & 
    (merged['treatment'] == 'miraclib') &
    (merged['sample_type'] == 'PBMC')
]

print(f"Samples analyzed: {filtered['sample'].nunique()}")
responder_count = filtered[filtered['response']=='yes']['sample'].nunique()
non_responder_count = filtered[filtered['response']=='no']['sample'].nunique()
print(f"Responders: {responder_count}, Non-responders: {non_responder_count}")

# Run statistical tests
results = []
for pop in cell_populations:
    pop_data = filtered[filtered['population'] == pop]
    responders = pop_data[pop_data['response'] == 'yes']['percentage']
    non_responders = pop_data[pop_data['response'] == 'no']['percentage']
    
    statistic, p_value = stats.mannwhitneyu(responders, non_responders, 
                                            alternative='two-sided')
    
    results.append({
        'population': pop,
        'responders_mean': round(responders.mean(), 2),
        'non_responders_mean': round(non_responders.mean(), 2),
        'p_value': round(p_value, 4),
        'significant': 'YES' if p_value < 0.05 else 'NO'
    })

results_df = pd.DataFrame(results)
results_df.to_csv('StatisticalResults_Part3.csv', index=False)

print("\nResults:")
print(results_df.to_string(index=False))
print(f"\nSaved to StatisticalResults_Part3.csv")

# Create boxplots
fig, axes = plt.subplots(2, 3, figsize=(15, 10))
axes = axes.flatten()

for idx, pop in enumerate(cell_populations):
    pop_data = filtered[filtered['population'] == pop]
    
    data_to_plot = [
        pop_data[pop_data['response'] == 'yes']['percentage'],
        pop_data[pop_data['response'] == 'no']['percentage']
    ]
    
    ax = axes[idx]
    bp = ax.boxplot(data_to_plot, tick_labels=['Responders', 'Non-Responders'], 
                    patch_artist=True)
    
    for patch in bp['boxes']:
        patch.set_facecolor('lightblue')
    
    ax.set_ylabel('Percentage (%)')
    ax.set_title(pop.replace('_', ' ').title())
    ax.grid(True, alpha=0.3)
    
    p_val = results_df[results_df['population'] == pop]['p_value'].values[0]
    ax.text(0.5, 0.95, f'p = {p_val:.4f}', transform=ax.transAxes, 
           ha='center', va='top', fontsize=9, 
           bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))

fig.delaxes(axes[5])
plt.tight_layout()
plt.savefig('CellBoxplots_Part3.png', dpi=300, bbox_inches='tight')
print(f"Boxplots saved to CellBoxplots_Part3.png\n")

# Part 4: Subset Analysis
print("="*60)
print("PART 4: Subset Analysis")
print("="*60)

# Query baseline melanoma PBMC samples
subset = merged[
    (merged['condition'] == 'melanoma') &
    (merged['treatment'] == 'miraclib') &
    (merged['time_from_treatment_start'] == 0) &
    (merged['sample_type'] == 'PBMC')
]

unique_samples = subset.drop_duplicates('sample')

print("\n1. Samples per project:")
project_info = df[df['sample'].isin(unique_samples['sample'])][['sample', 'project']].drop_duplicates()
for project, count in project_info['project'].value_counts().items():
    print(f"   {project}: {count}")

print("\n2. Response breakdown:")
responder_count = len(unique_samples[unique_samples['response']=='yes'])
non_responder_count = len(unique_samples[unique_samples['response']=='no'])
print(f"   Responders: {responder_count}")
print(f"   Non-responders: {non_responder_count}")

print("\n3. Gender breakdown:")
gender_info = df[df['sample'].isin(unique_samples['sample'])][['sample', 'sex']].drop_duplicates()
male_count = len(gender_info[gender_info['sex']=='M'])
female_count = len(gender_info[gender_info['sex']=='F'])
print(f"   Males: {male_count}")
print(f"   Females: {female_count}")

# Calculate average B cells for male responders
male_resp_samples = df[
    (df['condition'] == 'melanoma') &
    (df['treatment'] == 'miraclib') &
    (df['time_from_treatment_start'] == 0) &
    (df['sample_type'] == 'PBMC') &
    (df['sex'] == 'M') &
    (df['response'] == 'yes')
]['sample'].unique()

male_resp_bcells = subset[
    (subset['sample'].isin(male_resp_samples)) &
    (subset['population'] == 'b_cell')
]['count'].mean()

print(f"\n4. Average B cell count (male responders at baseline): {male_resp_bcells:.2f}")

subset.to_csv('SubsetData_Part4.csv', index=False)
print(f"\nSaved to SubsetData_Part4.csv")

conn.close()

print("\n" + "="*60)
print("ANALYSIS COMPLETE")
print("="*60)
print("\nGenerated files:")
print("  - ClinicalTrial_Part1.db")
print("  - FreqTable_Part2.csv")
print("  - StatisticalResults_Part3.csv")
print("  - CellBoxplots_Part3.png")
print("  - SubsetData_Part4.csv")