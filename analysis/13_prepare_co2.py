"""Reconstruct 11-station CO2 Welch tests from reported means and SEs."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t, false_discovery_control

HERE = Path(__file__).resolve().parent
data = pd.read_excel(HERE / 'input/Selected_incubations_MK-2.xlsx', header=3).iloc[:, :17]
data = data[data['Original sample'].notna() & data['Oil treatment'].isin(['No oil', 'Light oil', 'Heavy oil'])].copy()
lookup = data.dropna(subset=['Station']).drop_duplicates('Original sample').set_index('Original sample')['Station']
data['Station'] = data['Original sample'].map(lookup)
data['Ecosystem'] = pd.Categorical(data.Ecosystem, ['coast', 'shelf', 'deep sea'], ordered=True)
data = data.sort_values(['Ecosystem', 'Station', 'Oil treatment'])
assert len(data) == 33 and data.Station.nunique() == 11 and data.groupby('Station', observed=True)['Oil treatment'].nunique().eq(3).all()
grouped = data.set_index(['Station', 'Oil treatment'])
control = grouped.xs('No oil', level='Oil treatment')
tests = grouped.drop(index='No oil', level='Oil treatment').reset_index()
control = control.loc[tests.Station].reset_index(drop=True)
a, b = tests['SE (n=3)']**2, control['SE (n=3)']**2
variance = a + b
df = variance**2 / ((a*a + b*b)/2)
tests['p_raw'] = 2*t.sf(abs((tests['mean'] - control['mean']) / np.sqrt(variance)), df)
tests['p_bh'] = false_discovery_control(tests.p_raw.to_numpy())
tests = tests.rename(columns={'Oil treatment': 'Comparison'})
out = HERE / 'co2_results'
out.mkdir(exist_ok=True)
data.to_csv(out / 'co2_station_treatment_means.csv', index=False)
tests.to_csv(out / 'co2_pairwise_tests.csv', index=False)
