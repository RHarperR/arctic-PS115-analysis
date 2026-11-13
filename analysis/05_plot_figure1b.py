from pathlib import Path
import matplotlib
matplotlib.use('Agg')
HERE=Path(__file__).resolve().parent
OUT=HERE.parent/'figures'
OUT.mkdir(parents=True,exist_ok=True)
import csv
import math
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np

plt.rcParams['font.family'] = 'Arial'
plt.rcParams['pdf.fonttype'] = 42
plt.rcParams['ps.fonttype'] = 42
FONT_SIZE = 24

# Read data
with open(HERE/'reference_inputs/geochemistry/metadata.csv', 'r', encoding='gbk') as f:
    rows = list(csv.DictReader(f))

def p(v):
    v = v.strip()
    return None if v in ('-', '') else float(v)

# Build station-subregion-habitat mapping, exclude coastal
station_info = {}
for r in rows:
    s = r['Station']
    if s not in station_info:
        station_info[s] = (r['Subregion'], r['Area'], r['Habitat'])

# Filter: shelf and deep-sea only; sort shelf first, then deep-sea; within group by PS number
marine_stations = [(s, info[0], info[1], info[2])
                   for s, info in station_info.items()
                   if info[2] in ('shelf', 'deep sea')]

def habitat_sort_key(item):
    s, sub, area, hab = item
    parts = s.split('-')
    suffix = parts[-1]
    num = int(suffix[1:]) if suffix.startswith('C') else int(suffix)
    habitat_order = 0 if hab == 'shelf' else 1
    return (habitat_order, num)

marine_stations.sort(key=habitat_sort_key)

station_order = [(s, sub, area, hab) for s, sub, area, hab in marine_stations]

# Collect data
station_toc = {}
station_tc = {}
station_ts = {}

for s, sub, area, hab in station_order:
    station_toc[s] = []
    station_tc[s] = []
    station_ts[s] = []

for r in rows:
    s = r['Station']
    corg = p(r['Total organic carbon (%)'])
    cges = p(r['Total carbon (%)'])
    sges = p(r['Total sulur(%)'])
    if s in station_toc:
        if corg is not None: station_toc[s].append(corg)
        if cges is not None: station_tc[s].append(cges)
        if sges is not None: station_ts[s].append(sges)

# Subregion abbreviations
sub_abbr = {
    'East Greenland Ridge': 'EG Ridge',
    'Northeast Greenland Shelf': 'NG Shelf',
    'Fram Strait': 'Fram Strait',
    'Lincoln Sea': 'Lincoln Sea',
}

# Colors by habitat
hab_colors = {'shelf': '#E8A735', 'deep sea': '#3A7CA5'}

# Filter out stations with no geochem data
has_data = []
for s, sub, area, hab in station_order:
    if len(station_toc[s]) > 0 or len(station_tc[s]) > 0 or len(station_ts[s]) > 0:
        has_data.append((s, sub, area, hab))
station_order = has_data

# Rebuild data after filtering
toc_data = [np.array(station_toc[s]) for s, _, _, _ in station_order]
tc_data = [np.array(station_tc[s]) for s, _, _, _ in station_order]
ts_data = [np.array(station_ts[s]) for s, _, _, _ in station_order]

# Compute per-sample ratios
station_toc_tc = {}
station_toc_ts = {}
for s in station_toc:
    station_toc_tc[s] = []
    station_toc_ts[s] = []
    for i in range(min(len(station_toc[s]), len(station_tc[s]))):
        if station_tc[s][i] > 0:
            station_toc_tc[s].append(station_toc[s][i] / station_tc[s][i])
    for i in range(min(len(station_toc[s]), len(station_ts[s]))):
        if station_ts[s][i] > 0:
            station_toc_ts[s].append(station_toc[s][i] / station_ts[s][i])

ratio_tc_data = [np.array(station_toc_tc[s]) for s, _, _, _ in station_order]
ratio_ts_data = [np.array(station_toc_ts[s]) for s, _, _, _ in station_order]

x_labels = [f'{s} ({sub_abbr.get(sub, sub)})' for s, sub, area, hab in station_order]

# Create figure — 5 panels, 2:3 ratio
fig, axes = plt.subplots(5, 1, figsize=(12, 18), sharex=True)
fig.subplots_adjust(hspace=0.08)

positions = np.arange(len(station_order))
n_shelf = sum(1 for _, _, _, h in station_order if h == 'shelf')

# --- Panels 1–3: Boxplot + scatter ---
for ax, data, ylabel in [
    (axes[0], toc_data, 'TOC (wt%)'),
    (axes[1], tc_data, 'TC (wt%)'),
    (axes[2], ts_data, 'TS (wt%)'),
]:
    bp = ax.boxplot(data, positions=positions, widths=0.55, patch_artist=True,
                    showfliers=False, medianprops={'color': 'black', 'linewidth': 1.5})

    for i, (s, sub, area, hab) in enumerate(station_order):
        bp['boxes'][i].set_facecolor(hab_colors[hab])
        bp['boxes'][i].set_alpha(0.5)

    for i, (s, sub, area, hab) in enumerate(station_order):
        vals = data[i]
        if len(vals) > 0:
            jitter = np.random.default_rng(42).uniform(-0.12, 0.12, len(vals))
            ax.scatter(np.full(len(vals), i) + jitter, vals,
                      color=hab_colors[hab], edgecolors='black',
                      linewidth=0.5, s=60, zorder=3, alpha=0.9)

    ax.set_ylabel(ylabel, fontsize=FONT_SIZE)
    ax.grid(axis='y', alpha=0.3, linestyle='--')
    ax.tick_params(axis='y', labelsize=FONT_SIZE - 4)
    ax.yaxis.set_major_locator(ticker.MaxNLocator(nbins=4))
    if n_shelf > 0 and n_shelf < len(station_order):
        ax.axvline(x=n_shelf - 0.5, color='grey', linestyle='--', linewidth=1.2, alpha=0.7)

# --- Panels 4–5: Boxplot + scatter ---
for ax, data, ylabel in [
    (axes[3], ratio_tc_data, 'TOC / TC'),
    (axes[4], ratio_ts_data, 'TOC / TS'),
]:
    bp = ax.boxplot(data, positions=positions, widths=0.55, patch_artist=True,
                    showfliers=False, medianprops={'color': 'black', 'linewidth': 1.5})

    for i, (s, sub, area, hab) in enumerate(station_order):
        bp['boxes'][i].set_facecolor(hab_colors[hab])
        bp['boxes'][i].set_alpha(0.5)

    for i, (s, sub, area, hab) in enumerate(station_order):
        vals = data[i]
        if len(vals) > 0:
            jitter = np.random.default_rng(42).uniform(-0.12, 0.12, len(vals))
            ax.scatter(np.full(len(vals), i) + jitter, vals,
                      color=hab_colors[hab], edgecolors='black',
                      linewidth=0.5, s=60, zorder=3, alpha=0.9)

    ax.set_ylabel(ylabel, fontsize=FONT_SIZE)
    ax.grid(axis='y', alpha=0.3, linestyle='--')
    ax.tick_params(axis='y', labelsize=FONT_SIZE - 4)
    ax.yaxis.set_major_locator(ticker.MaxNLocator(nbins=4))
    if n_shelf > 0 and n_shelf < len(station_order):
        ax.axvline(x=n_shelf - 0.5, color='grey', linestyle='--', linewidth=1.2, alpha=0.7)

# X-axis labels
axes[-1].set_xticks(np.arange(len(station_order)))
axes[-1].set_xticklabels(x_labels, rotation=90, ha='right', fontsize=FONT_SIZE - 4)

# Habitat legend
from matplotlib.patches import Patch
legend_elements = [
    Patch(facecolor=hab_colors['shelf'], alpha=0.5, label='Shelf'),
    Patch(facecolor=hab_colors['deep sea'], alpha=0.5, label='Deep sea'),
]
fig.legend(handles=legend_elements, loc='upper right', fontsize=FONT_SIZE - 2, title='Habitat',
           title_fontsize=FONT_SIZE - 2, bbox_to_anchor=(0.98, 0.97))

fig.tight_layout()
fig.savefig(OUT/'fig1_b.png', dpi=200, bbox_inches='tight')
fig.savefig(OUT/'fig1_b.pdf', bbox_inches='tight')
print('Saved: figures/fig1_b.png and figures/fig1_b.pdf')
print(f'Stations plotted: {len(station_order)}')
