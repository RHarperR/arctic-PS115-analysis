from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

root = Path(__file__).resolve().parents[1]
inp = root / 'analysis' / 'input'
out = root / 'analysis' / 'oil_response' / 'dream'
figdir = root / 'figures'
counts = pd.read_csv(inp / 'microcosm_counts.tsv', sep='\t', index_col=0)
meta = pd.read_csv(inp / 'microcosm_metadata.tsv', sep='\t').set_index('sample').loc[counts.columns]
tax = pd.read_csv(inp / '01_taxonomy_formated.tsv', sep='\t').set_index('OTUID')
hits = pd.read_csv(out / 'union_BH0.05_ranked_by_oil_abundance.csv')['ASV']
assert len(hits) == 238 and hits.is_unique and hits.isin(tax.index).all() and hits.isin(counts.index).all()
family = tax.loc[hits, 'Family'].fillna('Unclassified')
family = family.where(family.str.endswith('aceae'), 'Unclassified')
relative = counts.loc[hits].div(counts.sum(axis=0), axis=1).mul(100)
relative['Family'] = family.to_numpy()
by_family = relative.groupby('Family').sum()
rank = by_family.drop(index='Unclassified', errors='ignore').sum(axis=1).sort_values(ascending=False)
top = rank.head(10).index.tolist()
other = by_family.index.difference(top + ['Unclassified'])
plotdata = by_family.reindex(top).copy()
plotdata.loc['Other'] = by_family.loc[other].sum() if len(other) else 0
if 'Unclassified' in by_family.index:
    plotdata.loc['Unclassified'] = by_family.loc['Unclassified']
assert np.allclose(plotdata.sum(), relative.drop(columns='Family').sum())
plotdata.T.rename_axis('sample').to_csv(out / 'family_relative_abundance_238asvs.csv')
colors = ['#a6cee3','#b15928','#33a02c','#b2df8a','#1f78b4','#fb9a99','#fdbf6f','#e31a1c','#6a3d9a','#cab2d6','#d0d0d0','#888888']
color = dict(zip(plotdata.index, colors))
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42})
fig, axes = plt.subplots(1, 3, figsize=(19, 7), sharey=True, gridspec_kw={'width_ratios':[39,77,27], 'wspace':0.035})
groups = [('control','Control'),('light_oil','Light oil'),('heavy_oil','Heavy oil')]
habitat_order = {'coast':0,'shelf':1,'deep sea':2}
for ax, (group, title) in zip(axes, groups):
    sub = meta[meta.Substrate.eq(group)].copy()
    sub['habitat_order'] = sub.Ecosystem.map(habitat_order)
    sub = sub.sort_values(['habitat_order','Original_Sample_id_alternative','sample'] if 'sample' in sub.columns else ['habitat_order','Original_Sample_id_alternative'], kind='stable')
    vals = plotdata[sub.index]
    bottom = np.zeros(len(sub))
    for fam in plotdata.index:
        ax.bar(np.arange(len(sub)), vals.loc[fam], bottom=bottom, color=color[fam], width=0.94, linewidth=0)
        bottom += vals.loc[fam].to_numpy()
    ax.set_xlim(-0.6,len(sub)-0.4)
    ax.set_xticks(np.arange(len(sub)), sub.Ecosystem.str.capitalize(), rotation=90, fontsize=6)
    ax.tick_params(axis='x', length=0, pad=2)
    ax.set_title(title, fontsize=13, fontweight='bold', backgroundcolor='#eeeeee', pad=7)
    ax.spines[['top','right']].set_visible(True)
    if ax is not axes[0]: ax.tick_params(axis='y',left=False,labelleft=False)
axes[0].set_ylabel('Relative abundance (%)', fontsize=12)
fig.supxlabel('Source habitat', y=0.045, fontsize=12)
fig.legend(handles=[Patch(facecolor=color[f],label=f) for f in plotdata.index], title='Family', loc='center left', bbox_to_anchor=(0.86,0.53), frameon=False, fontsize=9)
fig.subplots_adjust(left=0.05,right=0.85,top=0.91,bottom=0.19)
fig.savefig(figdir / 'oil_response_238_family.png', dpi=300)
fig.savefig(figdir / 'oil_response_238_family.pdf')
print('Top families:', ', '.join(top))
print('Max percentage:', plotdata.sum().max())
