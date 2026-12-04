"""Figure 4: network, reference phylogeny and hydrocarbon-pathway gene sets."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from Bio import Phylo

b = Path(__file__).resolve().parent
o = b / 'focal_phylogeny'
n = pd.read_csv(b / 'focal_network/nodes.csv').set_index('ASV')
z = pd.read_csv(b / 'focal_network/pairs_36.csv')
tree = Phylo.read(o / 'nine_asv_fasttree.tree', 'newick')
comp = pd.read_csv(b / 'reference_genome_functions/summary/category_completeness.csv')
refs = pd.read_csv(o / 'reference_annotations.csv')[['Reference', 'Display_label']]

COLS = ['Emulsan marker', 'alkB', 'almA', 'chnC',
        'Biphenyl genes', 'Naphthalene genes', 'Toluene genes']
SHORT = ['Emulsan', 'alkB', 'almA', 'chnC', 'Biphenyl', 'Naphthalene', 'Toluene']
B_CLASS = {'Emulsan marker'}
PATH, LIGHT, BLUE, GREY = '#ad0059', '#f6cddd', '#7fa5d9', '#eeeeee'

ids = dict(zip(n.index, n['rank']))
# Figure labels are consecutive among the final focal ASVs, ranked by oil abundance.
# Keep the original rank for layout and color assignments.
ordered_asvs = n.sort_values('pooled_oil_mean_relative_pct', ascending=False).index
figure_ids = {asv: i for i, asv in enumerate(ordered_asvs, start=1)}
names = {2: 'Polycyclovorans', 3: 'Cycloclasticus', 4: 'Parasphingorhabdus',
         6: 'Oleispira', 7: 'PGZG01', 8: 'UBA11222', 9: 'Immundisolibacter',
         10: 'Halopseudomonas', 11: 'Paraglaciecola'}
pos = {2: (1.3, 7), 3: (9.2, 2), 4: (6.1, 7), 6: (7.1, 5.2), 7: (1.2, 3.4),
       8: (3.4, 3.4), 9: (4.5, 5.1), 10: (4.2, 7), 11: (8.6, 7)}

def scientific_name(label):
    # Italicize formal genus and species names, leaving placeholder taxa,
    # species placeholders and accession numbers in roman type.
    parts = label.split(' ')
    if parts[0] not in {'UBA11222', 'PGZG01'}:
        parts[0] = r'$\mathit{' + parts[0] + '}$'
        if len(parts) > 1 and not parts[1].startswith(('sp', '(')):
            parts[1] = r'$\mathit{' + parts[1].replace('_', r'\_') + '}$'
    return ' '.join(parts)


plt.rcParams.update({'font.family': 'Arial', 'pdf.fonttype': 42, 'font.size': 22,
                     'svg.fonttype': 'none', 'mathtext.fontset': 'custom', 'mathtext.it': 'Arial:italic'})
fig = plt.figure(figsize=(14, 23))
gs = fig.add_gridspec(2, 3, height_ratios=[1.65, 1.8], width_ratios=[1.4, 4.4, 3.8],
                      hspace=.4, wspace=.02)

ax = fig.add_subplot(gs[0, :])
edges = z[(z.spearman_rho >= .35) & (z.spearman_q36 < .05)
          & (z.fisher_OR > 1) & (z.fisher_q36 < .01)]
for e in edges.itertuples():
    u, v = pos[ids[e.ASV1]], pos[ids[e.ASV2]]
    ax.plot([u[0], v[0]], [u[1], v[1]], color='#777',
            lw=1.35 * (1 + 12 * (e.spearman_rho - .35)), zorder=1)
for asv, row in n.iterrows():
    i = int(row['rank'])
    x, y = pos[i]
    c = '#4CAF50' if i == 3 else '#ed9b35' if i in (4, 6, 11) else '#b00062'
    ax.scatter(x, y, s=500 * row.pooled_oil_mean_relative_pct, c=c,
               edgecolors='#333', zorder=3)
    ax.text(x + (.25 if i == 11 else 0), y + (.46 if i == 10 else -.65), f'ASV{figure_ids[asv]:02d}\n{scientific_name(names[i])}',
            ha='left' if i == 11 else 'center', va='bottom' if i == 10 else 'top', fontsize=22)
ax.text(2.5, 8, 'Group II', ha='center', weight='bold', fontsize=22)
ax.text(7.3, 8, 'Group I', ha='center', weight='bold', fontsize=22)
ax.set(xlim=(0, 10.5), ylim=(.7, 8.7))
ax.set_aspect('equal', anchor='W')
ax.axis('off')
ax.set_title('a  Spearman + Fisher', loc='left', fontsize=22, weight='bold')
ax.text(.02, .98, 'r >= 0.35; BH q < 0.05; Fisher OR > 1; BH q < 0.01',
        transform=ax.transAxes, va='top', fontsize=22)
sizeh = [Line2D([], [], marker='o', linestyle='', markerfacecolor='white',
                markeredgecolor='#555', markersize=np.sqrt(500 * x), label=f'{x:g}%')
         for x in [.5, 2, 4]]
lineh = [Line2D([], [], color='#777', lw=1.35 * (1 + 12 * (x - .35)), label=f'{x:.2f}')
         for x in [.35, .45, .55]]
lg = ax.legend(handles=sizeh, loc='lower left', bbox_to_anchor=(.02, -.20), ncol=3,
               frameon=False, fontsize=22, handlelength=4.4, handletextpad=.8,
               columnspacing=.8)
ax.add_artist(lg)
ax.text(.02, -.11, 'Mean relative abundance', transform=ax.transAxes, fontsize=22)
ax.text(.76, -.11, 'Correlation coefficient', transform=ax.transAxes, fontsize=22)
ax.legend(handles=lineh, loc='lower right', bbox_to_anchor=(1.0, -.25), ncol=3,
          frameon=False, fontsize=22, handlelength=2.8, handletextpad=.7,
          columnspacing=1.3)

tips = tree.get_terminals()
N = len(tips)
ys = {t: N - 1 - i for i, t in enumerate(tips)}


def walk(node):
    if node not in ys:
        ys[node] = np.mean([walk(c) for c in node.clades])
    return ys[node]


walk(tree.root)
dep = tree.depths()
tr = fig.add_subplot(gs[1, 0])
lab = fig.add_subplot(gs[1, 1], sharey=tr)
heat = fig.add_subplot(gs[1, 2], sharey=tr)
for node in tree.find_clades(order='preorder'):
    if node.clades:
        yy = [ys[c] for c in node.clades]
        tr.plot([dep[node], dep[node]], [min(yy), max(yy)], color='#555', lw=.8)
        for ch in node.clades:
            tr.plot([dep[node], dep[ch]], [ys[ch], ys[ch]], color='#555', lw=.8)
        if node.confidence is not None and node.confidence > .5:
            tr.scatter(dep[node], ys[node], s=10, c='black', zorder=5)
tr.set_ylim(-1, N)
tr.set_yticks([])
tr.spines[['top', 'right', 'left']].set_visible(False)
tr.set_xlabel('Substitutions per site', ha='left', x=0)
tr.set_title('b', loc='left', fontweight='bold', fontsize=22)
lab.axis('off')
lab.set_xlim(0, 1)
heat.set_xlim(-.5, 6.5)
heat.set_xticks(range(7), SHORT, rotation=45, ha='left', fontsize=22)
heat.xaxis.tick_top()
heat.set_yticks([])
heat.spines[:].set_visible(False)
heat.set_aspect('equal', adjustable='box')

for tip in tips:
    name = tip.name
    y = ys[tip]
    ref_row = False
    if name in n.index:
        i = ids[name]
        c = '#4CAF50' if i == 3 else '#ed9b35' if i in (4, 6, 11) else '#b00062'
        tr.scatter(dep[tip], y, s=55, marker='s', color=c, zorder=6)
        label = f'ASV{figure_ids[name]:02d}'
        fills, shared = [np.nan] * 7, [0] * 7
    else:
        ref_row = True
        label = scientific_name(refs.set_index('Reference').loc[name, 'Display_label'])
        c = '#222'
        sub = comp[comp.Reference == name].set_index('category')
        fills, shared = [], []
        for col in COLS:
            r = sub.loc[col]
            if r.status == 'none' or (r.status == 'marker' and r.type == 'pathway'):
                fills.append('white')
            elif col == 'Emulsan marker':
                fills.append(BLUE)
            else:
                fills.append(PATH)
            shared.append(int(r.shared_loci) if pd.notna(r.shared_loci) else 0)
    lab.text(.01, y, label, va='center', fontsize=22 if name in n.index else 18, color=c,
             fontweight='bold' if name in n.index else 'normal')
    for j, f in enumerate(fills):
        fill = GREY if isinstance(f, float) and pd.isna(f) else f
        heat.add_patch(Rectangle((j - .36, y - .36), .72, .72, facecolor=fill,
                                 edgecolor='#aaa', linewidth=.5))
        if ref_row and shared[j] > 0 and f == PATH:
            heat.scatter(j + .27, y - .27, s=16, facecolor='white',
                         edgecolor='#333', linewidth=.5, zorder=7)

fig.legend(handles=[
    Patch(facecolor=PATH, label='Gene set at threshold (marker present)'),
    Patch(facecolor=BLUE, label='Emulsan detected (wzb + wzc)'),
    Patch(facecolor='white', edgecolor='#aaa', label='Not detected'),
    Patch(facecolor=GREY, label='No annotation / ASV'),
    Line2D([], [], marker='o', linestyle='', markerfacecolor='white',
           markeredgecolor='#333', markersize=4,
           label='loci shared with the other aromatic category')],
    loc='lower center', bbox_to_anchor=(.58, .003), ncol=2, frameon=False, fontsize=22)
fig.subplots_adjust(left=.05, right=.97, top=.97, bottom=.075)
for ext in ('png', 'pdf', 'svg'):
    fig.savefig(b.parent / f'figures/fig4.{ext}',
                dpi=220 if ext == 'png' else None, bbox_inches='tight')
print('tips', N, 'ASVs', sum(t.name in n.index for t in tips),
      'refs', sum(t.name in set(refs.Reference) for t in tips))

