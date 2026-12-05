"""Compare SparCC, station-adjusted partial correlation and Spearman networks."""
from pathlib import Path
from math import sqrt
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

b = Path(__file__).resolve().parent / 'focal_network'
z = pd.read_csv(b / 'pairs_36.csv')
n = pd.read_csv(b / 'nodes.csv')
fisher = (z.fisher_OR > 1) & (z.fisher_q36 < .01)
specs = [
    ('a  SparCC', 'r', (z.r >= .35) & (z.q_all_28203 < .05), '$r$ ≥ 0.35; BH-adjusted $P$ < 0.05', 'r_r035_fisher_q001_edges.csv'),
    ('b  Partial correlation + Fisher', 'rho', (z.rho >= .30) & (z.partial_q36 < .05) & fisher, '$r$ ≥ 0.30; BH-adjusted $P$ < 0.05\nFisher OR > 1; BH-adjusted $P$ < 0.01', 'rho_r030_fisher_q001_edges.csv'),
    ('c  Spearman + Fisher', 'spearman_rho', (z.spearman_rho >= .35) & (z.spearman_q36 < .05) & fisher, '$r$ ≥ 0.35; BH-adjusted $P$ < 0.05\nFisher OR > 1; BH-adjusted $P$ < 0.01', 'spearman_rho_r035_fisher_q001_edges.csv'),
]
pos={2:(1.6,7),3:(9.5,2),4:(6.1,7),6:(7,5.2),7:(1.3,3.4),8:(3.6,3.4),9:(4.5,5.1),10:(4.6,7),11:(8.3,7)}
ids = dict(zip(n.ASV, n['rank']))
gtdb = pd.read_csv(b/'gtdb_r226_best_hit_genera.csv')
labels = dict(zip(gtdb['rank'], gtdb['GTDB_best_hit_genera']))
labels[6] = 'Oleispira'
display_ids = {rank:i for i, rank in enumerate(sorted(n['rank']), start=1)}
plt.rcParams.update({
    'font.family': 'Arial',
    'mathtext.fontset': 'custom',
    'mathtext.rm': 'Arial',
    'mathtext.it': 'Arial:italic',
    'mathtext.bf': 'Arial:bold',
    'pdf.fonttype': 42,
})
fig, axes = plt.subplots(1,3,figsize=(8.0,4.7))
for ax, (title, col, mask, note, filename) in zip(axes, specs):
    edges=z[mask]
    edges.to_csv(b/filename,index=False,encoding='utf-8-sig')
    for e in edges.itertuples():
        u,v=pos[ids[e.ASV1]],pos[ids[e.ASV2]]
        ax.plot([u[0],v[0]],[u[1],v[1]],color='#777777',lw=0.6+5*(getattr(e,col)-.30),zorder=1)
    for row in n.itertuples():
        i=row.rank; x,y=pos[i]
        color='#4CAF50' if i==3 else '#ed9b35' if i in (4,6,11) else '#b00062'
        ax.scatter(x,y,s=75*row.pooled_oil_mean_relative_pct,color=color,edgecolor='#333',linewidth=.6,zorder=3)
        label=labels[i].replace(' / ','/').replace(' ',r'\ ')
        ax.text(x+(.35 if i==11 else 0),y+(.35 if i in (10,11) else -.50),f'ASV{display_ids[i]:02d}\n$\\it{{{label}}}$',ha='center',va=('bottom' if i in (10,11) else 'top'),fontsize=5.5,zorder=4)
    ax.text(2.5,8.9,'Group II',ha='center',fontsize=7,fontweight='bold',color='#8b004d')
    ax.text(7.3,8.9,'Group I',ha='center',fontsize=7,fontweight='bold',color='#a65a00')
    ax.set_title(title + r' ($\mathit{n}$ = ' + str(len(edges)) + ')',loc='left',fontsize=8,fontweight='bold')
    ax.text(.02,.98,note,transform=ax.transAxes,va='top',fontsize=6)
    ax.set_xlim(.4,10.5);ax.set_ylim(.8,11.1);ax.set_aspect('equal');ax.axis('off')
sizes=[.5,2,4]
size_handles=[Line2D([],[],marker='o',linestyle='',markerfacecolor='white',markeredgecolor='#333',markersize=sqrt(75*v),label=f'{v:g}%') for v in sizes]
line_values=[.30,.50,.70]
line_handles=[Line2D([],[],color='#777',linewidth=.6+5*(v-.30),label=f'{v:.2f}') for v in line_values]
fig.legend(handles=size_handles,loc='lower center',bbox_to_anchor=(.26,.16),ncol=3,frameon=False,fontsize=7)
fig.legend(handles=line_handles,loc='lower center',bbox_to_anchor=(.75,.16),ncol=3,frameon=False,fontsize=7)
fig.text(.26,.245,'Mean relative abundance in oil-treated bottles',ha='center',fontsize=7)
fig.text(.75,.245,'Positive correlation coefficient',ha='center',fontsize=7)
fig.subplots_adjust(left=.02,right=.98,top=.91,bottom=.31,wspace=.12)
fig.savefig(b.parent.parent/'figures/network_comparison.png',dpi=300)
fig.savefig(b.parent.parent/'figures/network_comparison.pdf')
print('Saved three-network comparison')
