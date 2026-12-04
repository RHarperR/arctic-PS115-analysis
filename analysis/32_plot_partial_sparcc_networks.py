from pathlib import Path
import pandas as pd, matplotlib.pyplot as plt
from matplotlib.lines import Line2D
b=Path(__file__).resolve().parent/'focal_network'; z=pd.read_csv(b/'pairs_36.csv'); n=pd.read_csv(b/'nodes.csv');
filters=[(z.spearman_rho>=.35)&(z.spearman_q36<.05)&(z.fisher_OR>1)&(z.fisher_q36<.01),(z.rho>=.35)&(z.partial_q36<.05)&(z.fisher_OR>1)&(z.fisher_q36<.01),(z.r>=.35)&(z.q_all_28203<.05)]
pos={2:(1.6,7),3:(9.5,2),4:(6.1,7),6:(7,5.2),7:(1.3,3.4),8:(3.6,3.4),9:(4.5,5.1),10:(4.6,7),11:(8.3,7)}; ids=dict(zip(n.ASV,n['rank'])); labels={2:'Polycyclovorans',3:'Cycloclasticus',4:'Sphingorhabdus',6:'Oleispira',7:'Alcanivorax',8:'uncultured alpha-prot.',9:'Immundisolibacter',10:'Pseudomonas',11:'Paraglaciecola'}
gtdb=pd.read_csv(b/'gtdb_r226_best_hit_genera.csv'); labels=dict(zip(gtdb['rank'],gtdb['GTDB_best_hit_genera']))
labels[6]='Oleispira'  # Display choice; the GTDB best-hit table retains the tie.
display_ids={rank: i for i, rank in enumerate(sorted(n['rank']), start=1)}
plt.rcParams.update({'font.family':'Arial','pdf.fonttype':42});fig,axes=plt.subplots(1,2,figsize=(12,6));titles=['a  Partial correlation + Fisher','b  SparCC']; cols=['rho','r']; filters=filters[1:];
for ax,title,col,mask in zip(axes,titles,cols,filters):
 edges=z[mask]
 for e in edges.itertuples():
  u,v=pos[ids[e.ASV1]],pos[ids[e.ASV2]];val=getattr(e,col);ax.plot([u[0],v[0]],[u[1],v[1]],color='#777777',lw=1+12*(val-.35),zorder=1)
 for row in n.itertuples():
  i=row.rank;x,y=pos[i];color='#4CAF50' if i==3 else '#ed9b35' if i in (4,6,11) else '#b00062';ax.scatter(x,y,s=260*row.pooled_oil_mean_relative_pct,color=color,edgecolor='#333',linewidth=.8,zorder=3);ax.text(x,y+(.34 if i==10 else -.43),f'ASV{display_ids[i]:02d}\n$\\it{{{labels[i].replace(" / ", "/").replace(chr(32), chr(92) + chr(32))}}}$',ha='center',va=('bottom' if i==10 else 'top'),fontsize=7.3,zorder=4)
 ax.text(2.5, 7.85, 'Group II', ha='center', va='center', fontsize=10, fontweight='bold', color='#8b004d')
 ax.text(7.3, 7.85, 'Group I', ha='center', va='center', fontsize=10, fontweight='bold', color='#a65a00')
 ax.set_title(f'{title}  (n={len(edges)} edges)',loc='left',fontsize=12,fontweight='bold');ax.set_xlim(.4,10.5);ax.set_ylim(.8,8.2);ax.set_aspect('equal');ax.axis('off')
# Scatter area is in points squared; legend markers use its square root.
from math import sqrt
sizes = [0.5, 1, 2, 3]
size_handles = [Line2D([], [], marker='o', linestyle='', markerfacecolor='#bbbbbb', markeredgecolor='#333333', markersize=sqrt(260*v), label=f'{v:g}%') for v in sizes]
line_values = [0.35, 0.5, 0.7]
line_handles = [Line2D([], [], color='#777777', linewidth=1+12*(v-.35), label=f'{v:.2f}') for v in line_values]
fig.legend(handles=size_handles, loc='lower center', bbox_to_anchor=(.29,.14), ncol=4, frameon=False, fontsize=8, title_fontsize=9, columnspacing=1.7, handletextpad=1.0)
fig.legend(handles=line_handles, loc='lower center', bbox_to_anchor=(.76,.14), ncol=3, frameon=False, fontsize=8, title_fontsize=9, columnspacing=1.5)
fig.text(.29,.225,'Mean relative abundance in oil-treated bottles',ha='center',fontsize=9)
fig.text(.76,.225,'Positive correlation (r or ρ)',ha='center',fontsize=9)
fig.subplots_adjust(left=.025,right=.98,top=.93,bottom=.28,wspace=.08);fig.savefig(b.parent.parent/'figures/partial_sparcc_networks.png',dpi=220,bbox_inches='tight');fig.savefig(b.parent.parent/'figures/partial_sparcc_networks.pdf',bbox_inches='tight');print('saved',b)
