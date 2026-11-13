from pathlib import Path
import pandas as pd, matplotlib.pyplot as plt
from matplotlib.lines import Line2D
b=Path(__file__).resolve().parent/'focal_network'; z=pd.read_csv(b/'pairs_36.csv'); n=pd.read_csv(b/'nodes.csv');
filters=[(z.spearman_rho>=.35)&(z.spearman_q36<.05)&(z.fisher_OR>1)&(z.fisher_q36<.01),(z.rho>=.35)&(z.partial_q36<.05)&(z.fisher_OR>1)&(z.fisher_q36<.01),(z.r>=.35)&(z.q_all_28203<.05)]
pos={2:(1.6,7),3:(9.5,2),4:(6.1,7),6:(7,5.2),7:(1.3,3.4),8:(3.6,3.4),9:(4.5,5.1),10:(4.6,7),11:(8.3,7)}; ids=dict(zip(n.ASV,n['rank'])); labels={2:'Polycyclovorans',3:'Cycloclasticus',4:'Sphingorhabdus',6:'Oleispira',7:'Alcanivorax',8:'uncultured alpha-prot.',9:'Immundisolibacter',10:'Pseudomonas',11:'Paraglaciecola'}
plt.rcParams.update({'font.family':'Arial','pdf.fonttype':42});fig,axes=plt.subplots(1,3,figsize=(18,6));titles=['A  Spearman + Fisher','B  Partial correlation + Fisher','C  SparCC']; cols=['spearman_rho','rho','r'];
for ax,title,col,mask in zip(axes,titles,cols,filters):
 edges=z[mask];edges.to_csv(b/(col+'_r035_fisher_q001_edges.csv'),index=False,encoding='utf-8-sig')
 for e in edges.itertuples():
  u,v=pos[ids[e.ASV1]],pos[ids[e.ASV2]];val=getattr(e,col);ax.plot([u[0],v[0]],[u[1],v[1]],color='#777777',lw=1+12*(val-.35),zorder=1)
 for row in n.itertuples():
  i=row.rank;x,y=pos[i];color='#4CAF50' if i==3 else '#ed9b35' if i in (4,6,11) else '#b00062';ax.scatter(x,y,s=260*row.pooled_oil_mean_relative_pct,color=color,edgecolor='#333',linewidth=.8,zorder=3);ax.text(x,y+(.34 if i==10 else -.43),f'ASV{i:02d}  {labels[i]}\n{row.ASV[:8]}',ha='center',va=('bottom' if i==10 else 'top'),fontsize=7.3,zorder=4)
 ax.set_title(f'{title}  (n={len(edges)} edges)',loc='left',fontsize=12,fontweight='bold');ax.set_xlim(.4,10.5);ax.set_ylim(.8,8.2);ax.set_aspect('equal');ax.axis('off')
fig.text(.5,.125,'Node area: mean relative abundance in oil-treated bottles; line width: positive correlation strength.',ha='center',fontsize=10)
fig.text(.5,.085,'r or ρ ≥ 0.35; BH q < 0.05 for correlations; Fisher BH q < 0.01 (36 pairs); SparCC BH q < 0.05 (28,203 pairs).',ha='center',fontsize=9)
fig.text(.5,.05,'Fisher odds ratio > 1; partial correlation adjusts Nutrient and Pressure. Exploratory associations.',ha='center',fontsize=9)
fig.subplots_adjust(left=.025,right=.98,top=.91,bottom=.19,wspace=.08);fig.savefig(b.parent.parent/'figures/network_comparison.png',dpi=220,bbox_inches='tight');fig.savefig(b.parent.parent/'figures/network_comparison.pdf',bbox_inches='tight');print('saved',b)

