"""Select dream candidates, auxiliary DESeq2 candidates and their intersection.

dream (primary)
  logFC > 2.5 and BH q < 0.05 in either oil contrast, then mean relative
  abundance across oil-treated bottles > 0.4%.
DESeq2 (auxiliary)
  log2FoldChange > 0 and BH-adjusted P < 1e-4 in either contrast, then mean
  relative abundance across oil-treated bottles > 0.4%.
The two sets are intersected on the full ASV identifier.
"""
from pathlib import Path
import argparse
import pandas as pd
p=argparse.ArgumentParser();p.add_argument('--check',action='store_true');args=p.parse_args()
a=Path(__file__).resolve().parent
out=a/'oil_response';net=a/'focal_network'
ABUNDANCE_MIN=0.4
d=pd.read_csv(out/'dream/dream_all_ASVs.csv')
keep=((d.light_logFC>2.5)&(d.light_BH<.05))|((d.heavy_logFC>2.5)&(d.heavy_BH<.05))
strong=d.loc[keep].sort_values('pooled_oil_mean_relative_pct',ascending=False).copy()
strong['rank']=range(1,len(strong)+1)
# Abundance filter instead of a fixed top-n, so both branches use one rule.
candidates=strong[strong.pooled_oil_mean_relative_pct>ABUNDANCE_MIN].copy()
aux=set()
for oil in ('light','heavy'):
 t=pd.read_csv(a/f'differential_abundance/{oil}_vs_control_all_ASVs.csv')
 aux.update(t.loc[(t.log2FoldChange>0)&(t.padj<1e-4),'ASV'])
aux_all=d[d.ASV.isin(aux)].copy()
aux_abundant=aux_all[aux_all.pooled_oil_mean_relative_pct>ABUNDANCE_MIN]
focal=candidates[candidates.ASV.isin(aux_abundant.ASV)].copy()
if args.check:
 assert (len(strong),len(candidates),len(aux_all),len(aux_abundant),len(focal))==(14,11,56,10,9), (len(strong),len(candidates),len(aux_all),len(aux_abundant),len(focal))
 existing=pd.read_csv(net/'nodes.csv')
 assert focal.ASV.tolist()==existing.ASV.tolist(), 'Focal identities/order differ from saved nine-node results'
print(f'dream {len(strong)} -> {len(candidates)}; DESeq2 {len(aux_all)} -> {len(aux_abundant)}; intersection {len(focal)}; check={args.check}')
if not args.check:
 strong.to_csv(out/'dream_strong_candidates.csv',index=False)
 candidates.to_csv(out/'dream_candidates.csv',index=False)
 aux_all.to_csv(out/'deseq2_auxiliary_BH1e-4.csv',index=False)
 aux_abundant.to_csv(out/'deseq2_auxiliary_BH1e-4_abundant.csv',index=False)
 focal.to_csv(out/'focal_intersection.csv',index=False)
 audit=d[['ASV','pooled_oil_mean_relative_pct']].copy()
 audit['dream_candidates']=audit.ASV.isin(candidates.ASV)
 audit['deseq2_auxiliary']=audit.ASV.isin(aux_abundant.ASV)
 audit['focal9']=audit.ASV.isin(focal.ASV)
 audit.to_csv(out/'selection_audit.csv',index=False)
