"""Export distance-model and PCoA-axis result tables for the project."""
from pathlib import Path
import pandas as pd
root=Path(__file__).resolve().parent
out=root/'analysis/microcosm_results'
def markdown(df):
 def cell(x):
  if pd.isna(x): return ''
  if isinstance(x,float): return f'{x:.6g}'
  return str(x)
 return '| '+' | '.join(df.columns)+' |\n| '+' | '.join(['---']*len(df.columns))+' |\n'+'\n'.join('| '+' | '.join(cell(x) for x in row)+' |' for row in df.itertuples(index=False,name=None))
z=pd.read_csv(out/'all_sources_PCoA_axis_LMM.csv')
z=z[z.Metric=='weighted_UniFrac']
cols=['Axis','Axis_explained_percent','Term','NumDF','DenDF','F_value','Partial_R2','p_raw','p_bh']
(out/'Table_beta_axis_models.md').write_text('# Weighted-UniFrac PCoA axis models\n\n'+markdown(z[cols])+"\n\nUncorrected PCoA; axis percentages use the sum of positive eigenvalues. Models include treatment terms and a Station random intercept. BH adjustment covers nine axis-by-term tests. Distance-level inference uses PERMANOVA with Station as a fixed effect.\n",encoding='utf-8')
paths=list(out.glob('all_sources_PERMANOVA_*_station_adjusted.csv'))
paths+=list((root/'analysis/sediment_diversity/rarefaction_6000_main').glob('*PERMANOVA*.csv'))
sections=['# PERMANOVA','Marginal tests using vegan::adonis2; add=FALSE and sqrt.dist=FALSE. R2 is term sum of squares divided by total sum of squares. Station is a fixed effect where indicated; permutations are restricted within Station for station-adjusted models. Surface-only models use unrestricted permutations.']
for p in sorted(paths):
 t=pd.read_csv(p)
 if t.columns[0].startswith('Unnamed'):t=t.rename(columns={t.columns[0]:'Term'})
 sections+=['## '+p.stem,markdown(t)]
(out/'Table_PERMANOVA.md').write_text('\n\n'.join(sections)+'\n',encoding='utf-8')
print('Exported PERMANOVA and PCoA-axis tables.')
