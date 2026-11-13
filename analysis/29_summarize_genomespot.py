"""Summarize the 16 reference-genome GenomeSPOT prediction files."""
from pathlib import Path
import pandas as pd
root=Path(__file__).resolve().parent
out=root/'genomespot'
refs=pd.read_csv(root/'reference_inputs/reference_genomes.csv')
sources=pd.read_csv(out/'genomespot_sources.csv').set_index('Accession')
rows=[]
for ref in refs.itertuples():
    source=sources.loc[ref.Accession]
    if 'local_input_proteins' in sources.columns:
        protein=root.parent/source.local_input_proteins
        assert protein.is_file(), protein
        contigs=root.parent/source.local_input_contigs
        assert contigs.is_file(), contigs
    p=out/'raw'/(ref.Accession+'.predictions.tsv')
    t=pd.read_csv(p,sep='\t',keep_default_na=False)
    assert len(t)==10 and t.target.is_unique
    t.insert(0,'Display_label',ref.Display_label)
    t.insert(0,'Reference',ref.Reference)
    t.insert(0,'Accession',ref.Accession)
    rows.append(t)
long=pd.concat(rows,ignore_index=True)
assert len(long)==160
long.to_csv(out/'predictions_long.csv',index=False)
flags=long[(long.warning!='None')|(long.is_novel.astype(str).str.lower()=='true')]
flags.to_csv(out/'predictions_flags.csv',index=False)
wide=long.pivot(index=['Accession','Reference','Display_label'],columns='target',values='value').reset_index()
wide=refs[['Accession']].merge(wide,on='Accession',validate='one_to_one')
wide.to_csv(out/'predictions_wide.csv',index=False)
print('Verified and summarized 16 genomes x 10 traits; error, units, novelty and warnings retained in long table.')
