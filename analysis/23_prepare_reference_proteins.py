"""Prepare working proteins from bundled inputs; optionally rebuild from GTDB."""
from pathlib import Path
import argparse,csv,gzip,json,subprocess
p=argparse.ArgumentParser()
p.add_argument('--references',type=Path,default=Path(__file__).resolve().parent/'reference_inputs/reference_genomes.csv')
base=Path(__file__).resolve().parent
p.add_argument('--gtdb-proteins',type=Path,help='Optional: rebuild from external GTDB archives instead of bundled proteins')
p.add_argument('--genomes-dir',type=Path,default=base/'reference_inputs/genomes')
p.add_argument('--out-dir',type=Path,default=base/'reference_genome_functions/proteins')
p.add_argument('--prodigal',default='prodigal')
a=p.parse_args();a.out_dir.mkdir(parents=True,exist_ok=True)
rows=[];commands=[]
for ref in csv.DictReader(a.references.open(encoding='utf-8-sig')):
 acc=ref['Accession'];genome=('RS_' if acc.startswith('GCF') else 'GB_')+acc
 target=a.out_dir/(genome+'_protein.faa')
 source=(a.gtdb_proteins/(genome+'_protein.faa.gz') if a.gtdb_proteins is not None
         else base/'reference_inputs/hadeg_proteins'/(genome+'_protein.faa'))
 if a.gtdb_proteins is None:
  content=source.read_bytes()
  if source.resolve()!=target.resolve():target.write_bytes(content)
  origin='Bundled original HADEG input protein'
 elif source.exists():
  target.write_bytes(gzip.decompress(source.read_bytes()));origin='GTDB r226 representative protein archive'
 else:
  if acc not in {'GCF_000315075.1','GCA_002716545.1'}:raise FileNotFoundError(source)
  source=a.genomes_dir/(acc+'.fna')
  cmd=[a.prodigal,'-m','-p','single','-q','-f','gff','-g','11','-a',str(target),'-i',str(source),'-o',str(a.out_dir/(genome+'.gff'))]
  with (a.out_dir/(genome+'_prodigal.log')).open('w') as log:subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
  commands.append(cmd);origin='Prodigal 2.6.3, single, masked N runs, translation table 11; non-representative genome'
 content=target.read_bytes()
 rows.append([acc,genome,origin,str(source.resolve()),str(target.resolve()),content.count(b'>')])
with (a.out_dir/'protein_sources.csv').open('w',newline='',encoding='utf-8') as f:
 w=csv.writer(f);w.writerow(['Accession','genome_id','origin','source_path','protein_path','protein_count']);w.writerows(rows)
(a.out_dir/'prodigal_commands.json').write_text(json.dumps(commands,indent=2),encoding='utf-8')
print('Prepared',len(rows),'reference proteomes.')
