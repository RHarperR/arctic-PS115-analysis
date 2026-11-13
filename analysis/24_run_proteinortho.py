"""Screen reference-genome proteins against HADEG using Proteinortho."""
import argparse,subprocess,shutil,json
from pathlib import Path
p=argparse.ArgumentParser()
base=Path(__file__).resolve().parent
p.add_argument('--proteins-dir',type=Path,default=base/'reference_inputs/hadeg_proteins')
p.add_argument('--database',type=Path,default=base/'reference_inputs/HADEG_protein_database_231119.faa')
p.add_argument('--supplementary',type=Path,default=Path(__file__).resolve().parent/'reference_genome_functions/tod_supplement.faa')
p.add_argument('--out-dir',type=Path,required=True)
p.add_argument('--proteinortho',default='proteinortho')
p.add_argument('--cpus',type=int,default=8)
p.add_argument('--project',default='HADEG')
a=p.parse_args()
assert a.cpus>0 and a.project.replace('_','').isalnum()
proteins=sorted(a.proteins_dir.resolve().glob('*_protein.faa'))
if not proteins:raise SystemExit('No *_protein.faa inputs found')
database=a.database.resolve()
if not database.is_file():raise FileNotFoundError(database)
out=a.out_dir.resolve();out.mkdir(parents=True,exist_ok=True)
# Canonical database basename matches the downstream orthogroup parser.
db=out/'HADEG_protein_database_231119.faa'
if database!=db:
 if db.exists():raise FileExistsError(db)
 shutil.copy2(database,db)
supplementary=a.supplementary.resolve()
if not supplementary.is_file():raise FileNotFoundError(supplementary)
cmd=[a.proteinortho,*map(str,proteins),str(db),str(supplementary),'-identity=40','-conn=0.1',
     '-cov=70','-e=1e-5',f'-cpus={a.cpus}',f'-project={a.project}']
(out/'run_command.json').write_text(json.dumps(cmd,indent=2),encoding='utf-8')
with (out/'run.log').open('w',encoding='utf-8') as log:
 subprocess.run(cmd,cwd=out,stdout=log,stderr=subprocess.STDOUT,check=True)
result=out/f'{a.project}.proteinortho.tsv'
if not result.is_file():raise FileNotFoundError(result)
print(result)
