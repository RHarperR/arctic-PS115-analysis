"""List project files and their sizes."""
from pathlib import Path
import csv
root=Path(__file__).resolve().parent
out=root/'PACKAGE_MANIFEST.csv'
rows=[]
for p in sorted(root.rglob('*')):
    if not p.is_file():continue
    rel=p.relative_to(root).as_posix()
    if rel==out.name or rel.startswith('.git/'):continue
    rows.append([rel,p.stat().st_size])
with out.open('w',newline='',encoding='utf-8') as f:
    w=csv.writer(f);w.writerow(['path','bytes']);w.writerows(rows)
print('Recorded',len(rows),'files in',out.name)
