"""Check the declared inputs; availability does not prove reproducibility."""
from pathlib import Path
import argparse
import csv

p = argparse.ArgumentParser()
p.add_argument('--require-all', action='store_true', help='Fail if a required declared input is absent')
a = p.parse_args()
root = Path(__file__).resolve().parent
problems = []
with (root / 'INPUT_FILES.csv').open(encoding='utf-8') as handle:
    for row in csv.DictReader(handle):
        path = root / row['path']
        optional = row['role'] == 'generated_cache'
        status = 'OK' if path.is_file() else ('REBUILD' if optional else 'ABSENT')
        if not path.is_file() and not optional:
            problems.append(row['path'])
        print(f'{status:8} [{row["role"]}] {row["path"]}')
if a.require_all and problems:
    raise SystemExit(1)
