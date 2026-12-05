"""Refresh partial-correlation results in the existing 36-pair workbooks."""
from copy import copy
from pathlib import Path
import pandas as pd
from openpyxl import load_workbook

base = Path(__file__).resolve().parent / 'focal_network'
nodes = pd.read_csv(base / 'nodes.csv').sort_values('pooled_oil_mean_relative_pct', ascending=False)
pairs = pd.read_csv(base / 'pairs_36.csv')
ids = {asv: f'ASV{i:02d}' for i, asv in enumerate(nodes.ASV, 1)}
lookup = {(ids[r.ASV1], ids[r.ASV2]): r for r in pairs.itertuples()}
assert len(lookup) == 36
for name in ('ASV_36_pairs_clear_headers.xlsx', 'ASV_36_pairs_three_networks.xlsx'):
    path = base / name
    book = load_workbook(path)
    sheet = book['36 ASV pairs']
    for row_number in range(5, 41):
        row = lookup[(sheet.cell(row_number, 1).value, sheet.cell(row_number, 3).value)]
        edge = row.rho >= .30 and row.partial_q36 < .05 and row.fisher_OR > 1 and row.fisher_q36 < .01
        for col, value in ((7, row.rho), (8, row.partial_q36)):
            cell = sheet.cell(row_number, col)
            cell.value = float(value)
            font = copy(cell.font)
            font.bold = bool(edge)
            font.color = '008000' if edge else '000000'
            cell.font = font
    sheet['A45'] = ('Partial: rho >= 0.30 and BH q < 0.05, Fisher OR > 1 and Fisher BH q < 0.01 '
                    '(8 edges); adjusted for nutrient, pressure and Station as categorical fixed effects.')
    book.save(path)
    print('Updated', path)
