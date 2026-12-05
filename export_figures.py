"""Index publication figures and their generating scripts."""
from pathlib import Path
import csv
root=Path(__file__).resolve().parent
out=root/'figures';out.mkdir(exist_ok=True)
generators={'fig1_a':'analysis/04_plot_figure1a.py','fig1_b':'analysis/05_plot_figure1b.py',
 'fig2':'analysis/08_plot_figure2.R','fig3':'analysis/34_plot_figure3_11_stations.py',
 'fig_s1':'analysis/07_plot_figure_s1.R','fig4':'analysis/30_plot_figure4.py',
 'network_comparison':'analysis/21_plot_networks.py',
 'partial_sparcc_networks':'analysis/32_plot_partial_sparcc_networks.py'}
rows=[]
for stem,script in generators.items():
 for ext in ('pdf','png','tif'):
  p=out/(stem+'.'+ext)
  if p.is_file():rows.append([p.name,p.relative_to(root).as_posix(),script])
with (out/'FIGURE_SOURCES.csv').open('w',newline='',encoding='utf-8') as f:
 w=csv.writer(f);w.writerow(['filename','source_relative_path','generator_script']);w.writerows(rows)
print('Indexed',len(rows),'publication figure files.')
