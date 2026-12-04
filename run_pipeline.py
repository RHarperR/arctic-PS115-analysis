"""Explicit final-analysis stages; run --help for usage."""
import argparse, subprocess, sys
from pathlib import Path
root=Path(__file__).resolve().parent
analysis=root/'analysis'
p=argparse.ArgumentParser()
p.add_argument('stage',choices=['sediment','microcosm','differential','network','figures','geochemistry','map','selection','tree','genomespot','function-summary'])
p.add_argument('--rscript',default='Rscript')
p.add_argument('--bathymetry',type=Path)
p.add_argument('--dry-run',action='store_true',help='Print commands without running analyses')
args=p.parse_args()
def run(name,*extra):
    runtime=args.rscript if name.endswith('.R') else sys.executable
    script=analysis/name
    if not script.is_file():raise FileNotFoundError(script)
    command=[runtime,str(script),*extra]
    if args.dry_run:
        print(subprocess.list2cmdline(command))
        return
    result=subprocess.run(command,cwd=root)
    if result.returncode:
        raise SystemExit(f'{name}: exit {result.returncode}; inspect outputs and runtime before continuing.')
if args.stage=='map':
    if not args.bathymetry:p.error('--bathymetry is required for map')
    run('04_plot_figure1a.py','--bathymetry',str(args.bathymetry.resolve()))
elif args.stage=='geochemistry':
    run('05_plot_figure1b.py')
elif args.stage=='sediment':
    run('03_prepare_asv_data.R');run('06_analyze_original_sediments.R');run('31_analyze_sediment_table_s6.R')
elif args.stage=='microcosm':
    for s in ['10_prepare_microcosms.R','11_analyze_microcosms.R','12_export_microcosm_ordination.R','13_prepare_co2.py']:run(s)
elif args.stage=='differential':
    for s in ['15_differential_abundance.R','16_dream_oil_response.R','17_select_focal_asvs.py']:run(s)
    run('lib/export_network_nodes.R')
elif args.stage=='genomespot':run('29_summarize_genomespot.py')
elif args.stage=='function-summary':
    f=analysis/'reference_genome_functions'
    run('25_summarize_hits.py','--orthogroups',str(f/'hadeg/PS115_16refs_HADEG.proteinortho.tsv'),
        '--pathways',str(f/'hadeg_pathway_definitions.csv'),
        '--supplementary',str(f/'supplementary_reference_genes.csv'),
        '--out-dir',str(f/'summary'))
    run('26_integrate_reference_functions.py')
    run('27_audit_bph_tod_components.py')
    run('28_export_hadeg_results.py')
elif args.stage=='selection':
    run('17_select_focal_asvs.py')
    run('lib/export_network_nodes.R')
elif args.stage=='tree':run('22_build_reference_tree.py')
elif args.stage=='network':run('20_analyze_networks.R')
else:
    for s in ['07_plot_figure_s1.R','08_plot_figure2.R','09_summarize_figure2.py','34_plot_figure3_11_stations.py']:run(s)
    if args.dry_run:
        print(subprocess.list2cmdline([sys.executable,str(root/'export_tables.py')]))
    else:
        subprocess.run([sys.executable,str(root/'export_tables.py')],cwd=root,check=True)
    run('21_plot_networks.py')
    run('30_plot_figure4.py')
