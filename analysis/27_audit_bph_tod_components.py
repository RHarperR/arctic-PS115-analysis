"""Export component-level evidence without changing pathway classification.

Different loci supporting bphD and todF are separate component evidence,
not experimental confirmation of substrate specificity.
"""
from pathlib import Path
import pandas as pd

r = Path(__file__).resolve().parent
p = r / 'reference_genome_functions'
ortho = pd.read_csv(p / 'summary/gene_hits.csv')
direct = pd.read_csv(p / 'summary/direct_hits.csv')
direct = direct[(direct.identity >= 40) & (direct.query_coverage >= .70)
                & (direct.evalue <= 1e-20)]
rules = pd.read_csv(p / 'pathway_gene_sets.csv')
comp = pd.read_csv(p / 'summary/category_completeness.csv')
rows, summary = [], []
for genome in comp.genome.unique():
    for el in rules[(rules.category.isin(['Biphenyl genes', 'Toluene genes']))
                    & (rules.element_type == 'gene')].itertuples():
        genes = el.hadeg_genes.split(';')
        a = ortho[(ortho.genome == genome) & ortho.gene.isin(genes)]
        b = direct[(direct.genome == genome) & direct.gene.isin(genes)]
        loci = sorted(set(a.genome_locus) | set(b.genome_locus))
        for loc in loci:
            oa = a[a.genome_locus == loc]
            db = b[b.genome_locus == loc].sort_values('bitscore', ascending=False)
            rows.append(dict(genome=genome, category=el.category,
                             element=el.element, genome_locus=loc,
                             orthogroup=int(not oa.empty),
                             orthogroup_genes=';'.join(sorted(set(oa.gene))),
                             direct_genes=';'.join(sorted(set(db.gene))),
                             direct_best_identity=db.identity.iloc[0] if len(db) else '',
                             direct_best_bitscore=db.bitscore.iloc[0] if len(db) else ''))
    item = dict(genome=genome, Display_label=comp[comp.genome == genome].Display_label.iloc[0])
    sets = {}
    for name, gene in [('bphD', 'AeCI_bphD'), ('todF', 'AeCZGII_todF')]:
        a = ortho[(ortho.genome == genome) & (ortho.gene == gene)]
        b = direct[(direct.genome == genome) & (direct.gene == gene)].sort_values('bitscore', ascending=False)
        sets[name] = set(a.genome_locus) | set(b.genome_locus)
        item[name + '_orthogroup_loci'] = ';'.join(sorted(set(a.genome_locus)))
        item[name + '_all_loci'] = ';'.join(sorted(sets[name]))
        item[name + '_direct_best_locus'] = b.genome_locus.iloc[0] if len(b) else ''
        item[name + '_direct_best_identity'] = b.identity.iloc[0] if len(b) else ''
    item['shared_hydrolase_loci'] = ';'.join(sorted(sets['bphD'] & sets['todF']))
    item['distinct_component_loci'] = int(bool(sets['bphD'] - sets['todF']) and bool(sets['todF'] - sets['bphD']))
    summary.append(item)
pd.DataFrame(rows).to_csv(p / 'summary/bph_tod_component_evidence.csv', index=False)
pd.DataFrame(summary).to_csv(p / 'summary/bph_tod_hydrolase_audit.csv', index=False)
print('Exported all qualifying component loci and paired hydrolase evidence for 16 references.')
