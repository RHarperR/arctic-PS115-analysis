"""Score the 16 reference genomes for the seven Fig. 4 categories.

Rule
  marker genes      : shared Proteinortho orthogroup only (identity 40 %, coverage 70 %)
  gene-set genes    : orthogroup or DIAMOND best hit (identity >= 40 %, query
                      coverage >= 70 %, E <= 1e-20)
  pathway detected  : marker present and detected genes / gene set >= the
                      category threshold (50 %, 100 % for emulsan)
  Biphenyl/toluene  : the RHD alpha subunits bphA, bphA1, bphAa, bedC1 and
                      todC1 form one marker family, because the encoded
                      enzymes share substrate range and cannot be separated by
                      sequence similarity.
"""
from pathlib import Path
import pandas as pd

r = Path(__file__).resolve().parent
ID_MIN, QCOV_MIN, EVAL_MAX = 40.0, 0.70, 1e-20

refs_path = r / 'focal_phylogeny/reference_annotations.csv'
refs = pd.read_csv(r / 'reference_inputs/reference_genomes.csv')
refs['genome'] = [('RS_' if a.startswith('GCF') else 'GB_') + a for a in refs.Accession]

ortho = pd.read_csv(r / 'reference_genome_functions/summary/gene_hits.csv')
direct = pd.read_csv(r / 'reference_genome_functions/summary/direct_hits.csv')
direct = direct[(direct.identity >= ID_MIN) & (direct.query_coverage >= QCOV_MIN)
                & (direct.evalue <= EVAL_MAX)]
rules = pd.read_csv(r / 'reference_genome_functions/pathway_gene_sets.csv')


def ortho_locus(genome, gene):
    z = ortho[(ortho.genome == genome) & (ortho.gene == gene)]
    return str(z.genome_locus.iloc[0]).split(';')[0] if not z.empty else ''


def direct_locus(genome, gene):
    z = direct[(direct.genome == genome) & (direct.gene == gene)]
    if z.empty:
        return ''
    return z.sort_values('bitscore', ascending=False).genome_locus.iloc[0]


def locus(genome, gene):
    return ortho_locus(genome, gene) or direct_locus(genome, gene)


def in_ortho(genome, gene):
    return bool(ortho_locus(genome, gene))


def detected(genome, gene):
    return in_ortho(genome, gene) or bool(direct_locus(genome, gene))


def cluster_count(loci):
    best, by = 0, {}
    for x in loci:
        parts = str(x).split('_')
        if len(parts) < 2 or not parts[-1].isdigit():
            continue
        by.setdefault('_'.join(parts[:-1]), []).append(int(parts[-1]))
    for v in by.values():
        v.sort()
        for a in range(len(v)):
            best = max(best, sum(1 for b in v[a:] if b - v[a] <= 10))
    return best


cats = list(dict.fromkeys(rules.category))
rows, loci_by = [], {}
for acc, g in zip(refs.Accession, refs.genome):
    label = refs.loc[refs.Accession == acc, 'Display_label'].iloc[0]
    ref = refs.loc[refs.Accession == acc, 'Reference'].iloc[0]
    for cat in cats:
        sub = rules[rules.category == cat]
        ctype = sub.category_type.iloc[0]
        threshold = float(sub.min_completeness.iloc[0])
        marker = [x for e in sub[sub.element_type == 'marker'].hadeg_genes
                  for x in e.split(';')]
        gate = any(in_ortho(g, x) for x in marker)
        els = list(sub[sub.element_type == 'gene'].itertuples())
        if ctype == 'marker':
            rows.append(dict(Reference=ref, Display_label=label, genome=g,
                             category=cat, type='marker', marker=int(gate),
                             genes_detected=pd.NA, genes_total=pd.NA,
                             completeness=pd.NA,
                             status='marker' if gate else 'none',
                             shared_loci=0, clustered=pd.NA))
            continue
        got, loci = [], []
        for el in els:
            hit = next((x for x in el.hadeg_genes.split(';') if detected(g, x)), None)
            if hit:
                got.append(el.element)
                loc = locus(g, hit)
                if loc:
                    loci.append(loc)
        loci_by[(g, cat)] = set(loci)
        n, total = len(got), len(els)
        comp = n / total
        if not gate:
            status = 'none'
        elif comp == 1:
            status = 'complete'
        elif comp >= threshold:
            status = 'partial'
        else:
            status = 'marker'
        rows.append(dict(Reference=ref, Display_label=label, genome=g, category=cat,
                         type='pathway', marker=int(gate), genes_detected=n,
                         genes_total=total, completeness=round(comp, 3),
                         status=status, shared_loci=0,
                         clustered=cluster_count(loci)))

comp = pd.DataFrame(rows)
pair = {'Biphenyl genes': 'Toluene genes', 'Toluene genes': 'Biphenyl genes'}
comp['shared_loci'] = [len(loci_by[(g, c)] & loci_by[(g, pair[c])]) if c in pair else 0
                       for g, c in zip(comp.genome, comp.category)]
comp[['Reference', 'Display_label', 'genome', 'category', 'type', 'marker',
      'genes_detected', 'genes_total', 'completeness', 'status', 'shared_loci',
      'clustered']].to_csv(
    r / 'reference_genome_functions/summary/category_completeness.csv', index=False)

for cat in cats:
    z = comp[comp.category == cat]
    pos = ((z.status == 'marker') if z.type.iloc[0] == 'marker'
           else z.status.isin(['partial', 'complete']))
    refs[cat] = [int(pos[comp.genome == g].iloc[0]) for g in refs.genome]
refs.drop(columns='genome').to_csv(refs_path, index=False)

overlap = []
for acc, g in zip(refs.Accession, refs.genome):
    a, b = loci_by[(g, 'Biphenyl genes')], loci_by[(g, 'Toluene genes')]
    bph = [direct[(direct.genome == g) & (direct.gene == x)].identity.max()
           for x in ['AeCI_bphA', 'AeCI_bphA1', 'AeCI_bphAa']]
    tod = direct[(direct.genome == g) & (direct.gene == 'TOD_todC1')].identity.max()
    bph_id = max([x for x in bph if pd.notna(x)], default=float('nan'))
    primary = ('none' if pd.isna(bph_id) and pd.isna(tod) else
               'bph' if pd.isna(tod) else 'tod' if pd.isna(bph_id) else
               'bph' if bph_id >= tod else 'tod')
    overlap.append(dict(Reference=refs.loc[refs.Accession == acc, 'Reference'].iloc[0],
                        genome=g, biphenyl_loci=len(a), toluene_loci=len(b),
                        shared=len(a & b),
                        bphA_identity=round(bph_id, 1) if not pd.isna(bph_id) else '',
                        todC1_identity=round(tod, 1) if not pd.isna(tod) else '',
                        primary_alpha=primary,
                        shared_loci=';'.join(sorted(a & b))))
pd.DataFrame(overlap).to_csv(
    r / 'reference_genome_functions/summary/bph_tod_overlap.csv', index=False)

print(refs[['Accession'] + cats].set_index('Accession').sum().to_string())
print(f'16 references x {len(cats)} categories written')
