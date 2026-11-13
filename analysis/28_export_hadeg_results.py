"""Organize HADEG evidence and final calls under the existing decision rules."""
from pathlib import Path
import json
import pandas as pd

r = Path(__file__).resolve().parent
p = r / 'reference_genome_functions'
s = p / 'summary'
refs = pd.read_csv(r / 'focal_phylogeny/reference_annotations.csv')
genomes = [('RS_' if x.startswith('GCF') else 'GB_') + x for x in refs.Accession]
labels = dict(zip(genomes, refs.Display_label))
rules = pd.read_csv(p / 'pathway_gene_sets.csv')
c = pd.read_csv(s / 'category_completeness.csv')
o = pd.read_csv(s / 'gene_hits.csv')
d = pd.read_csv(s / 'direct_hits.csv')
d = d[(d.identity >= 40) & (d.query_coverage >= .70) & (d.evalue <= 1e-20)]

# Full inventory: deduplicate reference hits to genome/gene/locus evidence.
okeys = set(map(tuple, o[['genome', 'gene', 'genome_locus']].values))
dk = {key: group for key, group in d.groupby(['genome', 'gene', 'genome_locus'])}
records = []
for key in sorted(okeys | set(dk)):
    genome, gene, loc = key
    b = dk.get(key)
    best = b.sort_values('bitscore', ascending=False).iloc[0] if b is not None else None
    records.append(dict(genome=genome, Display_label=labels[genome], gene=gene,
                        genome_locus=loc, orthogroup=int(key in okeys),
                        direct=int(b is not None),
                        direct_best_identity=best.identity if best is not None else None,
                        direct_best_query_coverage=best.query_coverage if best is not None else None,
                        direct_best_evalue=best.evalue if best is not None else None,
                        direct_best_bitscore=best.bitscore if best is not None else None))
evidence = pd.DataFrame(records)
evidence.to_csv(s / 'all_gene_evidence.csv', index=False)
inventory = evidence.groupby(['genome', 'gene']).agg(
    n_loci=('genome_locus', 'nunique'), orthogroup=('orthogroup', 'max'),
    direct=('direct', 'max')).reset_index()
inventory.to_csv(s / 'all_gene_inventory.csv', index=False)
inventory.pivot(index='genome', columns='gene', values='n_loci').reindex(genomes).fillna(0).astype(int).to_csv(s / 'all_gene_locus_counts.csv')

# Include missing elements explicitly, and keep marker eligibility separate.
elements = []
for genome in genomes:
    for el in rules.itertuples():
        z = evidence[(evidence.genome == genome) & evidence.gene.isin(el.hadeg_genes.split(';'))]
        a = z[z.orthogroup == 1]
        present = not (a if el.element_type == 'marker' else z).empty
        elements.append(dict(genome=genome, category=el.category,
                             element_type=el.element_type, element=el.element,
                             candidate_genes=el.hadeg_genes, detected=int(present),
                             orthogroup_loci=';'.join(sorted(set(a.genome_locus))),
                             direct_loci=';'.join(sorted(set(z[z.direct == 1].genome_locus)))))
elements = pd.DataFrame(elements)
elements.to_csv(s / 'category_element_evidence.csv', index=False)
c['positive'] = ((c.type == 'marker') & (c.status == 'marker')) | c.status.isin(['partial', 'complete'])
c['threshold'] = c.category.map(rules.groupby('category').min_completeness.first())
c['decision_reason'] = [
    'marker_detected' if typ == 'marker' and gate else
    'marker_not_detected' if not gate else
    'gene_set_threshold_met' if positive else 'below_gene_set_threshold'
    for typ, gate, positive in zip(c.type, c.marker, c.positive)]
c['positive'] = c.positive.astype(int)
c.to_csv(s / 'category_calls.csv', index=False)
cats = list(dict.fromkeys(rules.category))
matrix = c.pivot(index='genome', columns='category', values='positive').reindex(index=genomes, columns=cats)
matrix.insert(0, 'Display_label', [labels[g] for g in genomes])
matrix.to_csv(s / 'reference_function_matrix.csv')

summary = []
for cat in cats:
    z = c[c.category == cat]
    summary.append(dict(category=cat, n_references=len(z), n_positive=int(z.positive.sum()),
                        n_marker_only=int(((z.type == 'pathway') & (z.status == 'marker')).sum()),
                        threshold=z.threshold.iloc[0]))
summary = pd.DataFrame(summary)
summary.to_csv(s / 'category_summary.csv', index=False)

def markdown(df):
    return '| ' + ' | '.join(df.columns) + ' |\n| ' + ' | '.join(['---'] * len(df.columns)) + ' |\n' + '\n'.join(
        '| ' + ' | '.join('' if pd.isna(x) else str(x) for x in row) + ' |' for row in df.itertuples(index=False, name=None))

report = ['# HADEG结果汇总', '',
          '本报告从已保存的Proteinortho原始同源组及DIAMOND直接命中重新整理，未重新运行序列比对。', '',
          '判定沿用：marker仅接受同源组证据；其余元素接受同源组或直接比对（identity≥40%、query coverage≥70%、E≤1e-20）。普通基因集要求marker存在且检出率≥50%；Emulsan要求wzb同源组marker存在且wzb、wzc同时检出；alkB/almA按同源组marker判定。', '',
          '每个基因集元素只按实际命中计一次，替代名称不重复计数。complete表示所定义基因集全部检出。没有预定义基因集的HADEG条目只整理命中，不新增阳性判定。', '',
          markdown(summary), '', '## 16参考基因组功能矩阵', '',
          markdown(matrix.reset_index()), '',
          f'全库证据去重后包含{len(evidence)}条genome/gene/locus记录、{inventory.gene.nunique()}种命中基因标签。基因标签可共享位点，记录数不等于独立蛋白数量。', '',
          '## 文件', '',
          '- all_gene_evidence.csv：全库逐位点证据，含同源组和直接比对来源。',
          '- all_gene_inventory.csv / all_gene_locus_counts.csv：全库逐基因检出位点数量。',
          '- category_element_evidence.csv：7类中全部marker及基因集元素，包括未检出项。',
          '- category_calls.csv：112项分类决定、完整度、阈值及决定原因。',
          '- reference_function_matrix.csv / category_summary.csv：最终矩阵及类别汇总。',
          '- gene_hits.csv / pathway_summary.csv：完整HADEG同源组注释及其汇总；不包含直接比对补充。',
          '- bph_tod_component_evidence.csv / bph_tod_hydrolase_audit.csv：联苯/甲苯组分核查。', '',
          '7个联苯/甲苯双阳性参考均具有不同位点的bphD、todF同源组证据；部分其他组分共享位点。逐位点对照及文献解释见../BPH_TOD_AUDIT.md。', '',
          '功能结果对应16个参考基因组；ASV本身没有基因组测序。', '']
(s / 'HADEG_RESULTS.md').write_text('\n'.join(report), encoding='utf-8')
inputs = [p / 'hadeg/PS115_16refs_HADEG.proteinortho.tsv', p / 'hadeg_pathway_definitions.csv',
          p / 'supplementary_reference_genes.csv', p / 'pathway_gene_sets.csv', s / 'direct_hits.csv',
          r / 'reference_inputs/reference_genomes.csv']
provenance = dict(source='saved orthogroups and direct hits; no new alignment',
                  inputs=[x.relative_to(r.parent).as_posix() for x in inputs])
(s / 'summary_provenance.json').write_text(json.dumps(provenance, indent=2), encoding='utf-8')
print(f'Organized {len(evidence)} gene/locus evidence records and {len(c)} category calls.')
