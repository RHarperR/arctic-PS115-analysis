"""Summarize orthogroup hits between reference proteins and the 16 genomes."""
import csv
from collections import defaultdict
from pathlib import Path

import argparse

p = argparse.ArgumentParser()
p.add_argument('--orthogroups', type=Path, required=True)
p.add_argument('--pathways', type=Path, required=True)
p.add_argument('--supplementary', type=Path)
p.add_argument('--out-dir', type=Path, required=True)
args = p.parse_args()
root = args.out_dir.resolve()
root.mkdir(parents=True, exist_ok=True)

pathways = defaultdict(list)
with args.pathways.open(newline="", encoding="utf-8-sig") as fh:
    for row in csv.DictReader(fh):
        pathways[row["Protein_ID"].strip()].append(row)
if args.supplementary and args.supplementary.exists():
    with args.supplementary.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            pathways[row["Protein_ID"].strip()].append(row)

genome_rows = []
with args.orthogroups.open(newline="", encoding="utf-8") as fh:
    reader = csv.DictReader(fh, delimiter="\t")
    genome_cols = [c for c in reader.fieldnames if c.endswith("_protein.faa")]
    ref_cols = [c for c in reader.fieldnames
                if c.endswith(".faa") and c not in genome_cols]
    for group in reader:
        refs = []
        for rc in ref_cols:
            if group[rc] != "*":
                refs += group[rc].split(",")
        if not refs:
            continue
        for ref in refs:
            protein_id = ref.split("|", 1)[0].split()[0]
            for meta in pathways.get(protein_id, []):
                for genome_col in genome_cols:
                    if group[genome_col] == "*":
                        continue
                    for locus in group[genome_col].split(","):
                        genome_rows.append({
                            "genome": genome_col.replace("_protein.faa", ""),
                            "compound": meta["Compound"].strip(),
                            "pathway": meta["Pathway"].strip(),
                            "subpathway": meta["Subpathway"].strip(),
                            "gene": meta["Gene"].strip(),
                            "hadeg_protein_id": protein_id,
                            "genome_locus": locus,
                        })

out = root / "gene_hits.csv"
with out.open("w", newline="", encoding="utf-8") as fh:
    writer = csv.DictWriter(fh, fieldnames=["genome", "compound", "pathway",
                                            "subpathway", "gene",
                                            "hadeg_protein_id", "genome_locus"])
    writer.writeheader()
    writer.writerows(sorted(genome_rows, key=lambda r: (r["genome"], r["compound"],
                                                        r["pathway"], r["gene"])))

summary = defaultdict(lambda: {"genes": set(), "loci": set()})
for hit in genome_rows:
    key = (hit["genome"], hit["compound"], hit["pathway"])
    summary[key]["genes"].add(hit["gene"])
    summary[key]["loci"].add(hit["genome_locus"])

with (root / "pathway_summary.csv").open("w", newline="", encoding="utf-8") as fh:
    writer = csv.writer(fh)
    writer.writerow(["genome", "compound", "pathway", "n_distinct_genes",
                     "n_distinct_loci", "genes"])
    for (genome, compound, pathway), data in sorted(summary.items()):
        writer.writerow([genome, compound, pathway, len(data["genes"]),
                         len(data["loci"]), ";".join(sorted(data["genes"]))])

print(f"{len(genome_rows)} annotated hits; {len(summary)} genome-pathway combinations")
