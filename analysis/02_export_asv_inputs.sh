#!/usr/bin/env bash
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
table=""; sequence=""; taxonomy=""; tree=""; metadata=""; output="$script_dir/input"
while [[ $# -gt 0 ]]; do
 case "$1" in
  --table) table="$2"; shift 2;;
  --sequences) sequence="$2"; shift 2;;
  --taxonomy) taxonomy="$2"; shift 2;;
  --tree) tree="$2"; shift 2;;
  --metadata) metadata="$2"; shift 2;;
  --out-dir) output="$2"; shift 2;;
  *) echo "Unknown argument: $1" >&2; exit 2;;
 esac
done
for value in "$table" "$sequence" "$taxonomy" "$tree" "$metadata"; do
 [[ -f "$value" ]] || { echo "Provide --table, --sequences, --taxonomy, --tree and --metadata input files" >&2; exit 2; }
done
mkdir -p "$output"
qiime tools export --input-path "$table" --output-path "$output/qiime_exports/table"
qiime tools export --input-path "$sequence" --output-path "$output/qiime_exports/sequences"
qiime tools export --input-path "$taxonomy" --output-path "$output/qiime_exports/taxonomy"
qiime tools export --input-path "$tree" --output-path "$output/qiime_exports/tree"
biom convert -i "$output/qiime_exports/table/feature-table.biom" -o "$output/qiime_exports/table/feature-table.tsv" --to-tsv
awk 'NR>1' "$output/qiime_exports/table/feature-table.tsv" | sed 's/#OTU ID/OTUID/g' > "$output/01_otu_table_formated.txt"
python "$script_dir/lib/format_taxonomy.py" "$output/qiime_exports/taxonomy/taxonomy.tsv"
cp "$output/qiime_exports/taxonomy/taxonomy_formated.tsv" "$output/01_taxonomy_formated.tsv"
cp "$output/qiime_exports/tree/tree.nwk" "$output/01_tree.nwk"
cp "$output/qiime_exports/sequences/dna-sequences.fasta" "$output/01_seq.fasta"
cp "$metadata" "$output/01_metadata.txt"
