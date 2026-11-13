#!/usr/bin/env bash
# Predict from the bundled genomes and the same proteins used by HADEG.
# Models are acquired separately; set MODELS_DIR or pass --models-dir.
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
analysis_dir="$(cd "$script_dir/.." && pwd)"
GENOMES_DIR="${GENOMES_DIR:-$analysis_dir/reference_inputs/genomes}"
PROTEINS_DIR="${PROTEINS_DIR:-$analysis_dir/reference_inputs/hadeg_proteins}"
MODELS_DIR="${MODELS_DIR:-$analysis_dir/reference_inputs/genomespot_models}"
OUTPUT_BASE="${OUTPUT_BASE:-$script_dir/rerun}"
PARALLEL=1
DRY_RUN=false
RESUME=false
while [[ $# -gt 0 ]]; do
  case "$1" in
    --genomes-dir) GENOMES_DIR="$2"; shift 2 ;;
    --proteins-dir) PROTEINS_DIR="$2"; shift 2 ;;
    --models-dir) MODELS_DIR="$2"; shift 2 ;;
    --out-dir) OUTPUT_BASE="$2"; shift 2 ;;
    --parallel) PARALLEL="$2"; shift 2 ;;
    --parallel=*) PARALLEL="${1#*=}"; shift ;;
    --dry-run) DRY_RUN=true; shift ;;
    --resume) RESUME=true; shift ;;
    *) echo "Unknown argument: $1" >&2; exit 2 ;;
  esac
done
[[ "$PARALLEL" =~ ^[1-9][0-9]*$ ]] || { echo "--parallel must be positive" >&2; exit 2; }
[[ -d "$GENOMES_DIR" && -d "$PROTEINS_DIR" ]] || { echo "Genome/protein directory missing" >&2; exit 1; }
if ! $DRY_RUN; then
  python -c 'import genome_spot'
  [[ -d "$MODELS_DIR" ]] || { echo "Models missing: $MODELS_DIR; see docs/EXTERNAL_RESOURCES.md" >&2; exit 1; }
  mkdir -p "$OUTPUT_BASE"
fi
accessions=()
protein_file() {
  local acc="$1"
  if [[ -f "$PROTEINS_DIR/$acc.faa" ]]; then
    printf '%s' "$PROTEINS_DIR/$acc.faa"
  elif [[ "$acc" == GCF_* ]]; then
    printf '%s' "$PROTEINS_DIR/RS_${acc}_protein.faa"
  else
    printf '%s' "$PROTEINS_DIR/GB_${acc}_protein.faa"
  fi
}
for fna in "$GENOMES_DIR"/*.fna; do
  [[ -f "$fna" ]] || continue
  acc="$(basename "$fna" .fna)"
  [[ -f "$(protein_file "$acc")" ]] || { echo "Protein missing: $acc" >&2; exit 1; }
  accessions+=("$acc")
done
[[ ${#accessions[@]} -eq 16 ]] || { echo "Expected 16 bundled genomes, found ${#accessions[@]}" >&2; exit 1; }
run_one() {
  local acc="$1"
  # GenomeSPOT --output is a filename prefix, not a per-genome directory.
  local prefix="$OUTPUT_BASE/$acc"
  if $RESUME && [[ -s "$prefix.predictions.tsv" ]]; then
    echo "Skipping $acc: prediction exists"
    return 0
  fi
  if python -m genome_spot.genome_spot --models "$MODELS_DIR" \
      --contigs "$GENOMES_DIR/$acc.fna" --proteins "$(protein_file "$acc")" \
      --output-prefix "$prefix"; then
    echo "Completed $acc"
  else
    echo "Failed $acc" >&2
    return 1
  fi
}
if $DRY_RUN; then
  for acc in "${accessions[@]}"; do
    printf '%q ' python -m genome_spot.genome_spot --models "$MODELS_DIR" \
      --contigs "$GENOMES_DIR/$acc.fna" --proteins "$(protein_file "$acc")" \
      --output-prefix "$OUTPUT_BASE/$acc"
    printf '\n'
  done
elif [[ "$PARALLEL" -eq 1 ]]; then
  failed=0
  for acc in "${accessions[@]}"; do
    if ! run_one "$acc"; then failed=$((failed + 1)); fi
  done
  [[ "$failed" -eq 0 ]] || { echo "$failed genomes failed" >&2; exit 1; }
else
  export -f run_one protein_file
  export GENOMES_DIR PROTEINS_DIR MODELS_DIR OUTPUT_BASE RESUME
  printf '%s\n' "${accessions[@]}" | xargs -P "$PARALLEL" -I {} bash -c 'run_one "$1"' _ {}
fi
