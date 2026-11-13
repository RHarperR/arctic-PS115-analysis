#!/usr/bin/env bash
set -euo pipefail
manifest=""; batch=""; output=""; tools=""; threads=6
while [[ $# -gt 0 ]]; do
 case "$1" in
  --manifest) manifest="$2"; shift 2;;
  --batch) batch="$2"; shift 2;;
  --out-dir) output="$2"; shift 2;;
  --tools-dir) tools="$2"; shift 2;;
  --threads) threads="$2"; shift 2;;
  *) echo "Unknown argument: $1" >&2; exit 2;;
 esac
done
[[ -n "$manifest" && -n "$batch" && -n "$output" ]] || { echo "Required: --manifest FILE --batch 2018|2019 --out-dir DIR [--tools-dir DIR] [--threads N]" >&2; exit 2; }
manifest="$(cd "$(dirname "$manifest")" && pwd)/$(basename "$manifest")"
if [[ -n "$tools" ]]; then export PATH="$(cd "$tools" && pwd):$PATH"; fi
case "$batch" in
 2014) forward=105; reverse=165; expected=5;;
 2018|2019) forward=150; reverse=150; expected=2;;
 *) echo "Unsupported batch" >&2; exit 2;;
esac
mkdir -p "$output"
cd "$output"
pipeline-denoise.sh -m "$manifest" -p "$batch" -f 515f -r 806r -ef "$expected" -er "$expected" -rf "$forward" -rr "$reverse" -n "$threads"
