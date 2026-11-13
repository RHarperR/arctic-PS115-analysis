"""Summarize rarefied Fig. 2c candidate-ASV fractions by habitat."""
import csv
import math
from collections import defaultdict
from pathlib import Path
from statistics import mean, stdev

from scipy.stats import mannwhitneyu

root = Path(__file__).resolve().parent / "sediment_composition"
rows = list(csv.DictReader((root / "surface_24_rarefied_all_candidate_families.csv").open(newline="")))
total = defaultdict(float)
habitat = {}
family = defaultdict(dict)
for row in rows:
    sid = row["Sample_id"]
    value = float(row["Relative_abundance_pct"])
    total[sid] += value
    habitat[sid] = row["Ecosystem"]
    family[row["Family"]][sid] = value

groups = {name: [value for sid, value in total.items() if habitat[sid] == name]
          for name in ("Coast", "Shelf", "Deep sea")}
with (root / "surface_24_candidate_total_mean_sem.csv").open("w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["Habitat", "n", "Mean_pct", "SD_pct", "SEM_pct"])
    for name, values in groups.items():
        sd = stdev(values)
        writer.writerow([name, len(values), mean(values), sd, sd / math.sqrt(len(values))])

comparisons = []
for name in ("Shelf", "Deep sea"):
    result = mannwhitneyu(groups["Coast"], groups[name], alternative="two-sided", method="exact")
    comparisons.append((name, result.statistic, result.pvalue))
# Holm correction for the two prespecified comparisons.
comparisons.sort(key=lambda row: row[2])
with (root / "surface_24_candidate_total_pairwise_tests.csv").open("w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["Comparison", "Mann_Whitney_U", "P_exact_two_sided", "P_Holm"])
    adjusted = 0.0
    for index, (name, statistic, p) in enumerate(comparisons):
        adjusted = max(adjusted, min(1.0, p * (len(comparisons) - index)))
        writer.writerow([f"Coast vs {name}", statistic, p, adjusted])
