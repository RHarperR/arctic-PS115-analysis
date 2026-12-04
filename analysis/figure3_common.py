"""Figure 3 for the primary Station random-intercept treatment model.

Panel layout: (a) CO2 production, then one row per treatment factor with Shannon,
Chao1 and the weighted-UniFrac PCoA (b oil, c nutrient, d pressure).

All significance labels show BH-adjusted P with two significant digits; P < 0.1
is written in scientific notation (e.g. P = 5.1 × 10^-3).
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
from scipy.stats import false_discovery_control

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "figures"
OUT.mkdir(exist_ok=True)

alpha = pd.read_csv(HERE / "microcosm_results/all_sources_alpha_data.csv")
scores = pd.read_csv(HERE / "microcosm_results/ordination/weighted_UniFrac_scores.csv")
axis_var = pd.read_csv(HERE / "microcosm_results/ordination/weighted_UniFrac_axis_variance.csv")
data = alpha.merge(scores[["Sample_id", "PCoA1", "PCoA2"]], on="Sample_id", validate="one_to_one")
assert len(data) == 143 and data.Sample_id.is_unique
assert np.isfinite(axis_var.Explained_percent.iloc[:2]).all()

co2 = pd.read_csv(HERE / "co2_results/co2_station_treatment_means.csv")
# Eleven stations, ordered coastal -> shelf -> deep sea.
assert len(co2) == 33 and co2.Station.nunique() == 11
assert list(dict.fromkeys(co2.Ecosystem)) == ["coast", "shelf", "deep sea"]
assert all(co2.groupby("Station")["Oil treatment"].nunique() == 3)
co2_tests = pd.read_csv(HERE / "co2_results/co2_pairwise_tests.csv")
assert len(co2_tests) == 22 and {"p_bh", "p_raw"} <= set(co2_tests.columns)

# PCoA insets: marginal PERMANOVA R2 and station-restricted permutation P for each
# treatment term, read from the saved weighted-UniFrac table so the figure cannot
# drift from the analysis. Weighted UniFrac ordination.
permanova = pd.read_csv(
    HERE / "microcosm_results/all_sources_PERMANOVA_weighted_UniFrac_station_adjusted.csv")
beta_terms = ["Substrate", "Nutrient_amendment", "Pressure_status"]
permanova = permanova.set_index("Term").loc[beta_terms].copy()
permanova["p_bh"] = false_discovery_control(permanova["Pr(>F)"])


def fmt_p(p):
    """Two significant digits; scientific notation whenever P < 0.1."""
    p = float(p)
    if p < 0.1:
        mantissa, exponent = f"{p:.1e}".split("e")
        return f"{mantissa} × 10$^{{{int(exponent)}}}$"
    return f"{p:.2g}"


def p_label(p):
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def fmt_r2(r2):
    r2 = float(r2)
    return f"{r2:.3f}" if r2 >= 0.1 else f"{r2:.4f}"


def beta_inset(term):
    row = permanova.loc[term]
    return f"$\\mathit{{R}}^2$ = {fmt_r2(row.R2)}\n$\\mathit{{P}}$ = {fmt_p(row.p_bh)}"


specs = [
    ("b", "Substrate", "Substrate", ["control", "light_oil", "heavy_oil"],
     ["Control", "Light oil", "Heavy oil"], ["#8A8F98", "#4C78A8", "#F2B134"],
     beta_inset("Substrate")),
    ("c", "Nutrient", "Nutrient_amendment", ["unamended", "amended"],
     ["Unamended", "Amended"], ["#8A8F98", "#4C78A8"],
     beta_inset("Nutrient_amendment")),
    ("d", "Pressure", "Pressure_status", ["ambient", "pressurized"],
     ["Ambient", "Elevated"], ["#8A8F98", "#4C78A8"],
     beta_inset("Pressure_status")),
]
markers = {"control": "o", "light_oil": "^", "heavy_oil": "s"}
marker_labels = {"control": "Control", "light_oil": "Light oil", "heavy_oil": "Heavy oil"}

# Coefficient P values from the corresponding Station random-intercept model.
# Oil comparisons use control as reference; binary contrasts use unamended or ambient.
alpha_contrasts = pd.read_csv(HERE / "microcosm_results/alpha_treatment_contrast_estimates.csv")
alpha_contrasts = alpha_contrasts.loc[alpha_contrasts.Specification == "Neither"]
contrast_terms = {"b": ["Substratelight_oil", "Substrateheavy_oil"],
                  "c": ["Nutrient_amendmentamended"],
                  "d": ["Pressure_statuspressurized"]}
reported_contrasts = [term for terms in contrast_terms.values() for term in terms]
contrasts = {"treatments_only": {}}
for response in ("Shannon", "Chao1"):
    tab = alpha_contrasts.loc[alpha_contrasts.Response == response].set_index("Contrast")
    assert tab.index.is_unique
    tab = tab.loc[reported_contrasts].copy()
    tab["p_bh"] = false_discovery_control(tab.p_raw)
    contrasts["treatments_only"][response] = {
        panel: tab.loc[terms, "p_bh"].tolist()
        for panel, terms in contrast_terms.items()}
titles = {"treatments_only": "Microbial communities and CO₂ production after incubation"}

FS = {"base": 15, "axis": 17, "tick": 15, "sig": 14.5, "inset": 14.5,
      "title": 17, "letter": 30, "suptitle": 20, "legend": 13.5, "legend_title": 14.5}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": FS["base"],
                     "axes.labelsize": FS["axis"], "xtick.labelsize": FS["tick"],
                     "ytick.labelsize": FS["tick"],
                     "mathtext.default": "regular",
                     "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "ps.fonttype": 42})


def make(version, *, co2_data=co2, co2_stats=co2_tests, bottles=data,
         station=None, stem=OUT / "fig3", formats=("pdf", "png", "tif")):
    fig = plt.figure(figsize=(14.5, 19.0))
    grid = fig.add_gridspec(4, 3, left=.075, right=.98,
                            top=.955 if station is None else .938, bottom=.078,
                            wspace=.46, hspace=.58)
    rng = np.random.default_rng(20261029)

    # ---- panel a: CO2 production -------------------------------------------
    ax = fig.add_subplot(grid[0, :])
    stations = list(dict.fromkeys(co2_data.Station))
    co2_levels = ["No oil", "Light oil", "Heavy oil"]
    co2_colors = ["#8A8F98", "#4C78A8", "#F2B134"]
    pos = np.arange(len(stations))
    width = .30
    for j, (oil, color) in enumerate(zip(co2_levels, co2_colors)):
        subset = co2_data.set_index(["Station", "Oil treatment"]).loc[[(s, oil) for s in stations]]
        xpos = pos + (j-1)*width
        ax.bar(xpos, subset["mean"].to_numpy(), width=width,
               color=color, alpha=.85, label=oil)
        ax.errorbar(xpos, subset["mean"].to_numpy(),
                    yerr=subset["SE (n=3)"].to_numpy(), fmt="none",
                    ecolor="#263544", capsize=3, linewidth=1)
    # Same layout rule as the boxplot panels: the two comparisons of a station are
    # drawn as two bracket rows separated by well over one text height, each label
    # centred on its own bracket, and all labels in black.
    co2_max = .44 if station is None else 1.7 * (co2_data["mean"] + co2_data["SE (n=3)"]).max()
    row_step = .062 * co2_max / .44
    for i, station_name in enumerate(stations):
        sd = co2_data[co2_data.Station == station_name].set_index("Oil treatment")
        top = float((sd["mean"] + sd["SE (n=3)"]).max())
        for j, oil in enumerate(("Light oil", "Heavy oil")):
            test = co2_stats[(co2_stats.Station == station_name) & (co2_stats.Comparison == oil)]
            assert len(test) == 1
            x_oil = i + j * width          # light bar at i, heavy bar at i + width
            offset = .006 * co2_max / .44
            y_line = top + 3 * offset + row_step * j
            ax.plot([i - width, i - width, x_oil, x_oil],
                    [y_line - offset, y_line, y_line, y_line - offset],
                    color="#263544", linewidth=.9, clip_on=False)
            ax.text((i - width + x_oil) / 2, y_line + offset, p_label(test.iloc[0].p_bh),
                    ha="center", va="bottom", fontsize=FS["sig"], color="black")
    habitat_label = {"coast": "Coastal", "shelf": "Shelf", "deep sea": "Deep sea"}
    ax.set_xticks(pos, [f"{s}\n({habitat_label.get(co2_data.loc[co2_data.Station == s, 'Ecosystem'].iloc[0], '')})"
                        for s in stations])
    ax.set_xlim(-.7, len(stations) - .3)
    ax.set_ylim(0, co2_max)
    if station is None:
        ax.set_yticks([0, .1, .2, .3, .4])
    else:
        ax.yaxis.set_major_locator(MaxNLocator(5))
        fig.suptitle(f"{station} | Incubation diversity (6,000 reads per bottle)",
                     y=.998, fontsize=FS["suptitle"])
    ax.set_ylabel("CO₂ production rate\n(µmol day⁻¹ g⁻¹ wet weight)", fontsize=FS["axis"]-1)
    ax.grid(axis="y", color="#E6E9ED", linewidth=.8)
    ax.set_axisbelow(True)
    ax.legend(title="Oil treatment", ncol=3, frameon=False, loc="upper right",
              bbox_to_anchor=None if station is None else (1, 1.17),
              fontsize=FS["legend"], title_fontsize=FS["legend_title"])
    left, top = ax.get_position().x0, ax.get_position().y1
    fig.text(left-.055, top+.010, "a", fontsize=FS["letter"])
    fig.text(left + .025, top+.020,
             "CO₂ production ($\\mathit{n}$ = 3 per group)",
             fontsize=FS["title"])
    fig.text(.98, top+.020, "All $\\mathit{P}$ values are BH-adjusted",
             ha="right", fontsize=FS["title"])

    # ---- panels b-d: alpha diversity and PCoA per treatment factor ----------
    for row, (letter, title, col, levels, labels, colors, beta_text) in enumerate(specs, start=1):
        axs = [fig.add_subplot(grid[row, j]) for j in range(3)]
        counts = [int((bottles[col] == level).sum()) for level in levels]
        for metric, ax in zip(["Shannon", "Chao1"], axs[:2]):
            positions = np.flatnonzero(counts)
            vals = [bottles.loc[bottles[col] == levels[j], metric].dropna().to_numpy()
                    for j in positions]
            box = ax.boxplot(vals, positions=positions, widths=.55,
                             patch_artist=True, showfliers=False,
                             medianprops={"color": "#263544", "linewidth": 1.6},
                             whiskerprops={"color": "#526579"},
                             capprops={"color": "#526579"})
            for patch, color in zip(box["boxes"], (colors[j] for j in positions)):
                patch.set(facecolor=color, alpha=.30, edgecolor=color, linewidth=1.2)
            # Individual bottles carry the oil-treatment marker shape in every
            # panel, so shape is a single global cue (legend given in panel b)
            # while colour encodes the factor compared in that panel.
            for j, (level, color) in enumerate(zip(levels, colors)):
                part = bottles[bottles[col] == level]
                for oil, marker in markers.items():
                    sub = part[part.Substrate == oil][metric].dropna().to_numpy()
                    ax.scatter(j + rng.uniform(-.13, .13, len(sub)), sub, s=17,
                               marker=marker, color=color, alpha=.6,
                               edgecolors="none", rasterized=True)
            ax.set_xticks(np.arange(len(levels)),
                          [f"{lab}\n($\\mathit{{n}}$ = {n})" for lab, n in zip(labels, counts)])
            ax.set_ylabel(metric)
            ax.yaxis.set_major_locator(MaxNLocator(4))
            ax.grid(axis="y", color="#E6E9ED", linewidth=.8)
            ax.set_axisbelow(True)
            # Bracket rows are spaced at least two text heights apart so the two
            # P values of a panel never sit on top of each other.
            ax.set_xlim(-.5, len(levels) - .5)
            pvals = contrasts[version][metric][letter] if station is None else []
            if metric == "Shannon":
                base, step, tick, gap = 6.00, .78, .08, 1.45
                y_top = base + step * max(0, len(pvals) - 1) + .80
                ax.set_ylim(2, max(7.4, y_top))
            else:
                base, step, tick, gap = max(2080, bottles[metric].max() + 65), 390, 45, 1.45
                y_top = base + step * max(0, len(pvals) - 1) + 540
                ax.set_ylim(0, max(2700, y_top))
            for k, pval in enumerate(pvals):
                x1, x2 = 0, (k + 1 if letter == "b" else 1)
                y = base + step * k
                ax.plot([x1, x1, x2, x2], [y, y+tick, y+tick, y],
                        color="#263544", linewidth=1, clip_on=False)
                ax.text((x1+x2)/2, y+gap*tick, p_label(pval),
                        ha="center", va="bottom", fontsize=FS["sig"])
        ax = axs[2]
        for level, color in zip(levels, colors):
            part = bottles[bottles[col] == level]
            for oil, marker in markers.items():
                subset = part[part.Substrate == oil]
                ax.scatter(subset.PCoA1, subset.PCoA2, s=40, marker=marker,
                           color=color, alpha=.78, edgecolors="white", linewidths=.35)
        ax.set(xlim=(-.043, .085), ylim=(-.058, .032),
               xlabel=f"PCoA1 ({axis_var.Explained_percent.iloc[0]:.1f}%)",
               ylabel=f"PCoA2 ({axis_var.Explained_percent.iloc[1]:.1f}%)")
        ax.xaxis.set_major_locator(MaxNLocator(4))
        ax.yaxis.set_major_locator(MaxNLocator(4))
        ax.grid(color="#E6E9ED", linewidth=.8)
        ax.set_axisbelow(True)
        if station is None:
            ax.text(.98, .97, beta_text, transform=ax.transAxes, ha="right", va="top",
                    fontsize=FS["inset"], bbox={"facecolor": "white", "edgecolor": "#D2D9DF",
                                                "alpha": .95, "boxstyle": "round,pad=0.3"})
        color_handles = [Line2D([], [], marker="o", linestyle="none", color=color,
                                markersize=7, label=label)
                         for label, color in zip(labels, colors)]
        # Colour legend only: each panel's own factor. The marker shapes denoting
        # the oil treatment are explained once in a figure-level legend.
        ax.legend(handles=color_handles, title=title,
                  loc="lower left", bbox_to_anchor=(.03, .03), ncol=2,
                  fontsize=FS["legend"], title_fontsize=FS["legend_title"],
                  alignment="left", borderaxespad=0, frameon=False,
                  handletextpad=.3, columnspacing=.7)
        left, top = axs[0].get_position().x0, axs[0].get_position().y1
        fig.text(left-.055, top+.010, letter, fontsize=FS["letter"])
        fig.text(left + .025, top+.020, title, fontsize=FS["title"])

    # One figure-level legend for the marker shapes: every bottle point in panels
    # b-d carries the shape of its oil treatment.
    shape_handles = [Line2D([], [], marker=markers[oil], linestyle="none",
                            color="#45515D", markersize=9,
                            label=marker_labels[oil]) for oil in markers]
    fig.legend(handles=shape_handles, title="Oil treatment", loc="lower center",
               bbox_to_anchor=(.5, .002), ncol=3, frameon=False,
               fontsize=FS["legend"], title_fontsize=FS["legend_title"],
               handletextpad=.3, columnspacing=1.4)

    for ext in formats:
        kwargs = {"dpi": 300} if ext != "pdf" else {}
        if ext == "tif": kwargs["pil_kwargs"] = {"compression": "tiff_lzw"}
        fig.savefig(stem.with_suffix(f".{ext}"), bbox_inches="tight", **kwargs)
    plt.close(fig)
    print(stem)

