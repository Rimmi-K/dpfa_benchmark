"""Plot the ASR matrix and export the PA and MA data joined to external references."""
import argparse
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator, PercentFormatter
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts_asr/workflow"))
from inputs import TEST_DIR

BENCHMARK = ROOT / "scripts_benchmarking/benchmark_test_2"
sys.path.insert(0, str(BENCHMARK))
from analyze import tie_aware_ap

RUNS = ROOT / "results_asr"
REFERENCE = ROOT / "results_benchmarking/b2/inclusive/reference.csv"
NODES = ROOT / "data/subsystem_graphs/iJO1366_main/nodes.csv"
MEASUREMENTS = ROOT / "results_benchmarking/h3/candidate/measured.csv"

BLUE = "#21658C"
ORANGE = "#B96133"
TEAL = "#258074"
PURPLE = "#6F5889"
SLATE = "#7D8994"
INK = "#1E2B36"
MUTED = "#506171"
GRID = "#DEE5EA"

KEY = ["dataset", "contrast"]
CONTRASTS = [
    "Acetate_vs_Glucose", "Fructose_vs_Glucose", "Galactose_vs_Glucose", "Gluconate_vs_Glucose",
    "Glycerol_vs_Glucose", "Pyruvate_vs_Glucose", "Succinate_vs_Glucose",
    "pgi_vs_RF", "pgm_vs_RF", "rpe_vs_RF", "zwf_vs_RF", "WT_0_7_vs_RF",
]
SHORT = dict(zip(CONTRASTS, ["Ace", "Fru", "Gal", "Gnt", "Gly", "Pyr", "Suc", "Δpgi", "Δpgm", "Δrpe", "Δzwf", "WT .7"]))
METHODS = ["r-DPFA", "Uncentred", "DRF + ORA"]
VARIANTS = ["baseline", "uncentred_scc_fixed_graded_pairs", "without_fglob", "candidate_only"]


def read(path):
    return pd.read_csv(path, float_precision="round_trip")


def run_table(test, file="summary.csv"):
    return read(RUNS / TEST_DIR[test] / file)


def pathway_ap():
    ref = read(REFERENCE)
    reference = ref.groupby(KEY).KEGG_ID.agg(set)
    nodes = read(NODES).query("type == 'pathway'").set_index("name").id
    assert nodes.index.is_unique
    pa = run_table("PA", "details.csv.gz")
    pa["KEGG_ID"] = pa.pathway.map(nodes).str.replace(r"^KP_", "map", regex=True)
    records = []
    for (dataset, contrast), expected in reference.items():
        subset = pa.loc[pa.dataset.eq(dataset) & pa.contrast.eq(contrast)]
        uncentred = subset.loc[subset.variant.eq("uncentred_matched_top_n_include_ties")]
        ora = subset.loc[subset.variant.eq("adaptive_drf_ora_bh")]
        assert uncentred.KEGG_ID.notna().all() and uncentred.KEGG_ID.is_unique
        assert ora.KEGG_ID.is_unique and set(uncentred.KEGG_ID) == set(ora.KEGG_ID)
        assert expected <= set(uncentred.KEGG_ID), (contrast, expected - set(uncentred.KEGG_ID))
        rankings = [
            (uncentred, uncentred.score_baseline.rank(ascending=False)),
            (uncentred, uncentred.score.rank(ascending=False)),
            (ora, ora.ora_p.rank(ascending=True)),
        ]
        for method, (table, ranks) in zip(METHODS, rankings):
            assert ranks.notna().all()
            records.append(dict(dataset=dataset, contrast=contrast, method=method, n_reference=len(expected),
                                n_ranked=len(table), AP=tie_aware_ap(table.assign(rank=ranks), expected)))
    return pd.DataFrame(records)


def concentration_data():
    measurements = read(MEASUREMENTS).rename(columns={"Dataset": "dataset", "Contrast": "contrast", "M": "abs_log2FC"})
    measurements = measurements.loc[measurements.dataset.eq("Gerosa")]
    measurements = measurements[KEY + ["Chemical_ID", "Matched_IDs", "abs_log2FC", "Linking"]].copy()
    assert not measurements.duplicated(KEY + ["Chemical_ID"]).any()
    assert np.isfinite(measurements.abs_log2FC).all()
    ids = measurements.assign(metabolite_id=measurements.Matched_IDs.str.split(";")).explode("metabolite_id")
    ids["metabolite_id"] = ids.metabolite_id.str.strip()
    groups = KEY + ["Chemical_ID"]
    chosen = run_table("MA", "details.csv.gz").query("reported")[KEY + ["variant", "metabolite_id"]]
    selected = ids.merge(chosen, on=KEY + ["metabolite_id"], how="inner")
    selected = selected[groups + ["variant", "abs_log2FC"]].drop_duplicates()
    baseline = selected.loc[selected.variant.eq("baseline"), groups]
    expected = measurements.loc[measurements.Linking, groups]
    assert set(baseline.itertuples(index=False, name=None)) == set(expected.itertuples(index=False, name=None))
    return selected


def panel(ax, code, title, subtitle):
    ax.set_title(f"{code}   {title}", loc="left", fontsize=13.0, pad=23, fontweight="bold", color=INK)
    ax.text(0, 1.032, subtitle, transform=ax.transAxes, ha="left", va="bottom", color=MUTED, fontsize=8.1)
    ax.set_axisbelow(True)


def contrast_axis(ax, contrasts=CONTRASTS):
    x = np.arange(len(contrasts))
    ax.set_xticks(x, [SHORT[c] for c in contrasts], rotation=43, ha="right")
    ax.set_xlim(-0.65, len(contrasts) - 0.35)
    boundary = next((i - 0.5 for i, c in enumerate(contrasts) if c.endswith("_vs_RF")), None)
    if boundary is not None and boundary >= 0:
        ax.axvline(boundary, color=GRID, lw=0.85, linestyle="--", zorder=0)
    return x


def label_legend(ax, columns=3):
    ax.legend(loc="upper left", bbox_to_anchor=(0, 1.01), ncols=columns, frameon=False,
              borderaxespad=0, borderpad=0, handlelength=1.2, columnspacing=0.9, fontsize=7.6)


def grid_y(ax):
    ax.grid(axis="y", color=GRID, linewidth=0.62)


def stacked(ax, x, segments, width=0.70):
    bottom = np.zeros(len(x))
    for label, heights, color in segments:
        ax.bar(x, heights, width=width, bottom=bottom, color=color, label=label,
               edgecolor="white", linewidth=0.30)
        bottom += np.asarray(heights)


def plot_ra(ax):
    panel(ax, "RA", "Removing reaction background", "Informative reactions per contrast")
    stats = run_table("RA").set_index("contrast").loc[CONTRASTS]
    shared = stats.n_informative - stats.informative_added
    stacked(ax, contrast_axis(ax), [
        ("Shared", shared, BLUE), ("No background only", stats.informative_added, ORANGE),
        ("Baseline only", stats.informative_lost, SLATE),
    ])
    ax.set_ylim(0, 1.12 * (stats.n_informative + stats.informative_lost).max())
    ax.set_ylabel("Reactions")
    ax.yaxis.set_major_locator(MaxNLocator(5, integer=True))
    grid_y(ax)
    label_legend(ax)


def dataset_lines(ax, table, x, y):
    for dataset, color in (("Gerosa", BLUE), ("Ishii", ORANGE)):
        group = table.loc[table.dataset.eq(dataset)].groupby(x)[y]
        bounds = group.quantile([0.25, 0.5, 0.75]).unstack()
        ax.plot(bounds.index, bounds[0.5], color=color, label=dataset, marker="o", markersize=4, zorder=3)
        ax.fill_between(bounds.index, bounds[0.25], bounds[0.75], color=color, alpha=0.15, linewidth=0)


def plot_rs(ax):
    panel(ax, "RS", "Numerical tolerance", "Changed DRF classes · dataset median and IQR")
    table = run_table("RS")
    detail = run_table("RS", "details.csv.gz")
    counts = detail.groupby(KEY + ["variant"]).reaction_id.size().rename("reaction_count")
    table = table.join(counts, on=KEY + ["variant"], validate="one_to_one")
    assert table.reaction_count.notna().all()
    table["share"] = table.n_class_changes / table.reaction_count
    dataset_lines(ax, table, "epsilon", "share")
    ax.set_xscale("log")
    ax.set_xticks(sorted(table.epsilon.unique()))
    ax.set_ylim(bottom=0, top=ax.get_ylim()[1] * 1.14)
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax.set_xlabel(r"Numerical tolerance $\varepsilon$")
    ax.set_ylabel("Changed reactions")
    grid_y(ax)
    label_legend(ax)


def plot_rr(ax):
    panel(ax, "RR", "Growth background and pFBA", "DRF class changes from baseline · pFBA median and full range")
    growth = run_table("RR").set_index("contrast").loc[CONTRASTS]
    alternative = run_table("RR", "optima_summary.csv")
    spread = alternative.groupby("contrast").n_class_changes.agg(["min", "median", "max"]).loc[CONTRASTS]
    x = contrast_axis(ax)
    ax.bar(x - 0.18, growth.n_class_changes, 0.34, color=TEAL, label="Growth background")
    ax.bar(x + 0.18, spread["median"], 0.34, color=PURPLE, label="Alternative pFBA")
    ax.errorbar(x + 0.18, spread["median"], yerr=[spread["median"] - spread["min"], spread["max"] - spread["median"]],
                fmt="none", ecolor=INK, elinewidth=0.9, capsize=2, zorder=4)
    ax.set_ylim(0, 1.14 * max(growth.n_class_changes.max(), spread["max"].max()))
    ax.set_ylabel("Reactions")
    ax.yaxis.set_major_locator(MaxNLocator(5, integer=True))
    grid_y(ax)
    label_legend(ax)


def plot_pa(ax, data):
    panel(ax, "PA", "Pathway recovery", "Average precision against the Inclusive literature reference")
    contrasts = [c for c in CONTRASTS if c in set(data.contrast)]
    measures = data.pivot(index="contrast", columns="method", values="AP").loc[contrasts]
    x = contrast_axis(ax, contrasts)
    for offset, method, color in zip((-0.245, 0, 0.245), METHODS, (BLUE, ORANGE, TEAL)):
        ax.bar(x + offset, measures[method], width=0.23, color=color, label=method)
    ax.set_ylim(0, 1.12)
    ax.set_yticks([0, .25, .5, .75, 1])
    ax.set_ylabel("Average precision")
    grid_y(ax)
    label_legend(ax)


def plot_ps(ax):
    panel(ax, "PS", "Pathway selection threshold", "Selected pathways · dataset median and IQR")
    table = run_table("PS")
    table["threshold"] = table.variant.str.removeprefix("ydev_").astype(float)
    dataset_lines(ax, table, "threshold", "n_pathways")
    ticks = sorted(table.threshold.unique())
    ax.set_xticks(ticks, [f"{t:g}" for t in ticks])
    ax.axvline(1.0, color=SLATE, linestyle="--", lw=1.0, zorder=2)
    ax.set_ylim(bottom=0, top=ax.get_ylim()[1] * 1.14)
    ax.set_xlabel(r"Threshold $T_Y$")
    ax.set_ylabel("Pathways")
    ax.yaxis.set_major_locator(MaxNLocator(5, integer=True))
    grid_y(ax)
    label_legend(ax)


def plot_pr(ax):
    details = run_table("PR", "optima_details.csv.gz")
    crossing = details.n_pairs_selected.between(1, details.n_pairs - 1)
    shown = details.loc[crossing].copy()
    panel(ax, "PR", "Pathway-score stability", f"All {len(shown)} threshold crossings among {len(details)} pathway–contrast cases")
    if shown.empty:
        ax.text(0.5, 0.5, "No threshold crossings", ha="center", va="center", transform=ax.transAxes)
        return
    short_names = {
        "Glutathione metabolism": "Glutathione",
        "Glycolysis / Gluconeogenesis": "Glycolysis / gluconeogenesis",
        "Fructose and mannose metabolism": "Fructose / mannose",
        "Oxidative phosphorylation": "Oxidative phosphorylation",
        "Propanoate metabolism": "Propanoate",
    }
    shown["order"] = shown.contrast.map(dict(zip(CONTRASTS, range(len(CONTRASTS)))))
    shown = shown.sort_values(["order", "pathway"])
    labels = [f"{SHORT[c]} · {short_names.get(p, p)}" for c, p in zip(shown.contrast, shown.pathway)]
    y = np.arange(len(shown))[::-1]
    ax.hlines(y, shown.score_min, shown.score_max, lw=2.1, color=ORANGE, label="pFBA range")
    ax.scatter(shown.reference_score, y, color=BLUE, edgecolor="white", linewidth=0.55,
               s=34, zorder=4, label="Baseline")
    ax.axvline(1.0, color=SLATE, linestyle="--", linewidth=1.0, label=r"$T_Y=1$")
    ax.set_yticks(y, labels)
    ax.tick_params(axis="y", length=0, labelsize=7.6)
    ax.set_xlim(left=0, right=1.04 * max(shown.score_max.max(), shown.reference_score.max()))
    ax.set_ylim(-0.65, len(y) - 0.13)
    ax.set_xlabel(r"Pathway score $Y_P^{\mathrm{dev}}$")
    ax.grid(axis="x", color=GRID, linewidth=0.62)
    label_legend(ax)


def plot_ma(ax, selected):
    panel(ax, "MA", "Metabolite ablations", "Measured concentration changes · Gerosa, seven contrasts")
    groups = [selected.loc[selected.variant.eq(variant), "abs_log2FC"].to_numpy() for variant in VARIANTS]
    colors = [BLUE, ORANGE, TEAL, PURPLE]
    ax.boxplot(groups, widths=0.48, patch_artist=True, showfliers=False,
               boxprops=dict(linewidth=1.0), medianprops=dict(color=INK, linewidth=1.25),
               whiskerprops=dict(color=MUTED, linewidth=0.8), capprops=dict(color=MUTED, linewidth=0.8))
    # Render the boxes with a light fill, leaving observations individually visible.
    for patch, color in zip(ax.patches, colors):
        patch.set_facecolor(matplotlib.colors.to_rgba(color, 0.15))
        patch.set_edgecolor(color)
        patch.set_zorder(2)
    rng = np.random.default_rng(59)
    for x, values, color in zip(range(1, 5), groups, colors):
        ax.scatter(x + rng.uniform(-0.18, 0.18, len(values)), values, s=8, color=color,
                   linewidths=0, alpha=0.40, zorder=2.2)
    names = ["Baseline", "Uncentred\n$C_{m,P}$", "No $f_{glob}$", "Candidate\nonly"]
    ax.set_xticks(range(1, 5), [f"{name}\n(n={len(values)})" for name, values in zip(names, groups)])
    ax.set_ylabel(r"Measured $|\log_2(\mathrm{FC})|$")
    ax.set_ylim(bottom=0)
    ax.yaxis.set_major_locator(MaxNLocator(5))
    grid_y(ax)


def plot_ms(ax):
    panel(ax, "MS", "Sensitivity of Linking selection", "Mean number of Linking metabolites per contrast")
    table = run_table("MS")
    matrix = table.pivot_table(index="scc_threshold", columns="fglob_threshold", values="n_linking")
    image = ax.imshow(matrix.to_numpy(), cmap="YlGnBu", aspect="auto", interpolation="nearest", origin="lower")
    for (row, col), value in np.ndenumerate(matrix.to_numpy()):
        ax.text(col, row, f"{value:.1f}", ha="center", va="center", fontsize=8,
                color="white" if image.norm(value) > 0.58 else INK)
    r = list(matrix.index).index(0.2)
    c = list(matrix.columns).index(0.077)
    local_color = "white" if image.norm(matrix.iloc[r, c]) > 0.58 else INK
    ax.add_patch(Rectangle((c - .47, r - .47), .94, .94, fill=False, lw=1.8, edgecolor=local_color))
    ax.set_xticks(range(len(matrix.columns)), [f"{t:g}" for t in matrix.columns])
    ax.set_yticks(range(len(matrix.index)), [f"{t:g}" for t in matrix.index])
    ax.set_xlabel(r"$f_{\mathrm{glob}}$ threshold")
    ax.set_ylabel(r"$|C_{m,P}^{\mathrm{adj}}|$ threshold")
    for label, target in [(ax.get_xticklabels(), c), (ax.get_yticklabels(), r)]:
        label[target].set_fontweight("bold")
    ax.spines["bottom"].set_visible(False)
    ax.spines["left"].set_visible(False)


def plot_mr(ax):
    panel(ax, "MR", "Linking retention", "Per contrast among baseline Linking metabolites")
    details = run_table("MR", "optima_details.csv.gz").query("reference_linking").copy()
    details["always"] = details.n_pairs_linking.eq(details.n_pairs)
    details["sometimes"] = details.n_pairs_linking.between(1, details.n_pairs - 1)
    details["never"] = details.n_pairs_linking.eq(0)
    assert details[["always", "sometimes", "never"]].sum(axis=1).eq(1).all()
    totals = details.groupby("contrast").size().reindex(CONTRASTS, fill_value=0)
    proportions = details.groupby("contrast")[["always", "sometimes", "never"]].mean().reindex(CONTRASTS).fillna(0)
    x = contrast_axis(ax)
    stacked(ax, x, [
        ("Every pair", proportions.always, BLUE), ("Some pairs", proportions.sometimes, ORANGE),
        ("No pairs", proportions.never, SLATE),
    ])
    for xpos, n in zip(x, totals):
        ax.text(xpos, 1.018, str(n), ha="center", va="bottom", color=MUTED, fontsize=7.1)
    ax.set_ylim(0, 1.16)
    ax.set_yticks([0, .25, .5, .75, 1])
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax.set_ylabel("Baseline Linking metabolites")
    grid_y(ax)
    label_legend(ax)


def draw(ap, concentrations):
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9, "axes.labelsize": 9,
        "axes.labelcolor": INK, "axes.edgecolor": SLATE, "axes.spines.top": False, "axes.spines.right": False,
        "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelsize": 8, "ytick.labelsize": 8,
        "axes.linewidth": 0.65, "xtick.major.size": 3, "ytick.major.size": 3,
        "figure.facecolor": "white", "pdf.fonttype": 42, "svg.fonttype": "none",
        "svg.hashsalt": "dpfa-asr-matrix",
    })
    fig, grid = plt.subplots(3, 3, figsize=(16.4, 12.2), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.15, h_pad=0.15, wspace=0.075, hspace=0.11)
    fig.suptitle("DPFA ablation, sensitivity and robustness", fontsize=20, fontweight="bold", color=INK)
    plot_ra(grid[0, 0])
    plot_rs(grid[0, 1])
    plot_rr(grid[0, 2])
    plot_pa(grid[1, 0], ap)
    plot_ps(grid[1, 1])
    plot_pr(grid[1, 2])
    plot_ma(grid[2, 0], concentrations)
    plot_ms(grid[2, 1])
    plot_mr(grid[2, 2])
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "results_asr/figures")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    ap = pathway_ap()
    concentrations = concentration_data()
    ap.to_csv(args.out / "pa_average_precision.csv", index=False)
    concentrations.to_csv(args.out / "ma_concentration_changes.csv", index=False)
    figure = draw(ap, concentrations)
    for ext in ("pdf", "svg", "png"):
        figure.savefig(args.out / f"matrix.{ext}", dpi=240 if ext == "png" else None)
    plt.close(figure)
