"""Render alternate mc-DPFA maps from saved main_init SCC_adj exports."""

import argparse
from pathlib import Path
from shutil import copyfile

import numpy as np
import pandas as pd

from dpfa.config_loader import load_config
from dpfa.mcdpfa.plots import HEATMAP_TITLE, SCC_LABEL, plot_fluxsum_log2fc_heatmap
from dpfa.profile_figure import plot_combined_profiles
from dpfa.rdpfa.pathway_ydev import pathway_class_segments
from dpfa.utils.pathway_database import PathwayDatabase




def render_case(case, target, config, db):
    tissue = case.name
    supplements = case / "supplementary"
    all_paths = pd.read_csv(supplements / "pathways.csv", float_precision="round_trip")
    summary = all_paths.loc[all_paths["selected"]]
    pathways = summary["Pathways"].tolist()
    covered = set(summary.loc[summary["covered_by"].notna(), "Pathways"])
    drf = pd.read_csv(supplements / "drf.csv", float_precision="round_trip")
    flux = all_paths.loc[all_paths["flux_difference"].abs() > config.analysis["flux_diff_threshold"]]
    segments = pathway_class_segments(
        drf, db, pathway_merging=config.pathway_merging,
        min_reactions=config.analysis["pathway_ranking_min_reactions"],
        excluded_pathways=config.pathway_filter.get("blacklist"),
        allowed_pathways=pathways, split_direction=True,
    )
    ydev = segments.groupby("Pathways")["sum_u"].sum().reindex(pathways, fill_value=0)
    np.testing.assert_allclose(ydev, summary["Y_dev"], atol=1e-12)

    target.mkdir(parents=True, exist_ok=True)
    row = dict(contrast=case.name, pathways=len(pathways))
    linking_cells = pd.read_csv(supplements / "linking.csv", float_precision="round_trip")
    candidate_cells = pd.read_csv(supplements / "candidate.csv", float_precision="round_trip")
    candidate_cells["shared_drf_support"] = candidate_cells["shared_drf_support"].fillna("")
    maps = [
        ("linking", linking_cells, "Linking metabolites", HEATMAP_TITLE),
        ("candidate", candidate_cells, "Candidate metabolites", "mc-DPFA: Candidate-metabolite redistribution map"),
    ]
    for variant, cells, label, title in maps:
        dest = target / variant
        dest.mkdir(exist_ok=True)
        columns = [
            "metabolite_id", "Metabolites", "Pathway Group", "Metabolic Pathways", "SCC_adj", "passes",
            "Reactions", "candidate_metabolite", "displayed_linking_metabolite", "map_linking_evidence",
        ]
        if variant == "candidate":
            columns.extend(["candidate_block", "shared_drf_support"])
        cells.to_csv(dest / "cells.csv", index=False, columns=columns, float_format="%.17g")
        display = cells.copy()
        shared_name = display.groupby("Metabolites")["metabolite_id"].transform("nunique").gt(1)
        display.loc[shared_name, "Metabolites"] += " [" + display.loc[shared_name, "metabolite_id"] + "]"
        if variant == "candidate":
            display.attrs["column_blocks"] = (
                display.drop_duplicates("Metabolites").set_index("Metabolites")["candidate_block"]
                .map({"Linking": 0, "Other candidates": 1}).to_dict()
            )
            shared = display.loc[display["shared_drf_support"].ne("")]
            display.attrs["annotation_suffixes"] = dict.fromkeys(zip(shared["Pathway Group"], shared["Metabolites"]), "‡")
        tables = []
        rendered = plot_fluxsum_log2fc_heatmap(
            display, tissue, dest, pathways_filter=pathways, value_column="SCC_adj",
            value_label=SCC_LABEL, annot_fmt=".2f", value_limits=(-1, 1), merge_decimals=2,
            heatmap_tables=tables, show_empty=True, title=title, metabolite_label=label,
        )
        Path(rendered).rename(dest / "map.png")
        if variant == "linking":
            copyfile(dest / "map.png", target / "linking.png")
        (dest / "plots").rmdir()
        plot_combined_profiles(
            dest / "combined.png", drf, segments, pathways, flux, tables[0],
            ydev_threshold=config.analysis["ydev_threshold"], covered_pathways=covered,
            heatmap_title=title, metabolite_label=label,
        )
        passing = cells.loc[cells["passes"]].groupby("metabolite_id")["Pathway Group"].nunique()
        row.update({
            f"{variant}_metabolites": cells["metabolite_id"].nunique(),
            f"{variant}_columns": tables[0].shape[1],
            f"{variant}_cells": int(tables[0].notna().sum().sum()),
            f"{variant}_one_passing_pathway": int(passing.eq(1).sum()),
        })
    return row


def write_index(output, rows):
    pd.DataFrame(rows).to_csv(output / "summary.csv", index=False)
    lines = [
        "# Карты mc-DPFA для main_init", "",
        "**Linking** — основной приоритетный список. Метаболит проходит пороги оборота как минимум "
        "в двух отображаемых группах путей с разными наборами информативных DRF-реакций.",
        "",
        "**Candidate** показывает все метаболиты, прошедшие пороги оборота хотя бы в одном пути. "
        "Слева **Linking** из списка Linking, справа — **Other candidates**. В каждом блоке "
        "сначала идут профили с преобладающим положительным $C_{m,P}^{\\mathrm{adj}}$, затем с отрицательным. "
        "Внутри этих групп порядок определяется первым путём, в котором пройдены пороги.", "",
        "Панель mc-DPFA показывает только пути, где есть хотя бы одна численная оценка $C_{m,P}^{\\mathrm{adj}}$. "
        "Определённые нулевые значения отображаются.", "",
        "Метаболиты с одинаковым профилем $C_{m,P}^{\\mathrm{adj}}$ по всем показанным путям, включая пустые "
        "ячейки, делят одну колонку внутри своего блока. Имена перечислены под ней. На карте "
        "Candidate рамкой отмечены ячейки, в которых пороги прошли все метаболиты колонки. "
        "Знак † означает, что пороги прошла часть метаболитов. Знак ‡ отмечает один и тот же "
        "набор информативных DRF-реакций в нескольких путях для данного метаболита. "
        "На отдельной карте Linking прохождение порогов выделено жирным. "
        "Поимённый список, исходные значения и повторяющиеся наборы реакций сохранены в cells.csv "
        "рядом с каждой картой.", "",
        "Использованы сохранённые результаты main_init_drf_marked. Для панелей A и B "
        "сохранены исходные DRF, порядок путей, подписи реакций и отметки вложенности.", "",
        "| Контраст | Linking / Candidate, метаболиты | Linking / Candidate, колонки | Карты | Общие панели |",
        "|---|---:|---:|---|---|",
    ]
    for row in rows:
        path = f"{row['dataset']}/{row['contrast']}"
        metabolites, columns = (
            " / ".join(str(row[f"{kind}_{stat}"]) for kind in ("linking", "candidate"))
            for stat in ("metabolites", "columns")
        )
        lines.append(
            f"| {row['contrast']} | {metabolites} | {columns} | "
            f"[Linking]({path}/linking.png) · "
            f"[Candidate]({path}/candidate/map.png) | "
            f"[Linking]({path}/linking/combined.png) · [Candidate]({path}/candidate/combined.png) |"
        )
    lines += ["", "[Числа по контрастам](summary.csv)", ""]
    (output / "README.md").write_text("\n".join(lines))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    rows = []
    for dataset, cfg_name in (("gerosa", "ecoli"), ("ishii", "ishii")):
        config = load_config(f"DPFA/input_parameters_{cfg_name}_main_tinit.yaml")
        db = PathwayDatabase(config.get_pathway_database_path())
        for case in sorted((args.source / dataset / "dpfa").iterdir()):
            counts = render_case(case, args.output / dataset / case.name, config, db)
            rows.append(dict(dataset=dataset, **counts))
            print(case.name, counts["linking_columns"], counts["candidate_columns"], flush=True)
    write_index(args.output, rows)


if __name__ == "__main__":
    main()
