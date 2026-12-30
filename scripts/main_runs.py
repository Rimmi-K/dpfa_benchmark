"""Read configured tINIT contrasts and the main pathway graph."""
import os
import sys

sys.path.insert(0, os.getcwd())
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from graph_guard import MAIN_BLACKLIST, MAIN_CONFIGS, MAIN_GRAPH, TINIT_CONFIGS, expect_graph  # noqa: F401  # noqa: E402
from dpfa.utils.pathway_database import PathwayDatabase  # noqa: E402

MIN_REACTIONS = 3
CORE = ["Glycolysis / Gluconeogenesis", "Citrate cycle (TCA cycle)", "Pentose phosphate pathway",
        "Oxidative phosphorylation", "Pyruvate metabolism"]
UNANNOTATED = "Unannotated reactions"
KO = {"pgm", "pgi", "gapC", "zwf", "rpe"}
TEXTBOOK = [("Gerosa", "Acetate", "Glyoxylate shunt", "Glyoxylate and dicarboxylate metabolism", ["ICL", "MALS"]),
            ("Gerosa", "Galactose", "Leloir", "Galactose metabolism", ["GALKr", "UGLT", "UDPG4E"]),
            ("Gerosa", "Glycerol", "Glycerol entry", "Glycerolipid metabolism", ["GLYK"])]


def load_main(datasets=("Gerosa", "Ishii"), configs=None):
    graph, cases = None, {}
    configs = configs or MAIN_CONFIGS
    for ds in datasets:
        cfg = expect_graph(configs[ds], MAIN_GRAPH)
        assert graph in (None, cfg.get_pathway_database_path())
        graph = cfg.get_pathway_database_path()
        for t in cfg.get_tissue_configs():
            comparison = os.path.basename(t["output_dir"]).split("_vs_")[0]
            cases[(ds, comparison)] = dict(
                tissue=t["tissue"],
                case_dir=t["output_dir"],
                base=cfg.get_base_output_dir(),
            )
    db = PathwayDatabase(graph)
    assert set(MAIN_BLACKLIST) <= set(db.get_all_pathways()) and set(CORE) <= set(db.get_all_pathways())
    pathways = [p for p in sorted(db.get_all_pathways(exclude_empty=True)) if p != "Unknown" and p not in MAIN_BLACKLIST
                and len(set(db.get_reactions_for_pathway_group(p, None))) >= MIN_REACTIONS]
    return db, pathways, cases


def header(pathways, counts=None):
    """Graph header for a SUMMARY.md (Russian, as the reports)."""
    lines = [f"> **Граф: `{MAIN_GRAPH}`** (`data/subsystem_graphs/{MAIN_GRAPH}` = `iJO1366_kegg` + "
             f"`config/annotation_overrides_kegg.csv`).  ",
             f"> Чёрный список (из конфига): {', '.join(sorted(MAIN_BLACKLIST))}.  ",
             f"> Отображаемых путей (вне чёрного списка, |R(P)| ≥ {MIN_REACTIONS}): **{len(pathways)}**."]
    if counts:
        lines.append(">  \n> Путей с активными реакциями на сравнение: " + "; ".join(f"{k} {v}" for k, v in counts.items()) + ".")
    return "\n".join(lines) + "\n"
