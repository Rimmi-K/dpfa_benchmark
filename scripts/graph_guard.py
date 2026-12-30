"""
Graph guard for analysis scripts and reports: print the name of the pathway graph a config points
at and stop if it is not the expected one.

    from graph_guard import expect_graph
    config = expect_graph("DPFA/input_parameters_ecoli_main_tinit.yaml")      # iJO1366_main

Names (since 2026-10-07): iJO1366_main = the main graph, iJO1366_kegg with the manual annotation
overrides of config/annotation_overrides_kegg.csv; iJO1366_kegg = the original graph, reference only.
"""
import os
import sys

sys.path.insert(0, os.getcwd())
from dpfa.config_loader import load_config  # noqa: E402

MAIN_GRAPH = "iJO1366_main"
REFERENCE_GRAPH = "iJO1366_kegg"
TINIT_CONFIGS = {"Gerosa": "DPFA/input_parameters_ecoli_main_tinit.yaml",
                 "Ishii": "DPFA/input_parameters_ishii_main_tinit.yaml"}
MAIN_CONFIGS = TINIT_CONFIGS
MAIN_BLACKLIST = {"Transport and exchange", "Carbon fixation by Calvin cycle", "Methane metabolism",
                  "Other carbon fixation pathways", "Mycolic acid biosynthesis", "Aflatoxin biosynthesis"}


def graph_name(config):
    return os.path.basename(os.path.normpath(config.get_pathway_database_path()))


def expect_graph(config_path, expected=MAIN_GRAPH, blacklist=MAIN_BLACKLIST):
    """Load a config, print its graph and fail unless it is `expected` (and the blacklist is the agreed one)."""
    config = load_config(config_path)
    graph_path = config.get_pathway_database_path()
    if graph_path.startswith("results/subsystem_graphs/"):
        config.paths["pathway_database"] = graph_path.replace(
            "results/subsystem_graphs/", "data/subsystem_graphs/", 1
        )
    name = graph_name(config)
    print(f"graph: {name}  (config {config_path}, {config.get_pathway_database_path()})")
    if name != expected:
        raise SystemExit(f"STOP: expected graph {expected}, the config points at {name}")
    if blacklist is not None:
        found = set(config.pathway_filter.get("blacklist", []))
        if config.pathway_filter.get("mode") != "blacklist" or found != set(blacklist):
            raise SystemExit(f"STOP: blacklist of {config_path} is {sorted(found)}, expected {sorted(blacklist)}")
    return config
