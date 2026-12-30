from pathlib import Path
"""
Shared definitions of the native-subsystem comparison (results_benchmarking/native/).
Graph: the subsystem field of data/iJO1366.json, one subsystem per reaction. Nothing here touches production.
"""
import json
import os
import sys

import pandas as pd

sys.path.insert(0, os.getcwd())
sys.path.insert(0, str(Path(__file__).resolve().parent))

OUT = 'results_benchmarking/h2/support_audit'
MODEL = "data/iJO1366.json"
MIN_REACTIONS = 3
# the categories excluded on the KEGG graph (its pathway "Transport and exchange": transport, exchange /
# boundary reactions, biomass), named as the subsystems of iJO1366
EXCLUDED = {"Transport, Inner Membrane": "transport", "Transport, Outer Membrane": "transport",
            "Transport, Outer Membrane Porin": "transport", "Extracellular exchange": "exchange",
            "Intracellular demand": "demand / sink", "Biomass and maintenance functions": "biomass and maintenance",
            # the author's decision of 2026-10-09 (asked before the fixation): counted as transport
            "Inorganic Ion Transport and Metabolism": "transport (author's decision 2026-10-09)"}
# fixed on 2026-10-09 before any rank was computed (task text). Anaplerotic Reactions is NOT in the list.
CENTRAL = ["Glycolysis/Gluconeogenesis", "Citric Acid Cycle", "Pentose Phosphate Pathway", "Pyruvate Metabolism",
           "Oxidative Phosphorylation"]
CENTRAL_KEGG = ["Glycolysis / Gluconeogenesis", "Citrate cycle (TCA cycle)", "Pentose phosphate pathway",
                "Pyruvate metabolism", "Oxidative phosphorylation"]


def model_subsystems():
    """reaction id -> subsystem of the original iJO1366 (all 2583 reactions)."""
    return {r["id"]: r.get("subsystem", "") for r in json.load(open(MODEL))["reactions"]}


def native_graph():
    """The fixed graph: DataFrame(reaction, subsystem) of results_benchmarking/native/native_graph.csv."""
    return pd.read_csv("inputs/h2/native_graph.csv")


def native_members():
    g = native_graph()
    return {s: set(x["reaction"]) for s, x in g.groupby("subsystem")}
