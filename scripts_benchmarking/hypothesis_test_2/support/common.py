from pathlib import Path
"""
Shared loaders of the Test 1 scripts (graph iJO1366_main, main runs, the pre-registered list).
Nothing here changes production code or outputs.

Input since 2026-10-29: the DPFA runs on the tINIT context models (TINIT_CONFIGS), run with the
fix of 2026-10-23. Two consequences handled here so the Test 1-3 scripts keep their meaning:
  * the DRF tables now also list the reactions present in the models but inactive in both conditions (Unchanged);
    Runs.drf() returns the active rows only (|v| >= EPSILON in either condition), the table the scripts were
    written for.
  * DPFA ranks only the pathways with >= MIN_REACTIONS annotated reactions present in the two context models;
    Runs.universe() gives that set per contrast and graph, and every method of Test 1 is scored on it.
"""
import json
import os
import sys

import pandas as pd

sys.path.insert(0, os.getcwd())
sys.path.insert(0, "scripts")
from graph_guard import TINIT_CONFIGS, expect_graph  # noqa: E402
from main_runs import load_main  # noqa: E402

OUT = 'results_benchmarking/h2/support_audit'
CONFIGS = {"Gerosa": "inputs/main/tinit/gerosa.yaml", "Ishii": "inputs/main/tinit/ishii.yaml"}
EPSILON = 1e-6          # activity threshold of the DRF (DPFA EPSILON_DEFAULT)
MIN_REACTIONS = 3       # DPFA pathway_ranking_min_reactions
PREREGISTERED = 'inputs/h2/expected_pathways.csv'
CONTRASTS = {"Gerosa": ["Acetate", "Fructose", "Galactose", "Gluconate", "Glycerol", "Pyruvate", "Succinate"],
             "Ishii": ["pgi", "zwf", "rpe", "pgm", "WT_0_7"]}
DATASET_OF = {c: ds for ds, cs in CONTRASTS.items() for c in cs}

# enzyme of the pre-registered list -> reaction of iJO1366 (primary reaction of the gene's GPR; the
# gene's other reactions -- ACCOAL of acs, PTA2 of pta, OAADC of eda -- are not basis reactions)
ENZYME_REACTION = {"AceA": ["ICL"], "AceB": ["MALS"], "Acs": ["ACS"], "AckA-Pta": ["ACKr", "PTAr"], "Pta": ["PTAr"],
                   "AckA": ["ACKr"], "PckA": ["PPCK"], "MaeB": ["ME2"], "MaeA": ["ME1"], "GalK": ["GALKr"],
                   "GalT": ["UGLT"], "GalE": ["UDPG4E"], "GntK": ["GNK"], "Gnd": ["GND"], "Edd": ["EDD"],
                   "Eda": ["EDA"], "GlpK": ["GLYK"], "GlpD": ["G3PD5"], "PpsA": ["PPS"], "FruK": ["FRUK"],
                   "UdhA": ["NADTRHD"], "PntAB": ["THD2pp"]}
# a list entry that names two KEGG pathways
PATHWAY_NAMES = {"Glycerolipid / Glycerophospholipid metabolism": ["Glycerolipid metabolism", "Glycerophospholipid metabolism"]}


def preregistered():
    """The list, one row per (contrast, pathway of the graph); `entry` numbers the rows of the file."""
    t = pd.read_csv(PREREGISTERED, keep_default_na=False)
    t["entry"] = range(1, len(t) + 1)
    t["Pathways"] = t["kegg_pathway"].map(lambda p: PATHWAY_NAMES.get(p, [p]))
    return t.explode("Pathways").reset_index(drop=True)


def pathway_ids():
    nodes = pd.read_csv("data/subsystem_graphs/iJO1366_main/nodes.csv")
    return nodes[nodes["type"] == "pathway"].set_index("name")["id"].to_dict()


class Runs:
    """Main runs: fluxes, DRF tables, pathway scores and context models per contrast."""

    def __init__(self):
        configs = dict(CONFIGS)
        if os.environ.get('DPFA_ADAPTIVE_GEROSA_CONFIG'):
            configs['Gerosa'] = os.environ['DPFA_ADAPTIVE_GEROSA_CONFIG']
            configs['Ishii'] = os.environ['DPFA_ADAPTIVE_ISHII_CONFIG']
        self.db, self.pathways, cases = load_main(configs=configs)
        self.cases = {c: cases[(ds, c)] for ds, cs in CONTRASTS.items() for c in cs}
        self.models = {}
        for ds in CONTRASTS:
            cfg = expect_graph(configs[ds])
            for t in cfg.get_tissue_configs():
                c = os.path.basename(t["output_dir"]).split("_vs_")[0]
                if c in self.cases:
                    self.models[c] = (t["control_model"], t["experimental_model"])
        self._json = {}

    def drf(self, c):
        """Active rows of the production DRF table (see the module docstring)."""
        case = self.cases[c]
        t = pd.read_csv(f"{case['case_dir']}/drf.csv")
        return t[(t["flux_control"].abs() >= EPSILON) | (t["flux_experimental"].abs() >= EPSILON)].reset_index(drop=True)

    def model_reactions(self, c):
        """Reactions of the two context models of the contrast."""
        ctrl_path, exp_path = self.models[c]
        return set(self.model(ctrl_path)) | set(self.model(exp_path))

    def universe(self, c, members):
        """Pathways (keys of members) with >= MIN_REACTIONS reactions present in the two models: the set DPFA ranks."""
        present = self.model_reactions(c)
        return sorted(p for p in members if len(members[p] & present) >= MIN_REACTIONS)

    def fluxes(self, c):
        case = self.cases[c]
        s = f"{case['case_dir']}"
        ctrl = pd.read_csv(f"{s}/control.csv").set_index("reaction_id")["flux"]
        exp = pd.read_csv(f"{s}/experiment.csv").set_index("reaction_id")["flux"]
        return ctrl, exp

    def scores(self, c):
        case = self.cases[c]
        comparison = os.path.basename(case["case_dir"])
        return pd.read_csv(f"{case['case_dir']}/scores.csv").set_index("Pathways")

    def model(self, path):
        if path not in self._json:
            self._json[path] = {r["id"]: r for r in json.load(open(path))["reactions"]}
        return self._json[path]

    def members(self, pathway):
        return set(self.db.get_reactions_for_pathway_group(pathway, None))
