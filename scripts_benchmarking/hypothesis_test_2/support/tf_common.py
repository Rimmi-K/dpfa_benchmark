from pathlib import Path
"""
Shared definitions of the final Test 1 run for E. coli (results_benchmarking/test1_final/).
Reads the saved pFBA fluxes and DRF tables of the main runs; changes nothing in production, test1/, elim/, native/.
"""
import os
import sys

sys.path.insert(0, os.getcwd())
for d in (str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parent)):
    sys.path.insert(0, d)

from common import CONTRASTS, DATASET_OF, ENZYME_REACTION, Runs, pathway_ids, preregistered  # noqa: E402,F401
from native_common import CENTRAL, CENTRAL_KEGG, native_members  # noqa: E402,F401

OUT = os.environ.get('DPFA_ADAPTIVE_TEST1_OUT', "results_benchmarking/h2/support_audit")
T_Y = 1.0
DELTA = 0.10
EPSILON = 1e-6
L_PERCENTILE = 75
ORA_FDR = 0.05
INFORMATIVE = ["Reversed", "Counter", "Major", "Minor"]  # DRF_class, compared without the direction
CLASSES = ["Reversed", "Counter", "Major", "Minor", "Expected", "On", "Off", "Unchanged", "Inactive"]
METHODS = ["r-DPFA", "|L_P|", "ORA", "flux size", "deltaFBA"]
GRAPHS = ["KEGG", "native"]
STATUSES = ["testable", "model-limited", "to check"]
# Sensitivity count of reference (a): list rows moved to model-limited AFTER the results were seen
# (the author's decision of 2026-10-09, see README "Deviations"). The list file itself is not changed.
SENSITIVITY_MODEL_LIMITED = {5: "Glycerol: GLYK is On, G3PD5 is absent from both models",
                             8: "Fructose: FRUK is absent from both models",
                             10: "pgi, Nicotinate and nicotinamide: both basis reactions are On / Off"}


def graphs(runs):
    """graph -> (members: pathway -> set of reactions, tie key of a pathway, central pathways)."""
    ids = pathway_ids()
    return {"KEGG": ({p: runs.members(p) for p in runs.pathways}, lambda p: ids[p], CENTRAL_KEGG),
            "native": (native_members(), lambda p: p, CENTRAL)}


def expectations():
    """The pre-registered list bound to each graph: one row per (graph, entry, pathway).
    KEGG: test1/expected_pathways_preregistered.csv; native: native/expected_pathways_native.csv. Neither is edited."""
    import pandas as pd
    kegg = preregistered()[["entry", "contrast", "status", "kegg_pathway", "basis_reactions", "Pathways"]].assign(graph="KEGG")
    nat = pd.read_csv("results_benchmarking/native/expected_pathways_native.csv", keep_default_na=False)
    nat = nat.merge(kegg[["entry", "basis_reactions"]].drop_duplicates("entry"), on="entry", suffixes=("_native", ""))
    nat["Pathways"] = nat["native_subsystems"].str.split("; ")
    nat = nat.explode("Pathways")[["entry", "contrast", "status", "kegg_pathway", "basis_reactions", "Pathways"]].assign(graph="native")
    t = pd.concat([kegg, nat], ignore_index=True)
    t["dataset"] = t["contrast"].map(DATASET_OF)
    t["status_sensitivity"] = t["status"].where(~t["entry"].isin(SENSITIVITY_MODEL_LIMITED), "model-limited")
    t["basis"] = t["basis_reactions"].map(lambda s: [x for e in s.split(";") if e.strip() for x in ENZYME_REACTION[e.strip()]])
    return t
