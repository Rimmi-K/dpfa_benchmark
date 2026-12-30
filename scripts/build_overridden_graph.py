"""
Build the MAIN pathway graph iJO1366_main from the original KEGG graph and the manual overrides:

    data/subsystem_graphs/iJO1366_kegg  +  config/annotation_overrides_kegg.csv
        ->  data/subsystem_graphs/iJO1366_main

nodes.csv is copied unchanged; in edges.csv every overridden reaction loses its edge to
"Unannotated reactions" and gains one PART_OF edge per listed map; kegg_pathways/ (the separate
many-to-many KEGG table the pipeline reads for is_shared / quality metrics) is copied as it is.
iJO1366_kegg itself is never written to -- it stays as the reference graph without overrides.

Rules checked here: a map must exist in the graph, must not be in the blacklist of the main config
and must not be a global map (01100, 01110, 01120); a reaction must exist in the graph and be
annotated only to "Unannotated reactions". Anything else stops the script.
With --check nothing is written: the script fails unless the graph on disk equals what it would build.

    /opt/miniforge/bin/python scripts/build_overridden_graph.py [--check]      (repo root)
"""
import os
import shutil
import sys

import pandas as pd

sys.path.insert(0, os.getcwd())
from dpfa.config_loader import load_config  # noqa: E402

OVERRIDES = "config/annotation_overrides_kegg.csv"
SOURCE = "data/subsystem_graphs/iJO1366_kegg"
TARGET = "data/subsystem_graphs/iJO1366_main"
MAIN_CONFIG = "DPFA/input_parameters_ecoli_main_tinit.yaml"
GLOBAL_MAPS = {"01100", "01110", "01120"}
UNANNOTATED = "NP_UNANNOTATED"


def build():
    """(nodes, edges) of iJO1366_main."""
    ov = pd.read_csv(OVERRIDES, dtype=str).fillna("")
    nodes = pd.read_csv(f"{SOURCE}/nodes.csv", dtype=str).fillna("")
    edges = pd.read_csv(f"{SOURCE}/edges.csv", dtype=str).fillna("")
    name = dict(zip(nodes.id, nodes.name))
    blacklist = set(load_config(MAIN_CONFIG).pathway_filter.get("blacklist", []))
    ov["node"] = "KP_" + ov.map_id.str.replace("ec", "", regex=False)
    for r in ov.itertuples():
        number = r.map_id.replace("ec", "")
        assert number not in GLOBAL_MAPS, f"{r.reaction_id}: {r.map_id} is a global map"
        assert r.node in name, f"{r.reaction_id}: {r.map_id} is not in the graph"
        assert name[r.node] == r.map_name, f"{r.map_id}: graph name is {name[r.node]!r}, file says {r.map_name!r}"
        assert name[r.node] not in blacklist, f"{r.reaction_id}: {r.map_name} is blacklisted"
        assert r.reaction_id in set(nodes.id[nodes.type == "reaction"]), f"{r.reaction_id} is not in the graph"
    for rxn in ov.reaction_id.unique():
        current = set(edges.target[(edges.source == rxn) & (edges.relation == "PART_OF")])
        assert current == {UNANNOTATED}, f"{rxn} is annotated to {current}, not only to Unannotated reactions"
    keep = ~((edges.source.isin(ov.reaction_id)) & (edges.target == UNANNOTATED))
    new = pd.DataFrame({"source": ov.reaction_id, "target": ov.node, "relation": "PART_OF"})
    out = pd.concat([edges[keep], new], ignore_index=True)
    assert not out.duplicated().any()
    return nodes, out, len(edges), int((~keep).sum()), len(new)


def main():
    nodes, edges, n_old, n_removed, n_added = build()
    print(f"graph: iJO1366_main <- iJO1366_kegg + {OVERRIDES}; edges {n_old} -> {len(edges)} "
          f"(-{n_removed} to Unannotated reactions, +{n_added})")
    if "--check" in sys.argv:
        on_disk_nodes = pd.read_csv(f"{TARGET}/nodes.csv", dtype=str).fillna("")
        on_disk_edges = pd.read_csv(f"{TARGET}/edges.csv", dtype=str).fillna("")
        assert on_disk_nodes.equals(nodes), "nodes.csv on disk differs from the build"
        assert on_disk_edges.equals(edges), "edges.csv on disk differs from the build"
        print(f"check passed: {TARGET} equals the build")
        return
    os.makedirs(TARGET, exist_ok=True)
    nodes.to_csv(f"{TARGET}/nodes.csv", index=False)
    edges.to_csv(f"{TARGET}/edges.csv", index=False)
    if os.path.isdir(f"{TARGET}/kegg_pathways"):
        shutil.rmtree(f"{TARGET}/kegg_pathways")
    shutil.copytree(f"{SOURCE}/kegg_pathways", f"{TARGET}/kegg_pathways")
    print("written", TARGET)


if __name__ == "__main__":
    main()
