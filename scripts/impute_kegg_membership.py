"""Assign KEGG maps to iJO1366 reactions that KEGG itself does not place on any map, using
annotation-based tiers (EC numbers, then genes via GPR) instead of metabolite-overlap scoring.

Production step between the two graph builds:
    1. python -m dpfa.subsystem_matrix <config>   -> data/subsystem_graphs/iJO1366/kegg_pathways/
       (tier 0: KEGG maps of every reaction whose KEGG reaction id(s) resolve)
    2. python scripts/impute_kegg_membership.py        -> this script
    3. python scripts/build_kegg_pathway_graph.py      -> data/subsystem_graphs/iJO1366_kegg/

Tiers (first one that yields >= 1 map wins; all tiers are computed for every reaction and written
out, so they can be compared with each other and with tier 0):
  0  kegg_reaction  maps from step 1 (kegg.reaction / MetaNetX), unchanged except the map filter below
  1  ec             complete EC numbers of the reaction -> KEGG `link/pathway/ec`
  2  gene           GPR genes -> KEGG `link/pathway/<org>`, combined by GPR logic:
                      * GPR expanded to OR-of-complexes (disjunctive normal form)
                      * complex (AND): maps shared by all annotated subunits; if the subunits share
                        none, the union is used and the reaction is flagged `subunit_conflict`
                      * isozymes (OR): each informative complex votes; a map is kept if supported by
                        >= MIN_ISOZYME_SUPPORT of the informative complexes
Compound-consistency filter (tiers 1 and 2): a map is kept only if it contains at least
min(MIN_SHARED_COMPOUNDS, n) of the reaction's n non-currency metabolites (by kegg.compound id).
This removes maps inherited from the *other* functions of promiscuous / multifunctional enzymes.
Map filter (all tiers): only metabolic maps below map01100 are kept, i.e. the global / overview maps
(011xx, 012xx) and non-metabolic maps (transporters, signalling, ...) are dropped.
Excluded as before: transport / exchange subsystems, structural transport, boundary reactions, biomass.
Reactions with no map from any tier stay "unresolved" -- this is a valid outcome, not a gap to fill.

KEGG REST responses are cached in CACHE (with the KEGG release string) so runs are reproducible;
delete the cache directory to refresh.

Output (data/subsystem_graphs/iJO1366_kegg/membership/):
    kegg_membership_imputation.csv   one row per model reaction: status, reason, maps per tier, GPR
                                     diagnostics, compound-check diagnostics
    kegg_membership_imputed_long.csv reaction -> map (name + id), origin original / ec / gene
                                     (read by scripts/build_kegg_pathway_graph.py)
    kegg_tier_validation.csv         tiers 1-2 vs tier 0 on reactions that have tier-0 maps

Run from the repository root:
    python scripts/impute_kegg_membership.py
"""

import ast
import re
import time
import urllib.request
from pathlib import Path

import cobra
import pandas as pd

MODEL = "data/iJO1366.json"
KEGG_GRAPH = "data/subsystem_graphs/iJO1366/kegg_pathways/generated"
OUT = "data/subsystem_graphs/iJO1366_kegg/membership"
CACHE = "data/kegg_rest_cache"
ORGANISM = "eco"                 # KEGG organism code; iJO1366 gene ids are b-numbers = eco:bNNNN
NON_GENES = {"s0001"}            # iJO1366 placeholder "gene" for spontaneous reactions
MAX_MAP_NUMBER = 1100            # keep map00000-map01099 (metabolism without global/overview maps)
MIN_SHARED_COMPOUNDS = 2         # capped by the number of the reaction's mappable compounds
MIN_ISOZYME_SUPPORT = 0.5        # fraction of informative isozymes that must agree on a map
REQUIRE_COMPOUND_CHECK = False    # reject tier-1/2 maps for reactions whose compounds have no KEGG id
MAX_COMPLEXES = 512              # guard against DNF blow-up

# Cofactors / carriers / inorganics / group donors that link unrelated reactions (BiGG base ids).
CURRENCY = {
    "h", "h2o", "o2", "co2", "hco3", "nh4", "pi", "ppi", "pppi", "h2o2", "na1", "k",
    "atp", "adp", "amp", "gtp", "gdp", "gmp", "ctp", "cdp", "cmp", "utp", "udp", "ump",
    "itp", "idp", "dttp", "dtdp", "datp", "dadp", "dgtp", "dgdp", "dctp", "dcdp",
    "nad", "nadh", "nadp", "nadph", "fad", "fadh2", "fmn", "fmnh2",
    "q8", "q8h2", "mqn8", "mql8", "2dmmq8", "2dmmql8", "coa", "acp",
    "trdox", "trdrd", "grxox", "grxrd", "fldox", "fldrd", "gthrd", "gthox",
    # added: C1 / methyl donors, amino-group shuttles, acyl-CoA carriers, inorganic ions
    "amet", "ahcys", "thf", "mlthf", "methf", "10fthf", "5mthf",
    "glu__l", "akg", "gln__l", "accoa", "succoa", "malcoa",
    "so4", "so3", "h2s", "fe2", "fe3", "cl", "ca2", "mg2", "mn2", "zn2", "cobalt2", "cu2",
    "ni2", "mobd",
}
TRANSPORT_SUBSYSTEMS = {"Transport, Inner Membrane", "Transport, Outer Membrane",
                        "Transport, Outer Membrane Porin", "Extracellular exchange",
                        "Inorganic Ion Transport and Metabolism", "Intracellular demand"}


# ----------------------------------------------------------------------------------- KEGG REST
def kegg_text(op):
    """GET https://rest.kegg.jp/<op>, cached on disk."""
    path = Path(CACHE) / (op.replace("/", "_") + ".txt")
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        with urllib.request.urlopen(f"https://rest.kegg.jp/{op}", timeout=300) as resp:
            path.write_bytes(resp.read())
        time.sleep(0.5)                                   # be polite to the KEGG server
    return path.read_text()


def kegg_rows(op):
    return [line.split("\t") for line in kegg_text(op).splitlines() if "\t" in line]


def map_number(s):
    """'path:eco00010', 'path:map00010', 'map00010', 'ec00010' ... -> '00010' (None if no match)."""
    m = re.search(r"(\d{5})$", str(s).strip())
    return m.group(1) if m else None


def keep_map(num):
    return num is not None and int(num) < MAX_MAP_NUMBER


def kegg_link_maps(db):
    """KEGG `link/pathway/<db>` -> {entry id without prefix: {map numbers}} (filtered maps only)."""
    out = {}
    for a, b in kegg_rows(f"link/pathway/{db}"):
        entry, pathway = (a, b) if b.startswith("path:") else (b, a)
        num = map_number(pathway)
        if keep_map(num):
            out.setdefault(entry.split(":", 1)[1], set()).add(num)
    return out


# ----------------------------------------------------------------------------------- model helpers
def base(mid):
    return mid.rsplit("_", 1)[0].lower()


def ann_list(obj, key):
    v = obj.annotation.get(key, [])
    return [v] if isinstance(v, str) else list(v)


def is_structural_transport(rxn):
    by_base = {}
    for met, coef in rxn.metabolites.items():
        if base(met.id) in CURRENCY:
            continue
        by_base.setdefault(base(met.id), []).append((met.compartment, coef > 0))
    return any(len({c for c, _ in v}) > 1 and len({s for _, s in v}) > 1 for v in by_base.values())


def gpr_complexes(node):
    """cobrapy GPR AST -> list of complexes (frozensets of gene ids), i.e. DNF of the rule."""
    if node is None:
        return []
    if isinstance(node, ast.Name):
        return [frozenset([node.id])]
    if isinstance(node, ast.BoolOp):
        parts = [gpr_complexes(v) for v in node.values]
        if isinstance(node.op, ast.Or):
            out = [c for p in parts for c in p]
        else:
            out = [frozenset()]
            for p in parts:
                out = [a | b for a in out for b in p]
                if len(out) > MAX_COMPLEXES:
                    raise ValueError("GPR too large to expand")
        return list(dict.fromkeys(out))
    raise TypeError(f"unexpected GPR node {ast.dump(node)}")


# ----------------------------------------------------------------------------------- tiers
def compound_filter(maps, cpds, map_cpds):
    """Keep maps that contain >= min(MIN_SHARED_COMPOUNDS, n) of the reaction's mappable compounds.
    cpds: list of sets of KEGG C-ids, one set per non-currency metabolite."""
    if not cpds:
        return (set() if REQUIRE_COMPOUND_CHECK else set(maps)), "no KEGG compound ids"
    need = min(MIN_SHARED_COMPOUNDS, len(cpds))
    kept = {m for m in maps if sum(bool(ids & map_cpds.get(m, set())) for ids in cpds) >= need}
    return kept, f">= {need} of {len(cpds)} compounds"


def ec_tier(rxn, ec_maps, cpds, map_cpds):
    ecs = sorted(e for e in ann_list(rxn, "ec-code") if re.fullmatch(r"\d+\.\d+\.\d+\.\d+", e))
    raw = set().union(*(ec_maps.get(e, set()) for e in ecs)) if ecs else set()
    kept, check = compound_filter(raw, cpds, map_cpds)
    return dict(ecs=ecs, raw=raw, maps=kept, check=check)


def gene_tier(rxn, gene_maps, cpds, map_cpds):
    complexes = [c - NON_GENES for c in gpr_complexes(rxn.gpr.body)]
    complexes = [c for c in complexes if c]
    raw, per_complex, conflict = set(), [], False
    for cx in complexes:
        sets = [gene_maps[g] for g in cx if gene_maps.get(g)]
        if not sets:
            continue                                       # no subunit annotated: uninformative
        shared = set.intersection(*sets)
        if not shared:
            shared, conflict = set.union(*sets), True
        per_complex.append(shared)
        raw |= shared
    allowed, check = compound_filter(raw, cpds, map_cpds)
    votes = [cx & allowed for cx in per_complex]
    votes = [v for v in votes if v]                        # informative after the compound filter
    support = {m: sum(m in v for v in votes) / len(votes) for m in allowed} if votes else {}
    kept = {m for m, s in support.items() if s >= MIN_ISOZYME_SUPPORT - 1e-9}
    return dict(raw=raw, maps=kept, check=check, n_complexes=len(complexes),
                n_annotated=len(per_complex), n_informative=len(votes), conflict=conflict,
                support=support)


# ----------------------------------------------------------------------------------- main
def main():
    Path(OUT).mkdir(parents=True, exist_ok=True)
    model = cobra.io.load_json_model(MODEL)

    # tier 0 from the generated graph of step 1
    kn = pd.read_csv(f"{KEGG_GRAPH}/nodes.csv", dtype=str).fillna("")
    ke = pd.read_csv(f"{KEGG_GRAPH}/edges.csv", dtype=str).fillna("")
    pw = kn[kn.type == "kegg_pathway"]
    by_name = {b.strip().lower(): map_number(a) for a, b in kegg_rows("list/pathway")}
    node2num = {i: map_number(i) or by_name.get(n.strip().lower()) for i, n in zip(pw.id, pw.name)}
    lost = sorted(i for i, num in node2num.items() if num is None)
    if lost:
        print(f"WARNING: {len(lost)} kegg_pathway nodes without a map number (dropped): {lost[:5]}")
    orig = ke[(ke.relation == "PART_OF") & ke.target.isin(set(node2num))]
    ORIG_ALL, ORIG = {}, {}
    for src, tgt in orig[["source", "target"]].drop_duplicates().itertuples(index=False):
        num = node2num[tgt]
        if num:
            ORIG_ALL.setdefault(src, set()).add(num)
            if keep_map(num):
                ORIG.setdefault(src, set()).add(num)

    # KEGG reference data
    release = kegg_text("info/kegg").splitlines()
    gene_maps = kegg_link_maps(ORGANISM)
    ec_maps = kegg_link_maps("ec")
    map_cpds = {}
    for cpd, maps in kegg_link_maps("compound").items():
        for m in maps:
            map_cpds.setdefault(m, set()).add(cpd)
    NAME = {map_number(a): b for a, b in kegg_rows("list/pathway")}
    NAME.update({node2num[i]: n for i, n in zip(pw.id, pw.name) if node2num[i] and n})  # step-1 names win

    rows, long_rows, valid_rows = [], [], []
    for rxn in model.reactions:
        cpds = [ids for met in rxn.metabolites if base(met.id) not in CURRENCY
                for ids in [set(ann_list(met, "kegg.compound"))] if ids]
        ec = ec_tier(rxn, ec_maps, cpds, map_cpds)
        gn = gene_tier(rxn, gene_maps, cpds, map_cpds)
        o = ORIG.get(rxn.id, set())

        reason = ""
        if o:
            status, maps = "kegg_original", o
        elif "BIOMASS" in rxn.id.upper():
            status, maps, reason = "excluded", set(), "biomass"
        elif len(rxn.metabolites) == 1 or rxn.id.startswith(("EX_", "DM_", "SK_")):
            status, maps, reason = "excluded", set(), "boundary (exchange/demand/sink)"
        elif rxn.subsystem in TRANSPORT_SUBSYSTEMS:
            status, maps, reason = "excluded", set(), "transport/exchange subsystem"
        elif is_structural_transport(rxn):
            status, maps, reason = "excluded", set(), "structural transport"
        elif ec["maps"]:
            status, maps = "ec", ec["maps"]
        elif gn["maps"]:
            status, maps = "gene", gn["maps"]
        else:
            status, maps = "unresolved", set()
            if rxn.id in ORIG_ALL:
                reason = "KEGG reaction only on overview / non-metabolic maps"
            elif not cpds:
                reason = "only currency metabolites or no KEGG compound ids"
            elif ec["raw"] or gn["raw"]:
                reason = "candidate maps rejected by compound check / isozyme vote"
            elif not ec["ecs"] and not gn["n_annotated"]:
                reason = "no complete EC and no KEGG-annotated gene"
            else:
                reason = "EC / genes not on any metabolic map"

        fmt = lambda ms: "; ".join(f"map{m}" for m in sorted(ms))
        rows.append(dict(
            reaction_id=rxn.id, reaction_name=rxn.name, subsystem=rxn.subsystem, status=status,
            reason=reason, k_original=len(o), k_new=len(maps), map_ids=fmt(maps),
            kegg_maps="; ".join(NAME.get(m, f"map{m}") for m in sorted(maps)),
            maps_kegg_reaction=fmt(o), maps_ec=fmt(ec["maps"]), maps_ec_unfiltered=fmt(ec["raw"]),
            maps_gene=fmt(gn["maps"]), maps_gene_unfiltered=fmt(gn["raw"]),
            gene_map_support="; ".join(f"map{m}:{s:.2f}" for m, s in sorted(gn["support"].items())),
            ec_numbers="; ".join(ec["ecs"]), gpr=rxn.gene_reaction_rule,
            n_complexes=gn["n_complexes"], n_annotated_complexes=gn["n_annotated"],
            n_informative_complexes=gn["n_informative"], subunit_conflict=gn["conflict"],
            compound_check=ec["check"], n_mappable_compounds=len(cpds)))
        origin = {"kegg_original": "original", "ec": "ec", "gene": "gene"}.get(status)
        long_rows += [(rxn.id, NAME.get(m, f"map{m}"), f"map{m}", origin) for m in sorted(maps)]
        if o:
            for tier, pred in (("ec", ec["maps"]), ("gene", gn["maps"])):
                if pred:
                    valid_rows.append(dict(reaction_id=rxn.id, tier=tier, n_true=len(o), n_pred=len(pred),
                                           n_hit=len(pred & o), exact=pred == o))

    assign = pd.DataFrame(rows)
    assign.to_csv(f"{OUT}/kegg_membership_imputation.csv", index=False)
    pd.DataFrame(long_rows, columns=["reaction_id", "pathway", "map_id", "origin"]).to_csv(
        f"{OUT}/kegg_membership_imputed_long.csv", index=False)
    val = pd.DataFrame(valid_rows, columns=["reaction_id", "tier", "n_true", "n_pred", "n_hit", "exact"])
    val.to_csv(f"{OUT}/kegg_tier_validation.csv", index=False)

    print(f"KEGG: {release[1].strip() if len(release) > 1 else '?'}")
    print(f"{OUT}: {assign.status.value_counts().to_dict()}")
    for tier, g in val.groupby("tier"):
        print(f"  tier {tier} vs KEGG reaction maps on {len(g)} reactions: "
              f"precision {g.n_hit.sum() / g.n_pred.sum():.2f}, recall {g.n_hit.sum() / g.n_true.sum():.2f}, "
              f"exact {g.exact.mean():.2f}")


if __name__ == "__main__":
    main()
