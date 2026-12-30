"""Build a production pathway graph for DPFA in which pathways are KEGG maps instead of iJO1366 subsystems.

Membership = the imputed KEGG table written by scripts/impute_kegg_membership.py (KEGG maps of every
reaction whose KEGG reaction id(s) resolve, plus reactions assigned to KEGG maps via shared
non-cofactor metabolites). Until
2026-09-30 the table came from results/Ecoli_Gerosa2015/DPFA/cranberry_kegg_imputed/ (585 original +
769 imputed); see data/subsystem_graphs/iJO1366_kegg/METHOD.md. Pathway names, ids and BRITE domains come from the raw
KEGG graph written by dpfa.subsystem_matrix.

Reactions without a KEGG map are NOT left pathway-less (2026-09-30, so they are easy to track):
  status "unresolved" (metabolic, but neither KEGG nor the imputation places them)
      -> pathway "Unannotated reactions"          (id NP_UNANNOTATED)
  status "excluded"   (transport / exchange / boundary EX_,DM_,SK_ / structural transport / biomass)
      -> pathway "Transport and exchange"          (id NP_TRANSPORT_EXCHANGE)
Both sit in the domain "Not a KEGG pathway". Every model reaction therefore has >= 1 pathway.

Output (read by utils.pathway_database.PathwayDatabase via paths.pathway_database):
  data/subsystem_graphs/iJO1366_kegg/{nodes,edges}.csv
      reaction / pathway / domain nodes, PART_OF and PART_OF_DOMAIN edges (same schema as the
      subsystem graph).
  data/subsystem_graphs/iJO1366_kegg/kegg_pathways/{nodes,edges}.csv
      the same membership with kegg_pathway-typed nodes, so n_r / is_shared / culprit M(r)
      (rdpfa.quality_metrics, rdpfa.culprit_reactions) count exactly the pathways being ranked.

Run from the repository root:
    python scripts/build_kegg_pathway_graph.py
"""

import os
import re
import sys

import pandas as pd

sys.path.insert(0, os.getcwd())
from dpfa.subsystem_matrix.domain import load_kegg_domains  # noqa: E402

RAW_KEGG_DIR = 'data/subsystem_graphs/iJO1366/kegg_pathways/generated'
IMPUTED_LONG = 'data/subsystem_graphs/iJO1366_kegg/membership/kegg_membership_imputed_long.csv'
IMPUTATION = 'data/subsystem_graphs/iJO1366_kegg/membership/kegg_membership_imputation.csv'
# status of a reaction without any KEGG map -> (pathway id, pathway name)
NO_MAP_PATHWAYS = {'unresolved': ('NP_UNANNOTATED', 'Unannotated reactions'),
                   'excluded': ('NP_TRANSPORT_EXCHANGE', 'Transport and exchange')}
NO_MAP_DOMAIN = 'Not a KEGG pathway'
BR08901 = 'DPFA/subsystem_matrix/br08901.json'
OUT_DIR = 'data/subsystem_graphs/iJO1366_kegg'


def domain_id(name: str) -> str:
    return 'D_' + re.sub(r'[^A-Z0-9]+', '_', name.upper()).strip('_')


def main():
    raw_nodes = pd.read_csv(os.path.join(RAW_KEGG_DIR, 'nodes.csv'), dtype=str).fillna('')
    reactions = raw_nodes[raw_nodes.type == 'reaction'][['id', 'type', 'name', 'domain']]
    kp = raw_nodes[raw_nodes.type == 'kegg_pathway'][['id', 'name', 'domain']]
    id_by_name = dict(zip(kp.name, kp.id))

    long = pd.read_csv(IMPUTED_LONG, dtype=str)
    unknown_rxn = sorted(set(long.reaction_id) - set(reactions.id))
    assert not unknown_rxn, f'imputed reactions missing from model: {unknown_rxn[:10]}'
    if 'map_id' in long.columns:
        # Pathways are identified by KEGG map number (KP_<number>, same id scheme as the raw graph).
        # The EC / gene tiers can reach maps that no reaction reaches by KEGG reaction id, so they are
        # absent from the raw graph (e.g. map00190 Oxidative phosphorylation): add them here, name from
        # the membership table, BRITE domain from br08901 (same source dpfa.subsystem_matrix uses).
        long['target'] = 'KP_' + long.map_id.str.replace('map', '', regex=False)
        new = long[~long.target.isin(kp.id)][['target', 'pathway']].drop_duplicates('target')
        if len(new):
            kegg_domains = load_kegg_domains(BR08901)
            new_nodes = pd.DataFrame({'id': new.target, 'name': new.pathway,
                                      'domain': [kegg_domains.get(t[3:], ('', ''))[0] for t in new.target]})
            print(f'maps not in the raw KEGG graph, added: {dict(zip(new_nodes.id, new_nodes.name))}')
            kp = pd.concat([kp, new_nodes], ignore_index=True)
    else:                                                      # older tables: pathway name only
        unknown = sorted(set(long.pathway) - set(id_by_name))
        assert not unknown, f'imputed pathways missing from raw KEGG graph: {unknown}'
        long['target'] = long.pathway.map(id_by_name)
    part_of = (long.rename(columns={'reaction_id': 'source'})[['source', 'target']]
               .drop_duplicates()
               .assign(relation='PART_OF'))

    status = pd.read_csv(IMPUTATION, dtype=str).set_index('reaction_id').status
    mapped = set(part_of.source)
    extra = []
    for st, (pid, pname) in NO_MAP_PATHWAYS.items():
        rx = sorted(r for r in status.index[status == st] if r not in mapped)
        extra.append(pd.DataFrame({'source': rx, 'target': pid, 'relation': 'PART_OF'}))
        kp = pd.concat([kp, pd.DataFrame([{'id': pid, 'name': pname, 'domain': NO_MAP_DOMAIN}])], ignore_index=True)
    part_of = pd.concat([part_of] + extra, ignore_index=True)
    missing = sorted(set(reactions.id) - set(part_of.source))
    assert not missing, f'reactions without any pathway: {missing[:10]} (status not in NO_MAP_PATHWAYS?)'

    used = kp[kp.id.isin(part_of.target)]
    domains = sorted(d for d in used.domain.unique() if d)
    domain_nodes = pd.DataFrame({'id': [domain_id(d) for d in domains], 'type': 'domain',
                                 'name': domains, 'domain': ''})
    part_of_domain = pd.DataFrame({'source': used.loc[used.domain != '', 'id'],
                                   'target': used.loc[used.domain != '', 'domain'].map(domain_id),
                                   'relation': 'PART_OF_DOMAIN'})

    os.makedirs(os.path.join(OUT_DIR, 'kegg_pathways'), exist_ok=True)
    pd.concat([reactions, used.assign(type='pathway')[['id', 'type', 'name', 'domain']], domain_nodes]) \
        .to_csv(os.path.join(OUT_DIR, 'nodes.csv'), index=False)
    pd.concat([part_of, part_of_domain]).to_csv(os.path.join(OUT_DIR, 'edges.csv'), index=False)

    pd.concat([reactions, used.assign(type='kegg_pathway')[['id', 'type', 'name', 'domain']]]) \
        .to_csv(os.path.join(OUT_DIR, 'kegg_pathways', 'nodes.csv'), index=False)
    part_of.to_csv(os.path.join(OUT_DIR, 'kegg_pathways', 'edges.csv'), index=False)

    k = part_of.groupby('source').size()
    n_no_map = {pname: int((part_of.target == pid).sum()) for pid, pname in NO_MAP_PATHWAYS.values()}
    print(f'{OUT_DIR}: {len(reactions)} reactions, {len(used)} pathways ({len(used) - len(n_no_map)} KEGG maps + '
          f'{n_no_map}), {len(domains)} domains; k_r>1 for {(k > 1).sum()} reactions')


if __name__ == '__main__':
    main()
