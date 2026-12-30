import json
import yaml
import pandas as pd
from collections import defaultdict

# ── iJO1366 (JSON) ────────────────────────────────────────────────────────────
with open("data/iJO1366.json") as f:
    ecoli = json.load(f)

met_sub_ecoli = defaultdict(set)
for rxn in ecoli["reactions"]:
    subsystem = rxn.get("subsystem", "")
    if not subsystem:
        continue
    for met_id in rxn["metabolites"]:
        met_sub_ecoli[met_id].add(subsystem)

df_ecoli = pd.DataFrame([
    {"metabolite": met, "subsystems": ";".join(sorted(subs))}
    for met, subs in sorted(met_sub_ecoli.items())
])
df_ecoli.to_csv("data/enrichment_libs/iJO1366_metabolite_subsystems.csv", index=False)
print(f"iJO1366: {len(df_ecoli)} metabolites, "
      f"{df_ecoli['subsystems'].str.split(';').explode().nunique()} unique subsystems")

# ── Human-GEM (YAML) ──────────────────────────────────────────────────────────
# The file uses !!omap tags; load with yaml.full_load which handles them as lists
# of single-key dicts. Convert each reaction (list of {key: val}) to a plain dict.
def omap_to_dict(omap):
    if isinstance(omap, list):
        d = {}
        for item in omap:
            if isinstance(item, dict):
                d.update(item)
        return d
    return omap

with open("data/Human-GEM.yml") as f:
    gem_raw = yaml.full_load(f)

# full_load converts !!omap to list of (key, value) tuples
gem = dict(gem_raw)

met_sub_human = defaultdict(set)
for rxn_tuples in gem["reactions"]:
    rxn = dict(rxn_tuples)          # list of tuples → dict
    subsystem = rxn.get("subsystem", "")
    if not subsystem:
        continue
    mets = rxn.get("metabolites", [])
    for met_id, _ in mets:          # mets is also list of (id, coeff) tuples
        met_sub_human[met_id].add(subsystem)

df_human = pd.DataFrame([
    {"metabolite": met, "subsystems": ";".join(sorted(subs))}
    for met, subs in sorted(met_sub_human.items())
])
df_human.to_csv("data/enrichment_libs/HumanGEM_metabolite_subsystems.csv", index=False)
print(f"Human-GEM: {len(df_human)} metabolites, "
      f"{df_human['subsystems'].str.split(';').explode().nunique()} unique subsystems")

print("\nSample iJO1366:")
print(df_ecoli.head(5).to_string(index=False))
print("\nSample Human-GEM:")
print(df_human.head(5).to_string(index=False))
