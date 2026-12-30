"""Semantic check of the KEGG imputation: predicted KEGG pathway vs the model's own subsystem, for
every reaction assigned by an imputation tier (status in IMPUTED_STATUSES: "ec", "gene"; earlier
metabolite-overlap version: "imputed") in
data/subsystem_graphs/iJO1366_kegg/membership/kegg_membership_imputation.csv
(written by scripts/impute_kegg_membership.py).

Output (data/subsystem_graphs/iJO1366_kegg/membership/validation/):
    imputed_vs_subsystem.csv   one row per (reaction, predicted pathway): reaction_id, predicted_pathway,
                               model_subsystem (the two compared columns), tier (ec / gene),
                               reaction_name, agreement
    pair_summary.csv           one row per (model_subsystem, predicted_pathway): n reactions, agreement,
                               example reactions
    summary.txt                share of rows / reactions per agreement grade

Agreement grade of a (subsystem, predicted pathway) pair -- a manual reading written down in GRADES
below (judged on the reactions behind each pair, e.g. with this script's pair_summary.csv):
    consistent    the KEGG pathway describes the same biology as the subsystem (or lies within an
                  umbrella subsystem such as Alternate Carbon / Cofactor Biosynthesis / Cell Envelope)
    related       neighbouring process that shares enzymes or intermediates (e.g. TCA -> Other carbon
                  fixation, which reuses TCA enzymes; PPP -> Calvin cycle)
    inconsistent  different biology, a pathway E. coli does not have (streptomycin, carbapenem, plant
                  secondary metabolites, ...), or an obvious tie through a common metabolite
A pair not listed in GRADES is reported as "ungraded" (e.g. after the graph is rebuilt with new
pairs) -- add it here rather than guessing. A reaction's grade = best grade among its pathways
(reaction_best) and worst (reaction_worst).

Run from the repository root:
    python scripts/validate_imputed_kegg.py
"""

import os

import pandas as pd

MEMBERSHIP = "data/subsystem_graphs/iJO1366_kegg/membership/kegg_membership_imputation.csv"
OUT = "data/subsystem_graphs/iJO1366_kegg/membership/validation"
IMPUTED_STATUSES = ("ec", "gene", "imputed")
C, R, I = "consistent", "related", "inconsistent"

GRADES = {   # graded 2026-10-01 for the EC / gene tiers of scripts/impute_kegg_membership.py
    "Alanine and Aspartate Metabolism": {"D-Amino acid metabolism": C},
    "Alternate Carbon Metabolism": {
        "Phenylalanine metabolism": C, "Starch and sucrose metabolism": C,
        "Glyoxylate and dicarboxylate metabolism": C, "Galactose metabolism": C,
        "Inositol phosphate metabolism": C, "Propanoate metabolism": C,
        "Valine, leucine and isoleucine degradation": C,
        "Pentose phosphate pathway": R, "Benzoate degradation": R, "Dioxin degradation": R,
        "Xylene degradation": R, "Other carbon fixation pathways": R, "Purine metabolism": R,
        "Caprolactam degradation": I},
    "Cell Envelope Biosynthesis": {
        "Fatty acid biosynthesis": C, "Biosynthesis of various nucleotide sugars": C,
        "Peptidoglycan biosynthesis": C,
        "Biotin metabolism": R, "Fatty acid degradation": R, "Fatty acid elongation": R,
        "Fructose and mannose metabolism": R},
    "Citric Acid Cycle": {
        "Citrate cycle (TCA cycle)": C, "Pyruvate metabolism": R, "Butanoate metabolism": R,
        "Other carbon fixation pathways": R, "Oxidative phosphorylation": R},
    "Cofactor and Prosthetic Group Biosynthesis": {
        "Folate biosynthesis": C, "Biotin metabolism": C, "Nicotinate and nicotinamide metabolism": C,
        "Terpenoid backbone biosynthesis": C, "Lipoic acid metabolism": C, "Porphyrin metabolism": C,
        "Pantothenate and CoA biosynthesis": C, "Thiamine metabolism": C, "Vitamin B6 metabolism": C,
        "Purine metabolism": R, "Alanine, aspartate and glutamate metabolism": R, "Fatty acid biosynthesis": R},
    "Cysteine Metabolism": {
        "Sulfur metabolism": C, "Cysteine and methionine metabolism": C,
        "Monobactam biosynthesis": I, "Purine metabolism": I},
    "Glycerophospholipid Metabolism": {
        "Glycerophospholipid metabolism": C, "Glycerolipid metabolism": R,
        "Glycine, serine and threonine metabolism": R, "Fatty acid degradation": I},
    "Glycolysis/Gluconeogenesis": {        # iJO1366 files PDH and glycogen phosphorylase here
        "Glycolysis / Gluconeogenesis": C, "Pyruvate metabolism": C, "Starch and sucrose metabolism": C,
        "Citrate cycle (TCA cycle)": R, "Glycine, serine and threonine metabolism": R, "Lipoic acid metabolism": R},
    "Histidine Metabolism": {"Histidine metabolism": C},
    "Lipopolysaccharide Biosynthesis / Recycling": {
        "Lipopolysaccharide biosynthesis": C, "Biosynthesis of various nucleotide sugars": C},  # KDO, ADP-heptose
    "Membrane Lipid Metabolism": {"Fatty acid degradation": C, "Fatty acid biosynthesis": R},
    "Methionine Metabolism": {"Cysteine and methionine metabolism": C, "One carbon pool by folate": R},
    "Murein Biosynthesis": {"Peptidoglycan biosynthesis": C},
    "Murein Recycling": {"Amino sugar and nucleotide sugar metabolism": C},
    "Nitrogen Metabolism": {"Nitrogen metabolism": C},
    "Nucleotide Salvage Pathway": {"Purine metabolism": C, "Pyrimidine metabolism": C},
    "Oxidative Phosphorylation": {      # iJO1366 puts the respiratory dehydrogenases / reductases here
        "Oxidative phosphorylation": C, "Nitrogen metabolism": C, "Citrate cycle (TCA cycle)": C,
        "Glycerophospholipid metabolism": R, "Glyoxylate and dicarboxylate metabolism": R,
        "Pyruvate metabolism": R, "Sulfur metabolism": R, "Butanoate metabolism": R,
        "Other carbon fixation pathways": R, "Pentose phosphate pathway": R,
        "Methane metabolism": I},
    "Pentose Phosphate Pathway": {"Pentose phosphate pathway": C, "Carbon fixation by Calvin cycle": R},
    "Purine and Pyrimidine Biosynthesis": {"Pyrimidine metabolism": C},
    "Pyruvate Metabolism": {
        "Pyruvate metabolism": C, "Butanoate metabolism": R, "Citrate cycle (TCA cycle)": R,
        "Glycolysis / Gluconeogenesis": R, "Other carbon fixation pathways": R},
    "Threonine and Lysine Metabolism": {"Monobactam biosynthesis": I},
    "Valine, Leucine, and Isoleucine Metabolism": {"Valine, leucine and isoleucine biosynthesis": C},
    "tRNA Charging": {"Aminoacyl-tRNA biosynthesis": C},
}
ORDER = {C: 0, R: 1, I: 2, "ungraded": 3}


def main():
    os.makedirs(OUT, exist_ok=True)
    m = pd.read_csv(MEMBERSHIP)
    imp = m[m.status.isin(IMPUTED_STATUSES)]
    rows = (imp.assign(predicted_pathway=imp.kegg_maps.str.split("; "))
            .explode("predicted_pathway")
            .rename(columns={"subsystem": "model_subsystem", "status": "tier"}))
    rows["agreement"] = [GRADES.get(s, {}).get(p, "ungraded") for s, p in zip(rows.model_subsystem, rows.predicted_pathway)]
    rows = rows[["reaction_id", "predicted_pathway", "model_subsystem", "tier", "reaction_name", "agreement"]]
    rows.to_csv(f"{OUT}/imputed_vs_subsystem.csv", index=False)

    pairs = (rows.groupby(["model_subsystem", "predicted_pathway", "agreement"])
             .agg(n_reactions=("reaction_id", "size"),
                  examples=("reaction_id", lambda s: ", ".join(s.head(6))))
             .reset_index().sort_values(["model_subsystem", "n_reactions"], ascending=[True, False]))
    pairs.to_csv(f"{OUT}/pair_summary.csv", index=False)

    rk = rows.assign(o=rows.agreement.map(ORDER)).groupby("reaction_id").o
    inv = {v: k for k, v in ORDER.items()}
    best, worst = rk.min().map(inv), rk.max().map(inv)
    lines = [
        f"imputed reactions: {rows.reaction_id.nunique()}; reaction x pathway rows: {len(rows)}; "
        f"distinct (subsystem, pathway) pairs: {len(pairs)}",
        "rows by agreement:\n" + rows.agreement.value_counts().reindex(list(ORDER)).fillna(0).astype(int).to_string(),
        "rows by tier x agreement:\n" + pd.crosstab(rows.tier, rows.agreement).to_string(),
        "reactions, best grade among their pathways:\n" + best.value_counts().reindex(list(ORDER)).fillna(0).astype(int).to_string(),
        "reactions, worst grade among their pathways:\n" + worst.value_counts().reindex(list(ORDER)).fillna(0).astype(int).to_string(),
        "reactions with an inconsistent pathway, by subsystem:\n"
        + rows[rows.agreement == I].groupby("model_subsystem").reaction_id.nunique().sort_values(ascending=False).to_string(),
    ]
    ung = pairs[pairs.agreement == "ungraded"]
    if len(ung):
        lines.append("UNGRADED pairs (add to GRADES):\n" + ung.to_string(index=False))
    open(f"{OUT}/summary.txt", "w").write("\n\n".join(lines) + "\n")
    print("\n\n".join(lines))


if __name__ == "__main__":
    main()
