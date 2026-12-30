# currency_exclusion.R
#
# Apply the mc-DPFA currency filter before E. coli QEA and T2D ORA.
# Shared cofactors can dominate enrichment in large subsystems.

exclude_currency <- function(custom_lib, currency_list) {
  cleaned <- lapply(custom_lib, function(mets) setdiff(mets, currency_list))
  n_removed <- sum(lengths(custom_lib)) - sum(lengths(cleaned))
  n_total   <- sum(lengths(custom_lib))
  message(sprintf(
    "Removed %d currency entries out of %d total entries across %d pathways",
    n_removed, n_total, length(custom_lib)
  ))
  cleaned
}

# ─────────────────────────────────────────────────────────────────────────
# Names checked against the 1,145 unique entries in ecoli_custom_lib.rds.
# ─────────────────────────────────────────────────────────────────────────
CURRENCY_METABOLITES_ECOLI <- c(
  # Remove both forms of redox pairs, including FAD and FMN.
  "NAD(+)", "NADH", "NADP(+)", "NADPH", "FAD", "FADH2", "FMN", "FMNH2",

  # Energy carriers
  "ATP", "ADP", "AMP",

  # Retain long-chain acyl-CoAs specific to fatty acid metabolism.
  "CoA", "acetyl-CoA", "succinyl-CoA", "malonyl-CoA",
  "propanoyl-CoA", "butanoyl-CoA", "acetoacetyl-CoA",

  # Respiratory quinones
  "ubiquinone-8", "ubiquinol-8", "Menaquinol 8",
  "2-demethylmenaquinone-8", "2-demethylmenaquinol-8",

  # Exact names remove inorganic phosphate and spare phosphorylated sugars.
  "H2O", "CO2", "H(+)", "phosphate", "diphosphate"
)

# ─────────────────────────────────────────────────────────────────────────
# PAGE excludes whole structural categories that reuse the same amino acid
# and nucleotide pools across transport, exchange and biomass processes.
exclude_structural_categories <- function(custom_lib, exclude_names) {
  before <- length(custom_lib)
  cleaned <- custom_lib[!(names(custom_lib) %in% exclude_names)]
  message(sprintf("Removed %d structural categories out of %d pathways",
                   before - length(cleaned), before))
  cleaned
}

STRUCTURAL_CATEGORIES_ECOLI <- c(
  # Transport, exchange and biomass categories
  "Extracellular exchange",
  "Transport, Inner Membrane",
  "Transport, Outer Membrane",
  "Transport, Outer Membrane Porin",
  "Biomass and maintenance functions",
  "Intracellular demand",
  "Unassigned",
  # Broad categories spanning several biochemical processes
  "Cell Envelope Biosynthesis",
  "Cofactor and Prosthetic Group Biosynthesis",
  "Nucleotide Salvage Pathway",
  "tRNA Charging",
  "Inorganic Ion Transport and Metabolism"
)

#
# Draft. Validate against HumanGEM names before use. Check NAD, ATP, CoA,
# phosphate and quinone entries for synonyms and compartment suffixes.
# ─────────────────────────────────────────────────────────────────────────
CURRENCY_METABOLITES_HUMANGEM <- c(
  "NAD+", "NADH", "NADP+", "NADPH",
  "ATP", "ADP", "AMP",
  "CoA", "acetyl-CoA", "succinyl-CoA", "malonyl-CoA",
  "propanoyl-CoA", "butanoyl-CoA", "acetoacetyl-CoA",
  "ubiquinone", "ubiquinol",
  "H2O", "CO2", "H+", "Pi", "PPi", "HCO3-"
  # Check variants such as ATP[c], ATP[m] and orthophosphate.
)
