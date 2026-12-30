# Build MetaboAnalystR libraries using canonical MetaNetX common names.
# E. coli → data/enrichment_libs/ecoli_custom_lib.rds + data/enrichment_libs/chebi2name.rds
# Human   → data/enrichment_libs/human_custom_lib.rds

XREF_FILE <- "data/metanetx/chem_xref_annotated.tsv"

# Filter the 914 MB file with grep before loading it into R.
message("Loading mappings from MetaNetX chem_xref_annotated ...")

bigg_lines <- system(paste0("grep '^bigg\\.metabolite:' ", XREF_FILE), intern = TRUE)
bigg_df <- read.table(
  text = bigg_lines, sep = "\t", header = FALSE,
  col.names = c("xref", "mnx_id", "xref_desc", "common_name", "reference"),
  stringsAsFactors = FALSE, quote = "", comment.char = ""
)
bigg_df$bigg_id <- sub("^bigg\\.metabolite:", "", bigg_df$xref)
bigg_df <- bigg_df[nchar(trimws(bigg_df$common_name)) > 0, ]
bigg_df <- bigg_df[!duplicated(bigg_df$bigg_id), ]
bigg2name <- setNames(trimws(bigg_df$common_name), bigg_df$bigg_id)
message(sprintf("  BiGG → common_name: %d entries", length(bigg2name)))

# Ecoli_prepare_qea_input.R also uses the ChEBI mapping.
chebi_lines <- system(paste0("grep '^CHEBI:' ", XREF_FILE), intern = TRUE)
chebi_df <- read.table(
  text = chebi_lines, sep = "\t", header = FALSE,
  col.names = c("xref", "mnx_id", "xref_desc", "common_name", "reference"),
  stringsAsFactors = FALSE, quote = "", comment.char = ""
)
chebi_df <- chebi_df[nchar(trimws(chebi_df$common_name)) > 0, ]
chebi_df <- chebi_df[!duplicated(chebi_df$xref), ]
chebi2name <- setNames(trimws(chebi_df$common_name), chebi_df$xref)
message(sprintf("  ChEBI → common_name: %d entries", length(chebi2name)))

saveRDS(chebi2name, "data/enrichment_libs/chebi2name.rds")
message("  Saved: data/enrichment_libs/chebi2name.rds\n")

# === E. coli — iJO1366 ===
message("=== E. coli (iJO1366) ===")

ijo <- read.csv("data/enrichment_libs/iJO1366_metabolite_subsystems.csv", stringsAsFactors = FALSE)
ijo$bigg_base <- sub("_[cepmlnrx]$", "", ijo$metabolite)
ijo$cmpd_name <- bigg2name[ijo$bigg_base]

n_matched <- sum(!is.na(ijo$cmpd_name))
message(sprintf("  Metabolites: %d | named: %d (%.0f%%)",
                nrow(ijo), n_matched, 100 * n_matched / nrow(ijo)))

# Expand semicolon-separated subsystems into individual rows.
ijo_long <- do.call(rbind, lapply(seq_len(nrow(ijo)), function(i) {
  subs <- trimws(unlist(strsplit(ijo$subsystems[i], ";")))
  data.frame(cmpd_name = ijo$cmpd_name[i], subsystem = subs, stringsAsFactors = FALSE)
}))
ijo_long <- ijo_long[!is.na(ijo_long$cmpd_name) & nchar(ijo_long$cmpd_name) > 0, ]

ecoli_custom_lib <- lapply(split(ijo_long$cmpd_name, ijo_long$subsystem), unique)
ecoli_custom_lib <- ecoli_custom_lib[lengths(ecoli_custom_lib) >= 2]

# Keep the BiGG name and add the ChEBI alias to the same subsystems.
chebi_to_bigg_aliases <- list(
  "5-methyltetrahydrofolic acid"     = "(6S)-5-methyl-5,6,7,8-tetrahydrofolate",
  "1-(5-phospho-beta-D-ribosyl)-ATP" = "1-(5-Phosphoribosyl)-ATP"
)
for (chebi_nm in names(chebi_to_bigg_aliases)) {
  bigg_nm <- chebi_to_bigg_aliases[[chebi_nm]]
  for (subsys in names(ecoli_custom_lib)) {
    if (bigg_nm %in% ecoli_custom_lib[[subsys]])
      ecoli_custom_lib[[subsys]] <- unique(c(ecoli_custom_lib[[subsys]], chebi_nm))
  }
}

# Add compounds missing from iJO1366.
manual_additions <- list(
  "Folate Metabolism"                    = c("folate", "7,8-dihydroneopterin"),
  "Arginine and Proline Metabolism"      = c("N-Acetyl-ornithine", "N-acetylputrescine"),
  "Cysteine Metabolism"                  = c("Oxiglutathione"),
  "Valine, Leucine, and Isoleucine Metabolism" = c("2-isopropylmaleate"),
  "Oxidative Phosphorylation"            = c("4-(trimethylamino)butanoate")
)
for (subsys in names(manual_additions)) {
  if (subsys %in% names(ecoli_custom_lib)) {
    ecoli_custom_lib[[subsys]] <- unique(c(ecoli_custom_lib[[subsys]],
                                           manual_additions[[subsys]]))
  } else {
    ecoli_custom_lib[[subsys]] <- manual_additions[[subsys]]
  }
}
# Skip semicarbazide, which is not a standard E. coli metabolite.

message(sprintf("  Subsystems after updates: %d", length(ecoli_custom_lib)))
saveRDS(ecoli_custom_lib, "data/enrichment_libs/ecoli_custom_lib.rds")
message("  Saved: data/enrichment_libs/ecoli_custom_lib.rds\n")

# === Human — HumanGEM ===
message("=== Human (HumanGEM) ===")

hgem <- read.csv("data/enrichment_libs/HumanGEM_metabolite_subsystems.csv", stringsAsFactors = FALSE)
hgem$mam_base <- sub("[celpmirsngx]$", "", hgem$metabolite)

# Set the HumanGEM annotation path (mam_id, name) or use S7.csv as a fallback.
MAM_NAME_FILE <- ""

if (nchar(MAM_NAME_FILE) > 0 && file.exists(MAM_NAME_FILE)) {
  message("Reading MAM compound names from the annotation file")

  annot <- read.table(MAM_NAME_FILE, sep = "\t", header = TRUE,
                      stringsAsFactors = FALSE, quote = "", comment.char = "")
  mam2name <- setNames(annot$name, annot$mam_id)
  hgem$cmpd_name <- mam2name[hgem$mam_base]

  n_matched <- sum(!is.na(hgem$cmpd_name))
  message(sprintf("  Metabolites: %d | named: %d (%.0f%%)",
                  nrow(hgem), n_matched, 100 * n_matched / nrow(hgem)))

  hgem_long <- do.call(rbind, lapply(seq_len(nrow(hgem)), function(i) {
    subs <- trimws(unlist(strsplit(hgem$subsystems[i], ";")))
    data.frame(cmpd_name = hgem$cmpd_name[i], subsystem = subs, stringsAsFactors = FALSE)
  }))
  hgem_long <- hgem_long[!is.na(hgem_long$cmpd_name) & nchar(hgem_long$cmpd_name) > 0, ]

  human_custom_lib <- lapply(split(hgem_long$cmpd_name, hgem_long$subsystem), unique)
  human_custom_lib <- human_custom_lib[lengths(human_custom_lib) >= 2]

} else {
  message("Reading compound names and pathway groups from S7.csv")

  s7 <- read.table(
    "data/metadata_T2D/S7.csv",
    sep = "\t", header = TRUE, stringsAsFactors = FALSE,
    quote = "", fill = TRUE, check.names = FALSE
  )

  is_met <- grepl("^[[:space:]]*[0-9]+[[:space:]]*$", s7[["No."]])
  current_group <- NA_character_
  groups <- character(nrow(s7))
  for (i in seq_len(nrow(s7))) {
    if (!is_met[i]) {
      grp <- trimws(s7[i, "No."])
      if (nchar(grp) > 0) current_group <- grp
    }
    groups[i] <- current_group
  }

  s7_mets <- s7[is_met, ]
  s7_mets$pathway_group <- groups[is_met]
  s7_mets$cmpd_name     <- trimws(s7_mets[["Compound"]])

  valid <- s7_mets[nchar(s7_mets$cmpd_name) > 0 & !is.na(s7_mets$pathway_group), ]
  human_custom_lib <- lapply(split(valid$cmpd_name, valid$pathway_group), unique)
  human_custom_lib <- human_custom_lib[lengths(human_custom_lib) >= 2]
}

message(sprintf("  Subsystems in library: %d", length(human_custom_lib)))
saveRDS(human_custom_lib, "data/enrichment_libs/human_custom_lib.rds")
message("  Saved: data/enrichment_libs/human_custom_lib.rds")
