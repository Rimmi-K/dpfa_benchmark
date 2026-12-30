# Строит кастомные библиотеки MetaboAnalystR из GEM-маппингов.
# Идентификатор: MetaNetX canonical common_name (без KEGG-моста).
# E. coli → data/enrichment_libs/ecoli_custom_lib.rds + data/enrichment_libs/chebi2name.rds
# Human   → data/enrichment_libs/human_custom_lib.rds

XREF_FILE <- "data/metanetx/chem_xref_annotated.tsv"

# Файл 914MB — фильтруем grep, не читаем целиком в R.
message("Загрузка маппингов из MetaNetX chem_xref_annotated ...")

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
message(sprintf("  BiGG → common_name: %d записей", length(bigg2name)))

# Нужен также Ecoli_prepare_qea_input.R (ChEBI из MAF → common_name).
chebi_lines <- system(paste0("grep '^CHEBI:' ", XREF_FILE), intern = TRUE)
chebi_df <- read.table(
  text = chebi_lines, sep = "\t", header = FALSE,
  col.names = c("xref", "mnx_id", "xref_desc", "common_name", "reference"),
  stringsAsFactors = FALSE, quote = "", comment.char = ""
)
chebi_df <- chebi_df[nchar(trimws(chebi_df$common_name)) > 0, ]
chebi_df <- chebi_df[!duplicated(chebi_df$xref), ]
chebi2name <- setNames(trimws(chebi_df$common_name), chebi_df$xref)
message(sprintf("  ChEBI → common_name: %d записей", length(chebi2name)))

saveRDS(chebi2name, "data/enrichment_libs/chebi2name.rds")
message("  Сохранено: data/enrichment_libs/chebi2name.rds\n")

# === E. coli — iJO1366 ===
message("=== E. coli (iJO1366) ===")

ijo <- read.csv("data/enrichment_libs/iJO1366_metabolite_subsystems.csv", stringsAsFactors = FALSE)
ijo$bigg_base <- sub("_[cepmlnrx]$", "", ijo$metabolite)
ijo$cmpd_name <- bigg2name[ijo$bigg_base]

n_matched <- sum(!is.na(ijo$cmpd_name))
message(sprintf("  Метаболитов: %d | с именем: %d (%.0f%%)",
                nrow(ijo), n_matched, 100 * n_matched / nrow(ijo)))

# Разворачиваем подсистемы (разделитель ";") в отдельные строки
ijo_long <- do.call(rbind, lapply(seq_len(nrow(ijo)), function(i) {
  subs <- trimws(unlist(strsplit(ijo$subsystems[i], ";")))
  data.frame(cmpd_name = ijo$cmpd_name[i], subsystem = subs, stringsAsFactors = FALSE)
}))
ijo_long <- ijo_long[!is.na(ijo_long$cmpd_name) & nchar(ijo_long$cmpd_name) > 0, ]

ecoli_custom_lib <- lapply(split(ijo_long$cmpd_name, ijo_long$subsystem), unique)
ecoli_custom_lib <- ecoli_custom_lib[lengths(ecoli_custom_lib) >= 2]

# --- Патч 1: алиасы для соединений с расхождением имён ChEBI vs BiGG в MetaNetX ---
# Одно и то же соединение получает разные canonical names в зависимости от xref-источника.
# Решение: добавить алиас-имя из данных как синоним в те же подсистемы, где уже есть
# каноническое BiGG-имя, не удаляя оригинал.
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

# --- Патч 2: ручное добавление соединений, отсутствующих в iJO1366 ---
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
# semicarbazide пропускаем — не является стандартным метаболитом E. coli

message(sprintf("  Подсистем в библиотеке после патчей: %d", length(ecoli_custom_lib)))
saveRDS(ecoli_custom_lib, "data/enrichment_libs/ecoli_custom_lib.rds")
message("  Сохранено: data/enrichment_libs/ecoli_custom_lib.rds\n")

# === Human — HumanGEM ===
message("=== Human (HumanGEM) ===")

hgem <- read.csv("data/enrichment_libs/HumanGEM_metabolite_subsystems.csv", stringsAsFactors = FALSE)
hgem$mam_base <- sub("[celpmirsngx]$", "", hgem$metabolite)

# Вариант A: аннотация HumanGEM (mam_id, name), например metabolites.tsv из Human1.
# Вариант B (fallback): pathway groups + compound names напрямую из S7.csv.
MAM_NAME_FILE <- ""   # ← укажи путь, когда появится аннотация HumanGEM

if (nchar(MAM_NAME_FILE) > 0 && file.exists(MAM_NAME_FILE)) {
  message("  Вариант A: MAM → compound names из файла аннотации")

  annot <- read.table(MAM_NAME_FILE, sep = "\t", header = TRUE,
                      stringsAsFactors = FALSE, quote = "", comment.char = "")
  mam2name <- setNames(annot$name, annot$mam_id)
  hgem$cmpd_name <- mam2name[hgem$mam_base]

  n_matched <- sum(!is.na(hgem$cmpd_name))
  message(sprintf("  Метаболитов: %d | с именем: %d (%.0f%%)",
                  nrow(hgem), n_matched, 100 * n_matched / nrow(hgem)))

  hgem_long <- do.call(rbind, lapply(seq_len(nrow(hgem)), function(i) {
    subs <- trimws(unlist(strsplit(hgem$subsystems[i], ";")))
    data.frame(cmpd_name = hgem$cmpd_name[i], subsystem = subs, stringsAsFactors = FALSE)
  }))
  hgem_long <- hgem_long[!is.na(hgem_long$cmpd_name) & nchar(hgem_long$cmpd_name) > 0, ]

  human_custom_lib <- lapply(split(hgem_long$cmpd_name, hgem_long$subsystem), unique)
  human_custom_lib <- human_custom_lib[lengths(human_custom_lib) >= 2]

} else {
  message("  Вариант B: compound names + pathway groups из S7.csv (MAM_NAME_FILE не указан)")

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

message(sprintf("  Подсистем в библиотеке: %d", length(human_custom_lib)))
saveRDS(human_custom_lib, "data/enrichment_libs/human_custom_lib.rds")
message("  Сохранено: data/enrichment_libs/human_custom_lib.rds")
