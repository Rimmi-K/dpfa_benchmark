# currency_exclusion.R
#
# Общая утилита для исключения currency-метаболитов (редокс-кофакторов,
# энергетических нуклеотидов, ацил-переносящих интермедиатов, хинонов
# дыхательной цепи и неорганических малых молекул) из библиотек путей
# перед enrichment/агрегационным анализом.
#
# Используется единообразно в E. coli (QEA/globaltest) и T2D (ORA)
# пайплайнах, чтобы гарантировать тот же критерий исключения, что уже
# определён для mc-DPFA (Section 2.2.3 статьи) — без этого крупные и
# средние подсистемы систематически "выигрывают" за счёт диффузного,
# не специфичного для пути кофакторного сигнала (см. диагностику на
# Glyoxylate Metabolism в E. coli случае: 100% измеренных "hits" для
# этого пути были кофакторами, а не специфичными метаболитами шунта).

exclude_currency <- function(custom_lib, currency_list) {
  cleaned <- lapply(custom_lib, function(mets) setdiff(mets, currency_list))
  n_removed <- sum(lengths(custom_lib)) - sum(lengths(cleaned))
  n_total   <- sum(lengths(custom_lib))
  message(sprintf(
    "Currency-метаболиты убраны из библиотеки: %d из %d вхождений (%d путей)",
    n_removed, n_total, length(custom_lib)
  ))
  cleaned
}

# ─────────────────────────────────────────────────────────────────────────
# E. coli (iJO1366-конвенция имён) — ПРОВЕРЕНО напрямую на реальном
# ecoli_custom_lib.rds (grep по паттернам NAD/ATP/CoA/phosphate/quinone
# и т.д. в 1145 уникальных именах метаболитов библиотеки).
# ─────────────────────────────────────────────────────────────────────────
CURRENCY_METABOLITES_ECOLI <- c(
  # редокс-кофакторы (окисленная + восстановленная форма — исключать
  # только одну форму пары бессмысленно). FAD/FMN добавлены во второй
  # итерации: изначально пропущены, что давало "Inorganic Ion Transport
  # and Metabolism" ложно высокий скор за счёт FAD, а не иона/переносчика.
  "NAD(+)", "NADH", "NADP(+)", "NADPH", "FAD", "FADH2", "FMN", "FMNH2",

  # энергетические валютные метаболиты
  "ATP", "ADP", "AMP",

  # ацил-переносящие интермедиаты: свободный CoA + короткоцепочечные
  # (C2-C4) ацил-CoA; длинноцепочечные ацил-CoA (напр. hexadecanoyl-CoA)
  # НЕ исключаются — они специфичны для метаболизма жирных кислот
  "CoA", "acetyl-CoA", "succinyl-CoA", "malonyl-CoA",
  "propanoyl-CoA", "butanoyl-CoA", "acetoacetyl-CoA",

  # хиноны дыхательной цепи
  "ubiquinone-8", "ubiquinol-8", "Menaquinol 8",
  "2-demethylmenaquinone-8", "2-demethylmenaquinol-8",

  # неорганические ионы и малые молекулы (H2O, CO2, H+, HPO4^2-, PPi);
  # "phosphate"/"diphosphate" здесь — bare-формы (неорганический Pi/PPi),
  # НЕ строки вида "D-glucose 6-phosphate", которые остаются в библиотеке
  "H2O", "CO2", "H(+)", "phosphate", "diphosphate"
)

# ─────────────────────────────────────────────────────────────────────────
# Структурно-логистические категории (не "путь" в биохимическом смысле —
# агрегаты общего пула аминокислот/нуклеотидов под разными функциональными
# ярлыками транспорта/обмена/биомассы). Исключаются ЦЕЛИКОМ из PAGE-анализа
# (на уровне категории, а не отдельных членов, в отличие от currency).
#
# Обоснование: L-glutamate/L-alanine/glycine одновременно входят в
# Extracellular exchange, Transport Inner/Outer Membrane, Biomass and
# maintenance functions, Cell Envelope Biosynthesis, tRNA Charging —
# это не независимые биологические пути, а разные срезы одного и того же
# широко распределённого по сети пула, который меняется при любой смене
# условия роста независимо от специфической биохимии.
exclude_structural_categories <- function(custom_lib, exclude_names) {
  before <- length(custom_lib)
  cleaned <- custom_lib[!(names(custom_lib) %in% exclude_names)]
  message(sprintf("Структурных категорий убрано: %d из %d путей",
                   before - length(cleaned), before))
  cleaned
}

STRUCTURAL_CATEGORIES_ECOLI <- c(
  # точно не путь по определению
  "Extracellular exchange",
  "Transport, Inner Membrane",
  "Transport, Outer Membrane",
  "Transport, Outer Membrane Porin",
  "Biomass and maintenance functions",
  "Intracellular demand",
  "Unassigned",
  # спорные, но по решению — тоже исключаем: широкие/гетерогенные
  # конгломераты без единой специфичной биохимии
  "Cell Envelope Biosynthesis",
  "Cofactor and Prosthetic Group Biosynthesis",
  "Nucleotide Salvage Pathway",
  "tRNA Charging",
  "Inorganic Ion Transport and Metabolism"
)

#
# !!! ЧЕРНОВИК — НЕ ПРОВАЛИДИРОВАНО на реальной humangem_custom_lib.rds !!!
#
# Конвенция именования в humanGEM почти наверняка отличается от iJO1366
# (например, "NAD+" без скобок вместо "NAD(+)"; возможны компартмент-
# специфичные суффиксы вида "[c]"/"[m]", если консолидация по компартментам
# для целей построения библиотеки путей ещё не выполнена). Перед
# использованием нужно повторить тот же диагностический шаг, что и для
# E. coli: выгрузить humangem_custom_lib.rds, найти реальные строки по
# паттернам "NAD", "ATP", "CoA", "phosphate", "quinone" и т.д., и обновить
# список ниже под фактическую конвенцию.
# ─────────────────────────────────────────────────────────────────────────
CURRENCY_METABOLITES_HUMANGEM <- c(
  "NAD+", "NADH", "NADP+", "NADPH",
  "ATP", "ADP", "AMP",
  "CoA", "acetyl-CoA", "succinyl-CoA", "malonyl-CoA",
  "propanoyl-CoA", "butanoyl-CoA", "acetoacetyl-CoA",
  "ubiquinone", "ubiquinol",
  "H2O", "CO2", "H+", "Pi", "PPi", "HCO3-"
  # TODO: сверить с реальными именами; возможно понадобятся компартмент-
  # специфичные варианты (напр. "ATP[c]", "ATP[m]") или другие синонимы
  # ("orthophosphate" вместо "Pi" и т.п.)
)
