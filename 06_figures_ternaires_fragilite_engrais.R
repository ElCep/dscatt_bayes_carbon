#!/usr/bin/env Rscript

# Diagrammes ternaires : performance, fragilite et reconfiguration
# -----------------------------------------------------------------------------
# Ce script repart du tableau complet des simulations du reseau bayesien et
# produit trois figures ggtern :
#
#   S1. trajectoire moyenne High -> Medium -> Low -> None ;
#   S2. trajectoire des seuls contextes initialement suffisants sous High ;
#   S3. retrait simple de l'engrais versus reconfiguration des pratiques.
#
# Usage :
#   Rscript 06_figures_ternaires_fragilite_engrais.R \
#     bn_resultats_11_facteurs.csv \
#     resultats_ternaires_fragilite
#
# Si le CSV n'est pas dans le repertoire courant, le script essaie aussi
# automatiquement le sous-repertoire "upload".

options(
  stringsAsFactors = FALSE,
  warn = 1
)

# =============================================================================
# 0. Arguments et dependances
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)

input_csv <- if (length(args) >= 1L) {
  args[[1L]]
} else {
  "bn_resultats_11_facteurs.csv"
}

if (!file.exists(input_csv)) {
  alternative_input <- file.path("upload", basename(input_csv))

  if (file.exists(alternative_input)) {
    input_csv <- alternative_input
  }
}

output_dir <- if (length(args) >= 2L) {
  args[[2L]]
} else {
  "resultats_ternaires_fragilite"
}

required_packages <- c(
  "dplyr",
  "ggplot2",
  "ggtern",
  "scales",
  "gridExtra"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    quietly = TRUE,
    FUN.VALUE = logical(1L)
  )
]

if (length(missing_packages) > 0L) {
  stop(
    paste0(
      "Packages R manquants : ",
      paste(missing_packages, collapse = ", "),
      ".\nInstallez-les avec :\ninstall.packages(c(",
      paste0('"', missing_packages, '"', collapse = ", "),
      "))"
    ),
    call. = FALSE
  )
}

if (!file.exists(input_csv)) {
  stop(
    paste0("Fichier introuvable : ", input_csv),
    call. = FALSE
  )
}

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Charger ggtern APRES ggplot2. Cette sequence est importante : ggtern adapte
# les geoms de ggplot2 aux trois esthetiques x, y et z.
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(scales)
  library(gridExtra)
  library(ggtern)
})

if (
  utils::packageVersion("ggplot2") >= "4.0.0" &&
    utils::packageVersion("ggtern") < "4.0.0"
) {
  stop(
    paste0(
      "Cette combinaison de versions est incompatible : ggplot2 ",
      utils::packageVersion("ggplot2"),
      " et ggtern ",
      utils::packageVersion("ggtern"),
      ".\nMettez ggtern a jour avec : install.packages('ggtern')"
    ),
    call. = FALSE
  )
}

# =============================================================================
# 1. Parametres scientifiques
# =============================================================================

# Les domaines sont definis uniquement par les SORTIES du reseau. Le niveau
# d'engrais n'est volontairement pas inclus dans leur definition afin de pouvoir
# comparer High, Medium, Low et None sans circularite.
central_thresholds <- c(
  stability = 0.50,
  losses = 0.25,
  biomass = 0.50,
  nutrients = 0.50
)

stringent_thresholds <- c(
  stability = 0.55,
  losses = 0.20,
  biomass = 0.60,
  nutrients = 0.60
)

fertilizer_levels <- c(
  "High",
  "Medium",
  "Low",
  "None"
)

input_nodes <- c(
  "Culture_annuelle",
  "Culture_associée",
  "engrais_mineraux",
  "Depenses_annuelles",
  "Culture_précédente",
  "Densite_arbre",
  "embouche_bovine",
  "Residus_culture",
  "Frequence_parcage_n",
  "Taille_troupeau_parc",
  "Type_sol"
)

# Ces cinq facteurs constituent le bundle de pratiques compare dans la figure 3.
# Tous les autres facteurs restent des contextes residuels.
bundle_variables <- c(
  "Frequence_parcage_n",
  "Taille_troupeau_parc",
  "Residus_culture",
  "Culture_annuelle",
  "Culture_associée"
)

set.seed(42)
maximum_background_points <- 5000L

# =============================================================================
# 2. Lecture et validation des donnees
# =============================================================================

resultat <- utils::read.csv(
  input_csv,
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  fileEncoding = "UTF-8"
)

# Variantes sans accents parfois creees lors d'un import de CSV.
if (
  !"Culture_associée" %in% names(resultat) &&
    "Culture_associee" %in% names(resultat)
) {
  names(resultat)[names(resultat) == "Culture_associee"] <-
    "Culture_associée"
}

if (
  !"Culture_précédente" %in% names(resultat) &&
    "Culture_precedente" %in% names(resultat)
) {
  names(resultat)[names(resultat) == "Culture_precedente"] <-
    "Culture_précédente"
}

required_columns <- c(
  input_nodes,
  "entree",
  "stable",
  "sortie",
  "production_biomasse__elevee",
  "production_biomasse__moyenne",
  "nutriments_disponibles__moyenne",
  "nutriments_disponibles__elevee"
)

missing_columns <- setdiff(
  required_columns,
  names(resultat)
)

if (length(missing_columns) > 0L) {
  stop(
    paste0(
      "Colonnes absentes du CSV : ",
      paste(missing_columns, collapse = ", ")
    ),
    call. = FALSE
  )
}

normalize_fertilizer <- function(x) {
  x_normalized <- tolower(trimws(as.character(x)))

  dplyr::case_when(
    x_normalized %in% c("fort", "forte", "high") ~ "High",
    x_normalized %in% c("moyen", "moyenne", "medium") ~ "Medium",
    x_normalized %in% c("faible", "low") ~ "Low",
    x_normalized %in% c(
      "nul",
      "nulle",
      "none",
      "no fertilizer"
    ) ~ "None",
    TRUE ~ NA_character_
  )
}

resultat <- resultat |>
  dplyr::mutate(
    fertilizer = normalize_fertilizer(engrais_mineraux)
  )

if (anyNA(resultat$fertilizer)) {
  unknown_levels <- unique(
    resultat$engrais_mineraux[is.na(resultat$fertilizer)]
  )

  stop(
    paste0(
      "Modalites d'engrais non reconnues : ",
      paste(unknown_levels, collapse = ", ")
    ),
    call. = FALSE
  )
}

missing_fertilizer_levels <- setdiff(
  fertilizer_levels,
  unique(resultat$fertilizer)
)

if (length(missing_fertilizer_levels) > 0L) {
  stop(
    paste0(
      "Les quatre niveaux d'engrais sont necessaires. Niveaux absents : ",
      paste(missing_fertilizer_levels, collapse = ", ")
    ),
    call. = FALSE
  )
}

resultat$fertilizer <- factor(
  resultat$fertilizer,
  levels = fertilizer_levels,
  ordered = TRUE
)

# Une ligne unique est necessaire pour chaque configuration complete afin de
# comparer exactement le meme contexte sous les quatre niveaux d'engrais.
duplicate_configurations <- resultat |>
  dplyr::count(
    dplyr::across(dplyr::all_of(input_nodes)),
    name = "n_repetitions"
  ) |>
  dplyr::filter(n_repetitions != 1L)

if (nrow(duplicate_configurations) > 0L) {
  stop(
    "Le CSV contient des configurations dupliquees.",
    call. = FALSE
  )
}

probability_columns <- c(
  "entree",
  "stable",
  "sortie",
  "production_biomasse__elevee",
  "production_biomasse__moyenne",
  "nutriments_disponibles__moyenne",
  "nutriments_disponibles__elevee"
)

invalid_probability <- vapply(
  resultat[probability_columns],
  function(x) {
    any(!is.finite(x)) || any(x < -1e-10 | x > 1 + 1e-10)
  },
  FUN.VALUE = logical(1L)
)

if (any(invalid_probability)) {
  stop(
    paste0(
      "Probabilites invalides dans : ",
      paste(names(invalid_probability)[invalid_probability], collapse = ", ")
    ),
    call. = FALSE
  )
}

composition_error <- abs(
  resultat$entree + resultat$stable + resultat$sortie - 1
)

if (max(composition_error) > 1e-6) {
  stop(
    paste0(
      "Les colonnes entree, stable et sortie ne somment pas a 1. ",
      "Ecart maximal : ",
      signif(max(composition_error), 4)
    ),
    call. = FALSE
  )
}

# =============================================================================
# 3. Domaines de suffisance et indicateurs
# =============================================================================

resultat_analyse <- resultat |>
  dplyr::mutate(
    p_biomasse_acceptable =
      production_biomasse__elevee +
      production_biomasse__moyenne,

    p_nutriments_suffisants =
      nutriments_disponibles__moyenne +
      nutriments_disponibles__elevee,

    central_outcome =
      stable >= central_thresholds[["stability"]] &
      sortie <= central_thresholds[["losses"]] &
      p_biomasse_acceptable >= central_thresholds[["biomass"]] &
      p_nutriments_suffisants >= central_thresholds[["nutrients"]],

    stringent_outcome =
      stable >= stringent_thresholds[["stability"]] &
      sortie <= stringent_thresholds[["losses"]] &
      p_biomasse_acceptable >= stringent_thresholds[["biomass"]] &
      p_nutriments_suffisants >= stringent_thresholds[["nutrients"]],

    # Score uniquement descriptif, utilise apres les taux central et exigeant
    # pour departager d'eventuels bundles ex aequo.
    performance_equal_weight =
      (
        stable +
        (1 - sortie) +
        p_biomasse_acceptable +
        p_nutriments_suffisants
      ) / 4
  )

if (
  any(
    resultat_analyse$p_biomasse_acceptable > 1 + 1e-8 |
      resultat_analyse$p_nutriments_suffisants > 1 + 1e-8
  )
) {
  stop(
    "Les probabilites agregees de biomasse ou de nutriments depassent 1.",
    call. = FALSE
  )
}

# Fond gris commun : un echantillon deterministe de l'espace complet des
# reponses. Il montre la forme reelle du domaine simule sans surcharger le PDF.
if (nrow(resultat_analyse) > maximum_background_points) {
  ternary_background <- resultat_analyse |>
    dplyr::slice_sample(n = maximum_background_points)
} else {
  ternary_background <- resultat_analyse
}

# Projection, dans le triangle carbone, des deux contraintes carbone du domaine
# central : stable >= 0.50 et sortie <= 0.25.
# Le domaine central complet impose AUSSI les seuils de biomasse et nutriments.
carbon_central_zone <- data.frame(
  entree = c(0.50, 0.00, 0.00, 0.25),
  stable = c(0.50, 1.00, 0.75, 0.50),
  sortie = c(0.00, 0.00, 0.25, 0.25)
)

# Cree de nouvelles coordonnees ternaires pour les etiquettes. Les deplacements
# sont effectues dans l'espace compositionnel puis renormalises a somme 1.
# Cela evite position_nudge(), qui n'est pas approuve par certaines versions de
# ggtern.
add_ternary_label_positions <- function(data) {
  required_nudges <- c(
    "nudge_entree",
    "nudge_stable",
    "nudge_sortie"
  )

  missing_nudges <- setdiff(required_nudges, names(data))

  if (length(missing_nudges) > 0L) {
    data[missing_nudges] <- 0
  }

  raw_entree <- pmax(data$entree + data$nudge_entree, 0.001)
  raw_stable <- pmax(data$stable + data$nudge_stable, 0.001)
  raw_sortie <- pmax(data$sortie + data$nudge_sortie, 0.001)
  raw_sum <- raw_entree + raw_stable + raw_sortie

  data$label_entree <- raw_entree / raw_sum
  data$label_stable <- raw_stable / raw_sum
  data$label_sortie <- raw_sortie / raw_sum

  data
}

base_ternary_plot <- function(title, subtitle) {
  ggtern() +
    geom_polygon(
      data = carbon_central_zone,
      mapping = aes(
        x = entree,
        y = sortie,
        z = stable,
        group = 1
      ),
      inherit.aes = FALSE,
      fill = "#D9F0D3",
      colour = "#238B45",
      alpha = 0.48,
      linewidth = 0.6
    ) +
    geom_point(
      data = ternary_background,
      mapping = aes(
        x = entree,
        y = sortie,
        z = stable
      ),
      inherit.aes = FALSE,
      colour = "grey45",
      alpha = 0.10,
      size = 0.45
    ) +
    # Memes reperes a 0.5 que dans le premier diagramme ternaire.
    geom_Tline(
      Tintercept = 0.5,
      colour = "grey80"
    ) +
    geom_Lline(
      Lintercept = 0.5,
      colour = "grey80"
    ) +
    geom_Rline(
      Rintercept = 0.5,
      colour = "grey80"
    ) +
    labs(
      x = "Carbon inputs",
      y = "Carbon losses",
      z = "Carbon stability",
      title = title,
      subtitle = subtitle,
      caption = paste0(
        "Green area: carbon projection of the central domain ",
        "(stability >= 0.50; losses <= 0.25). ",
        "C = rate satisfying the full carbon-biomass-nutrient domain."
      )
    ) +
    theme_bw(base_size = 11) +
    theme_showarrows() +
    theme_notitles() +
    theme_arrowshort() +
    theme(
      plot.title.position = "plot",
      plot.caption.position = "plot",
      plot.title = element_text(face = "bold", size = 12),
      plot.subtitle = element_text(size = 9.5),
      plot.caption = element_text(size = 7.5, hjust = 0),
      tern.axis.text = element_text(size = 7),
      axis.title = element_blank(),
      legend.position = "bottom",
      legend.title = element_blank(),
      panel.grid.major = element_line(
        colour = "grey88",
        linewidth = 0.35
      ),
      panel.grid.minor = element_line(
        colour = "grey93",
        linewidth = 0.25
      )
    )
}

# =============================================================================
# 4. Figure S1 : trajectoire moyenne des quatre niveaux d'engrais
# =============================================================================

fertilizer_trajectory <- resultat_analyse |>
  dplyr::group_by(fertilizer) |>
  dplyr::summarise(
    n_configurations = dplyr::n(),
    entree = mean(entree),
    stable = mean(stable),
    sortie = mean(sortie),
    central_rate = mean(central_outcome),
    stringent_rate = mean(stringent_outcome),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    trajectory_order = match(
      as.character(fertilizer),
      fertilizer_levels
    ),
    point_label = paste0(
      as.character(fertilizer),
      "\nC = ",
      scales::percent(central_rate, accuracy = 0.1)
    ),
    nudge_entree = dplyr::case_when(
      fertilizer == "High" ~ 0.060,
      fertilizer == "Medium" ~ 0.025,
      TRUE ~ 0
    ),
    nudge_stable = dplyr::case_when(
      fertilizer == "Low" ~ 0.050,
      TRUE ~ 0
    ),
    nudge_sortie = dplyr::case_when(
      fertilizer == "None" ~ 0.060,
      TRUE ~ 0
    )
  ) |>
  dplyr::arrange(trajectory_order) |>
  add_ternary_label_positions()

utils::write.csv(
  fertilizer_trajectory,
  file.path(output_dir, "01_trajectory_by_fertilizer.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

figure_1 <- base_ternary_plot(
  title = "Average soil-carbon trajectory across fertilizer levels",
  subtitle = paste0(
    "The arrow follows High -> Medium -> Low -> None; ",
    "all factorial contexts receive equal weight"
  )
) +
  geom_path(
    data = fertilizer_trajectory,
    mapping = aes(
      x = entree,
      y = sortie,
      z = stable,
      group = 1
    ),
    inherit.aes = FALSE,
    colour = "#2C3E50",
    linewidth = 1.15,
    arrow = grid::arrow(
      type = "closed",
      length = grid::unit(0.12, "inches")
    )
  ) +
  geom_point(
    data = fertilizer_trajectory,
    mapping = aes(
      x = entree,
      y = sortie,
      z = stable,
      fill = fertilizer
    ),
    inherit.aes = FALSE,
    shape = 21,
    colour = "white",
    stroke = 0.8,
    size = 4.2
  ) +
  geom_text(
    data = fertilizer_trajectory,
    mapping = aes(
      x = label_entree,
      y = label_sortie,
      z = label_stable,
      label = point_label
    ),
    inherit.aes = FALSE,
    size = 3.0,
    lineheight = 0.93,
    check_overlap = FALSE
  ) +
  scale_fill_manual(
    values = c(
      "High" = "#2166AC",
      "Medium" = "#67A9CF",
      "Low" = "#F4A582",
      "None" = "#B2182B"
    ),
    drop = FALSE
  ) +
  guides(fill = "none")

# =============================================================================
# 5. Figure S2 : fragilite des contextes initialement suffisants sous High
# =============================================================================

context_variables <- setdiff(
  input_nodes,
  "engrais_mineraux"
)

high_central_contexts <- resultat_analyse |>
  dplyr::filter(
    fertilizer == "High",
    central_outcome
  ) |>
  dplyr::select(dplyr::all_of(context_variables))

if (nrow(high_central_contexts) == 0L) {
  stop(
    "Aucun contexte n'appartient au domaine central sous High.",
    call. = FALSE
  )
}

fertilizer_shock_trajectory <- resultat_analyse |>
  dplyr::semi_join(
    high_central_contexts,
    by = context_variables
  ) |>
  dplyr::group_by(fertilizer) |>
  dplyr::summarise(
    n_initially_central_contexts = dplyr::n(),
    entree = mean(entree),
    stable = mean(stable),
    sortie = mean(sortie),
    central_rate = mean(central_outcome),
    stringent_rate = mean(stringent_outcome),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    trajectory_order = match(
      as.character(fertilizer),
      fertilizer_levels
    ),
    point_label = paste0(
      as.character(fertilizer),
      "\nC = ",
      scales::percent(central_rate, accuracy = 0.1)
    ),
    nudge_entree = dplyr::case_when(
      fertilizer == "High" ~ 0.055,
      fertilizer == "Medium" ~ 0.020,
      TRUE ~ 0
    ),
    nudge_stable = dplyr::case_when(
      fertilizer == "Low" ~ 0.050,
      TRUE ~ 0
    ),
    nudge_sortie = dplyr::case_when(
      fertilizer == "None" ~ 0.065,
      TRUE ~ 0
    )
  ) |>
  dplyr::arrange(trajectory_order) |>
  add_ternary_label_positions()

utils::write.csv(
  fertilizer_shock_trajectory,
  file.path(output_dir, "02_high_contexts_under_fertilizer_shock.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

figure_2 <- base_ternary_plot(
  title = "Fragility of configurations initially sufficient under High fertilizer",
  subtitle = paste0(
    "The same crop-livestock-tree contexts are recomputed under ",
    "Medium, Low and None"
  )
) +
  geom_path(
    data = fertilizer_shock_trajectory,
    mapping = aes(
      x = entree,
      y = sortie,
      z = stable,
      group = 1
    ),
    inherit.aes = FALSE,
    colour = "#B2182B",
    linewidth = 1.2,
    arrow = grid::arrow(
      type = "closed",
      length = grid::unit(0.12, "inches")
    )
  ) +
  geom_point(
    data = fertilizer_shock_trajectory,
    mapping = aes(
      x = entree,
      y = sortie,
      z = stable,
      fill = fertilizer
    ),
    inherit.aes = FALSE,
    shape = 21,
    colour = "white",
    stroke = 0.8,
    size = 4.2
  ) +
  geom_text(
    data = fertilizer_shock_trajectory,
    mapping = aes(
      x = label_entree,
      y = label_sortie,
      z = label_stable,
      label = point_label
    ),
    inherit.aes = FALSE,
    size = 3.0,
    lineheight = 0.93,
    check_overlap = FALSE
  ) +
  scale_fill_manual(
    values = c(
      "High" = "#2166AC",
      "Medium" = "#67A9CF",
      "Low" = "#F4A582",
      "None" = "#B2182B"
    ),
    drop = FALSE
  ) +
  guides(fill = "none")

# =============================================================================
# 6. Figure S3 : retrait simple versus reconfiguration coordonnee
# =============================================================================

bundle_summary <- resultat_analyse |>
  dplyr::group_by(
    fertilizer,
    dplyr::across(dplyr::all_of(bundle_variables))
  ) |>
  dplyr::summarise(
    n_residual_contexts = dplyr::n(),
    entree = mean(entree),
    stable = mean(stable),
    sortie = mean(sortie),
    central_rate = mean(central_outcome),
    stringent_rate = mean(stringent_outcome),
    mean_performance = mean(performance_equal_weight),
    .groups = "drop"
  )

utils::write.csv(
  bundle_summary,
  file.path(output_dir, "03_all_bundle_performances.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

choose_robust_bundle <- function(data, fertilizer_level) {
  selected <- data |>
    dplyr::filter(fertilizer == fertilizer_level) |>
    dplyr::arrange(
      dplyr::desc(stringent_rate),
      dplyr::desc(central_rate),
      dplyr::desc(mean_performance)
    ) |>
    dplyr::slice(1L)

  if (nrow(selected) != 1L) {
    stop(
      paste0(
        "Impossible de selectionner le bundle robuste pour ",
        fertilizer_level,
        "."
      ),
      call. = FALSE
    )
  }

  selected
}

# Reference orientee engrais : meilleur bundle sous High selon, dans l'ordre,
# le taux exigeant, le taux central puis la performance moyenne.
reference_high <- choose_robust_bundle(
  bundle_summary,
  "High"
)

# Alternatives reconfigurees : meilleur bundle propre a Low ou None.
redesigned_low <- choose_robust_bundle(
  bundle_summary,
  "Low"
)

redesigned_none <- choose_robust_bundle(
  bundle_summary,
  "None"
)

reference_key <- reference_high |>
  dplyr::select(dplyr::all_of(bundle_variables))

same_bundle_all_fertilizers <- bundle_summary |>
  dplyr::semi_join(
    reference_key,
    by = bundle_variables
  )

same_bundle_high <- same_bundle_all_fertilizers |>
  dplyr::filter(fertilizer == "High") |>
  dplyr::slice(1L)

same_bundle_low <- same_bundle_all_fertilizers |>
  dplyr::filter(fertilizer == "Low") |>
  dplyr::slice(1L)

same_bundle_none <- same_bundle_all_fertilizers |>
  dplyr::filter(fertilizer == "None") |>
  dplyr::slice(1L)

if (
  nrow(same_bundle_high) != 1L ||
    nrow(same_bundle_low) != 1L ||
    nrow(same_bundle_none) != 1L
) {
  stop(
    "Le bundle High de reference n'existe pas sous tous les niveaux compares.",
    call. = FALSE
  )
}

strategy_points <- dplyr::bind_rows(
  same_bundle_high |>
    dplyr::mutate(
      strategy_id = "high_reference",
      strategy_label = "High reference",
      point_type = "High reference",
      nudge_entree = 0.025,
      nudge_stable = 0.070,
      nudge_sortie = 0
    ),
  same_bundle_low |>
    dplyr::mutate(
      strategy_id = "same_low",
      strategy_label = "Same bundle - Low",
      point_type = "Simple withdrawal",
      nudge_entree = 0,
      nudge_stable = 0.045,
      nudge_sortie = 0.025
    ),
  same_bundle_none |>
    dplyr::mutate(
      strategy_id = "same_none",
      strategy_label = "Same bundle - None",
      point_type = "Simple withdrawal",
      nudge_entree = 0,
      nudge_stable = 0.005,
      nudge_sortie = 0.065
    ),
  redesigned_low |>
    dplyr::mutate(
      strategy_id = "redesigned_low",
      strategy_label = "Redesigned - Low",
      point_type = "Coordinated redesign",
      nudge_entree = 0.070,
      nudge_stable = 0,
      nudge_sortie = 0
    ),
  redesigned_none |>
    dplyr::mutate(
      strategy_id = "redesigned_none",
      strategy_label = "Redesigned - None",
      point_type = "Coordinated redesign",
      nudge_entree = 0.035,
      nudge_stable = 0,
      nudge_sortie = 0.020
    )
) |>
  dplyr::mutate(
    point_label = paste0(
      strategy_label,
      "\nC = ",
      scales::percent(central_rate, accuracy = 0.1)
    )
  ) |>
  add_ternary_label_positions()

utils::write.csv(
  strategy_points,
  file.path(output_dir, "04_withdrawal_vs_redesign_points.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# Trois trajectoires : une trajectoire rouge de retrait simple et deux branches
# vertes vers les meilleurs bundles Low et None. Le point High est duplique dans
# les donnees de chemin, mais dessine une seule fois dans strategy_points.
withdrawal_path <- strategy_points |>
  dplyr::filter(
    strategy_id %in% c(
      "high_reference",
      "same_low",
      "same_none"
    )
  ) |>
  dplyr::mutate(
    path_group = "withdrawal",
    path_type = "Simple fertilizer withdrawal",
    path_order = match(
      strategy_id,
      c(
        "high_reference",
        "same_low",
        "same_none"
      )
    )
  ) |>
  dplyr::arrange(path_order)

redesign_low_path <- strategy_points |>
  dplyr::filter(
    strategy_id %in% c(
      "high_reference",
      "redesigned_low"
    )
  ) |>
  dplyr::mutate(
    path_group = "redesign_low",
    path_type = "Coordinated redesign",
    path_order = match(
      strategy_id,
      c("high_reference", "redesigned_low")
    )
  ) |>
  dplyr::arrange(path_order)

redesign_none_path <- strategy_points |>
  dplyr::filter(
    strategy_id %in% c(
      "high_reference",
      "redesigned_none"
    )
  ) |>
  dplyr::mutate(
    path_group = "redesign_none",
    path_type = "Coordinated redesign",
    path_order = match(
      strategy_id,
      c("high_reference", "redesigned_none")
    )
  ) |>
  dplyr::arrange(path_order)

strategy_paths <- dplyr::bind_rows(
  withdrawal_path,
  redesign_low_path,
  redesign_none_path
)

figure_3 <- base_ternary_plot(
  title = "Simple fertilizer withdrawal versus coordinated redesign",
  subtitle = paste0(
    "Red keeps the High-oriented bundle unchanged; ",
    "green selects robust Low- and no-fertilizer bundles"
  )
) +
  # Les points sont traces AVANT les trajectoires. Les fleches restent ainsi
  # visibles meme lorsque les configurations sont tres proches dans le triangle.
  geom_point(
    data = strategy_points,
    mapping = aes(
      x = entree,
      y = sortie,
      z = stable,
      fill = point_type
    ),
    inherit.aes = FALSE,
    shape = 21,
    colour = "white",
    stroke = 0.7,
    size = 3.8
  ) +
  geom_path(
    data = strategy_paths,
    mapping = aes(
      x = entree,
      y = sortie,
      z = stable,
      group = path_group,
      colour = path_type
    ),
    inherit.aes = FALSE,
    linewidth = 0.7,
    lineend = "round",
    linejoin = "round",
    arrow = grid::arrow(
      type = "closed",
      length = grid::unit(0.08, "inches")
    )
  ) +
  geom_text(
    data = strategy_points,
    mapping = aes(
      x = label_entree,
      y = label_sortie,
      z = label_stable,
      label = point_label
    ),
    inherit.aes = FALSE,
    size = 2.75,
    lineheight = 0.92,
    check_overlap = FALSE
  ) +
  scale_colour_manual(
    values = c(
      "Simple fertilizer withdrawal" = "#B2182B",
      "Coordinated redesign" = "#006D2C"
    ),
    breaks = c(
      "Simple fertilizer withdrawal",
      "Coordinated redesign"
    )
  ) +
  scale_fill_manual(
    values = c(
      "High reference" = "#2166AC",
      "Simple withdrawal" = "#EF8A62",
      "Coordinated redesign" = "#66BD63"
    )
  ) +
  guides(
    colour = guide_legend(
      order = 1,
      override.aes = list(linewidth = 0.9)
    ),
    fill = "none"
  )

# =============================================================================
# 7. Enregistrement des figures et tableau de synthese
# =============================================================================

save_plot <- function(plot, filename, width, height) {
  ggplot2::ggsave(
    filename = file.path(output_dir, paste0(filename, ".png")),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = 320,
    bg = "white"
  )

  ggplot2::ggsave(
    filename = file.path(output_dir, paste0(filename, ".pdf")),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    device = "pdf",
    bg = "white"
  )
}

save_plot(
  figure_1,
  "figure_S1_trajectoire_moyenne_engrais",
  width = 7.4,
  height = 6.6
)

save_plot(
  figure_2,
  "figure_S2_fragilite_contextes_high",
  width = 7.4,
  height = 6.6
)

save_plot(
  figure_3,
  "figure_S3_retrait_vs_reconfiguration",
  width = 7.8,
  height = 6.8
)

combined_figure <- gridExtra::arrangeGrob(
  figure_1,
  figure_2,
  figure_3,
  ncol = 3
)

ggplot2::ggsave(
  filename = file.path(
    output_dir,
    "figure_S1_S3_diagrammes_ternaires.png"
  ),
  plot = combined_figure,
  width = 20,
  height = 7,
  units = "in",
  dpi = 320,
  bg = "white"
)

ggplot2::ggsave(
  filename = file.path(
    output_dir,
    "figure_S1_S3_diagrammes_ternaires.pdf"
  ),
  plot = combined_figure,
  width = 20,
  height = 7,
  units = "in",
  device = "pdf",
  bg = "white"
)

analysis_summary <- data.frame(
  item = c(
    "input_csv",
    "n_simulations",
    "n_high_central_contexts",
    "central_stability_threshold",
    "central_loss_threshold",
    "central_biomass_threshold",
    "central_nutrient_threshold",
    "stringent_stability_threshold",
    "stringent_loss_threshold",
    "stringent_biomass_threshold",
    "stringent_nutrient_threshold"
  ),
  value = c(
    normalizePath(input_csv, winslash = "/", mustWork = TRUE),
    as.character(nrow(resultat_analyse)),
    as.character(nrow(high_central_contexts)),
    as.character(central_thresholds[["stability"]]),
    as.character(central_thresholds[["losses"]]),
    as.character(central_thresholds[["biomass"]]),
    as.character(central_thresholds[["nutrients"]]),
    as.character(stringent_thresholds[["stability"]]),
    as.character(stringent_thresholds[["losses"]]),
    as.character(stringent_thresholds[["biomass"]]),
    as.character(stringent_thresholds[["nutrients"]])
  ),
  stringsAsFactors = FALSE
)

utils::write.csv(
  analysis_summary,
  file.path(output_dir, "00_analysis_summary.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

message("")
message("Analyse terminee.")
message("Resultats : ", normalizePath(output_dir, winslash = "/"))
message("")
message("Figures creees :")
message("  - figure_S1_trajectoire_moyenne_engrais.png/.pdf")
message("  - figure_S2_fragilite_contextes_high.png/.pdf")
message("  - figure_S3_retrait_vs_reconfiguration.png/.pdf")
message("  - figure_S1_S3_diagrammes_ternaires.png/.pdf")
message("")
message("Les CSV sources de chaque figure sont dans le meme dossier.")
