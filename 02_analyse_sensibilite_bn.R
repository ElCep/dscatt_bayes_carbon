#!/usr/bin/env Rscript

# Analyse globale de sensibilite d'un reseau bayesien rSMILE
# ---------------------------------------------------------------------------
# Ce script analyse le plan factoriel complet produit par le script rSMILE.
# Il ne contient pas la licence rSMILE et ne relance pas le reseau : il lit
# uniquement le fichier CSV des simulations.
#
# Usage :
#   Rscript analyse_sensibilite_bn.R \
#     bn_resultats_11_facteurs.csv \
#     resultats_sensibilite
#
# Sorties :
#   - indices globaux pour la composition entree/stable/sortie ;
#   - indices par sortie ;
#   - effets moyens de chaque modalite ;
#   - trois figures en PNG et PDF ;
#   - un court diagnostic textuel.

args <- commandArgs(trailingOnly = TRUE)

input_csv <- if (length(args) >= 1L) {
  args[[1L]]
} else {
  "bn_resultats_embouche.csv"
}

output_dir <- if (length(args) >= 2L) {
  args[[2L]]
} else {
  "resultats_sensibilite"
}

if (!file.exists(input_csv)) {
  stop(
    paste0(
      "Fichier introuvable : ", input_csv, "\n",
      "Usage : Rscript analyse_sensibilite_bn.R ",
      "bn_resultats_embouche.csv resultats_sensibilite"
    ),
    call. = FALSE
  )
}

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop(
    paste0(
      "Le package ggplot2 est necessaire pour produire les figures.\n",
      "Installez-le avec : install.packages(\"ggplot2\")"
    ),
    call. = FALSE
  )
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# 1. Description des noeuds d'entree et de leurs modalites
# ---------------------------------------------------------------------------

# Codages one-hot utilises par les deux anciens CSV.
input_groups <- list(
  Culture_annuelle = c(
    "CultAnCereales",
    "CultAnlegumineuses",
    "CultAnMaraichage"
  ),
  Culture_associee = c(
    "CultAssoCereales",
    "CultAssoLegumineuses",
    "CultAssoBissap",
    "CultAssoAucune"
  ),
  Engrais_mineraux = c(
    "EngraisFort",
    "EngraisMoyen",
    "EngraisFaible",
    "EngraisNul"
  ),
  Depenses_annuelles = c(
    "DepensesExeptionnelle",
    "DepensesNormales"
  ),
  Culture_precedente = c(
    "CultPrecCereales",
    "CultPrecLegumineuses",
    "CultPrecJachere",
    "CultPrecMaraichage"
  ),
  Densite_arbre = c(
    "DensiteArbreForte",
    "DensiteArbreMoyenne",
    "DensiteArbreFaible"
  ),
  Embouche_bovine = c(
    "EmboucheZero",
    "EmboucheUne",
    "EmboucheSup"
  )
)

# Colonnes categorielles produites par generer_scenarios_bn_11_facteurs.R.
# Les noms de gauche sont des identifiants internes sans accent ; les noms de
# droite sont les identifiants exacts des noeuds dans le fichier XDSL/CSV.
categorical_input_columns <- c(
  Culture_annuelle = "Culture_annuelle",
  Culture_associee = "Culture_associée",
  Engrais_mineraux = "engrais_mineraux",
  Depenses_annuelles = "Depenses_annuelles",
  Culture_precedente = "Culture_précédente",
  Densite_arbre = "Densite_arbre",
  Embouche_bovine = "embouche_bovine",
  Residus_culture = "Residus_culture",
  Frequence_parcage_n = "Frequence_parcage_n",
  Taille_troupeau_parc = "Taille_troupeau_parc",
  Type_sol = "Type_sol"
)

variable_order <- names(categorical_input_columns)

variable_labels <- c(
  Culture_annuelle = "Annual crop",
  Culture_associee = "Associated crop",
  Engrais_mineraux = "Mineral fertilizer",
  Depenses_annuelles = "Annual expenses",
  Culture_precedente = "Previous crop",
  Densite_arbre = "Tree density",
  Embouche_bovine = "Cattle fattening",
  Residus_culture = "Crop residues",
  Frequence_parcage_n = "Penning frequency",
  Taille_troupeau_parc = "Penned herd size",
  Type_sol = "Soil type"
)

level_labels <- c(
  CultAnCereales = "Cereals",
  CultAnlegumineuses = "Legumes",
  CultAnMaraichage = "Vegetables",
  CultAssoCereales = "Cereals",
  CultAssoLegumineuses = "Legumes",
  CultAssoBissap = "Roselle",
  CultAssoAucune = "None",
  EngraisFort = "High",
  EngraisMoyen = "Medium",
  EngraisFaible = "Low",
  EngraisNul = "None",
  DepensesExeptionnelle = "Exceptional",
  DepensesNormales = "Normal",
  CultPrecCereales = "Cereals",
  CultPrecLegumineuses = "Legumes",
  CultPrecJachere = "Fallow",
  CultPrecMaraichage = "Vegetables",
  DensiteArbreForte = "High",
  DensiteArbreMoyenne = "Medium",
  DensiteArbreFaible = "Low",
  EmboucheZero = "None",
  EmboucheUne = "One animal",
  EmboucheSup = "More than one"
)

normalize_token <- function(x) {
  transliterated <- iconv(
    x,
    from = "",
    to = "ASCII//TRANSLIT"
  )
  transliterated[is.na(transliterated)] <- x[is.na(transliterated)]
  tolower(gsub("[^[:alnum:]]+", "", transliterated))
}

display_level_label <- function(variable, level) {
  known_label <- unname(level_labels[level])

  if (length(known_label) == 1L && !is.na(known_label)) {
    return(known_label)
  }

  normalized <- normalize_token(level)

  if (identical(variable, "Residus_culture")) {
    if (grepl("part", normalized)) {
      return("Partially retained")
    }
    if (grepl("export", normalized)) {
      return("Exported")
    }
    if (grepl("laiss|retain", normalized)) {
      return("Retained")
    }
  }

  if (identical(variable, "Frequence_parcage_n")) {
    if (grepl("frequ", normalized)) {
      return("Frequent")
    }
    if (grepl("rare", normalized)) {
      return("Rare")
    }
    if (grepl("jamais|never", normalized)) {
      return("Never")
    }
  }

  if (identical(variable, "Taille_troupeau_parc")) {
    if (grepl("grand|large", normalized)) {
      return("Large")
    }
    if (grepl("moyen|medium", normalized)) {
      return("Medium")
    }
    if (grepl("petit|small", normalized)) {
      return("Small")
    }
  }

  if (identical(variable, "Type_sol")) {
    if (grepl("dekk.*dior|dior.*dekk", normalized)) {
      return("Dekk-Dior")
    }
    if (grepl("^dekk$", normalized)) {
      return("Dekk")
    }
    if (grepl("dior", normalized)) {
      return("Dior")
    }
  }

  fallback <- gsub("_+", " ", level)
  tools::toTitleCase(tolower(fallback))
}

output_cols <- c("entree", "stable", "sortie")
output_labels <- c(
  entree = "Carbon inputs",
  stable = "Carbon stability",
  sortie = "Carbon losses"
)

# ---------------------------------------------------------------------------
# 2. Lecture et controles
# ---------------------------------------------------------------------------

raw <- utils::read.csv(
  input_csv,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

one_hot_presence <- vapply(
  input_groups,
  function(columns) all(columns %in% names(raw)),
  logical(1L)
)

partial_groups <- names(input_groups)[
  vapply(
    names(input_groups),
    function(variable) {
      columns <- input_groups[[variable]]
      present <- columns %in% names(raw)
      categorical_column <- categorical_input_columns[[variable]]
      categorical_available <- categorical_column %in% names(raw)
      !categorical_available && any(present) && !all(present)
    },
    logical(1L)
  )
]

if (length(partial_groups) > 0L) {
  stop(
    paste0(
      "Certaines variables ont un codage one-hot incomplet :\n- ",
      paste(partial_groups, collapse = "\n- ")
    ),
    call. = FALSE
  )
}

categorical_presence <- setNames(
  categorical_input_columns %in% names(raw),
  names(categorical_input_columns)
)

has_one_hot <- setNames(
  rep(FALSE, length(variable_order)),
  variable_order
)

has_one_hot[names(one_hot_presence)] <- one_hot_presence

active_variables <- variable_order[
  categorical_presence[variable_order] |
    has_one_hot[variable_order]
]

input_groups <- input_groups[
  names(input_groups) %in% active_variables &
    !categorical_presence[names(input_groups)]
]

if (length(active_variables) == 0L) {
  stop("Aucun noeud d'entree reconnu dans le CSV.", call. = FALSE)
}

missing_outputs <- setdiff(output_cols, names(raw))

if (length(missing_outputs) > 0L) {
  stop(
    paste0(
      "Sorties manquantes dans le CSV : ",
      paste(missing_outputs, collapse = ", ")
    ),
    call. = FALSE
  )
}

decode_one_hot <- function(data, columns, variable, tolerance = 1e-10) {
  values <- as.matrix(data[, columns, drop = FALSE])
  storage.mode(values) <- "double"

  is_zero_or_one <- apply(
    values,
    1L,
    function(x) all(abs(x) < tolerance | abs(x - 1) < tolerance)
  )
  one_active <- rowSums(abs(values - 1) < tolerance) == 1L

  if (any(!is_zero_or_one | !one_active)) {
    bad_rows <- which(!is_zero_or_one | !one_active)
    stop(
      paste0(
        "Codage one-hot incorrect pour ", variable,
        ". Lignes concernees : ",
        paste(utils::head(bad_rows, 10L), collapse = ", ")
      ),
      call. = FALSE
    )
  }

  selected <- max.col(values, ties.method = "first")
  factor(columns[selected], levels = columns)
}

scenario_factors <- data.frame(row.names = seq_len(nrow(raw)))

for (variable in active_variables) {
  if (categorical_presence[[variable]]) {
    column_name <- categorical_input_columns[[variable]]
    values <- as.character(raw[[column_name]])

    if (anyNA(values) || any(!nzchar(values))) {
      stop(
        paste0(
          "Valeur categorielle manquante pour ", column_name, "."
        ),
        call. = FALSE
      )
    }

    scenario_factors[[variable]] <- factor(
      values,
      levels = unique(values)
    )
  } else {
    scenario_factors[[variable]] <- decode_one_hot(
      raw,
      input_groups[[variable]],
      variable
    )
  }
}

expected_runs <- prod(
  vapply(
    scenario_factors,
    nlevels,
    integer(1L)
  )
)

if (nrow(raw) != expected_runs) {
  warning(
    paste0(
      "Le plan complet attendu contient ", expected_runs,
      " configurations, mais le fichier en contient ", nrow(raw), ". ",
      "Les indices seront calcules, mais ils ne seront exacts que si toutes ",
      "les combinaisons sont presentes avec la meme ponderation."
    ),
    call. = FALSE
  )
}

probabilities <- as.matrix(raw[, output_cols, drop = FALSE])
storage.mode(probabilities) <- "double"

if (any(!is.finite(probabilities))) {
  stop("Les sorties contiennent des valeurs non finies.", call. = FALSE)
}

if (any(probabilities < -1e-10)) {
  stop("Les sorties contiennent des probabilites negatives.", call. = FALSE)
}

row_totals <- rowSums(probabilities)

if (any(row_totals <= 0)) {
  stop("Au moins une ligne a une somme de probabilites nulle.", call. = FALSE)
}

# Normalisation de precaution en cas de petits ecarts numeriques.
probabilities <- probabilities / row_totals

# Les logarithmes de l'ILR ne sont pas definis en presence de zeros exacts.
# Le pseudo-compte n'est applique qu'au classement compositionnel global.
pseudocount <- 1e-10
zero_count <- sum(probabilities <= 0)

if (zero_count > 0L) {
  warning(
    paste0(
      zero_count, " probabilite(s) nulle(s) detectee(s). ",
      "Un pseudo-compte de ", pseudocount,
      " sera utilise uniquement pour la transformation ILR."
    ),
    call. = FALSE
  )
}

probabilities_ilr <- pmax(probabilities, pseudocount)
probabilities_ilr <- probabilities_ilr / rowSums(probabilities_ilr)

# Deux coordonnees ILR orthonormales pour la composition a trois parties.
# La sensibilite globale obtenue en sommant leurs variances est independante
# du choix de cette base orthonormale.
ilr_coordinates <- cbind(
  ilr_input_vs_stable =
    sqrt(1 / 2) *
      log(probabilities_ilr[, "entree"] / probabilities_ilr[, "stable"]),
  ilr_retention_vs_loss =
    sqrt(2 / 3) *
      log(
        sqrt(
          probabilities_ilr[, "entree"] *
            probabilities_ilr[, "stable"]
        ) /
          probabilities_ilr[, "sortie"]
      )
)

analysis_data <- cbind(
  scenario_factors,
  as.data.frame(probabilities),
  as.data.frame(ilr_coordinates)
)

# Verification que chaque combinaison de facteurs n'apparait qu'une fois.
combination_key <- do.call(
  interaction,
  c(scenario_factors, list(drop = TRUE, lex.order = TRUE))
)

if (anyDuplicated(combination_key)) {
  warning(
    paste0(
      "Certaines combinaisons de conditions initiales sont dupliquees. ",
      "Verifiez le plan d'experiences avant l'interpretation."
    ),
    call. = FALSE
  )
}

# ---------------------------------------------------------------------------
# 3. Indices de Sobol exacts pour facteurs categoriels independants
# ---------------------------------------------------------------------------

population_variance <- function(x) {
  mean((x - mean(x))^2)
}

conditional_variance <- function(y, grouping_data) {
  grouping_factor <- do.call(
    interaction,
    c(grouping_data, list(drop = TRUE, lex.order = TRUE))
  )

  conditional_means <- tapply(y, grouping_factor, mean)
  group_sizes <- as.numeric(table(grouping_factor))
  grand_mean <- weighted.mean(conditional_means, group_sizes)

  weighted.mean((conditional_means - grand_mean)^2, group_sizes)
}

clamp_index <- function(x, tolerance = 1e-10) {
  x[abs(x) < tolerance] <- 0
  x[abs(x - 1) < tolerance] <- 1
  pmin(1, pmax(0, x))
}

scalar_sensitivity <- function(data, output, inputs) {
  y <- data[[output]]
  total_variance <- population_variance(y)

  if (total_variance <= .Machine$double.eps) {
    return(
      data.frame(
        variable = inputs,
        S1 = NA_real_,
        ST = NA_real_,
        interaction = NA_real_
      )
    )
  }

  result <- lapply(inputs, function(variable) {
    other_variables <- setdiff(inputs, variable)

    first_variance <- conditional_variance(
      y,
      data[, variable, drop = FALSE]
    )

    complement_variance <- conditional_variance(
      y,
      data[, other_variables, drop = FALSE]
    )

    first_index <- first_variance / total_variance
    total_index <- 1 - complement_variance / total_variance

    data.frame(
      variable = variable,
      S1 = first_index,
      ST = total_index,
      interaction = total_index - first_index
    )
  })

  result <- do.call(rbind, result)
  result$S1 <- clamp_index(result$S1)
  result$ST <- clamp_index(result$ST)
  result$interaction <- pmax(0, result$ST - result$S1)
  row.names(result) <- NULL
  result
}

multivariate_sensitivity <- function(data, outputs, inputs) {
  total_variance <- sum(
    vapply(data[, outputs, drop = FALSE], population_variance, numeric(1L))
  )

  if (total_variance <= .Machine$double.eps) {
    stop("La variance compositionnelle totale est nulle.", call. = FALSE)
  }

  result <- lapply(inputs, function(variable) {
    other_variables <- setdiff(inputs, variable)

    first_variance <- sum(
      vapply(
        outputs,
        function(output) {
          conditional_variance(
            data[[output]],
            data[, variable, drop = FALSE]
          )
        },
        numeric(1L)
      )
    )

    complement_variance <- sum(
      vapply(
        outputs,
        function(output) {
          conditional_variance(
            data[[output]],
            data[, other_variables, drop = FALSE]
          )
        },
        numeric(1L)
      )
    )

    data.frame(
      variable = variable,
      S1 = first_variance / total_variance,
      ST = 1 - complement_variance / total_variance
    )
  })

  result <- do.call(rbind, result)
  result$S1 <- clamp_index(result$S1)
  result$ST <- clamp_index(result$ST)
  result$interaction <- pmax(0, result$ST - result$S1)
  result$variable_label <- unname(variable_labels[result$variable])
  result <- result[order(result$ST, decreasing = TRUE), ]
  result$rank_total <- seq_len(nrow(result))
  row.names(result) <- NULL
  result
}

pairwise_sensitivity <- function(data, output, inputs) {
  if (length(inputs) < 2L) {
    return(data.frame())
  }

  y <- data[[output]]
  total_variance <- population_variance(y)

  if (total_variance <= .Machine$double.eps) {
    return(data.frame())
  }

  first_indices <- vapply(
    inputs,
    function(variable) {
      conditional_variance(
        y,
        data[, variable, drop = FALSE]
      ) / total_variance
    },
    numeric(1L)
  )

  pairs <- utils::combn(inputs, 2L, simplify = FALSE)

  result <- lapply(pairs, function(pair) {
    joint_variance <- conditional_variance(
      y,
      data[, pair, drop = FALSE]
    )

    second_order <- joint_variance / total_variance -
      first_indices[[pair[[1L]]]] -
      first_indices[[pair[[2L]]]]

    data.frame(
      variable_1 = pair[[1L]],
      variable_2 = pair[[2L]],
      S2 = second_order
    )
  })

  result <- do.call(rbind, result)
  result$S2[abs(result$S2) < 1e-10] <- 0
  result$S2 <- pmax(0, result$S2)
  result <- result[order(result$S2, decreasing = TRUE), ]
  row.names(result) <- NULL
  result
}

input_names <- names(scenario_factors)
ilr_names <- colnames(ilr_coordinates)

global_indices <- multivariate_sensitivity(
  analysis_data,
  outputs = ilr_names,
  inputs = input_names
)

per_output_indices <- do.call(
  rbind,
  lapply(output_cols, function(output) {
    current <- scalar_sensitivity(
      analysis_data,
      output = output,
      inputs = input_names
    )
    current$output <- output
    current
  })
)

per_output_indices$variable_label <- unname(
  variable_labels[per_output_indices$variable]
)
per_output_indices$output_label <- unname(
  output_labels[per_output_indices$output]
)
per_output_indices <- per_output_indices[
  order(
    per_output_indices$output,
    -per_output_indices$ST
  ),
]
row.names(per_output_indices) <- NULL

pairwise_indices <- do.call(
  rbind,
  lapply(output_cols, function(output) {
    current <- pairwise_sensitivity(
      analysis_data,
      output = output,
      inputs = input_names
    )

    if (nrow(current) > 0L) {
      current$output <- output
      current$output_label <- unname(output_labels[output])
      current$variable_1_label <- unname(
        variable_labels[current$variable_1]
      )
      current$variable_2_label <- unname(
        variable_labels[current$variable_2]
      )
    }

    current
  })
)

# ---------------------------------------------------------------------------
# 4. Effet directionnel des modalites
# ---------------------------------------------------------------------------

overall_means <- colMeans(probabilities)

main_effects <- do.call(
  rbind,
  lapply(input_names, function(variable) {
    do.call(
      rbind,
      lapply(output_cols, function(output) {
        conditional_means <- tapply(
          analysis_data[[output]],
          analysis_data[[variable]],
          mean
        )

        data.frame(
          variable = variable,
          variable_label = unname(variable_labels[variable]),
          level = names(conditional_means),
          level_label = vapply(
            names(conditional_means),
            function(level) display_level_label(variable, level),
            character(1L)
          ),
          output = output,
          output_label = unname(output_labels[output]),
          mean_probability = as.numeric(conditional_means),
          delta_from_mean =
            as.numeric(conditional_means) - overall_means[[output]]
        )
      })
    )
  })
)

row.names(main_effects) <- NULL

# ---------------------------------------------------------------------------
# 5. Export des tableaux
# ---------------------------------------------------------------------------

utils::write.csv(
  global_indices,
  file.path(output_dir, "01_sensibilite_globale_composition.csv"),
  row.names = FALSE
)

utils::write.csv(
  per_output_indices,
  file.path(output_dir, "02_sensibilite_par_sortie.csv"),
  row.names = FALSE
)

utils::write.csv(
  main_effects,
  file.path(output_dir, "03_effets_moyens_modalites.csv"),
  row.names = FALSE
)

utils::write.csv(
  pairwise_indices,
  file.path(output_dir, "04_interactions_deuxieme_ordre.csv"),
  row.names = FALSE
)

# ---------------------------------------------------------------------------
# 6. Figures
# ---------------------------------------------------------------------------

ggplot2 <- asNamespace("ggplot2")

global_long <- rbind(
  data.frame(
    variable = global_indices$variable,
    variable_label = global_indices$variable_label,
    index = "First-order (S1)",
    value = global_indices$S1
  ),
  data.frame(
    variable = global_indices$variable,
    variable_label = global_indices$variable_label,
    index = "Total-order (ST)",
    value = global_indices$ST
  )
)

global_long$variable_label <- factor(
  global_long$variable_label,
  levels = rev(global_indices$variable_label)
)

figure_global <- ggplot2$ggplot(
  global_long,
  ggplot2$aes(
    x = value,
    y = variable_label,
    colour = index,
    shape = index
  )
) +
  ggplot2$geom_segment(
    data = global_indices,
    ggplot2$aes(
      x = S1,
      xend = ST,
      y = factor(
        variable_label,
        levels = rev(global_indices$variable_label)
      ),
      yend = factor(
        variable_label,
        levels = rev(global_indices$variable_label)
      )
    ),
    inherit.aes = FALSE,
    colour = "grey70",
    linewidth = 0.7
  ) +
  ggplot2$geom_point(size = 3) +
  ggplot2$scale_colour_manual(
    values = c(
      "First-order (S1)" = "#2878B5",
      "Total-order (ST)" = "#D95F02"
    )
  ) +
  ggplot2$scale_x_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.2)
  ) +
  ggplot2$labs(
    x = "Sensitivity index",
    y = NULL,
    colour = NULL,
    shape = NULL,
    title = "Global sensitivity of soil-carbon outcomes",
    subtitle = "ILR/Aitchison analysis of the input-stability-loss composition"
  ) +
  ggplot2$theme_minimal(base_size = 12) +
  ggplot2$theme(
    legend.position = "bottom",
    panel.grid.major.y = ggplot2$element_blank()
  )

heatmap_data <- per_output_indices
heatmap_data$variable_label <- factor(
  heatmap_data$variable_label,
  levels = rev(global_indices$variable_label)
)
heatmap_data$output_label <- factor(
  heatmap_data$output_label,
  levels = unname(output_labels)
)

figure_outputs <- ggplot2$ggplot(
  heatmap_data,
  ggplot2$aes(
    x = output_label,
    y = variable_label,
    fill = ST
  )
) +
  ggplot2$geom_tile(colour = "white", linewidth = 0.5) +
  ggplot2$geom_text(
    ggplot2$aes(label = sprintf("%.2f", ST)),
    size = 3.5
  ) +
  ggplot2$scale_fill_gradient(
    low = "#F7FBFF",
    high = "#08519C",
    limits = c(0, max(heatmap_data$ST, na.rm = TRUE))
  ) +
  ggplot2$labs(
    x = NULL,
    y = NULL,
    fill = "Total-order\nindex",
    title = "Sensitivity of each soil-carbon outcome"
  ) +
  ggplot2$theme_minimal(base_size = 12) +
  ggplot2$theme(
    panel.grid = ggplot2$element_blank(),
    axis.text.x = ggplot2$element_text(
      angle = 25,
      hjust = 1
    )
  )

main_effects$variable_label <- factor(
  main_effects$variable_label,
  levels = unname(variable_labels)
)
main_effects$output_label <- factor(
  main_effects$output_label,
  levels = unname(output_labels)
)

figure_modalities <- ggplot2$ggplot(
  main_effects,
  ggplot2$aes(
    x = level_label,
    y = delta_from_mean,
    group = 1
  )
) +
  ggplot2$geom_hline(
    yintercept = 0,
    colour = "grey60",
    linewidth = 0.4
  ) +
  ggplot2$geom_line(colour = "#4D4D4D", linewidth = 0.6) +
  ggplot2$geom_point(
    ggplot2$aes(colour = delta_from_mean),
    size = 2.2
  ) +
  ggplot2$scale_colour_gradient2(
    low = "#B2182B",
    mid = "grey85",
    high = "#2166AC",
    midpoint = 0,
    guide = ggplot2$guide_colourbar(
      angle = 45,
      direction = "horizontal"
    )
  ) +
  ggplot2$facet_grid(
    rows = ggplot2$vars(output_label),
    cols = ggplot2$vars(variable_label),
    scales = "free_x",
    space = "free_x"
  ) +
  ggplot2$labs(
    x = NULL,
    y = "Difference from the overall mean probability",
    colour = "Difference",
    title = "Direction of the effects associated with each modality"
  ) +
  ggplot2$theme_minimal(base_size = 10) +
  ggplot2$theme(
    panel.grid.major.x = ggplot2$element_blank(),
    axis.text.x = ggplot2$element_text(
      angle = 55,
      hjust = 1
    ),
    strip.text.x = ggplot2$element_text(size = 8),
    legend.position = "bottom"
  )

save_plot <- function(plot, filename, width, height) {
  png_arguments <- list(
    filename = file.path(output_dir, paste0(filename, ".png")),
    width = width,
    height = height,
    units = "in",
    res = 320,
    bg = "white"
  )

  # Sur certaines installations, ggsave() selectionne automatiquement ragg.
  # Si ragg a ete compile avec une autre version de R, cela produit l'erreur
  # « Version de l'API graphiques incompatible ». On utilise donc ici les
  # peripheriques graphiques fournis directement avec R.
  if (capabilities("cairo")) {
    png_arguments$type <- "cairo"
  }

  do.call(grDevices::png, png_arguments)
  tryCatch(
    print(plot),
    finally = grDevices::dev.off()
  )

  grDevices::pdf(
    file = file.path(output_dir, paste0(filename, ".pdf")),
    width = width,
    height = height,
    bg = "white",
    useDingbats = FALSE
  )
  tryCatch(
    print(plot),
    finally = grDevices::dev.off()
  )
}

save_plot(
  figure_global,
  "figure_1_sensibilite_globale",
  width = 8,
  height = 5
)

save_plot(
  figure_outputs,
  "figure_2_sensibilite_par_sortie",
  width = 8,
  height = 5
)

save_plot(
  figure_modalities,
  "figure_3_effets_modalites",
  width = max(16, 2 * length(input_names)),
  height = 8
)

# ---------------------------------------------------------------------------
# 7. Diagnostic automatique
# ---------------------------------------------------------------------------

most_influential <- global_indices[1L, ]
least_influential <- global_indices[nrow(global_indices), ]
most_interactive <- global_indices[
  which.max(global_indices$interaction),
]

diagnostic <- c(
  "ANALYSE GLOBALE DE SENSIBILITE",
  "================================",
  paste0("Fichier analyse : ", normalizePath(input_csv)),
  paste0("Nombre de configurations : ", nrow(raw)),
  paste0("Plan factoriel complet attendu : ", expected_runs),
  "",
  paste0(
    "Variable la plus influente (effet total) : ",
    most_influential$variable_label,
    " ; ST = ",
    sprintf("%.4f", most_influential$ST),
    " ; S1 = ",
    sprintf("%.4f", most_influential$S1)
  ),
  paste0(
    "Variable la moins influente (effet total) : ",
    least_influential$variable_label,
    " ; ST = ",
    sprintf("%.4f", least_influential$ST),
    " ; S1 = ",
    sprintf("%.4f", least_influential$S1)
  ),
  paste0(
    "Variable la plus dependante des interactions : ",
    most_interactive$variable_label,
    " ; ST - S1 = ",
    sprintf("%.4f", most_interactive$interaction)
  ),
  "",
  "Interpretation :",
  "- S1 mesure l'effet propre moyen d'une condition initiale.",
  "- ST mesure son effet propre et toutes ses interactions.",
  "- Une valeur faible de ST indique une variable peu influente.",
  "- Un ecart important entre ST et S1 indique un effet contextuel.",
  "",
  paste0(
    "Attention : ce classement suppose que toutes les modalites et toutes ",
    "les combinaisons sont considerees comme equiprobables. Il decrit la ",
    "sensibilite du reseau aux etats initiaux, pas l'incertitude des tables ",
    "de probabilites conditionnelles construites par expertise."
  ),
  if (zero_count > 0L) {
    paste0(
      "Attention : ", zero_count,
      " probabilite(s) nulle(s) ont necessite un pseudo-compte de ",
      pseudocount,
      " pour le classement compositionnel."
    )
  } else {
    "Aucune probabilite nulle : aucune correction ILR n'a ete necessaire."
  }
)

writeLines(
  diagnostic,
  con = file.path(output_dir, "00_diagnostic.txt"),
  useBytes = TRUE
)

message(
  paste0(
    "Analyse terminee. Resultats disponibles dans : ",
    normalizePath(output_dir)
  )
)
