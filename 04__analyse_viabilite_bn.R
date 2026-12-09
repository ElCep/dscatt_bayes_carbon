#!/usr/bin/env Rscript

# Analyse de suffisance agronomique d'un reseau bayesien
# ---------------------------------------------------------------------------
# Le script identifie des configurations qui satisfont simultanement :
#
#   - une dependance faible ou nulle aux engrais mineraux ;
#   - une probabilite minimale de stabilite du carbone ;
#   - une probabilite maximale de pertes de carbone ;
#   - une probabilite minimale de production de biomasse acceptable ;
#   - une probabilite minimale de nutriments disponibles suffisants.
#
# Il ne recherche pas une configuration optimale. Il construit trois domaines
# imbriques de suffisance : permissif, central et exigeant.
#
# Usage :
#   Rscript 03_analyse_viabilite_bn.R \
#     bn_resultats_11_facteurs.csv \
#     resultats_viabilite_bn
#
# Arguments :
#   1. tableau complet produit par le reseau bayesien ;
#   2. repertoire dans lequel enregistrer les resultats.

args <- commandArgs(trailingOnly = TRUE)

input_csv <- if (length(args) >= 1L) {
  args[[1L]]
} else {
  "bn_resultats_11_facteurs.csv"
}

output_dir <- if (length(args) >= 2L) {
  args[[2L]]
} else {
  "resultats_viabilite_bn"
}

if (!file.exists(input_csv)) {
  stop(
    paste0("Fichier introuvable : ", input_csv),
    call. = FALSE
  )
}

required_packages <- c(
  "dplyr",
  "tidyr",
  "ggplot2",
  "scales"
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
      "\nInstallez-les avant de relancer le script."
    ),
    call. = FALSE
  )
}

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ---------------------------------------------------------------------------
# 1. Parametres scientifiques a discuter avec les experts du projet
# ---------------------------------------------------------------------------

# Les seuils sont des hypotheses analytiques modifiables.
# Ils ne constituent pas des normes agronomiques universelles.
domaines <- data.frame(
  domaine = c(
    "permissif",
    "central",
    "exigeant"
  ),
  seuil_stabilite = c(
    0.45,
    0.50,
    0.55
  ),
  seuil_pertes = c(
    0.30,
    0.25,
    0.20
  ),
  seuil_biomasse = c(
    0.40,
    0.50,
    0.60
  ),
  seuil_nutriments = c(
    0.40,
    0.50,
    0.60
  ),
  stringsAsFactors = FALSE
)

# Mettre TRUE uniquement si le projet considere que des depenses annuelles
# normales constituent une condition necessaire d'accessibilite.
imposer_depenses_normales <- FALSE

utils::write.csv(
  domaines,
  file.path(
    output_dir,
    "00_parametres_domaines.csv"
  ),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# ---------------------------------------------------------------------------
# 2. Lecture et validation du tableau
# ---------------------------------------------------------------------------

resultat <- utils::read.csv(
  input_csv,
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  fileEncoding = "UTF-8"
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

carbon_columns <- c(
  "entree",
  "stable",
  "sortie"
)

biomass_columns <- c(
  "production_biomasse__elevee",
  "production_biomasse__moyenne",
  "production_biomasse__faible"
)

export_columns <- c(
  "biomasse_exportee__laissee",
  "biomasse_exportee__partiellement_laissee",
  "biomasse_exportee__exportee"
)

nutrient_columns <- c(
  "nutriments_disponibles__faible",
  "nutriments_disponibles__moyenne",
  "nutriments_disponibles__elevee"
)

input_quantity_columns <- c(
  "quantite_intrants__forte",
  "quantite_intrants__moyenne",
  "quantite_intrants__faible"
)

probability_groups <- list(
  carbone = carbon_columns,
  production_biomasse = biomass_columns,
  biomasse_exportee = export_columns,
  nutriments_disponibles = nutrient_columns,
  quantite_intrants = input_quantity_columns
)

required_columns <- unique(
  c(
    input_nodes,
    unlist(
      probability_groups,
      use.names = FALSE
    )
  )
)

missing_columns <- setdiff(
  required_columns,
  names(resultat)
)

if (length(missing_columns) > 0L) {
  stop(
    paste0(
      "Colonnes manquantes dans le tableau :\n- ",
      paste(missing_columns, collapse = "\n- ")
    ),
    call. = FALSE
  )
}

if (anyNA(resultat[, required_columns, drop = FALSE])) {
  stop(
    "Le tableau contient des valeurs manquantes.",
    call. = FALSE
  )
}

probability_errors <- vapply(
  probability_groups,
  function(columns) {
    max(
      abs(
        rowSums(
          resultat[, columns, drop = FALSE]
        ) - 1
      )
    )
  },
  numeric(1L)
)

if (any(probability_errors > 1e-8)) {
  stop(
    paste0(
      "Certaines distributions ne somment pas a 1 :\n",
      paste(
        paste0(
          names(probability_errors),
          " = ",
          format(
            probability_errors,
            scientific = TRUE
          )
        ),
        collapse = "\n"
      )
    ),
    call. = FALSE
  )
}

number_of_modalities <- vapply(
  resultat[, input_nodes, drop = FALSE],
  function(x) length(unique(x)),
  integer(1L)
)

expected_runs <- prod(number_of_modalities)
complete_factorial <- nrow(resultat) == expected_runs

# ---------------------------------------------------------------------------
# 3. Construire les indicateurs de suffisance
# ---------------------------------------------------------------------------

resultat_viabilite <- resultat |>
  dplyr::mutate(
    p_biomasse_acceptable =
      production_biomasse__elevee +
      production_biomasse__moyenne,
    
    p_nutriments_suffisants =
      nutriments_disponibles__moyenne +
      nutriments_disponibles__elevee,
    
    # Ces deux indicateurs sont descriptifs et ne sont pas inclus par defaut
    # dans les contraintes de suffisance.
    p_biomasse_retenue =
      biomasse_exportee__laissee +
      biomasse_exportee__partiellement_laissee,
    
    p_biomasse_exportee =
      biomasse_exportee__exportee,
    
    p_intrants_faibles_ou_moyens =
      quantite_intrants__moyenne +
      quantite_intrants__faible,
    
    faible_dependance_engrais =
      engrais_mineraux %in%
      c("Faible", "Nul"),
    
    depenses_ordinaires =
      Depenses_annuelles == "Normales"
  )

for (domain_index in seq_len(nrow(domaines))) {
  current_domain <- domaines[domain_index, ]
  output_column <- paste0(
    "suffisant_",
    current_domain$domaine
  )
  
  domain_flag <-
    resultat_viabilite$faible_dependance_engrais &
    resultat_viabilite$stable >=
    current_domain$seuil_stabilite &
    resultat_viabilite$sortie <=
    current_domain$seuil_pertes &
    resultat_viabilite$p_biomasse_acceptable >=
    current_domain$seuil_biomasse &
    resultat_viabilite$p_nutriments_suffisants >=
    current_domain$seuil_nutriments
  
  if (imposer_depenses_normales) {
    domain_flag <-
      domain_flag &
      resultat_viabilite$depenses_ordinaires
  }
  
  resultat_viabilite[[output_column]] <- domain_flag
}

domain_flag_columns <- paste0(
  "suffisant_",
  domaines$domaine
)

resultat_viabilite$score_robustesse <- rowSums(
  resultat_viabilite[
    ,
    domain_flag_columns,
    drop = FALSE
  ]
)

resultat_viabilite$classe_suffisance <- dplyr::case_when(
  resultat_viabilite$suffisant_exigeant ~
    "Noyau robuste",
  resultat_viabilite$suffisant_central ~
    "Domaine central",
  resultat_viabilite$suffisant_permissif ~
    "Domaine permissif",
  TRUE ~
    "Hors domaine"
)

resultat_viabilite$classe_suffisance <- factor(
  resultat_viabilite$classe_suffisance,
  levels = c(
    "Hors domaine",
    "Domaine permissif",
    "Domaine central",
    "Noyau robuste"
  ),
  ordered = TRUE
)

utils::write.csv(
  resultat_viabilite,
  file.path(
    output_dir,
    "01_scenarios_classes_suffisance.csv"
  ),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# ---------------------------------------------------------------------------
# 4. Taille des domaines
# ---------------------------------------------------------------------------

low_fertilizer_rows <-
  resultat_viabilite$faible_dependance_engrais

resume_domaines <- do.call(
  rbind,
  lapply(
    seq_len(nrow(domaines)),
    function(domain_index) {
      domain_id <- domaines$domaine[domain_index]
      flag_column <- paste0(
        "suffisant_",
        domain_id
      )
      flag <- resultat_viabilite[[flag_column]]
      
      data.frame(
        domaine = domain_id,
        n_suffisant = sum(flag),
        proportion_tous_scenarios = mean(flag),
        n_faible_ou_nul =
          sum(low_fertilizer_rows),
        proportion_parmi_faible_ou_nul =
          mean(flag[low_fertilizer_rows]),
        stringsAsFactors = FALSE
      )
    }
  )
)

utils::write.csv(
  resume_domaines,
  file.path(
    output_dir,
    "02_resume_domaines.csv"
  ),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

resume_domaines_engrais <- resultat_viabilite |>
  dplyr::filter(
    faible_dependance_engrais
  ) |>
  dplyr::group_by(
    engrais_mineraux
  ) |>
  dplyr::summarise(
    n_total = dplyr::n(),
    proportion_permissive =
      mean(suffisant_permissif),
    proportion_centrale =
      mean(suffisant_central),
    proportion_exigeante =
      mean(suffisant_exigeant),
    stabilite_moyenne =
      mean(stable),
    pertes_moyennes =
      mean(sortie),
    biomasse_acceptable_moyenne =
      mean(p_biomasse_acceptable),
    nutriments_suffisants_moyens =
      mean(p_nutriments_suffisants),
    .groups = "drop"
  )

utils::write.csv(
  resume_domaines_engrais,
  file.path(
    output_dir,
    "03_resume_domaines_par_engrais.csv"
  ),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# ---------------------------------------------------------------------------
# 5. Identifier les contraintes bloquantes
# ---------------------------------------------------------------------------

criterion_labels <- c(
  stabilite = "Carbon stability",
  pertes = "Limited carbon losses",
  biomasse = "Acceptable biomass production",
  nutriments = "Sufficient nutrient availability",
  depenses = "Ordinary annual expenses"
)

build_criteria <- function(
    data,
    domain_row
) {
  criteria <- data.frame(
    stabilite =
      data$stable >=
      domain_row$seuil_stabilite,
    pertes =
      data$sortie <=
      domain_row$seuil_pertes,
    biomasse =
      data$p_biomasse_acceptable >=
      domain_row$seuil_biomasse,
    nutriments =
      data$p_nutriments_suffisants >=
      domain_row$seuil_nutriments,
    check.names = FALSE
  )
  
  if (imposer_depenses_normales) {
    criteria$depenses <-
      data$depenses_ordinaires
  }
  
  criteria
}

resume_criteres <- do.call(
  rbind,
  lapply(
    seq_len(nrow(domaines)),
    function(domain_index) {
      domain_id <- domaines$domaine[domain_index]
      criteria <- build_criteria(
        resultat_viabilite[
          low_fertilizer_rows,
          ,
          drop = FALSE
        ],
        domaines[domain_index, ]
      )
      
      data.frame(
        domaine = domain_id,
        critere = names(criteria),
        critere_label =
          unname(
            criterion_labels[names(criteria)]
          ),
        n_respecte =
          colSums(criteria),
        n_non_respecte =
          colSums(!criteria),
        proportion_respectee =
          colMeans(criteria),
        stringsAsFactors = FALSE
      )
    }
  )
)

utils::write.csv(
  resume_criteres,
  file.path(
    output_dir,
    "04_criteres_bloquants.csv"
  ),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

central_domain <- domaines[
  domaines$domaine == "central",
  ,
  drop = FALSE
]

central_data <- resultat_viabilite[
  low_fertilizer_rows,
  ,
  drop = FALSE
]

central_criteria <- build_criteria(
  central_data,
  central_domain
)

failure_profiles <- apply(
  central_criteria,
  1L,
  function(criteria_row) {
    failed <- names(criteria_row)[
      !as.logical(criteria_row)
    ]
    
    if (length(failed) == 0L) {
      "aucun"
    } else {
      paste(
        failed,
        collapse = " + "
      )
    }
  }
)

resume_profils_echec <- as.data.frame(
  table(failure_profiles),
  stringsAsFactors = FALSE
)

names(resume_profils_echec) <- c(
  "criteres_non_respectes",
  "n"
)

resume_profils_echec <- resume_profils_echec |>
  dplyr::mutate(
    proportion =
      n / sum(n)
  ) |>
  dplyr::arrange(
    dplyr::desc(n)
  )

utils::write.csv(
  resume_profils_echec,
  file.path(
    output_dir,
    "05_profils_echec_domaine_central.csv"
  ),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# ---------------------------------------------------------------------------
# 6. Effets marginaux des modalites
# ---------------------------------------------------------------------------

global_central_rate <- mean(
  resultat_viabilite$suffisant_central[
    low_fertilizer_rows
  ]
)

global_strict_rate <- mean(
  resultat_viabilite$suffisant_exigeant[
    low_fertilizer_rows
  ]
)

resume_modalites <- do.call(
  rbind,
  lapply(
    input_nodes,
    function(variable_id) {
      resultat_viabilite |>
        dplyr::filter(
          faible_dependance_engrais
        ) |>
        dplyr::group_by(
          modalite =
            .data[[variable_id]]
        ) |>
        dplyr::summarise(
          n_total = dplyr::n(),
          proportion_permissive =
            mean(suffisant_permissif),
          proportion_centrale =
            mean(suffisant_central),
          proportion_exigeante =
            mean(suffisant_exigeant),
          stabilite_moyenne =
            mean(stable),
          pertes_moyennes =
            mean(sortie),
          biomasse_acceptable_moyenne =
            mean(p_biomasse_acceptable),
          nutriments_suffisants_moyens =
            mean(p_nutriments_suffisants),
          .groups = "drop"
        ) |>
        dplyr::mutate(
          variable = variable_id,
          enrichissement_central =
            proportion_centrale /
            global_central_rate,
          enrichissement_exigeant =
            proportion_exigeante /
            global_strict_rate
        ) |>
        dplyr::select(
          variable,
          modalite,
          dplyr::everything()
        )
    }
  )
)

utils::write.csv(
  resume_modalites,
  file.path(
    output_dir,
    "06_effets_marginaux_modalites.csv"
  ),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# ---------------------------------------------------------------------------
# 7. Parcage et ensembles de pratiques
# ---------------------------------------------------------------------------

summarise_sufficiency <- function(
    data,
    grouping_variables
) {
  data |>
    dplyr::filter(
      faible_dependance_engrais
    ) |>
    dplyr::group_by(
      dplyr::across(
        dplyr::all_of(
          grouping_variables
        )
      )
    ) |>
    dplyr::summarise(
      n_total = dplyr::n(),
      proportion_permissive =
        mean(suffisant_permissif),
      proportion_centrale =
        mean(suffisant_central),
      proportion_exigeante =
        mean(suffisant_exigeant),
      stabilite_moyenne =
        mean(stable),
      pertes_moyennes =
        mean(sortie),
      biomasse_acceptable_moyenne =
        mean(p_biomasse_acceptable),
      nutriments_suffisants_moyens =
        mean(p_nutriments_suffisants),
      biomasse_retenue_moyenne =
        mean(p_biomasse_retenue),
      intrants_faibles_ou_moyens =
        mean(p_intrants_faibles_ou_moyens),
      .groups = "drop"
    )
}

resume_parcage <- summarise_sufficiency(
  resultat_viabilite,
  c(
    "engrais_mineraux",
    "Frequence_parcage_n",
    "Taille_troupeau_parc"
  )
) |>
  dplyr::arrange(
    engrais_mineraux,
    dplyr::desc(
      proportion_centrale
    )
  )

utils::write.csv(
  resume_parcage,
  file.path(
    output_dir,
    "07_resume_parcage.csv"
  ),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

resume_pratiques <- summarise_sufficiency(
  resultat_viabilite,
  c(
    "engrais_mineraux",
    "Residus_culture",
    "Culture_annuelle",
    "Culture_associée"
  )
) |>
  dplyr::arrange(
    dplyr::desc(
      proportion_centrale
    ),
    dplyr::desc(
      proportion_exigeante
    )
  )

utils::write.csv(
  resume_pratiques,
  file.path(
    output_dir,
    "08_resume_pratiques.csv"
  ),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

configurations_robustes <- summarise_sufficiency(
  resultat_viabilite,
  c(
    "engrais_mineraux",
    "Frequence_parcage_n",
    "Taille_troupeau_parc",
    "Residus_culture",
    "Culture_annuelle",
    "Culture_associée"
  )
) |>
  dplyr::arrange(
    dplyr::desc(
      proportion_exigeante
    ),
    dplyr::desc(
      proportion_centrale
    )
  )

utils::write.csv(
  configurations_robustes,
  file.path(
    output_dir,
    "09_configurations_robustes.csv"
  ),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# ---------------------------------------------------------------------------
# 8. Traductions pour les figures
# ---------------------------------------------------------------------------

variable_labels <- c(
  Culture_annuelle = "Annual crop",
  Culture_associée = "Associated crop",
  engrais_mineraux = "Mineral fertilizer",
  Depenses_annuelles = "Annual expenses",
  Culture_précédente = "Previous crop",
  Densite_arbre = "Tree density",
  embouche_bovine = "Cattle fattening",
  Residus_culture = "Crop residues",
  Frequence_parcage_n = "Penning frequency",
  Taille_troupeau_parc = "Penned herd size",
  Type_sol = "Soil type"
)

translate_modality <- function(
    variable,
    modality
) {
  keys <- paste(
    variable,
    modality,
    sep = "::"
  )
  
  translations <- c(
    "Culture_annuelle::Cereales" = "Cereals",
    "Culture_annuelle::legumineuses" = "Legumes",
    "Culture_annuelle::maraïchage" = "Vegetables",
    "Culture_associée::aucune" = "None",
    "Culture_associée::bissap" = "Roselle",
    "Culture_associée::cereales" = "Cereals",
    "Culture_associée::legumineuses" = "Legumes",
    "engrais_mineraux::Faible" = "Low",
    "engrais_mineraux::Fort" = "High",
    "engrais_mineraux::Moyen" = "Medium",
    "engrais_mineraux::Nul" = "None",
    "Depenses_annuelles::Exceptionnelles" = "Exceptional",
    "Depenses_annuelles::Normales" = "Normal",
    "Culture_précédente::cereales" = "Cereals",
    "Culture_précédente::jachere" = "Fallow",
    "Culture_précédente::legumineuses" = "Legumes",
    "Culture_précédente::maraichage" = "Vegetables",
    "Densite_arbre::Faible" = "Low",
    "Densite_arbre::Forte" = "High",
    "Densite_arbre::Moyenne" = "Medium",
    "embouche_bovine::Une" = "One animal",
    "embouche_bovine::supp_2" = "More than two animals",
    "embouche_bovine::zero" = "None",
    "Residus_culture::exportes" = "Removed",
    "Residus_culture::laisses" = "Retained",
    "Frequence_parcage_n::Frequent" = "Frequent",
    "Frequence_parcage_n::Jamais" = "Never",
    "Frequence_parcage_n::Rare" = "Rare",
    "Taille_troupeau_parc::Grande" = "Large",
    "Taille_troupeau_parc::Moyenne" = "Medium",
    "Taille_troupeau_parc::Petite" = "Small",
    "Type_sol::dekk" = "Deck",
    "Type_sol::dekk_dior" = "Deck-Dior",
    "Type_sol::dior" = "Dior"
  )
  
  translations[
    paste0(
      "Residus_culture::",
      "partiellement_laissepartiellement_laisses"
    )
  ] <- "Partially retained"
  
  translated <- unname(
    translations[keys]
  )
  
  translated[is.na(translated)] <-
    modality[is.na(translated)]
  
  translated
}

translate_fertilizer <- function(x) {
  factor(
    dplyr::recode(
      x,
      "Faible" = "Low",
      "Nul" = "None"
    ),
    levels = c(
      "Low",
      "None"
    )
  )
}

# ---------------------------------------------------------------------------
# 9. Figures
# ---------------------------------------------------------------------------

save_plot <- function(
    plot,
    filename,
    width,
    height
) {
  ggplot2::ggsave(
    filename = file.path(
      output_dir,
      paste0(
        filename,
        ".png"
      )
    ),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = 320,
    bg = "white"
  )
  
  ggplot2::ggsave(
    filename = file.path(
      output_dir,
      paste0(
        filename,
        ".pdf"
      )
    ),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    device = "pdf",
    bg = "white"
  )
}

domain_labels <- c(
  permissif = "Permissive",
  central = "Central",
  exigeant = "Robust core"
)

figure_domains_data <- resume_domaines_engrais |>
  dplyr::mutate(
    fertilizer =
      translate_fertilizer(
        engrais_mineraux
      )
  ) |>
  tidyr::pivot_longer(
    cols = c(
      proportion_permissive,
      proportion_centrale,
      proportion_exigeante
    ),
    names_to = "domaine",
    values_to = "proportion"
  ) |>
  dplyr::mutate(
    domaine = dplyr::recode(
      domaine,
      proportion_permissive = "Permissive",
      proportion_centrale = "Central",
      proportion_exigeante = "Stringent core"
    ),
    domaine = factor(
      domaine,
      levels = c(
        "Permissive",
        "Central",
        "Stringent core"
      )
    )
  )

figure_domains <- ggplot2::ggplot(
  figure_domains_data,
  ggplot2::aes(
    x = domaine,
    y = proportion,
    fill = fertilizer
  )
) +
  ggplot2::geom_col(
    position = ggplot2::position_dodge(
      width = 0.8
    ),
    width = 0.7
  ) +
  ggplot2::geom_text(
    ggplot2::aes(
      label = scales::percent(
        proportion,
        accuracy = 0.1
      )
    ),
    position = ggplot2::position_dodge(
      width = 0.8
    ),
    vjust = -0.4,
    size = 3.3
  ) +
  ggplot2::scale_fill_manual(
    values = c(
      Low = "#74A9CF",
      None = "#0570B0"
    )
  ) +
  ggplot2::scale_y_continuous(
    labels = scales::label_percent(),
    limits = c(
      0,
      max(
        figure_domains_data$proportion
      ) * 1.15
    ),
    expand = ggplot2::expansion(
      mult = c(0, 0.02)
    )
  ) +
  ggplot2::labs(
    x = NULL,
    y = "Share of configurations",
    fill = "Mineral fertilizer",
    title = "Nested domains of agronomic sufficiency",
    subtitle = paste0(
      "Rates are calculated separately for low and ",
      "no-mineral-fertilizer configurations"
    )
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(
    legend.position = "top",
    axis.text.x =
      ggplot2::element_text(
        angle = 20,
        hjust = 1
      )
  )

save_plot(
  figure_domains,
  "figure_1_domaines_suffisance",
  width = 7.5,
  height = 5
)

figure_bottlenecks_data <- resume_criteres |>
  dplyr::filter(
    domaine == "central"
  ) |>
  dplyr::arrange(
    proportion_respectee
  ) |>
  dplyr::mutate(
    critere_label = factor(
      critere_label,
      levels = critere_label
    )
  )

figure_bottlenecks <- ggplot2::ggplot(
  figure_bottlenecks_data,
  ggplot2::aes(
    x = proportion_respectee,
    y = critere_label
  )
) +
  ggplot2::geom_segment(
    ggplot2::aes(
      x = 0,
      xend = proportion_respectee,
      yend = critere_label
    ),
    linewidth = 1,
    colour = "#BDBDBD"
  ) +
  ggplot2::geom_point(
    size = 3.5,
    colour = "#238B45"
  ) +
  ggplot2::geom_text(
    ggplot2::aes(
      label = scales::percent(
        proportion_respectee,
        accuracy = 0.1
      )
    ),
    hjust = -0.2,
    size = 3.5
  ) +
  ggplot2::scale_x_continuous(
    labels = scales::label_percent(),
    limits = c(0, 1.08)
  ) +
  ggplot2::labs(
    x = "Share satisfying each criterion",
    y = NULL,
    title = "Constraints shaping the central sufficiency domain",
    subtitle = "Configurations with low or no mineral fertilizer"
  ) +
  ggplot2::theme_bw()

save_plot(
  figure_bottlenecks,
  "figure_2_criteres_bloquants",
  width = 8,
  height = 4.8
)

figure_penning_data <- resume_parcage |>
  dplyr::mutate(
    fertilizer =
      translate_fertilizer(
        engrais_mineraux
      ),
    penning_frequency =
      factor(
        dplyr::recode(
          Frequence_parcage_n,
          "Jamais" = "Never",
          "Rare" = "Rare",
          "Frequent" = "Frequent"
        ),
        levels = c(
          "Never",
          "Rare",
          "Frequent"
        )
      ),
    herd_size =
      factor(
        dplyr::recode(
          Taille_troupeau_parc,
          "Petite" = "Small",
          "Moyenne" = "Medium",
          "Grande" = "Large"
        ),
        levels = c(
          "Small",
          "Medium",
          "Large"
        )
      )
  ) |>
  tidyr::pivot_longer(
    cols = c(
      proportion_centrale,
      proportion_exigeante
    ),
    names_to = "domaine",
    values_to = "proportion"
  ) |>
  dplyr::mutate(
    domaine = dplyr::recode(
      domaine,
      proportion_centrale = "Central",
      proportion_exigeante = "Robust core"
    ),
    domaine = factor(
      domaine,
      levels = c(
        "Central",
        "Robust core"
      )
    )
  )

figure_penning <- ggplot2::ggplot(
  figure_penning_data,
  ggplot2::aes(
    x = herd_size,
    y = penning_frequency,
    fill = proportion
  )
) +
  ggplot2::geom_tile(
    colour = "white",
    linewidth = 0.7
  ) +
  ggplot2::geom_text(
    ggplot2::aes(
      label = scales::percent(
        proportion,
        accuracy = 1
      )
    ),
    size = 3.4
  ) +
  ggplot2::facet_grid(
    rows = ggplot2::vars(
      domaine
    ),
    cols = ggplot2::vars(
      fertilizer
    )
  ) +
  ggplot2::scale_fill_gradient(
    low = "white",
    high = "#238B45",
    labels = scales::label_percent()
  ) +
  ggplot2::labs(
    x = "Penned herd size",
    y = "Penning frequency",
    fill = "Sufficiency rate",
    title = "Animal penning in low-input sufficiency pathways",
    subtitle = paste0(
      "Proportion of the remaining contexts satisfying ",
      "all agronomic constraints"
    )
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(
    strip.text =
      ggplot2::element_text(
        face = "bold"
      )
  )

save_plot(
  figure_penning,
  "figure_3_parcage_et_suffisance",
  width = 8,
  height = 6
)

figure_modalities_data <- resume_modalites |>
  dplyr::mutate(
    variable_label =
      unname(
        variable_labels[variable]
      ),
    modalite_en =
      translate_modality(
        variable,
        modalite
      )
  ) |>
  dplyr::arrange(
    match(
      variable,
      input_nodes
    ),
    enrichissement_central
  ) |>
  dplyr::mutate(
    modalite_id = paste(
      variable,
      modalite_en,
      sep = "___"
    ),
    modalite_id = factor(
      modalite_id,
      levels = unique(
        modalite_id
      )
    ),
    variable_label = factor(
      variable_label,
      levels = unname(
        variable_labels[
          input_nodes
        ]
      )
    )
  )

figure_modalities <- ggplot2::ggplot(
  figure_modalities_data,
  ggplot2::aes(
    x = enrichissement_central,
    y = modalite_id
  )
) +
  ggplot2::geom_vline(
    xintercept = 1,
    linetype = 2,
    colour = "#636363"
  ) +
  ggplot2::geom_segment(
    ggplot2::aes(
      x = 1,
      xend = enrichissement_central,
      yend = modalite_id
    ),
    colour = "#BDBDBD"
  ) +
  ggplot2::geom_point(
    ggplot2::aes(
      colour =
        enrichissement_central >= 1
    ),
    size = 2.6,
    show.legend = FALSE
  ) +
  ggplot2::facet_wrap(
    facets = ggplot2::vars(
      variable_label
    ),
    scales = "free_y",
    ncol = 3
  ) +
  ggplot2::scale_y_discrete(
    labels = function(x) {
      sub(
        "^.*___",
        "",
        x
      )
    }
  ) +
  ggplot2::scale_colour_manual(
    values = c(
      "FALSE" = "#B2182B",
      "TRUE" = "#238B45"
    )
  ) +
  ggplot2::labs(
    x = "Enrichment in the central sufficiency domain",
    y = NULL,
    title = "Modalities associated with agronomic sufficiency",
    subtitle = paste0(
      "Values above 1 indicate overrepresentation among ",
      "sufficient configurations"
    )
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(
    strip.text =
      ggplot2::element_text(
        face = "bold"
      )
  )

save_plot(
  figure_modalities,
  "figure_4_enrichissement_modalites",
  width = 10,
  height = 10
)

# ---------------------------------------------------------------------------
# 10. Diagnostic reproductible
# ---------------------------------------------------------------------------

diagnostic_lines <- c(
  paste0(
    "Fichier analyse : ",
    normalizePath(
      input_csv,
      winslash = "/"
    )
  ),
  paste0(
    "Nombre de configurations : ",
    format(
      nrow(resultat),
      big.mark = " ",
      scientific = FALSE
    )
  ),
  paste0(
    "Plan factoriel complet : ",
    complete_factorial
  ),
  paste0(
    "Nombre attendu selon les modalites : ",
    format(
      expected_runs,
      big.mark = " ",
      scientific = FALSE
    )
  ),
  paste0(
    "Depenses normales imposees : ",
    imposer_depenses_normales
  ),
  "",
  "Erreur maximale des sommes de probabilites :",
  paste0(
    "- ",
    names(probability_errors),
    " : ",
    format(
      probability_errors,
      scientific = TRUE
    )
  ),
  "",
  "Taille des domaines parmi les scenarios a engrais faible ou nul :",
  paste0(
    "- ",
    resume_domaines$domaine,
    " : ",
    scales::percent(
      resume_domaines$proportion_parmi_faible_ou_nul,
      accuracy = 0.1
    ),
    " (n = ",
    format(
      resume_domaines$n_suffisant,
      big.mark = " ",
      scientific = FALSE
    ),
    ")"
  ),
  "",
  paste0(
    "Les seuils sont des hypotheses analytiques. ",
    "Ils doivent etre discutes avec les experts du projet."
  ),
  paste0(
    "Biomasse_exportee et Quantite_intrants sont conservees ",
    "comme indicateurs descriptifs, sans etre imposees ",
    "comme contraintes."
  )
)

writeLines(
  diagnostic_lines,
  con = file.path(
    output_dir,
    "00_diagnostic.txt"
  ),
  useBytes = TRUE
)

cat(
  paste0(
    "\nAnalyse terminee.\n",
    "Resultats : ",
    normalizePath(
      output_dir,
      winslash = "/"
    ),
    "\n",
    "Configurations du domaine central : ",
    format(
      sum(
        resultat_viabilite$suffisant_central
      ),
      big.mark = " ",
      scientific = FALSE
    ),
    "\n",
    "Configurations du noyau robuste : ",
    format(
      sum(
        resultat_viabilite$suffisant_exigeant
      ),
      big.mark = " ",
      scientific = FALSE
    ),
    "\n"
  )
)
