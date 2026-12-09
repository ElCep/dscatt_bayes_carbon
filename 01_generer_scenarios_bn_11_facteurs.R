#!/usr/bin/env Rscript

# Exploration factorielle d'un reseau bayesien rSMILE
# ---------------------------------------------------------------------------
# Ce script fait varier onze noeuds racines :
#
#   - les sept noeuds deja explores ;
#   - Residus_culture ;
#   - Frequence_parcage_n ;
#   - Taille_troupeau_parc ;
#   - Type_sol.
#
# Pour chaque configuration, le script extrait les distributions posterieures
# des noeuds suivants :
#
#   - Carbone_ds_sol ;
#   - Production_biomasse ;
#   - Biomasse_exportee ;
#   - nutriments_disponibles ;
#   - Quantite_intrants.
#
# Les identifiants des modalites d'entree et de sortie sont lus directement
# dans le fichier XDSL. Il n'est donc pas necessaire de les recopier ici.
#
# Le plan complet attendu contient 279 936 configurations si les nombres de
# modalites sont respectivement ceux du modele actuel.
#
# Usage :
#   Rscript generer_scenarios_bn_11_facteurs.R \
#     atelier_avril_dscatt.xdsl \
#     bn_resultats_11_facteurs.csv \
#     License.R \
#     5000
#
# Arguments :
#   1. fichier XDSL ;
#   2. fichier CSV de sortie ;
#   3. fichier R contenant l'appel rSMILE::License(...) ;
#   4. frequence de sauvegarde du point de reprise.
#
# En cas d'interruption, relancer exactement la meme commande. Le calcul
# reprendra a partir du fichier .checkpoint.rds.
#
# Quatre tableaux sont produits :
#   - bn_resultats_11_facteurs_en_cours.csv pendant les simulations ;
#   - bn_resultats_11_facteurs.csv lorsque toutes les simulations sont finies.
#   - bn_resultats_11_facteurs_modalites.csv pour les variables d'entree ;
#   - bn_resultats_11_facteurs_sorties.csv pour la correspondance entre les
#     modalites des noeuds de sortie et les colonnes du tableau de simulation.

library(rSMILE)
rm(list = ls())

args <- commandArgs(trailingOnly = TRUE)

model_file <- if (length(args) >= 1L) {
  args[[1L]]
} else {
  "dscatt_bn_network.xdsl"
}

output_csv <- if (length(args) >= 2L) {
  args[[2L]]
} else {
  "bn_resultats_11_facteurs.csv"
}

license_file <- if (length(args) >= 3L) {
  args[[3L]]
} else {
  "License.R"
}

checkpoint_every <- if (length(args) >= 4L) {
  as.integer(args[[4L]])
} else {
  5000L
}

if (
  length(checkpoint_every) != 1L ||
  is.na(checkpoint_every) ||
  checkpoint_every < 1L
) {
  stop(
    "La frequence de sauvegarde doit etre un entier strictement positif.",
    call. = FALSE
  )
}

if (!file.exists(model_file)) {
  stop(
    paste0("Fichier XDSL introuvable : ", model_file),
    call. = FALSE
  )
}

if (!file.exists(license_file)) {
  stop(
    paste0(
      "Fichier de licence introuvable : ", license_file, "\n",
      "Ce fichier doit contenir l'appel rSMILE::License(...)."
    ),
    call. = FALSE
  )
}

if (!requireNamespace("rSMILE", quietly = TRUE)) {
  stop(
    paste0(
      "Le package rSMILE n'est pas installe.\n",
      "Installez la version correspondant a votre version de R."
    ),
    call. = FALSE
  )
}

output_directory <- dirname(normalizePath(
  output_csv,
  winslash = "/",
  mustWork = FALSE
))

dir.create(
  output_directory,
  recursive = TRUE,
  showWarnings = FALSE
)

checkpoint_file <- paste0(output_csv, ".checkpoint.rds")
partial_csv <- sub(
  "\\.csv$",
  "_en_cours.csv",
  output_csv,
  ignore.case = TRUE
)

if (identical(partial_csv, output_csv)) {
  partial_csv <- paste0(output_csv, "_en_cours.csv")
}

metadata_file <- sub(
  "\\.csv$",
  "_modalites.csv",
  output_csv,
  ignore.case = TRUE
)

if (identical(metadata_file, output_csv)) {
  metadata_file <- paste0(output_csv, "_modalites.csv")
}

output_metadata_file <- sub(
  "\\.csv$",
  "_sorties.csv",
  output_csv,
  ignore.case = TRUE
)

if (identical(output_metadata_file, output_csv)) {
  output_metadata_file <- paste0(output_csv, "_sorties.csv")
}

if (file.exists(output_csv)) {
  stop(
    paste0(
      "Le fichier de sortie existe deja : ", output_csv, "\n",
      "Choisissez un autre nom pour eviter de l'ecraser."
    ),
    call. = FALSE
  )
}

# La licence doit etre initialisee avant la creation du premier objet rSMILE.
suppressPackageStartupMessages(library(rSMILE))
source(license_file, local = globalenv())

net <- Network()
net$readFile(model_file)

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

carbon_target_node <- "Carbone_ds_sol"

agronomic_output_nodes <- c(
  "Production_biomasse",
  "Biomasse_exportee",
  "nutriments_disponibles",
  "Quantite_intrants"
)

output_nodes <- c(
  carbon_target_node,
  agronomic_output_nodes
)

all_nodes <- net$getAllNodeIds()

missing_nodes <- setdiff(
  c(input_nodes, output_nodes),
  all_nodes
)

if (length(missing_nodes) > 0L) {
  stop(
    paste0(
      "Noeuds introuvables dans le reseau :\n- ",
      paste(missing_nodes, collapse = "\n- ")
    ),
    call. = FALSE
  )
}

# Certains fichiers XDSL contiennent deja un ou plusieurs noeuds cibles.
# Dans ce cas, SMILE ne calcule pas necessairement la valeur des autres noeuds.
# Declarer explicitement toutes les sorties garantit que leur distribution
# posterieure sera actualisee par updateBeliefs().
for (node_id in output_nodes) {
  if (!net$isTarget(node_id)) {
    net$setTarget(
      node_id,
      TRUE
    )
  }
}

# Verifier que les onze variables sont bien des noeuds racines.
non_root_nodes <- input_nodes[
  vapply(
    input_nodes,
    function(node_id) {
      length(net$getParentIds(node_id)) > 0L
    },
    logical(1L)
  )
]

if (length(non_root_nodes) > 0L) {
  stop(
    paste0(
      "Les noeuds suivants ne sont pas des noeuds racines :\n- ",
      paste(non_root_nodes, collapse = "\n- "),
      "\nIl ne faut pas remplacer leur table conditionnelle."
    ),
    call. = FALSE
  )
}

input_outcomes <- setNames(
  lapply(
    input_nodes,
    function(node_id) net$getOutcomeIds(node_id)
  ),
  input_nodes
)

empty_nodes <- names(input_outcomes)[
  lengths(input_outcomes) == 0L
]

if (length(empty_nodes) > 0L) {
  stop(
    paste0(
      "Aucune modalite trouvee pour :\n- ",
      paste(empty_nodes, collapse = "\n- ")
    ),
    call. = FALSE
  )
}

new_nodes <- c(
  "Residus_culture",
  "Frequence_parcage_n",
  "Taille_troupeau_parc",
  "Type_sol"
)

wrong_new_counts <- new_nodes[
  lengths(input_outcomes[new_nodes]) != 3L
]

if (length(wrong_new_counts) > 0L) {
  stop(
    paste0(
      "Trois modalites etaient attendues pour les noeuds suivants :\n- ",
      paste(wrong_new_counts, collapse = "\n- "),
      "\nModalites lues dans le XDSL :\n",
      paste(
        vapply(
          wrong_new_counts,
          function(node_id) {
            paste0(
              node_id,
              " = ",
              paste(input_outcomes[[node_id]], collapse = ", ")
            )
          },
          character(1L)
        ),
        collapse = "\n"
      )
    ),
    call. = FALSE
  )
}

modalities_table <- do.call(
  rbind,
  lapply(
    input_nodes,
    function(node_id) {
      data.frame(
        node = node_id,
        order = seq_along(input_outcomes[[node_id]]),
        outcome_id = input_outcomes[[node_id]],
        stringsAsFactors = FALSE,
        check.names = FALSE
      )
    }
  )
)

utils::write.csv(
  modalities_table,
  metadata_file,
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

cat("Modalites lues dans le modele :\n")

for (node_id in input_nodes) {
  cat(
    sprintf(
      "- %s : %s\n",
      node_id,
      paste(input_outcomes[[node_id]], collapse = ", ")
    )
  )
}

factorial_arguments <- c(
  input_outcomes,
  list(
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
)

design <- do.call(
  expand.grid,
  factorial_arguments
)

names(design) <- input_nodes
number_of_runs <- nrow(design)

cat(
  paste0(
    "\nNombre total de configurations : ",
    format(number_of_runs, big.mark = " ", scientific = FALSE),
    "\nCSV en cours de calcul : ",
    normalizePath(partial_csv, winslash = "/", mustWork = FALSE),
    "\nCSV final : ",
    normalizePath(output_csv, winslash = "/", mustWork = FALSE),
    "\n"
  )
)

normalize_id <- function(x) {
  transliterated <- iconv(
    x,
    from = "",
    to = "ASCII//TRANSLIT"
  )
  transliterated[is.na(transliterated)] <- x[is.na(transliterated)]
  tolower(gsub("[^[:alnum:]]+", "", transliterated))
}

normalize_column_id <- function(x) {
  transliterated <- iconv(
    x,
    from = "",
    to = "ASCII//TRANSLIT"
  )
  transliterated[is.na(transliterated)] <- x[is.na(transliterated)]
  normalized <- tolower(
    gsub("[^[:alnum:]]+", "_", transliterated)
  )
  normalized <- gsub("^_+|_+$", "", normalized)
  normalized[normalized == ""] <- "modalite"
  normalized
}

expected_target_outcomes <- c(
  entree = "entree",
  stable = "stable",
  sortie = "sortie"
)

build_output_specification <- function(node_id) {
  outcome_ids <- net$getOutcomeIds(node_id)
  
  if (length(outcome_ids) == 0L) {
    stop(
      paste0(
        "Aucune modalite trouvee pour le noeud de sortie : ",
        node_id
      ),
      call. = FALSE
    )
  }
  
  if (identical(node_id, carbon_target_node)) {
    positions <- match(
      expected_target_outcomes,
      normalize_id(outcome_ids)
    )
    
    if (anyNA(positions)) {
      stop(
        paste0(
          "Impossible d'identifier entree, stable et sortie dans ",
          node_id, ". Modalites trouvees : ",
          paste(outcome_ids, collapse = ", ")
        ),
        call. = FALSE
      )
    }
    
    selected_outcomes <- outcome_ids[positions]
    csv_columns <- names(expected_target_outcomes)
  } else {
    positions <- seq_along(outcome_ids)
    selected_outcomes <- outcome_ids
    csv_columns <- paste0(
      normalize_column_id(node_id),
      "__",
      normalize_column_id(selected_outcomes)
    )
    csv_columns <- make.unique(
      csv_columns,
      sep = "__"
    )
  }
  
  list(
    node_id = node_id,
    positions = positions,
    outcome_ids = selected_outcomes,
    csv_columns = csv_columns
  )
}

output_specifications <- setNames(
  lapply(
    output_nodes,
    build_output_specification
  ),
  output_nodes
)

output_columns <- unlist(
  lapply(
    output_specifications,
    function(specification) specification$csv_columns
  ),
  use.names = FALSE
)

if (anyDuplicated(output_columns)) {
  stop(
    paste0(
      "Certaines colonnes de sortie ont le meme nom : ",
      paste(
        unique(output_columns[duplicated(output_columns)]),
        collapse = ", "
      )
    ),
    call. = FALSE
  )
}

output_modalities_table <- do.call(
  rbind,
  lapply(
    output_specifications,
    function(specification) {
      data.frame(
        node = specification$node_id,
        order = seq_along(specification$outcome_ids),
        outcome_id = specification$outcome_ids,
        csv_column = specification$csv_columns,
        stringsAsFactors = FALSE,
        check.names = FALSE
      )
    }
  )
)

utils::write.csv(
  output_modalities_table,
  output_metadata_file,
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

cat("\nSorties enregistrees :\n")

for (node_id in output_nodes) {
  specification <- output_specifications[[node_id]]
  
  cat(
    sprintf(
      "- %s : %s\n",
      node_id,
      paste(
        paste0(
          specification$outcome_ids,
          " -> ",
          specification$csv_columns
        ),
        collapse = ", "
      )
    )
  )
}

design_signature <- paste(
  c(
    vapply(
      input_nodes,
      function(node_id) {
        paste(
          "input",
          node_id,
          paste(input_outcomes[[node_id]], collapse = ";"),
          sep = "="
        )
      },
      character(1L)
    ),
    vapply(
      output_specifications,
      function(specification) {
        paste(
          "output",
          specification$node_id,
          paste(specification$outcome_ids, collapse = ";"),
          paste(specification$csv_columns, collapse = ";"),
          sep = "="
        )
      },
      character(1L)
    )
  ),
  collapse = "|"
)

output_values <- matrix(
  NA_real_,
  nrow = number_of_runs,
  ncol = length(output_columns),
  dimnames = list(
    NULL,
    output_columns
  )
)

start_row <- 1L

if (file.exists(checkpoint_file)) {
  checkpoint <- readRDS(checkpoint_file)
  
  checkpoint_valid <- is.list(checkpoint) &&
    identical(checkpoint$signature, design_signature) &&
    identical(checkpoint$number_of_runs, number_of_runs) &&
    is.matrix(checkpoint$output_values) &&
    identical(dim(checkpoint$output_values), dim(output_values))
  
  if (!checkpoint_valid) {
    stop(
      paste0(
        "Le point de reprise ne correspond pas au plan actuel : ",
        checkpoint_file, "\n",
        "Renommez-le ou supprimez-le apres verification."
      ),
      call. = FALSE
    )
  }
  
  output_values <- checkpoint$output_values
  start_row <- checkpoint$last_completed + 1L
  
  cat(
    sprintf(
      "Reprise apres la configuration %s.\n",
      format(
        checkpoint$last_completed,
        big.mark = " ",
        scientific = FALSE
      )
    )
  )
}

save_checkpoint <- function(last_completed) {
  saveRDS(
    list(
      signature = design_signature,
      number_of_runs = number_of_runs,
      last_completed = as.integer(last_completed),
      output_values = output_values
    ),
    checkpoint_file,
    compress = FALSE
  )
}

write_partial_results <- function(last_completed) {
  completed_rows <- seq_len(last_completed)
  partial_results <- cbind(
    design[completed_rows, , drop = FALSE],
    as.data.frame(
      output_values[completed_rows, , drop = FALSE],
      check.names = FALSE
    )
  )
  
  temporary_partial_csv <- paste0(partial_csv, ".tmp")
  
  utils::write.csv(
    partial_results,
    temporary_partial_csv,
    row.names = FALSE,
    fileEncoding = "UTF-8"
  )
  
  if (file.exists(partial_csv)) {
    unlink(partial_csv)
  }
  
  if (!file.rename(temporary_partial_csv, partial_csv)) {
    stop(
      paste0(
        "Impossible d'actualiser le tableau provisoire : ",
        partial_csv
      ),
      call. = FALSE
    )
  }
  
  invisible(NULL)
}

net$clearAllEvidence()
last_completed <- start_row - 1L
start_time <- Sys.time()

# Creer le tableau immediatement, meme s'il ne contient encore que l'en-tete.
# Lors d'une reprise, cette operation le synchronise avec le point de reprise.
write_partial_results(last_completed)

simulation_error <- tryCatch(
  {
    if (start_row <= number_of_runs) {
      for (row_index in seq.int(start_row, number_of_runs)) {
        for (node_id in input_nodes) {
          net$setEvidence(
            node_id,
            design[[node_id]][row_index]
          )
        }
        
        net$updateBeliefs()
        
        for (node_id in output_nodes) {
          specification <- output_specifications[[node_id]]
          beliefs <- net$getNodeValue(node_id)
          
          output_values[
            row_index,
            specification$csv_columns
          ] <- beliefs[specification$positions]
        }
        
        last_completed <- row_index
        
        if (
          row_index %% checkpoint_every == 0L ||
          row_index == number_of_runs
        ) {
          save_checkpoint(row_index)
          write_partial_results(row_index)
          
          elapsed_minutes <- as.numeric(
            difftime(
              Sys.time(),
              start_time,
              units = "mins"
            )
          )
          
          cat(
            sprintf(
              "[%s] %s / %s configurations (%.1f%%, %.1f min)\n",
              format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
              format(row_index, big.mark = " ", scientific = FALSE),
              format(number_of_runs, big.mark = " ", scientific = FALSE),
              100 * row_index / number_of_runs,
              elapsed_minutes
            )
          )
        }
      }
    }
    
    NULL
  },
  interrupt = function(error) {
    save_checkpoint(last_completed)
    if (last_completed > 0L) {
      try(
        write_partial_results(last_completed),
        silent = TRUE
      )
    }
    error
  },
  error = function(error) {
    save_checkpoint(last_completed)
    if (last_completed > 0L) {
      try(
        write_partial_results(last_completed),
        silent = TRUE
      )
    }
    error
  }
)

net$clearAllEvidence()

if (!is.null(simulation_error)) {
  stop(
    paste0(
      "Simulation interrompue apres la ligne ", last_completed, ".\n",
      "Le point de reprise a ete enregistre dans : ",
      checkpoint_file, "\n",
      "Message initial : ", conditionMessage(simulation_error)
    ),
    call. = FALSE
  )
}

if (anyNA(output_values)) {
  stop(
    "La simulation est terminee, mais certaines sorties sont manquantes.",
    call. = FALSE
  )
}

probability_errors <- vapply(
  output_specifications,
  function(specification) {
    max(
      abs(
        rowSums(
          output_values[
            ,
            specification$csv_columns,
            drop = FALSE
          ]
        ) - 1
      )
    )
  },
  numeric(1L)
)

probability_error <- max(probability_errors)

if (any(probability_errors > 1e-8)) {
  invalid_probability_nodes <- names(
    probability_errors[probability_errors > 1e-8]
  )
  
  stop(
    paste0(
      "Les probabilites ne somment pas a 1 pour :\n- ",
      paste(
        paste0(
          invalid_probability_nodes,
          " (erreur = ",
          format(
            probability_errors[invalid_probability_nodes],
            scientific = TRUE
          ),
          ")"
        ),
        collapse = "\n- "
      )
    ),
    call. = FALSE
  )
}

final_results <- cbind(
  design,
  as.data.frame(
    output_values,
    check.names = FALSE
  )
)

temporary_csv <- paste0(output_csv, ".tmp")

utils::write.csv(
  final_results,
  temporary_csv,
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

if (!file.rename(temporary_csv, output_csv)) {
  stop(
    paste0(
      "Impossible de publier le CSV final. Le fichier temporaire est : ",
      temporary_csv
    ),
    call. = FALSE
  )
}

if (file.exists(checkpoint_file)) {
  unlink(checkpoint_file)
}

if (file.exists(partial_csv)) {
  unlink(partial_csv)
}

cat(
  paste0(
    "\nSimulation terminee.\n",
    "Resultats : ", normalizePath(output_csv), "\n",
    "Modalites d'entree : ", normalizePath(metadata_file), "\n",
    "Modalites de sortie : ", normalizePath(output_metadata_file), "\n",
    "Erreurs maximales sur les sommes de probabilites :\n",
    paste(
      paste0(
        "- ",
        names(probability_errors),
        " : ",
        format(probability_errors, scientific = TRUE)
      ),
      collapse = "\n"
    ),
    "\n"
  )
)
