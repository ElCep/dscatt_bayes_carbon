# ======================================================================
# Analyse des simulations bayésiennes
#
# Objectifs :
#   1. Identifier les variables d'entrée les plus influentes.
#   2. Représenter l'effet de leurs modalités dans un diagramme ternaire.
#   3. Construire un gradient synthétique des réponses à partir d'une ACP
#      réalisée sur des coordonnées ILR.
#   4. Enregistrer automatiquement toutes les figures produites.
# ======================================================================


# ----------------------------------------------------------------------
# 0. Initialisation
# ----------------------------------------------------------------------

# tidyverse contient notamment dplyr, tidyr, readr et ggplot2.
library(tidyverse)
library(ggtern)

# Supprime les objets éventuellement présents dans l'environnement.
rm(list = ls())

# Dossier principal du projet.
# Il est généralement préférable d'utiliser un projet RStudio plutôt que
# setwd(), mais cette ligne est conservée pour rester proche du script initial.
setwd("~/Documents/CIRAD/2023/DSCATT/simu_bayesienne/")

# Fonction personnalisée servant à traduire les modalités.
source("traduire_modalites.R")

# Dossier dans lequel les figures seront enregistrées.
dossier_figures <- "figures_ternaire"

# recursive = TRUE permet de créer également les éventuels dossiers parents.
# showWarnings = FALSE évite un avertissement si le dossier existe déjà.
dir.create(
  dossier_figures,
  recursive = TRUE,
  showWarnings = FALSE
)

# Nombre de variables à représenter dans la figure ternaire.
# Utiliser 11 pour représenter toutes les variables d'entrée.
nombre_variables <- 6

# Nombre maximal de simulations affichées en arrière-plan.
nombre_points_fond <- 2500

# Graine aléatoire assurant la reproductibilité de l'échantillonnage.
graine_aleatoire <- 42


# ----------------------------------------------------------------------
# 1. Lecture des données
# ----------------------------------------------------------------------

# Résultats des simulations bayésiennes.
resultat <- read.csv(
  file = "bn_resultats_11_facteurs.csv",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Indices globaux de sensibilité.
sensibilite <- read.csv(
  file = file.path(
    "resultats_sensibilite_11_facteurs",
    "01_sensibilite_globale_composition.csv"
  ),
  check.names = FALSE,
  stringsAsFactors = FALSE
)


# ----------------------------------------------------------------------
# 2. Correspondance entre les variables de l'analyse et les colonnes CSV
# ----------------------------------------------------------------------

# À gauche : noms internes utilisés dans l'analyse de sensibilité.
# À droite : noms exacts des colonnes présentes dans le fichier de simulations.
input_columns <- c(
  Culture_annuelle     = "Culture_annuelle",
  Culture_associee     = "Culture_associée",
  Engrais_mineraux     = "engrais_mineraux",
  Depenses_annuelles   = "Depenses_annuelles",
  Culture_precedente   = "Culture_précédente",
  Densite_arbre        = "Densite_arbre",
  Embouche_bovine      = "embouche_bovine",
  Residus_culture      = "Residus_culture",
  Frequence_parcage_n  = "Frequence_parcage_n",
  Taille_troupeau_parc = "Taille_troupeau_parc",
  Type_sol             = "Type_sol"
)

# Transformation du vecteur de correspondance en tableau.
dictionnaire <- tibble(
  variable = names(input_columns),
  input_column = unname(input_columns)
)


# ----------------------------------------------------------------------
# 3. Vérification des colonnes nécessaires
# ----------------------------------------------------------------------

colonnes_resultat_attendues <- c(
  unname(input_columns),
  "entree",
  "sortie",
  "stable"
)

colonnes_resultat_manquantes <- setdiff(
  colonnes_resultat_attendues,
  names(resultat)
)

if (length(colonnes_resultat_manquantes) > 0) {
  stop(
    "Colonnes absentes du fichier de simulations : ",
    paste(colonnes_resultat_manquantes, collapse = ", ")
  )
}

colonnes_sensibilite_attendues <- c(
  "variable",
  "variable_label",
  "ST"
)

colonnes_sensibilite_manquantes <- setdiff(
  colonnes_sensibilite_attendues,
  names(sensibilite)
)

if (length(colonnes_sensibilite_manquantes) > 0) {
  stop(
    "Colonnes absentes du fichier de sensibilité : ",
    paste(colonnes_sensibilite_manquantes, collapse = ", ")
  )
}


# ----------------------------------------------------------------------
# 4. Sélection des variables les plus influentes
# ----------------------------------------------------------------------

# Les variables sont classées selon leur indice total de sensibilité ST.
# Seules les nombre_variables premières sont conservées.
selection <- sensibilite %>%
  inner_join(
    dictionnaire,
    by = "variable"
  ) %>%
  arrange(desc(ST)) %>%
  slice_head(n = nombre_variables) %>%
  mutate(
    # Texte utilisé comme titre de chaque facette.
    panel = sprintf(
      "%s\nST = %.2f",
      variable_label,
      ST
    )
  )

if (nrow(selection) == 0) {
  stop(
    "Aucune variable du fichier de sensibilité ne correspond ",
    "aux variables du dictionnaire."
  )
}


# ----------------------------------------------------------------------
# 5. Calcul du centre conditionnel de chaque modalité
# ----------------------------------------------------------------------

# Passage du format large au format long :
# une ligne est créée pour chaque combinaison simulation-variable.
centres_modalites <- resultat %>%
  pivot_longer(
    cols = all_of(unname(input_columns)),
    names_to = "input_column",
    values_to = "modalite"
  ) %>%
  
  # Association avec les noms internes des variables.
  inner_join(
    dictionnaire,
    by = "input_column"
  ) %>%
  
  # Conservation des variables sélectionnées uniquement.
  inner_join(
    selection %>%
      select(
        variable,
        variable_label,
        ST,
        panel
      ),
    by = "variable"
  ) %>%
  
  # Calcul de la composition moyenne pour chaque modalité.
  group_by(
    variable,
    variable_label,
    ST,
    panel,
    modalite
  ) %>%
  summarise(
    entree = mean(entree, na.rm = TRUE),
    sortie = mean(sortie, na.rm = TRUE),
    stable = mean(stable, na.rm = TRUE),
    .groups = "drop"
  )


# ----------------------------------------------------------------------
# 6. Calcul du centre global des simulations
# ----------------------------------------------------------------------

centre_global <- resultat %>%
  summarise(
    entree = mean(entree, na.rm = TRUE),
    sortie = mean(sortie, na.rm = TRUE),
    stable = mean(stable, na.rm = TRUE)
  )

# Ajout du centre global à chaque ligne.
# Ces coordonnées serviront de point de départ aux flèches.
centres_modalites <- centres_modalites %>%
  mutate(
    global_entree = centre_global$entree,
    global_sortie = centre_global$sortie,
    global_stable = centre_global$stable
  )

# Conservation de l'ordre décroissant des indices ST dans les facettes.
centres_modalites <- centres_modalites %>%
  mutate(
    panel = factor(
      panel,
      levels = selection$panel
    )
  )

# Une seule ligne par panneau suffit pour représenter le centre global.
centres_globaux <- centres_modalites %>%
  distinct(
    panel,
    global_entree,
    global_sortie,
    global_stable
  )


# ----------------------------------------------------------------------
# 7. Préparation du nuage de simulations en arrière-plan
# ----------------------------------------------------------------------

set.seed(graine_aleatoire)

fond <- resultat %>%
  slice_sample(
    n = min(nombre_points_fond, nrow(resultat))
  ) %>%
  select(
    entree,
    sortie,
    stable
  )

# Le même nuage de simulations est répété dans chaque facette.
fond <- tidyr::crossing(
  panel = selection$panel,
  fond
) %>%
  mutate(
    panel = factor(
      panel,
      levels = selection$panel
    )
  )


# ----------------------------------------------------------------------
# 8. Traduction des modalités
# ----------------------------------------------------------------------

# Cette fonction doit notamment créer la colonne "modalite_en",
# utilisée ensuite pour les étiquettes de la figure.
centres_modalites <- traduire_modalites(
  centres_modalites
)

if (!"modalite_en" %in% names(centres_modalites)) {
  stop(
    "La fonction traduire_modalites() doit produire ",
    "une colonne nommée 'modalite_en'."
  )
}


# ----------------------------------------------------------------------
# 9. Création de la figure ternaire
# ----------------------------------------------------------------------

figure_ternaire <- ggtern() +
  
  # Ensemble des simulations affiché en arrière-plan.
  geom_point(
    data = fond,
    aes(
      x = entree,
      y = sortie,
      z = stable
    ),
    colour = "grey65",
    alpha = 0.12,
    size = 0.5
  ) +
  
  # Flèche allant du centre global au centre de chaque modalité.
  geom_segment(
    data = centres_modalites,
    aes(
      x = global_entree,
      y = global_sortie,
      z = global_stable,
      xend = entree,
      yend = sortie,
      zend = stable
    ),
    colour = "#2878B5",
    linewidth = 0.8,
    arrow = grid::arrow(
      length = grid::unit(0.10, "inches"),
      type = "closed"
    )
  ) +
  
  # Centre moyen de l'ensemble des simulations.
  geom_point(
    data = centres_globaux,
    aes(
      x = global_entree,
      y = global_sortie,
      z = global_stable
    ),
    colour = "black",
    shape = 4,
    size = 3,
    stroke = 1.2
  ) +
  
  # Centre global
  geom_point(
    data = centres_globaux,
    aes(
      x = global_entree,
      y = global_sortie,
      z = global_stable
    ),
    colour = "black",
    shape = 4,
    size = 3,
    stroke = 1.2
  ) +
  
  # Centres des modalités
  geom_point(
    data = centres_modalites,
    mapping = ggtern::aes(
      x = entree,
      y = sortie,
      z = stable
    ),
    colour = "#D95F02",
    size = 3,
    inherit.aes = FALSE
  ) +
  
  # Placer le masque avant les étiquettes
  ggtern::geom_mask() +
  
  # Étiquettes des modalités
  geom_label(
    data = centres_modalites,
    mapping = ggtern::aes(
      x = entree,
      y = sortie,
      z = stable,
      label = as.character(modalite_en)
    ),
    inherit.aes = FALSE,
    colour = "#7F2704",
    position = "identity",
    fill = "white",
    size = 2.3,
    linewidth = 0.15,
    label.padding = grid::unit(0.08, "lines"),
    vjust = -0.5,
    show.legend = FALSE
  ) +
  
  facet_wrap(
    ~ panel,
    ncol = 3
  ) +
  
  # Lignes de référence correspondant à une proportion de 0,5.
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
    title = "Influence of input modalities on soil-carbon outcomes",
    subtitle = paste0(
      "Arrows connect the overall mean to modality-specific means; ",
      "ST indicates total sensitivity"
    )
  ) +
  
  theme_bw() +
  theme_showarrows() +
  theme_notitles() +
  theme(
    strip.text = element_text(size = 9),
    plot.title = element_text(face = "bold"),
    axis.title = element_blank()
  )

# Affichage dans la fenêtre graphique de RStudio.
print(figure_ternaire)


# ----------------------------------------------------------------------
# 10. Enregistrement de la figure ternaire
# ----------------------------------------------------------------------

ggsave(
  filename = file.path(
    dossier_figures,
    "figure_ternaire.png"
  ),
  plot = figure_ternaire,
  width = 12,
  height = 9,
  units = "in",
  dpi = 320,
  bg = "white"
)

# Version vectorielle adaptée à l'impression ou à la publication.
ggsave(
  filename = file.path(
    dossier_figures,
    "figure_ternaire.pdf"
  ),
  plot = figure_ternaire,
  width = 12,
  height = 9,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)


# ======================================================================
# ANALYSE EXPLORATOIRE PAR TRANSFORMATION ILR ET ACP
# ======================================================================


# ----------------------------------------------------------------------
# 11. Préparation de la composition
# ----------------------------------------------------------------------

# La composition est construite dans l'ordre :
# entrées, stabilité et sorties.
composition <- resultat %>%
  select(
    entree,
    stable,
    sortie
  ) %>%
  as.matrix()

# Une transformation logarithmique ne peut pas être appliquée aux zéros.
# Les valeurs nulles sont donc remplacées par une très petite valeur positive.
epsilon <- 1e-10
composition <- pmax(composition, epsilon)

# Fermeture de la composition :
# chaque ligne est ramenée à une somme égale à 1.
composition <- composition / rowSums(composition)


# ----------------------------------------------------------------------
# 12. Transformation ILR
# ----------------------------------------------------------------------

# Première coordonnée :
# opposition entre les entrées et la stabilité.
#
# Deuxième coordonnée :
# opposition entre la rétention du carbone
# (entrées et stabilité) et les pertes.
coordonnees_ilr <- cbind(
  entree_vs_stable =
    sqrt(1 / 2) *
    log(
      composition[, "entree"] /
        composition[, "stable"]
    ),
  
  retention_vs_pertes =
    sqrt(2 / 3) *
    log(
      sqrt(
        composition[, "entree"] *
          composition[, "stable"]
      ) /
        composition[, "sortie"]
    )
)


# ----------------------------------------------------------------------
# 13. Analyse en composantes principales
# ----------------------------------------------------------------------

acp_ilr <- prcomp(
  coordonnees_ilr,
  center = TRUE,
  scale. = FALSE
)

# Pourcentage de variance expliqué par chaque composante.
variance_expliquee <- 100 *
  acp_ilr$sdev^2 /
  sum(acp_ilr$sdev^2)

cat(
  "\nVariance expliquée par les composantes principales (%) :\n"
)
print(
  round(variance_expliquee, 2)
)

# Corrélation entre PC1 et les trois composantes originales.
correlations_pc1 <- cor(
  acp_ilr$x[, 1],
  composition
)

cat(
  "\nCorrélations entre PC1 et la composition :\n"
)
print(
  round(correlations_pc1, 3)
)


# ----------------------------------------------------------------------
# 14. Ajout du score PC1 aux simulations
# ----------------------------------------------------------------------

resultat_pc <- resultat %>%
  mutate(
    PC1 = acp_ilr$x[, 1],
    decile_PC1 = ntile(PC1, 10)
  )

# Comparaison des compositions moyennes aux deux extrémités de PC1.
comparaison_extremes_pc1 <- resultat_pc %>%
  filter(
    decile_PC1 %in% c(1, 10)
  ) %>%
  group_by(decile_PC1) %>%
  summarise(
    entree = mean(entree, na.rm = TRUE),
    stable = mean(stable, na.rm = TRUE),
    sortie = mean(sortie, na.rm = TRUE),
    .groups = "drop"
  )

cat(
  "\nComposition moyenne des premier et dernier déciles de PC1 :\n"
)
print(comparaison_extremes_pc1)


# ----------------------------------------------------------------------
# 15. Construction du profil moyen le long de PC1
# ----------------------------------------------------------------------

# PC1 est divisé en 20 classes de taille approximativement égale.
profil_pc1 <- resultat_pc %>%
  mutate(
    classe_PC1 = ntile(PC1, 20)
  ) %>%
  group_by(classe_PC1) %>%
  summarise(
    PC1 = mean(PC1, na.rm = TRUE),
    entree = mean(entree, na.rm = TRUE),
    stable = mean(stable, na.rm = TRUE),
    sortie = mean(sortie, na.rm = TRUE),
    .groups = "drop"
  )

# Passage au format long pour représenter les trois réponses
# dans une même figure.
profil_long <- profil_pc1 %>%
  pivot_longer(
    cols = c(
      entree,
      stable,
      sortie
    ),
    names_to = "sortie",
    values_to = "probabilite"
  )

# Classe de PC1 présentant la stabilité moyenne maximale.
maximum_stabilite <- profil_pc1 %>%
  slice_max(
    order_by = stable,
    n = 1,
    with_ties = FALSE
  )

# Texte calculé automatiquement à partir des résultats.
etiquette_maximum <- sprintf(
  "Maximum stability = %.3f",
  maximum_stabilite$stable
)


# ----------------------------------------------------------------------
# 16. Création de la figure du profil PC1
# ----------------------------------------------------------------------

figure_profil <- ggplot(
  profil_long,
  aes(
    x = PC1,
    y = probabilite,
    colour = sortie
  )
) +
  
  # Évolution moyenne de chaque réponse le long de PC1.
  geom_line(
    linewidth = 1.2
  ) +
  geom_point(
    size = 2
  ) +
  
  # Position du maximum de stabilité.
  geom_vline(
    xintercept = maximum_stabilite$PC1,
    linetype = "dashed",
    colour = "grey35"
  ) +
  
  # Mise en évidence du maximum.
  geom_point(
    data = maximum_stabilite,
    aes(
      x = PC1,
      y = stable
    ),
    inherit.aes = FALSE,
    colour = "#238B45",
    fill = "white",
    shape = 21,
    size = 4,
    stroke = 1.2
  ) +
  
  # Étiquette dont la valeur est calculée automatiquement.
  annotate(
    geom = "text",
    x = maximum_stabilite$PC1,
    y = maximum_stabilite$stable + 0.05,
    label = etiquette_maximum,
    size = 3.5
  ) +
  
  scale_colour_manual(
    values = c(
      entree = "#2878B5",
      stable = "#238B45",
      sortie = "#D95F02"
    ),
    labels = c(
      entree = "Carbon inputs",
      stable = "Carbon stability",
      sortie = "Carbon losses"
    )
  ) +
  
  labs(
    x = "Principal response gradient (PC1)",
    y = "Mean posterior probability",
    colour = NULL
  ) +
  
  theme_bw() +
  theme(
    legend.position = "top"
  )

# Affichage dans la fenêtre graphique.
print(figure_profil)


# ----------------------------------------------------------------------
# 17. Enregistrement de la figure du profil PC1
# ----------------------------------------------------------------------

ggsave(
  filename = file.path(
    dossier_figures,
    "figure_profil_PC1.png"
  ),
  plot = figure_profil,
  width = 10,
  height = 6,
  units = "in",
  dpi = 320,
  bg = "white"
)

ggsave(
  filename = file.path(
    dossier_figures,
    "figure_profil_PC1.pdf"
  ),
  plot = figure_profil,
  width = 10,
  height = 6,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)


# ----------------------------------------------------------------------
# 18. Message de confirmation
# ----------------------------------------------------------------------

message(
  "Analyse terminée. Les figures ont été enregistrées dans : ",
  normalizePath(dossier_figures)
)