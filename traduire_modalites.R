traduire_modalites <- function(data) {
  
  data %>%
    mutate(
      modalite_originale = modalite,
      
      # Normalisation pour gérer accents, majuscules et tirets
      modalite_code = iconv(
        modalite,
        from = "",
        to = "ASCII//TRANSLIT"
      ),
      
      modalite_code = if_else(
        is.na(modalite_code),
        modalite,
        modalite_code
      ),
      
      modalite_code = tolower(
        gsub(
          "[^a-zA-Z0-9]+",
          "",
          modalite_code
        )
      ),
      
      modalite_en = case_when(
        
        # ------------------------------------------------------------
        # Annual crop
        # ------------------------------------------------------------
        
        variable == "Culture_annuelle" &
          modalite_code == "cereales" ~
          "Cereals",
        
        variable == "Culture_annuelle" &
          modalite_code == "legumineuses" ~
          "Legumes",
        
        variable == "Culture_annuelle" &
          modalite_code == "maraichage" ~
          "Vegetables",
        
        # ------------------------------------------------------------
        # Associated crop
        # ------------------------------------------------------------
        
        variable == "Culture_associee" &
          modalite_code == "aucune" ~
          "None",
        
        variable == "Culture_associee" &
          modalite_code == "bissap" ~
          "Roselle",
        
        variable == "Culture_associee" &
          modalite_code == "cereales" ~
          "Cereals",
        
        variable == "Culture_associee" &
          modalite_code == "legumineuses" ~
          "Legumes",
        
        # ------------------------------------------------------------
        # Mineral fertilizer
        # ------------------------------------------------------------
        
        variable == "Engrais_mineraux" &
          modalite_code == "fort" ~
          "High",
        
        variable == "Engrais_mineraux" &
          modalite_code == "moyen" ~
          "Medium",
        
        variable == "Engrais_mineraux" &
          modalite_code == "faible" ~
          "Low",
        
        variable == "Engrais_mineraux" &
          modalite_code == "nul" ~
          "No fertilizer",
        
        # ------------------------------------------------------------
        # Annual expenses
        # ------------------------------------------------------------
        
        variable == "Depenses_annuelles" &
          modalite_code %in% c(
            "exceptionnelle",
            "exceptionnelles",
            "exeptionnelle",
            "exeptionnelles"
          ) ~
          "Exceptional",
        
        variable == "Depenses_annuelles" &
          modalite_code %in% c(
            "normale",
            "normales"
          ) ~
          "Normal",
        
        # ------------------------------------------------------------
        # Previous crop
        # ------------------------------------------------------------
        
        variable == "Culture_precedente" &
          modalite_code == "cereales" ~
          "Cereals",
        
        variable == "Culture_precedente" &
          modalite_code == "legumineuses" ~
          "Legumes",
        
        variable == "Culture_precedente" &
          modalite_code == "jachere" ~
          "Fallow",
        
        variable == "Culture_precedente" &
          modalite_code == "maraichage" ~
          "Vegetables",
        
        # ------------------------------------------------------------
        # Tree density
        # ------------------------------------------------------------
        
        variable == "Densite_arbre" &
          modalite_code == "forte" ~
          "High",
        
        variable == "Densite_arbre" &
          modalite_code == "moyenne" ~
          "Medium",
        
        variable == "Densite_arbre" &
          modalite_code == "faible" ~
          "Low",
        
        # ------------------------------------------------------------
        # Cattle fattening
        # ------------------------------------------------------------
        
        variable == "Embouche_bovine" &
          modalite_code == "une" ~
          "One animal",
        
        variable == "Embouche_bovine" &
          modalite_code %in% c(
            "supp2",
            "sup2"
          ) ~
          "More than two animals",
        
        variable == "Embouche_bovine" &
          modalite_code == "zero" ~
          "None",
        
        # ------------------------------------------------------------
        # Crop residues
        # ------------------------------------------------------------
        
        variable == "Residus_culture" &
          modalite_code %in% c(
            "exporte",
            "exportes"
          ) ~
          "Removed",
        
        variable == "Residus_culture" &
          grepl("^partiellement", modalite_code) ~
          "Partially retained",
        
        variable == "Residus_culture" &
          modalite_code %in% c(
            "laisse",
            "laisses"
          ) ~
          "Retained",
        
        # ------------------------------------------------------------
        # Penning frequency
        # ------------------------------------------------------------
        
        variable == "Frequence_parcage_n" &
          grepl("^frequ", modalite_code) ~
          "Frequent",
        
        variable == "Frequence_parcage_n" &
          modalite_code == "rare" ~
          "Rare",
        
        variable == "Frequence_parcage_n" &
          modalite_code == "jamais" ~
          "Never",
        
        # ------------------------------------------------------------
        # Penned herd size
        # ------------------------------------------------------------
        
        variable == "Taille_troupeau_parc" &
          modalite_code %in% c(
            "grand",
            "grande"
          ) ~
          "Large",
        
        variable == "Taille_troupeau_parc" &
          modalite_code %in% c(
            "moyen",
            "moyenne"
          ) ~
          "Medium",
        
        variable == "Taille_troupeau_parc" &
          modalite_code %in% c(
            "petit",
            "petite"
          ) ~
          "Small",
        
        # ------------------------------------------------------------
        # Soil type
        # ------------------------------------------------------------
        
        variable == "Type_sol" &
          modalite_code %in% c(
            "dekkdiorr",
            "dekkdior",
            "deckdior",
            "dekdior"
          ) ~
          "Deck-Dior",
        
        variable == "Type_sol" &
          modalite_code %in% c(
            "dekk",
            "deck",
            "dek"
          ) ~
          "Deck",
        
        variable == "Type_sol" &
          modalite_code %in% c(
            "dior",
            "diorr"
          ) ~
          "Dior",
        
        # Modalité non reconnue : conserver une version lisible
        TRUE ~ tools::toTitleCase(
          tolower(
            gsub("_+", " ", modalite)
          )
        )
      )
    ) %>%
    select(-modalite_code)
}