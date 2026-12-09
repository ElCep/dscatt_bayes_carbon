#!/usr/bin/env bash

set -euo pipefail

# Se placer dans le dossier contenant ce script.
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

echo "1/5 — Génération des scénarios"

Rscript \
  01_generer_scenarios_bn_11_facteurs.R \
  dscatt_bn_network.xdsl \
  bn_resultats_11_facteurs.csv \
  License.R \
  5000

echo "2/5 — Analyse de sensibilité"

Rscript \
  02_analyse_sensibilite_bn.R \
  bn_resultats_11_facteurs.csv \
  resultats_sensibilite_11_facteurs

echo "Traitement terminé."
echo "Simulations : $SCRIPT_DIR/bn_resultats_11_facteurs.csv"
echo "Analyse : $SCRIPT_DIR/resultats_sensibilite_11_facteurs"

echo "3/5 — Ternary analysis and ILR-PCA"

Rscript 03_ggterngraph.R

echo "4/5 — Agronomic sufficiency analysis"

Rscript 04__analyse_viabilite_bn.R \
  bn_resultats_11_facteurs.csv \
  resultats_viabilite_bn

echo "5/5 — Fertilizer vulnerability and redesign"

Rscript 06_figures_ternaires_fragilite_engrais.R \
  bn_resultats_11_facteurs.csv \
  resultats_ternaires_fragilite
