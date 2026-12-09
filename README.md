# DSCATT — Bayesian network exploration and global sensitivity analysis

This repository provides a Bayesian network and R scripts for exploring the influence of agricultural practices and soil characteristics on soil-carbon outcomes within the DSCATT project.

The workflow systematically evaluates all combinations of eleven categorical input factors, computes posterior probability distributions for five network nodes, and performs a variance-based global sensitivity analysis of soil-carbon outcomes.

## 1. Repository contents

| File | Description |
| --- | --- |
| `dscatt_bn_network.xdsl` | Bayesian network in GeNIe/SMILE XDSL format, including its structure, states and probability tables. |
| `00_lancer_analyse.sh` | Bash launcher for the complete two-stage workflow. |
| `01_generer_scenarios_bn_11_facteurs.R` | Full factorial exploration of eleven root nodes with checkpointing. |
| `02_analyse_sensibilite_bn.R` | Global sensitivity analysis and generation of tables and figures. |
| `SmallExplo_rSMILE.R` | Historical seven-factor exploration using one-hot encoding and modifications of root-node probability distributions. Not required for the main workflow. |
| `traduire_modalites.R` | Optional helper function for translating French state labels into English. Not called by the main workflow. |
| `License.R` | User-specific rSMILE license file; must be supplied locally and must not be committed. |

## 2. Requirements

- R and `Rscript` available on the command line.
- [rSMILE](https://www.bayesfusion.com/) (BayesFusion), with a valid license and a package build compatible with your operating system and R version.
- `ggplot2` for sensitivity-analysis figures.
- Bash for the optional automated launcher (Linux, macOS or a compatible Windows environment).
- UTF-8 support to preserve the original French node identifiers.
- `dplyr` only if using the optional translation helper.

Install the CRAN dependencies in R:

```r
install.packages(c(
  "tidyverse",
  "ggplot2",
  "ggtern",
  "scales",
  "gridExtra"
))
# Optional:
install.packages("dplyr")
```

Obtain rSMILE from BayesFusion and follow its installation and licensing instructions. For a downloaded compatible package archive, the installation command is:

```r
install.packages("path/to/rSMILE_package_archive", repos = NULL)
```

Create a local file named `License.R` in the repository root, containing the complete `rSMILE::License(...)` call supplied by BayesFusion for your own license. The call must be executed before creating a network object.

Do not share this file or personal license credentials. Add `License.R` to `.gitignore`.

For analysis of an existing simulation CSV, neither rSMILE nor its license is required.

## 3. Running the workflow

Open a terminal in the directory containing the scripts and the XDSL file.

### Preparing the simulation datasets

To comply with GitHub file size limits, the large simulation datasets are distributed as gzip-compressed CSV files. Before running the analysis scripts, decompress the datasets using:

```
gzip -dk bn_resultats_11_facteurs.csv.gz
gzip -dk resultats_viabilite_bn/01_scenarios_classes_suffisance.csv.gz
```

Alternatively, compressed CSV files can be read directly in R using read.csv().

Compression is lossless and does not affect the numerical results or their reproducibility.

### Option A — Run everything

```bash
bash 00_lancer_analyse.sh
```

This first generates the simulation dataset, then performs the sensitivity analysis. The launcher stops if either stage fails.

### Option B — Run the two stages separately

**Stage 1: Full factorial exploration**

```bash
Rscript 01_generer_scenarios_bn_11_facteurs.R \\
  dscatt_bn_network.xdsl \\
  bn_resultats_11_facteurs.csv \\
  License.R \\
  5000
```

Arguments, in order:

1. XDSL network file.
2. Output CSV filename.
3. Local R license file.
4. Checkpoint interval (number of configurations; default: 5000).

The script reads state identifiers from the network itself, builds the full factorial design, sets evidence on the eleven root nodes, updates network beliefs, and records the posterior probabilities of the five selected output nodes for every configuration.

If interrupted, rerun the same command with the same model and arguments. The checkpoint allows the exploration to resume. Do not reuse a checkpoint after modifying the network, even if its node and state identifiers are unchanged.

The script refuses to overwrite an existing final simulation CSV. To repeat a completed exploration, choose a new output filename or archive the previous result first.

**Stage 2: Global sensitivity analysis**

```bash
Rscript 02_analyse_sensibilite_bn.R \\
  bn_resultats_11_facteurs.csv \\
  resultats_sensibilite_11_facteurs
```

Arguments: input simulation CSV and output directory. This stage reads the CSV without rerunning the Bayesian network. Always supply the input filename explicitly, since the script's default refers to a historical dataset.

## 4. Experimental design

The supplied XDSL file defines the following eleven categorical root nodes. The original identifiers are retained for compatibility with the network.

| Network node | Meaning | States (English description) | Number |
| --- | --- | --- | ---: |
| `Culture_annuelle` | Annual crop | Cereals, legumes, vegetables | 3 |
| `Culture_associée` | Associated crop | Cereals, legumes, roselle, none | 4 |
| `engrais_mineraux` | Mineral fertilizer | High, medium, low, none | 4 |
| `Depenses_annuelles` | Annual expenses | Exceptional, normal | 2 |
| `Culture_précédente` | Previous crop | Cereals, legumes, fallow, vegetables | 4 |
| `Densite_arbre` | Tree density | High, medium, low | 3 |
| `embouche_bovine` | Cattle fattening | None, one animal, `supp_2` (original state identifier) | 3 |
| `Residus_culture` | Crop residues | Retained, partially retained, exported | 3 |
| `Frequence_parcage_n` | Penning frequency | Frequent, rare, never | 3 |
| `Taille_troupeau_parc` | Penned herd size | Large, medium, small | 3 |
| `Type_sol` | Soil type | Dior, Dekk, Dekk-Dior | 3 |

The full factorial design contains **279,936 configurations** (3 × 4 × 4 × 2 × 4 × 3 × 3 × 3 × 3 × 3 × 3). Each combination is evaluated once. These are model configurations, not field observations or a sample of farms.

The exact state identifiers are exported automatically in the input-state metadata CSV. English descriptions above are explanatory labels, not replacements for the XDSL identifiers.

### Network outputs

| Network node | Meaning |
| --- | --- |
| `Carbone_ds_sol` | Soil-carbon outcomes: inputs (`entree`), stability (`stable`) and losses (`sortie`). |
| `Production_biomasse` | Biomass production |
| `Biomasse_exportee` | Biomass export |
| `nutriments_disponibles` | Available nutrients |
| `Quantite_intrants` | Quantity of inputs |

The three soil-carbon probabilities form a composition summing to one. The other four posterior distributions are exported for further analysis, but are not included in the supplied sensitivity-analysis script.

## 5. Sensitivity-analysis method

The analysis treats input factors as independent and their states as equally weighted in the full factorial design. It computes variance-based Sobol indices directly from conditional means over the enumerated configurations, rather than estimating them from a Monte Carlo sample.

- **S1 (first-order index):** share of output variance explained by a factor alone.
- **ST (total-order index):** share of variance attributable to a factor, including all interactions involving that factor.
- **ST − S1:** contribution involving interactions with other factors.
- **S2:** second-order interaction index for each pair of factors, calculated separately for each soil-carbon outcome.

For joint analysis of the three soil-carbon probabilities, the script applies an isometric log-ratio (ILR) transformation and aggregates variance across the two orthonormal ILR coordinates (Aitchison geometry). Zero probabilities are floored at `1e-10` and the composition is renormalized for the ILR calculation only.

The script also calculates the mean probability conditional on each factor state and its difference from the overall mean probability, providing information about the direction of associations within the model.

### Interpretation and limitations

These sensitivity indices describe the response of the specified Bayesian network under a uniform factorial exploration. They do not measure the empirical frequency of agricultural practices, demonstrate causal effects in the field, or quantify uncertainty in the conditional probability tables.

Some combinations may not correspond to feasible or frequently encountered agricultural situations. Interpretation should therefore distinguish the explored model space from observed farming systems.

Use the complete, non-duplicated factorial dataset for exact indices under the stated assumptions. The script issues warnings for incomplete or duplicated designs, but can continue computing indices; such results should not be interpreted as exact full-factorial indices.

## 6. Generated files

### Simulation outputs (repository root)

| File | Contents |
| --- | --- |
| `bn_resultats_11_facteurs.csv` | Final dataset: eleven input columns and fifteen posterior probability columns (one row per configuration). |
| `bn_resultats_11_facteurs_modalites.csv` | Input node identifiers, state order and exact state identifiers. |
| `bn_resultats_11_facteurs_sorties.csv` | Mapping from output nodes and states to CSV probability columns. |
| `bn_resultats_11_facteurs_en_cours.csv` | Temporary partial dataset, removed after successful completion. |
| `bn_resultats_11_facteurs.csv.checkpoint.rds` | Temporary restart state, removed after successful completion. |

The generator verifies that all five posterior distributions sum to one within numerical tolerance before writing the final CSV.

### Sensitivity-analysis outputs

The default launcher writes the following files to `resultats_sensibilite_11_facteurs/`:

| File | Contents |
| --- | --- |
| `00_diagnostic.txt` | Summary of the design and sensitivity rankings. |
| `01_sensibilite_globale_composition.csv` | Global compositional S1, ST and interaction contributions, with ranking. |
| `02_sensibilite_par_sortie.csv` | Sensitivity indices for each of the three soil-carbon probabilities. |
| `03_effets_moyens_modalites.csv` | Conditional mean probabilities and differences from overall means. |
| `04_interactions_deuxieme_ordre.csv` | Pairwise second-order indices for each soil-carbon probability. |
| `figure_1_sensibilite_globale.png` / `.pdf` | Global sensitivity ranking. |
| `figure_2_sensibilite_par_sortie.png` / `.pdf` | Heatmap of total-order sensitivity indices. |
| `figure_3_effets_modalites.png` / `.pdf` | Direction of effects associated with each input state. |

PNG figures are exported at 320 dpi; PDF versions are also provided.

## 7. Optional scripts

`SmallExplo_rSMILE.R` documents an earlier seven-factor exploration. It is not the recommended entry point for reproducing the eleven-factor analysis. The historical script references `atelier_avril_dscatt.xdsl`, which is not included in the supplied files; reproducing that historical run requires the corresponding model version.

`traduire_modalites.R` provides a standalone translation function for data frames with `variable` and `modalite` columns:

```r
library(dplyr)
source("traduire_modalites.R")
example_data <- data.frame(
  variable = "Culture_annuelle",
  modalite = "Cereales"
)
traduire_modalites(example_data)
```

The helper preserves the original state label and adds an English label. It is separate from the main analysis, which has its own labelling functions.

## 8. Reproducibility and citation

For an archival release accompanying a publication, retain the exact XDSL model, scripts, simulation dataset, sensitivity outputs and software versions used for the article. The following commands can document the R environment:

```r
sessionInfo()
packageVersion("rSMILE")
packageVersion("ggplot2")
```

Please cite the associated scientific article and the archived software/data release when reusing this material.

- Associated article: [insert full article reference and DOI].
- Archived release: [insert repository DOI, if available].

## 9. License

The materials in this repository are distributed under the following licenses:

Source code (R and Bash scripts): GNU General Public License version 2 (GPL-2.0-only).

Bayesian network model (XDSL file): Creative Commons Attribution 4.0 International (CC BY 4.0).

Simulation datasets and sensitivity analysis results: Creative Commons Attribution 4.0 International (CC BY 4.0).

Figures and documentation: Creative Commons Attribution 4.0 International (CC BY 4.0).

The rSMILE Bayesian inference engine is proprietary software developed by BayesFusion and is subject to its own licensing conditions. It is not distributed as part of this repository.

Users are kindly requested to cite the associated scientific publication and dataset when reusing the model, code, or simulation results in academic work.

# dscatt_bayes_carbon
