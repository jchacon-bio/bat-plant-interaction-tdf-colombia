# Bat–plant interaction networks in Colombian tropical dry forests

Data and R code for **Structure and species centrality in bat–fruit interaction networks in Colombian tropical dry forests: a regional synthesis**.

[Zenodo archive](https://doi.org/10.5281/zenodo.25019281) · [GitHub repository](https://github.com/jchacon-bio/bat-plant-interaction-tdf-colombia)

## Repository contents

| File | Purpose |
| --- | --- |
| `data/matrix_interaction.xlsx` | Original interaction-record workbook (sheet `Hoja1`, including source and locality fields). |
| `data/study_level_interactions.csv` | **One compact long-format table for nine sources**; columns: `study_id`, abbreviated bat taxon, plant genus and documented interaction frequency. |
| `data/compiled_matrix.csv` | Pooled regional 23-bat × 29-plant quantitative matrix; rows = bats, columns = plant genera. |
| `analysis.R` | Reconstructs study matrices, validates totals, calculates network and taxon indices, generates Figures 2–4 and S1, and runs GAM, sensitivity and optional null-model analyses. |
| `README.md` | Data dictionary, running instructions and limitations. |

Supporting metadata: `CITATION.cff`, `.zenodo.json`, `LICENSE`. Generated figures/tables are written to `results/` when the script is executed and are **not committed as duplicate source files**.

## Run the analysis

Open an R session with the repository as working directory.

```r
install.packages(c("bipartite", "mgcv", "ggplot2",
                   "gridExtra", "ppcor", "vegan", "igraph",
                   "ggraph", "ggforce", "ggrepel"))
source("analysis.R")
```

For a quick pilot of the optional Patefield null-model comparisons (including QuanBiMo runs), first use `N_NULL=10`. For the manuscript-level run, set `N_NULL=1000` and inspect the warnings and valid replicate counts:

```r
Sys.setenv(RUN_NULLS = "true", N_NULL = "10") # change to "1000" for final inference
source("analysis.R")
Sys.unsetenv(c("RUN_NULLS", "N_NULL"))
```

The script generates `results/Figure2_bipartite.tiff` (600 dpi), `results/Figure3_modules.tiff` (600 dpi), `results/Figure4_GAM.tiff` and `results/Figure_S1_GAM.tiff` (300 dpi). Figure 3 uses `ggraph` and `ggforce::geom_mark_hull()` to colour groups of species according to the existing Dormann–Strauss/QuanBiMo partition. The network is positioned with a seeded Fruchterman–Reingold layout and uses weighted edges; it does not recalculate modules using Louvain. The palette has six specified colours and is extended automatically if more modules are found. Layout coordinates are not artificially cropped. These are regenerated outputs, not committed image duplicates; verify the final artwork against the manuscript.

A study-specific quantitative matrix can be regenerated within the R session using `study_matrix("AR001")` through `study_matrix("AR009")`. There is no need to store nine additional copies.

## Data provenance and validation

The dataset pools **736 accepted interaction records** from **nine sources and 12 localities**. The compiled matrix contains **23 bat taxa, 29 plant genera and 124 distinct observed bat–plant links**. The workbook includes records from the source material; 30 records without genus-level plant identification were excluded when assembling the analytic dataset.

`study_level_interactions.csv` has **172 nonzero source-level bat–plant pairs**, summed over each study; its frequencies total 736. The code reconstructs the pooled matrix from this file and checks exact agreement with `compiled_matrix.csv`.

**Taxon note:** the analytical matrices standardize the corresponding bat identification as `S. giannae`, following the taxonomic decision used in the analysis. The original workbook is retained as a source-data record. Future changes should be checked against the original sources.

**Statistical note:** the original exploratory R code labelled `nested(..., method = "NODF")` as weighted nestedness. The published script computes both unweighted NODF and weighted NODF separately. QuanBiMo is stochastic; recheck the final modularity, module membership and null-model statistics against the manuscript before declaring full numerical reproducibility.

**Code-validation status:** the updated script has not been executed end-to-end in a local R environment as part of repository preparation. Check `bipartite` version compatibility (especially `plotweb`), module assignments, and expected output before publication. Users should run it, check for package-version changes and compare outputs to the final manuscript.

### Original spreadsheet columns

`N-ARTICULO`, `REFERENCIA`, `CLASE`, `ORDEN`, first `FAMILIA/GENERO/ESPECIE` (bat taxonomy), `ESPECIE ABREVIADA`, `DEPARTAMENTO`, `MUNICIPIO`, `LOCALIDAD`, `LATITUD`, `LONGITUD`, second `FAMILIA/GENERO/ESPECIE` (plant taxonomy). Repeated column names in the Excel file should be renamed on import to avoid ambiguity.

### Source IDs

AR001–AR009 identify the nine bibliographic sources used in the compilation. The full original references and localities are recorded in `matrix_interaction.xlsx`; the IDs do **not** each represent a different locality (one source covers four localities).

## License and citation

See `LICENSE` and `CITATION.cff`. **Archived version 1.1.0:** [Zenodo DOI 10.5281/zenodo.25019281](https://doi.org/10.5281/zenodo.25019281). This is the DOI for the published release; later changes on the `main` branch are not automatically reflected in the archive until another release is published. The creator is listed as `Anonymous` for peer review, but the public GitHub owner and commit history may still disclose identity.
