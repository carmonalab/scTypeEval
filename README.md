# scTypeEval :microscope: :chart_with_upwards_trend:

[![](https://www.bioconductor.org/shields/build/release/bioc/scTypeEval.svg)](https://bioconductor.org/checkResults/release/bioc-LATEST/scTypeEval)
[![](https://www.bioconductor.org/shields/availability/release/scTypeEval.svg)](https://bioconductor.org/packages/release/bioc/html/scTypeEval.html)
[![](https://www.bioconductor.org/shields/years-in-bioc/scTypeEval.svg)](https://bioconductor.org/packages/release/bioc/html/scTypeEval.html)
[![](https://www.bioconductor.org/shields/downloads/release/scTypeEval.svg)](https://bioconductor.org/packages/stats/bioc/scTypeEval)
[![GitHub stars](https://img.shields.io/github/stars/carmonalab/scTypeEval?style=social)](https://github.com/carmonalab/scTypeEval/stargazers)

[![DOI](https://img.shields.io/badge/DOI-10.64898%2F2026.06.10.731285-blue)](https://doi.org/10.64898/2026.06.10.731285)

<p align="center">

<img src="docs/scTypeEval_logo.png" height="180"/>

</p>

## A Framework for Evaluating Single-Cell Transcriptomics Cell Type Annotations


Accurate cell type annotation is essential but difficult in single-cell RNA sequencing (**scRNA-seq**).  
- **Manual approaches** are time-consuming, subjective, and inconsistent.  
- **Automated classifiers** are faster but often fail to generalize across tissues, conditions, or closely related cell types.  
- A key limitation for both is the **lack of true ground truth** for benchmarking.  

**`scTypeEval`** provides a **ground-truth-agnostic framework** to systematically assess annotation quality using internal validation metrics.  
- Quantifies **inter-sample label consistency (ISC)**.  
- Identifies **ambiguous or misclassified populations**.  
- Enables reproducible **benchmarking of manual annotations, automated classifiers, or clustering results**.  

### :key: Key Features  

- **Ground-truth agnostic** – Evaluate annotations without external references.  
- **Cross-dataset benchmarking** – Assess consistency across samples and studies.  
- **Customizable** – Works with Seurat, SCE, or matrices; supports custom gene lists and parameters.  
- **Robust** – Sensitive to misclassification; reliable across batch effects, label granularity, and sample sizes.  

## Documentation & Resources

For comprehensive tutorials, detailed metric explanations, and real-world case studies, please visit our documentation website:  
**[scTypeEval Tutorials and Case Studies](https://carmonalab.github.io/scTypeEval_CaseStudies/)**

## Installation

Install `scTypeEval` from Bioconductor (recommended) or GitHub.

``` r
# Option 1 (recommended): Bioconductor/devel install (R >= 4.6.0)
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
BiocManager::install("scTypeEval")
```

``` r
# Option 2: Install GitHub releases
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}
# Installing without @<tag> pulls the current GitHub branch (R >= 4.6.0)
remotes::install_github("carmonalab/scTypeEval")

# R-4.3.0_prerelease installs the pre-release compatible with R >= 4.3.0
remotes::install_github("carmonalab/scTypeEval@R-4.3.0_prerelease")
```

### Typical install time on desktop computer

- Only scTypeEval package: **~10 seconds**.
- First-time Bioconductor install (including dependencies): typically **~5-10 minutes**.


<details>
<summary><strong>System requirements</strong></summary> 

This package is supported on macOS, Linux, and Windows through continuous integration and automated builds.

- **Operating systems (tested)**
  - Developed and tested locally on **macOS**.
  - **Bioconductor continuous checks**: package installation, examples, vignettes, and tests are run automatically on the Bioconductor build system across Linux, macOS, and Windows (release and devel).
  - **r-universe continuous builds**: automated source and binary builds are provided for Linux, macOS, Windows, and WebAssembly (wasm).
- **R version requirements**
  - Package requirement: **R >= 4.6.0** (see [`DESCRIPTION`](https://github.com/carmonalab/scTypeEval/blob/master/DESCRIPTION)).
  - Also tested in **R 4.3**, **R 4.4**, and **R 4.5** (pre-release branch/workflows).
- **Software dependencies**
  - Core dependencies and minimum versions are declared in [`DESCRIPTION`](https://github.com/carmonalab/scTypeEval/blob/master/DESCRIPTION) under `Imports`:
    - `Matrix (>= 1.6-5)`
    - `BiocParallel (>= 1.34.2)`
    - `dplyr (>= 1.1.4)`
    - `tidyr (>= 1.3.1)`
    - `scrapper (>= 1.6.0)`
    - `bluster (>= 1.12.0)`
    - `ggplot2 (>= 3.5.1)`
    - `ggrepel (>= 0.9.6)`
    - `cluster (>= 2.1.4)`
    - `SingleR (>= 2.4.1)`
    - `irlba (>= 2.3.5.1)`
    - `transport (>= 0.15-4)`
    - Base/recommended: `grDevices`, `methods`, `stats`, `utils`
- **Non-standard hardware**: None required.
</details>

## Usage

To run `scTypeEval` on your own data, follow the workflow below.

For complete runnable examples, see the repository vignettes:
- Full workflow vignette: [vignettes/scTypeEval.Rmd](https://github.com/carmonalab/scTypeEval/blob/master/vignettes/scTypeEval.Rmd) - Runtime: 16s
- Quick start vignette: [vignettes/quick-start.Rmd](https://github.com/carmonalab/scTypeEval/blob/master/vignettes/quick-start.Rmd) - Runtime: 2s

For larger datasets, runtime increases with dataset size (especially number of samples), feature space, and selected dissimilarity method:
- **Pseudobulk-based methods** are typically very fast (often milliseconds to seconds).
- **Reciprocal classification methods** from seconds to a few minutes.
- **Wasserstein-based methods** are usually slower and can require several minutes.

<details>
<summary><strong>1. Create scTypeEval object</strong></summary>

`scTypeEval` objects accept either a count matrix (rows as genes and columns as cells) and its corresponding metadata, a Seurat object, or a SingleCellExperiment (SCE) object. Metadata is expected to contain annotation labels and sample identifiers.

```r
library(scTypeEval)

# From count matrix and metadata dataframe
sceval <- create_scTypeEval(matrix = count_matrix,
                           metadata = metadata)

# From Seurat object
sceval <- create_scTypeEval(seurat_obj)

# From SCE object
sceval <- create_scTypeEval(sce)
```
</details>


<details>
<summary><strong>2. Process data </strong></summary> 

Process and normalize data stored in an `scTypeEval` object. 

This step aggregates, filters, and normalizes the count matrix, storing results as `data_assay` objects for single-cell and pseudobulk data.  

```r
# Run data processing on an scTypeEval object
sceval <- run_processing_data(
  scTypeEval = sceval,
  ident = "celltype",        # column in metadata defining identities (e.g. cell type)
  sample = "patient_id",     # column in metadata defining sample IDs
  min_samples = 5,           # minimum samples required to retain a cell type
  min_cells = 10            # minimum cells required per sample-celltype
)
```

</details>


<details>
<summary><strong>3. Obtain relevant features</strong></summary> 

Extract relevant features such as **highly variable genes (HVGs)** and **cell type marker genes**, or add custom gene lists.
Dissimilarity and subsequently consistency will be evaluated using these features.

```r
# Identify highly variable genes (HVGs)
sceval <- run_hvg(
  scTypeEval = sceval,
  var_method = "scrapper",   # method to compute HVGs
  ngenes = 2000,          # number of HVGs to retain
  sample = TRUE   # whether to perform sample-level blocking
)

# Identify marker genes per cell type
sceval <- run_gene_markers(
  scTypeEval = sceval,
  method = "scrapper.scoreMarkers", # supported: scrapper.scoreMarkers
  ngenes_celltype = 50          # max markers per cell type
)
```

Custom gene list may be also added using `add_gene_list()`.

</details>


<details>
<summary><strong>Optional: Add dimensional reduction embedding</strong></summary> 


Consistency metrics can be measured directly on relevant features selected earlier.  
However, for most methods, their computation in a **low-dimensional space** (e.g., PCA) speeds up the process while yielding very similar results.  

```r
sceval <- run_pca(
  scTypeEval = sceval,
  ndim = 30          # number of PCs
)
```

Alternatively, you can insert pre-computed embeddings (e.g., PCA, UMAP, t-SNE) using `add_dim_reduction()`.


</details>


<details>
<summary><strong>4. Compute dissimilarity across cell type and samples</strong></summary> 

The function `run_dissimilarity()` computes pairwise dissimilarities between cell types across samples stored in a `scTypeEval` object.  
You can choose among several strategies depending on whether you want to compare **cell type pseudobulk profiles**, **cell type single-cell distributions**, or **classification-based matches**.  

**Available methods include:**
- **`Pseudobulk:<distance>`** – computes distances between pseudobulk gene expression profiles.  
  Supported distances: *euclidean*, *cosine*, *pearson*.  
- **`WasserStein`** – computes Wasserstein distances between distributions of cells.  
- **`recip_classif:<method>`** – matches cells across groups using a classifier and computes dissimilarities.  
  Supported methods: *Match*, *Score*.  

By default, if `reduction = TRUE`, dissimilarity is computed on dimensional reduction embeddings (e.g. PCA).  
Set `reduction = FALSE` to instead compute dissimilarities on processed expression data.  


```r
# Euclidean distance based on pseudobulk aggregation
sceval <- run_dissimilarity(sceval,
                       method = "Pseudobulk:Euclidean",
                       reduction = FALSE) # whether to compute dissimilarities in low dimensional space

# Wasserstein distance on embeddings
sceval <- run_dissimilarity(sceval,
                       method = "WasserStein",
                       reduction = TRUE)

# Reciprocal Classification Match using SingleR classifier
sceval <- run_dissimilarity(sceval,
                       method = "recip_classif:Match",
                       reciprocal_classifier = "SingleR")
```

<details>
<summary>Visualize dissimilarity matrix</summary>

The function `plot_heatmap()` visualizes dissimilarity matrices stored in a scTypeEval object as annotated heatmaps.
This produces a ggplot2 heatmap with cell types grouped and optionally ordered by similarity or consistency.

```r
plot_heatmap(sceval,
            dissimilarity_slot = "recip_classif:Match",
            sort_consistency = "silhouette",
            sort_similarity = "Pseudobulk:Euclidean")
```

<p align="center">

<img src="docs/dissimilarity_heatmap.png" height="500"/>

</p>

</details>

</details>

<details>
<summary><strong>5. Compute consistency metrics</strong></summary> 

Evaluate inter-sample label consistency.

<details>
<summary>Consistency Metrics</summary>

`scTypeEval` supports a range of **internal validation metrics** to evaluate cell type annotation quality without external ground truth:

- **silhouette** – standard cohesion/separation score per cell type
- **2label_silhouette** – silhouette variant comparing "own type" vs. all others
- **NeighborhoodPurity** – fraction of K nearest neighbors sharing the same cell type
- **ward_PropMatch** – proportion of a cell type in its dominant cluster (Ward-based)
- **Orbital_medoid** – fraction of cells closer to their medoid than any other type’s medoid
- **Average_similarity** – within-cell type similarity relative to other types

Higher values indicate stronger internal consistency. Metrics can be computed per dissimilarity assay for downstream comparison across cell types, metrics, and methods.

</details>

``` r
consis <- get_consistency(scTypeEval,
                          dissimilarity_slot = "Pseudobulk:Euclidean", # indicate in which dissimilarity space compute metrics
                          consistency_metric = "silhouette" # choose consistency metric
                          )
```

Example of results table:

| celltype    | measure     | consistency_metric | dissimilarity_method     | ident     |
|------------|------------|------------------|------------------------|-----------|
| CD4.Tn     | -0.03104529 | silhouette       | Pseudobulk:Euclidean   | celltype  |
| CD4.Tstr   | -0.01739486 | silhouette       | Pseudobulk:Euclidean   | celltype  |
| CD4.Tfh    | 0.01741703  | silhouette       | Pseudobulk:Euclidean   | celltype  |
| CD4.Tcm    | 0.04147180  | silhouette       | Pseudobulk:Euclidean   | celltype  |
| CD8.t.Teff | 0.04487724  | silhouette       | Pseudobulk:Euclidean   | celltype  |
| CD4.Tctl   | 0.10953912  | silhouette       | Pseudobulk:Euclidean   | celltype  |
| CD8.Teff   | 0.09775360  | silhouette       | Pseudobulk:Euclidean   | celltype  |
| CD8.Tcm    | 0.10451983  | silhouette       | Pseudobulk:Euclidean   | celltype  |
| CD8.Tn     | 0.13723062  | silhouette       | Pseudobulk:Euclidean   | celltype  |
| CD8.Tstr   | 0.15740846  | silhouette       | Pseudobulk:Euclidean   | celltype  |
| CD4.Th17   | 0.24654894  | silhouette       | Pseudobulk:Euclidean   | celltype  |
| CD8.Tex    | 0.27483708  | silhouette       | Pseudobulk:Euclidean   | celltype  |
| CD4.Treg   | 0.26537602  | silhouette       | Pseudobulk:Euclidean   | celltype  |



</details>


## Recommended metrics

Based on our benchmark across **31 real scRNA-seq datasets**, we recommend the following ISC metric choices:

By default (and in the benchmark), these metrics are computed on **highly variable genes (HVGs) identified with `scrapper`** via `run_hvg(var_method = "scrapper")`.

In our benchmark we observed a trade-off: some metrics are more sensitive to **global, gradual signal degradation**, while others are more sensitive to **local structural inconsistencies/over-partitioning**, so we recommend using one from each class.

- **Local consistency (over-partitioning / fragmentation sensitive)**: `silhouette` in the **reciprocal-classification match** space (`recip_classif:Match`) — also the top-ranked overall choice in the benchmark.
- **Global consistency (signal degradation sensitive)**: `2label_silhouette` in **pseudobulk cosine** space (`Pseudobulk:Cosine`).
- **Integrated score**: combine local + global ISC score by taking the **geometric mean**. In some datasets with high granularity (e.g. only CD8+ T cells subsets) usage of only Local consistency is recommended.

<p align="center">

<img src="docs/benchmark_results.png" height="550"/>

</p>

### Minimal code to compute the recommended metrics on your own dataset:

```r
library(dplyr)
library(scTypeEval)

## Assumes you already created `sceval` and ran processing (see Usage above)

# Default feature space used in the benchmark: scrapper HVGs, sample-blocked,
# on single-cell data
# Also, we recommend removing from selected genes within HVG the black listed
# genes with high inter-sample variability
data(black_list)
bl <- list(black_list$TCR,
           black_list$Immunoglobulins,
           black_list$Ygenes) |>
       unlist()
       
sceval <- run_hvg(
  scTypeEval = sceval,
  var_method = "scrapper",
  ngenes = 2000,
  sample = TRUE,
  aggregation = "single-cell",
  black_list = bl
)

# Not affecting recip_classif:Match but for Pseudobulk-based metrics,
# computation in PCA space is faster with similar results
# (See Usage above to add dimensional reduction).

# (1) Overall best and local structure: silhouette in
# reciprocal-classification match space
sceval <- run_dissimilarity(
  sceval,
  method = "recip_classif:Match",
  reduction = FALSE
)
# (2) Complementary for global structure: 2-label silhouette 
# in pseudobulk cosine space
sceval <- run_dissimilarity(
  sceval,
  method = "Pseudobulk:Cosine",
  reduction = TRUE
)
# (3) Obtain consistency scores for computed dissimilarities and
# for silhouette and 2label_silhouette
isc <- get_consistency(
  sceval,
  dissimilarity_slot = c("recip_classif:Match", "Pseudobulk:Cosine"),
  consistency_metric = c("silhouette", "2label_silhouette")
)

# (4) Filter to obtain best combinations for each cell type
sel.methods <- c("local" = "silhouette | recip_classif:Match",
                "global" = "2label_silhouette | Pseudobulk:Cosine")

isc |>
  mutate(method.type = paste(consistency_metric,
                             dissimilarity_method,
                             sep = " | ")
                             ) |>
  filter(method.type %in% sel.methods)
```

## Reproduction instructions

To reproduce the manuscript benchmarking analyses and figures (task simulations + scoring helpers), use:

- [ISC_benchmark_reproducibility](https://github.com/carmonalab/ISC_benchmark_reproducibility)

This external repository contains the dedicated code and instructions for full quantitative reproduction.


## Citation  

If you use scTypeEval in your work, please cite the associated preprint:

Garnica J, Andreatta M, Carmona SJ (2026).
Evaluating cell type annotations in single-cell omics in the absence of ground truth.
bioRxiv. https://doi.org/10.64898/2026.06.10.731285

This work is currently available as a preprint; a peer-reviewed publication will be added when available. 

