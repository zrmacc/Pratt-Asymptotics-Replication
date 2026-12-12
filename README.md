# Replication materials for *Asymptotic Inference for the Pratt Interaction Index*

Each figure and table has a directory named by its position in the manuscript. Its `analyze.R` script runs the simulation, statistical analysis, or quadrature. Its `render.R` script reads the resulting summaries and writes the PDF figure or LaTeX table. The library contains the shared simulation code and the PrattIndex 0.0.5 implementation from commit `ab0f1229a5b8bd359aaaba969913937b88178069`.

## Setup

Run the commands from the repository root. The workflows were checked on macOS with R 4.5.2. Install the dependencies and the bundled PrattIndex source into a repository-local R library.

```sh
mkdir -p .r-library
export R_LIBS_USER="$PWD/.r-library"
Rscript -e 'install.packages(c("arrow", "jsonlite", "digest", "ggplot2", "cowplot", "ggsci", "CompQuadForm", "Rcpp", "RcppArmadillo", "assertthat", "glue", "tidyselect"), repos = "https://cloud.r-project.org")'
R CMD INSTALL --clean lib/PrattIndex
```

The checked versions include ggplot2 4.0.2, cowplot 1.2.0, ggsci 4.1.0, and Arrow 22.0.0. Package installation requires a working R compilation toolchain. The workspace setup uses symbolic links on macOS or Linux.

## Reproduce the figures and tables

Run an item’s `analyze.R` script to generate its inputs in `work/`. Then run its `render.R` script to create the figure or table in `output/`. To use a different work directory, pass it as the first argument to both scripts. A renderer also accepts an output directory as its second argument.

### Figures

Run the figures in the order below to satisfy the input dependencies. Figure S2 uses the singular-null replicates generated for Figure 1. Figure 5 uses estimates derived for Figure S2 and runs four additional simulations. Several simulations take substantial compute time and disk space.

```sh
for item in figure1 figure2 figure3 figure4 figure6 figure7 figureS1 figureS2 figure5; do
  Rscript "$item/analyze.R" || exit 1
  Rscript "$item/render.R" || exit 1
done
```

Figures 1, 4, 6, and 7 also accept a second analysis argument of `1` through `6` to run one shard. Run the `validate` action before sharding Figures 4 and 6. After all six shards finish, run `merge` before rendering. With no second argument, each script performs its required stages in sequence.

| Figure | Simulation or analysis |
| --- | --- |
| 1 | Regular- and singular-null sampling distributions. |
| 2 | Influence-function linearization and jackknife comparisons. |
| 3 | Regular-null size and power benchmark. |
| 4 | Strict-global-null distributions for centered and noncentered designs. |
| 5 | Standardized Pratt estimator densities across eight settings. |
| 6 | Asymmetric regular-null calibration. |
| 7 | Mean paired differences between Pratt-Wald and coefficient-Wald statistics. |
| S1 | Strict-global-null calibration at five sample sizes. |
| S2 | Gaussian reference validation at three regular nulls and the singular null. |

### Tables

Tables 1 and S2 use the public spirometry CSV from Vanderbilt. Table 1 reports the age-first increments in model R² and its analysis prints the two interaction tests. Table S2 compares both orders of main-effect entry with the Pratt decomposition. Table S1 computes the limiting rejection rates by numerical integration and Gauss–Hermite quadrature.

```sh
Rscript table1/analyze.R
Rscript table1/render.R

Rscript tableS1/analyze.R
Rscript tableS1/render.R

Rscript tableS2/analyze.R
Rscript tableS2/render.R
```

To analyze a local copy of [Vanderbilt’s FEV.csv](https://hbiostat.org/data/repo/FEV.csv), pass its path as the second analysis argument.

```sh
Rscript table1/analyze.R work /path/to/FEV.csv
Rscript table1/render.R
Rscript tableS2/analyze.R work /path/to/FEV.csv
Rscript tableS2/render.R
```

Run `shasum -a 256 -c inputs/SHA256SUMS` from the repository root to verify the table templates.
