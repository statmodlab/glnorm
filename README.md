# glnorm

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25169270.svg)](https://doi.org/10.5281/zenodo.25169270)
[![License: GPL-3](https://img.shields.io/badge/License-GPL--3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0.html)

`glnorm` is an R package for the generalized Lambert-normal (GLN) distribution, a four-parameter continuous probability model capable of representing unimodal and bimodal densities without an explicit finite-mixture representation.

The package provides tools for probability evaluation, random generation, distributional moments, geometric shape analysis, maximum likelihood estimation, model comparison, and parametric bootstrap goodness-of-fit assessment.

## Installation

To install the package from a local copy of the source repository, run the following commands from its root directory:

```r
install.packages("remotes")
remotes::install_local(".")
library(glnorm)
```

The package can also be installed from GitHub using:

```r
remotes::install_github("statmodlab/glnorm")
library(glnorm)
```

To install the archived version, use `remotes::install_github("statmodlab/glnorm", ref = "v0.1.0")`. Installing the package is sufficient for its statistical functions; reproducing the manuscript also requires the full repository, including the archived results.

## Main functions

| Purpose | Functions |
| --- | --- |
| Probability evaluation and random generation | `dGLN()`, `pGLN()`, `qGLN()`, `rGLN()` |
| Distributional moments | `momentsGLN()`, `momentGLN()`, `meanGLN()`, `varGLN()`, `skewnessGLN()` |
| Geometric shape analysis | `gln_shape_profiles()`, `shapeGLN()`, `stationaryGLN()`, `inflectionGLN()`, `modesGLN()` |
| Maximum likelihood estimation | `fitGLN_mle()` |
| Model comparison | `compareGLNmodels()` |
| Goodness-of-fit assessment | `gofGLN()` |

## Basic usage

Evaluate the density, cumulative distribution function, and quantile function:

```r
dGLN(0, mu = 0, sigma = 1, alpha = 5, beta = 25)
pGLN(0, mu = 0, sigma = 1, alpha = 5, beta = 25)
qGLN(0.5, mu = 0, sigma = 1, alpha = 5, beta = 25)
```

Generate observations and display their histogram:

```r
set.seed(2026)
x <- rGLN(500, alpha = 5, beta = 25)
hist(x, probability = TRUE, breaks = 20)
```

## Distributional moments

```r
momentsGLN(alpha = 5, beta = 25)
meanGLN(alpha = 5, beta = 25)
varGLN(alpha = 5, beta = 25)
skewnessGLN(alpha = 5, beta = 25)
```

## Geometric shape analysis

The geometric analysis identifies stationary and inflection points and classifies the density according to its detected shape. The configuration below has two local maxima, one local minimum, and four inflection points (B4).

```r
shp <- shapeGLN(alpha = 5, beta = 25)
print(shp)
summary(shp)
plot(shp)
```

## Maximum likelihood estimation

The estimation procedure uses multi-start numerical optimization and diagnostic checks of candidate solutions.

```r
fit <- fitGLN_mle(
  x,
  seed = 2026L,
  n_screen = 24L,
  n_final = 8L,
  verbose = FALSE
)

summary(fit)
coef(fit)
vcov(fit)
logLik(fit)
confint(fit)
```

Numerical validation of a local solution does not constitute a guarantee of global optimality. Hessian-based inference should be interpreted in light of the numerical diagnostics and model identifiability.

## Model comparison

The default comparison includes the normal (N), generalized Lambert-normal (GLN), beta-normal (BN), alpha-beta-skew-normal (ABSN), alpha-beta-power-normal (ABPN), homoscedastic normal mixture (HMN), and two-component normal mixture (MN) models. The alpha-skew-normal (ASN) and Kumaraswamy-normal (KwN) models are also available through explicit selection.

```r
cmp <- compareGLNmodels(
  x,
  models = "all",
  sort_by = "AIC",
  seed = 2026L,
  n_screen = 24L,
  n_final = 8L,
  verbose = FALSE
)

print(cmp)
summary(cmp)
```

Display selected fitted densities over a histogram:

```r
plot(cmp, models = c("GLN", "ABSN", "MN"), breaks = 20)
```

Compare the empirical cumulative distribution function with the fitted GLN cumulative distribution function, without a legend (the default CDF model is GLN):

```r
plot(cmp, type = "cdf", legend = FALSE)
```

The plots reuse the fitted models without performing additional estimation.

## Goodness-of-fit assessment

The Kolmogorov-Smirnov, Cramer-von Mises, and Anderson-Darling statistics can be calibrated using a parametric bootstrap with parameter re-estimation. Sequential and parallel execution are supported.

```r
gof <- gofGLN(
  x,
  fit = fit,
  B = 10L,
  seed = 2026L,
  workers = 1L,
  valid = TRUE,
  time = TRUE
)
print(gof)
```

The small number of bootstrap replicates in this example is intended solely to demonstrate the interface. Use a substantially larger number (for example, `B = 1000L`) for an inferential analysis and inspect the proportion of validated replicates. For rounded observations, specify `round_digits` to reproduce the measurement precision in the bootstrap samples.

## Reproducibility scripts and results

The full source repository includes scripts and precomputed numerical results associated with the manuscript.

| Directory | Contents |
| --- | --- |
| `R/` | Statistical and computational functions |
| `inst/` | Scripts for figures, simulation studies, and data applications |
| `man/` | Package documentation |
| `results/` | Precomputed numerical results |

The scripts currently included are:

| Script | Purpose |
| --- | --- |
| `01_plot_density.R` | Representative GLN densities |
| `02_plot_shape_profiles.R` | Geometric shape profiles |
| `03_plot_shape_regions.R` | Shape regions in the parameter space |
| `04_plot_skewness.R` | Skewness analysis |
| `05_MonteCarlo_scenarioA.R` | Monte Carlo study, scenario A |
| `06_MonteCarlo_scenarioB.R` | Monte Carlo study, scenario B |
| `07_plots_scenarios.R` | Simulation results and comparative figures |
| `08_application1_swissbanknotes.R` | Swiss banknotes: bottom margin |
| `09_application2_penguins.R` | Penguins: bill depth |
| `10_application3_bicepsgirth.R` | Body dimensions: biceps girth |

### Reproducing the manuscript

Download or clone the full source repository and open its root directory in RStudio (or set it as the working directory in R). Install the package from that directory as described above. The application datasets require the optional packages:

```r
install.packages(c("mclust", "palmerpenguins", "openintro"))
```

Run the desired script individually from the repository root. For example:

```r
source("inst/01_plot_density.R")
source("inst/03_plot_shape_regions.R")
source("inst/07_plots_scenarios.R")
source("inst/08_application1_swissbanknotes.R")
```

The scripts use the installed `glnorm` package where needed. The simulation comparison script (07) uses base R and does not require prior execution of scripts 05 and 06. Figures are displayed through the R graphics device.

By default, scripts 03–06 and 08–10 use `force_recompute <- FALSE`. Scripts 03 and 04 load archived numerical results; scripts 05 and 06 recover stored Monte Carlo replicates and reconstruct performance summaries. Script 07 reads and validates the archived simulation results directly. Scripts 08–10 refit the competing models and recover the archived GLN bootstrap results after checking consistency with the fitted GLN model. They stop if the archived results are missing or incompatible rather than silently starting a new computational study.

The archive includes 74,000 Monte Carlo replicates and 3,000 requested bootstrap replicates across the three applications, together with the numerical studies of shape regions and skewness. The original `results/` directory is read-only in reproduction mode. This workflow was checked locally on Windows using R 4.6.2; file inventories and/or MD5 checksums were used to verify the preservation of the archived files.

### Running new studies

To explicitly repeat a numerical study, edit `force_recompute <- TRUE` in the configuration section of the corresponding script (03–06 or 08–10). New outputs are directed to `results_new/`, not `results/`.

- Scripts 03 and 04 create a fresh run directory for each new computation.
- Scripts 05, 06 and 08–10 use a persistent `run_id` (e.g., `"run_001"`). Keep the same identifier and configuration to resume an interrupted study; choose a new identifier for an independent study.
- Script 07 uses `run_id_A <- NULL` and `run_id_B <- NULL` by default to select the archived simulation results. Set either identifier to a completed compatible new simulation run to plot its results instead.

The default study sizes can be computationally intensive. The new-study and checkpoint-restart workflows have not yet undergone the same end-to-end validation as the reproduction workflow.

The `results/` directory is retained in the full source repository but excluded from the built R package. The `results_new/` directory is reserved for local computations and is not part of the distributed manuscript archive. Installing the package alone therefore does not provide the complete reproduction materials.

## Documentation

After loading the package, consult the help pages for arguments, return values, and additional examples:

```r
?dGLN
?momentsGLN
?shapeGLN
?fitGLN_mle
?compareGLNmodels
?gofGLN
```

## Repository and archived software

The public source repository is [statmodlab/glnorm](https://github.com/statmodlab/glnorm). The first release is available on [GitHub (v0.1.0)](https://github.com/statmodlab/glnorm/releases/tag/v0.1.0) and is permanently archived in Zenodo.

- All versions (concept DOI): [10.5281/zenodo.25169270](https://doi.org/10.5281/zenodo.25169270).
- Version 0.1.0: [10.5281/zenodo.25169271](https://doi.org/10.5281/zenodo.25169271).

For exact reproduction, download the full version 0.1.0 archive, including `results/`, rather than only the installed R package.

## Citation

Iriarte, Y. A. (2026). *glnorm: Generalized Lambert-Normal Distribution* (Version 0.1.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25169271

The package citation can also be obtained in R:

```r
citation("glnorm")
```

For reproducible research, cite the DOI of the specific software version used. The manuscript reference will be added when available.

## License

GNU General Public License version 3 (GPL-3), as declared in `DESCRIPTION`.
