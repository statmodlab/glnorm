# glnorm 0.1.0

## Initial release

- Implements the generalized Lambert-normal distribution for unimodal and bimodal continuous data.
- Provides density, distribution, quantile, and random-generation functions.
- Includes distributional moments, variance, skewness, and kurtosis calculations.
- Provides geometric shape analysis through stationary points, modes, inflection points, and density classification.
- Implements multi-start maximum likelihood estimation with numerical validation of candidate solutions and diagnostic tools.
- Includes model comparison with normal, beta-normal, alpha-skew-normal, alpha-beta-skew-normal, alpha-beta-power-normal, Kumaraswamy-normal, and two-component normal mixture models with common or distinct variances.
- Provides model comparison using AIC, AICc, and BIC, with customizable plots of fitted densities and cumulative distribution functions.
- Implements parametric-bootstrap goodness-of-fit assessment using the Kolmogorov-Smirnov, Cramer-von Mises, and Anderson-Darling statistics, with sequential and parallel execution, validation diagnostics, and checkpoint support.
- Includes reproducibility scripts for figures, simulation studies, and data applications in `inst/`, with precomputed manuscript results in the source repository's `results/` directory.
- Reproduces archived numerical studies and bootstrap results without modifying the original result files. New computations are directed to `results_new/`, with checkpoint support where applicable.
