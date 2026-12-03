# HOIJ-2 for SEM: replication code

Replication code for:

> Vanbrabant, L., & Rosseel, Y. *Approximating percentile bootstrap
> confidence intervals in SEM without repeated refitting: The second-order infinitesimal jackknife.*

The second-order infinitesimal jackknife (HOIJ-2) approximates the
nonparametric bootstrap distribution of (functions of) the parameters of
a fitted SEM from a single model fit plus a one-time derivative setup,
instead of refitting the model for every bootstrap resample.

## Files

| File | What it does |
|---|---|
| `00_install_dependencies.R` | Installs the development version of **lavaan** and the remaining packages. Run once. |
| `hoij_core.R` | Computational kernel: casewise scores and curvature, third derivatives, the IJ and HOIJ-2 replicates. |
| `01_worked_example.R` | Section 3. |
| `02_timing_comparison.R` | Subsection 3.3: timing decomposition for the mediation (D = 30) and bifactor (D = 36) models, including nine free intercepts each. |
| `03_simulation_study.R` | Section 4. |
| `hoij_lavaan.R` | `hoij_lavaan()`, a reusable function that returns HOIJ-2 standard errors and percentile intervals for your own fitted lavaan model. |
| `04_lavaan_builtin.R` | Subsection 5.1, Steps 1 to 5: the built-in IJ and HOIJ-2 options in lavaan on the Holzinger-Swineford data, with diagnostics, validation against bootstrap refits, the model with the x9 cross-loading, and the guard. The reported results were obtained with lavaan 0.7-3.3475. |

Scripts assume the repository root as the working directory and write
their output to a script-specific subdirectory ending in `_means`.
These directories separate the joint mean/covariance runs from earlier
outputs and simulation checkpoints. Both output paths in the simulation
script, including the figure-regeneration section, use the new directory.

```r
source("00_install_dependencies.R")   # once
source("01_worked_example.R")
```

`03_simulation_study.R` is the expensive one (12 cells x 1,000 data sets
x 1,001 fits). Run it with `SMOKE_TEST <- TRUE` first.

## Using HOIJ-2 on your own model

```r
library(lavaan)

source("hoij_core.R") 
source("hoij_lavaan.R")

model <- '
  visual  =~ x1 + x2 + x3
  textual =~ x4 + x5 + x6
  speed   =~ x7 + x8 + x9
  visual ~ c*textual + b*speed
  speed  ~ a*textual
'
fit <- sem(model, data = HolzingerSwineford1939, estimator = "ML",
           meanstructure = TRUE)

hoij_lavaan(fit, functional = c(ab = "a*b"), B = 5000, order = 2, seed = 42)

HOIJ-2 (second-order infinitesimal jackknife)
B = 5000 weight vectors | 95% percentile CI | N = 301, D = 30
setup 5.39s + replicates 4.11s
derivative checks: gradient 9.7e-06, casewise 7.3e-06
inadmissible replicates: 1.3% (kept)

 functional   est    se    lo    hi n_used
         ab 0.095 0.053 0.017 0.228   5000
```

`functional` accepts expressions in the free-parameter names, functions
of the parameter vector, or `NULL` for every free parameter. The current
scope is single-group ML with complete data and continuous indicators,
without equality constraints.

## HOIJ-2 in lavaan

The development version of lavaan (installed by `00_install_dependencies.R`)
offers HOIJ-2 as a bootstrap option. Defined parameters (`:=`), standard
errors and percentile intervals work as for the ordinary bootstrap.

```r
fit <- sem(model, data = HolzingerSwineford1939, meanstructure = TRUE,
           se = "bootstrap", iseed = 42,
           bootstrap = list(R = 1000, method = "hoij2", guard = TRUE))  # or "ij", "refit"
parameterEstimates(fit, boot.ci.type = "perc")
```

By default (`guard = TRUE`, `guard_tol = 0.25`), lavaan refits the model for
bootstrap samples whose HOIJ-2 replicate fails an accuracy check. The
guarded result therefore mixes HOIJ-2 replicates with exact refits. Use
`guard = FALSE` for HOIJ-2 alone, as evaluated in the paper.
