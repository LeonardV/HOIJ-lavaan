# =====================================================================
# 04_lavaan_builtin.R
#
# Reproduces Subsection 5.1 (From a lavaan model to a HOIJ-2 interval):
#   the built-in IJ and HOIJ-2 bootstrap options in lavaan, applied to
#   ab, psi_speed and omega_speed in the original Holzinger-Swineford
#   data (N = 301), following Steps 1 to 5 of the manuscript.
#
#   Step 1  HOIJ-2 intervals without the guard
#   Step 2  diagnostics without refitting: inadmissible replicates,
#           omega_speed outside [0, 1], IJ intervals, distances
#   Step 3  validation against bootstrap refits
#   Step 4  model fit, modification indices, and the model with the
#           x9 cross-loading
#   Step 5  HOIJ-2 with the guard
#
# All runs use iseed = 42, so lavaan draws the same R = 1,000 bootstrap
# samples for every method. Differences between the methods are
# therefore approximation error, not different bootstrap draws.
# These samples differ from the weight vectors of hoij_lavaan(seed = 42).
#
# Run 00_install_dependencies.R once before this script. The built-in
# option needs a lavaan version with bootstrap = list(method = "hoij2").
# The manuscript results were obtained with lavaan 0.7-3.3475.
# =====================================================================

suppressPackageStartupMessages(library(lavaan))
cat("lavaan", as.character(packageVersion("lavaan")), "\n")
if (!exists("lav_bootstrap_hoij2", envir = asNamespace("lavaan"))) {
  stop("This lavaan version has no built-in HOIJ-2 option; ",
       "run 00_install_dependencies.R to install the development version.")
}

## --- settings --------------------------------------------------------
SEED      <- 42
R_BOOT    <- 1000
GUARD_TOL <- 0.25   # lavaan default
TARGETS   <- c("psi", "ab", "omega")

out_dir <- "hoij_lavaan_builtin_output_means"
if (!dir.exists(out_dir)) dir.create(out_dir)

## --- model: Section 5.1, with labels for ab and omega_speed -----------
model <- '
  visual  =~ x1 + x2 + x3
  textual =~ x4 + x5 + x6
  speed   =~ x7 + l8*x8 + l9*x9
  speed   ~ a*textual
  visual  ~ b*speed + c*textual
  textual ~~ vt*textual
  speed   ~~ psi*speed
  x7 ~~ t7*x7
  x8 ~~ t8*x8
  x9 ~~ t9*x9
  ab    := a*b
  omega := (1 + l8 + l9)^2 * (a^2*vt + psi) /
           ((1 + l8 + l9)^2 * (a^2*vt + psi) + t7 + t8 + t9)
'

fit_boot <- function(method, guard = FALSE, mod = model) {
  elapsed <- system.time(
    fit <- sem(mod, data = HolzingerSwineford1939, meanstructure = TRUE,
               se = "bootstrap", iseed = SEED,
               bootstrap = list(R = R_BOOT, method = method, guard = guard,
                                guard_tol = GUARD_TOL))
  )[["elapsed"]]
  attr(fit, "elapsed") <- elapsed
  fit
}

ci <- function(fit, targets = TARGETS) {
  pe <- parameterEstimates(fit, boot.ci.type = "perc")
  pe <- pe[pe$label %in% targets, c("label", "est", "se",
                                    "ci.lower", "ci.upper")]
  pe[match(targets, pe$label), ]
}

## counts replicates with at least one negative variance, and per parameter
neg_variances <- function(fit) {
  boot <- lavInspect(fit, "boot")
  pt   <- parTable(fit)
  vars <- pt$free[pt$op == "~~" & pt$lhs == pt$rhs & pt$free > 0]
  neg  <- boot[, vars, drop = FALSE] < 0
  list(n_inadmissible = sum(rowSums(neg) > 0),
       per_parameter  = { s <- colSums(neg); s[s > 0] })
}

omega_reps <- function(fit) {
  with(as.data.frame(lavInspect(fit, "boot")),
       (1 + l8 + l9)^2 * (a^2*vt + psi) /
         ((1 + l8 + l9)^2 * (a^2*vt + psi) + t7 + t8 + t9))
}

## =====================================================================
## Step 1. HOIJ-2 intervals without the guard
## =====================================================================
fit_hoij2 <- fit_boot("hoij2")
cat("\n== Step 1: HOIJ-2 (guard = FALSE) ==\n")
print(ci(fit_hoij2), digits = 3, row.names = FALSE)

## =====================================================================
## Step 2. Diagnostics without refitting
## =====================================================================
cat("\n== Step 2: diagnostics ==\n")
nv_hoij2 <- neg_variances(fit_hoij2)
cat("HOIJ-2 replicates with a negative variance:",
    nv_hoij2$n_inadmissible, "of", R_BOOT, "\n")
print(nv_hoij2$per_parameter)

omega <- omega_reps(fit_hoij2)
print(c(below = sum(omega < 0), above = sum(omega > 1)))
print(range(omega))
print(quantile(omega[omega >= 0 & omega <= 1], c(.025, .975)))

fit_ij <- fit_boot("ij")
cat("\nIJ (same bootstrap samples)\n")
print(ci(fit_ij), digits = 3, row.names = FALSE)
cat("IJ replicates with a negative variance:",
    neg_variances(fit_ij)$n_inadmissible, "of", R_BOOT, "\n")

dist <- attr(lavInspect(fit_hoij2, "boot"), "dist")
cat("\nEstimated distance of each HOIJ-2 replicate from its refit\n")
print(summary(dist), digits = 4)
cat("replicates with distance >", GUARD_TOL, ":", sum(dist > GUARD_TOL), "\n")

## =====================================================================
## Step 3. Validation against bootstrap refits
## =====================================================================
fit_refit <- fit_boot("refit")
cat("\n== Step 3: bootstrap refits ==\n")
print(ci(fit_refit), digits = 3, row.names = FALSE)
cat("refits with a negative variance:",
    neg_variances(fit_refit)$n_inadmissible, "of", R_BOOT, "\n")
cat("elapsed seconds: refit", round(attr(fit_refit, "elapsed"), 1),
    "| HOIJ-2", round(attr(fit_hoij2, "elapsed"), 1), "\n")

## =====================================================================
## Step 4. Model fit and the model with the x9 cross-loading
## =====================================================================
cat("\n== Step 4: model fit ==\n")
fit_ml <- sem(model, data = HolzingerSwineford1939, meanstructure = TRUE)
print(round(fitMeasures(fit_ml, c("chisq", "df", "cfi", "rmsea", "srmr")), 3))
mi <- modindices(fit_ml, sort. = TRUE)
print(head(mi[, c("lhs", "op", "rhs", "mi")], 3))

## Cross-loading of x9 on the visual factor. omega_speed is omitted
## because its definition changes when x9 also loads on visual.
model_cl <- sub("visual  =~ x1 + x2 + x3", "visual  =~ x1 + x2 + x3 + x9",
                model, fixed = TRUE)
model_cl <- sub("  omega := (1 + l8 + l9)^2 * (a^2*vt + psi) /\n           ((1 + l8 + l9)^2 * (a^2*vt + psi) + t7 + t8 + t9)\n",
                "", model_cl, fixed = TRUE)
stopifnot(!grepl("omega", model_cl))

fit_ml_cl <- sem(model_cl, data = HolzingerSwineford1939, meanstructure = TRUE)
cat("\nWith the x9 cross-loading\n")
print(round(fitMeasures(fit_ml_cl, c("chisq", "df", "cfi", "rmsea", "srmr")), 3))

fit_hoij2_cl <- fit_boot("hoij2", mod = model_cl)
fit_refit_cl <- fit_boot("refit", mod = model_cl)
dist_cl <- attr(lavInspect(fit_hoij2_cl, "boot"), "dist")
cat("replicates with distance >", GUARD_TOL, ":", sum(dist_cl > GUARD_TOL), "\n")
cat("HOIJ-2\n");    print(ci(fit_hoij2_cl, c("psi", "ab")), digits = 3, row.names = FALSE)
cat("bootstrap\n"); print(ci(fit_refit_cl, c("psi", "ab")), digits = 3, row.names = FALSE)

## =====================================================================
## Step 5. HOIJ-2 with the guard
## =====================================================================
fit_guard <- fit_boot("hoij2", guard = TRUE)
n_refit <- length(attr(lavInspect(fit_guard, "boot"), "guard")$refit.idx)
cat("\n== Step 5: HOIJ-2 with the guard (tol =", GUARD_TOL, ") ==\n")
print(ci(fit_guard), digits = 3, row.names = FALSE)
cat("refitted", n_refit, "of", R_BOOT, "bootstrap samples in",
    round(attr(fit_guard, "elapsed"), 1), "seconds\n")

## --- save ------------------------------------------------------------
runs <- list(ij = fit_ij, hoij2 = fit_hoij2, hoij2_guard = fit_guard,
             bootstrap = fit_refit)
limits <- do.call(rbind, lapply(names(runs), function(m)
  data.frame(method = m, ci(runs[[m]]), row.names = NULL)))
write.csv(limits, file.path(out_dir, "limits.csv"), row.names = FALSE)

timing <- vapply(runs, attr, numeric(1), "elapsed")
writeLines(c(paste("lavaan", as.character(packageVersion("lavaan"))),
             paste("HOIJ-2 replicates with distance >", GUARD_TOL, ":",
                   sum(dist > GUARD_TOL)),
             paste("guard refits", n_refit, "of", R_BOOT),
             paste(names(timing), round(timing, 2), sep = ": ")),
           file.path(out_dir, "run_info.txt"))
