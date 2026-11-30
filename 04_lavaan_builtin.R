# =====================================================================
# 04_lavaan_builtin.R
#
# Reproduces Subsection 5.2 (Implementation in lavaan):
#   the built-in HOIJ-2 bootstrap option in lavaan, with and without
#   the guard, against IJ and the ordinary (refit) bootstrap, for ab,
#   psi_speed and omega_speed in the original Holzinger-Swineford data
#   (N = 301).
#
# All four runs use iseed = 42, so lavaan draws the same R = 1,000
# bootstrap samples for every method. Differences between the methods
# are therefore approximation error, not different bootstrap draws.
# These samples differ from the weight vectors of hoij_lavaan(seed = 42).
#
# Run 00_install_dependencies.R once before this script. The built-in
# option needs a lavaan version with bootstrap = list(method = "hoij2").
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
TARGETS   <- c("ab", "psi", "omega")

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

fit_boot <- function(method, guard = TRUE) {
  elapsed <- system.time(
    fit <- sem(model, data = HolzingerSwineford1939, meanstructure = TRUE,
               se = "bootstrap", iseed = SEED,
               bootstrap = list(R = R_BOOT, method = method, guard = guard,
                                guard_tol = GUARD_TOL))
  )[["elapsed"]]
  attr(fit, "elapsed") <- elapsed
  fit
}

runs <- list(
  ij           = fit_boot("ij"),
  hoij2        = fit_boot("hoij2", guard = FALSE),
  hoij2_guard  = fit_boot("hoij2", guard = TRUE),
  bootstrap    = fit_boot("refit")
)

## --- percentile limits ----------------------------------------------
limits <- do.call(rbind, lapply(names(runs), function(m) {
  pe <- parameterEstimates(runs[[m]], boot.ci.type = "perc")
  pe <- pe[pe$label %in% TARGETS, ]
  data.frame(method = m, functional = pe$label, est = pe$est, se = pe$se,
             lower = pe$ci.lower, upper = pe$ci.upper)
}))

## largest distance of a limit from the bootstrap limit, in bootstrap se
ref <- limits[limits$method == "bootstrap", ]
limits$max_diff_se <- NA_real_
for (k in TARGETS) {
  r <- ref[ref$functional == k, ]
  i <- limits$functional == k
  limits$max_diff_se[i] <- pmax(abs(limits$lower[i] - r$lower),
                                abs(limits$upper[i] - r$upper)) / r$se
}

guard_info <- attr(lavInspect(runs$hoij2_guard, "boot"), "guard")
n_refit    <- length(guard_info$refit.idx)
timing     <- vapply(runs, attr, numeric(1), "elapsed")

cat("\nPercentile limits (R =", R_BOOT, ", iseed =", SEED, ")\n")
print(limits, digits = 3, row.names = FALSE)
cat("\nGuard (tol =", GUARD_TOL, "): refitted", n_refit, "of", R_BOOT,
    "bootstrap samples\n")
cat("Elapsed seconds:", paste(names(timing), round(timing, 1),
                              sep = " = ", collapse = ", "), "\n")

write.csv(limits, file.path(out_dir, "limits.csv"), row.names = FALSE)
writeLines(c(paste("lavaan", as.character(packageVersion("lavaan"))),
             paste("guard refits", n_refit, "of", R_BOOT),
             paste(names(timing), round(timing, 2), sep = ": ")),
           file.path(out_dir, "run_info.txt"))
