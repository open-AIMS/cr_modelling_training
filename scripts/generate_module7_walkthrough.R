# ---------------------------------------------------------------------------
# Fits the ametryn model sets that module 7 works through step by step, and
# saves them for the module to load.
#
# Module 7 follows the workflow of `bayesnec`'s example9 vignette: prepare the
# data and choose the family, fit the candidate set, screen the sampler, check
# the fit, report. Two fits of the candidate set are needed rather than one,
# because step 3 is a demonstration and not an assertion:
#
#   m7_am_reduced   iter = 4000 over 2 chains, below bnec()'s defaults
#   m7_am_fit       bnec()'s defaults, with adapt_delta and max_treedepth set
#
# Running short guarantees that some equations miss a threshold, which is what
# lets the module show what each kind of failure calls for. The reduced fit is a
# teaching device and every estimate module 7 reports comes from the fit made at
# the defaults.
#
# m7_scale_log and m7_scale_raw belong to the predictor-scale callout of step 1
# and are not part of the candidate set. They were made by nothing between
# 2026-09 and 2026-12, because module 7 is not in the MODULES list of
# scripts/generate_taught_fits.R.
#
# The objects are saved rather than fitted at render time because the decline
# set is fifteen equations and takes about a quarter of an hour. The module
# shows the bnec() call and the save(), marked `eval: false`, and runs the
# load(), which is the workflow modules 2 to 6 follow.
#
# Run with:
#   Rscript scripts/generate_module7_walkthrough.R [--force]
# ---------------------------------------------------------------------------

suppressMessages({
  library(bayesnec)
  library(brms)
})

options(brms.backend = "cmdstanr", mc.cores = 4)

FORCE <- "--force" %in% commandArgs(trailingOnly = TRUE)
out_dir <- "vignettes/fits"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

SEED <- 17

# The equation module 7 names in its dispersion chunk. pull_best() is read below
# and this script stops where the two disagree, because the module writes the
# name out rather than deriving it.
BEST_MODEL <- "ecx4param"

save_fit <- function(obj, name) {
  assign(name, obj)
  path <- file.path(out_dir, paste0(name, ".RData"))
  save(list = name, file = path)
  v <- bnec_version(obj)
  message(sprintf("  wrote %s (%.1f MB), bayesnec %s %s", basename(path),
                  file.size(path) / 1024^2, v$bayesnec[1],
                  substr(v$commit[1], 1, 8)))
}

message("fitting: ", format(Sys.time()))
t0 <- Sys.time()

data(herbicide)
ametryn <- herbicide[herbicide$herbicide == "ametryn", ]

# --- the predictor-scale comparison of step 1 --------------------------------
# Three equations on log(concentration) and nec4param on the raw axis, which the
# module compares by elpd_loo. Written out as the module's chunk writes them,
# seeds included, so that the page and this script cannot drift apart.
scale_targets <- file.path(out_dir, c("m7_scale_log.RData",
                                      "m7_scale_raw.RData"))
if (!FORCE && all(file.exists(scale_targets))) {
  message("  skipping, both scale fits already saved")
} else {
  message("  ametryn: three equations on the log axis")
  set.seed(333)
  m7_scale_log <- bnec(fvfm ~ crf(log(concentration),
                                  model = c("nec4param", "ecx4param", "ecxll4")),
                       data = ametryn, seed = 333)
  save_fit(m7_scale_log, "m7_scale_log")

  message("  ametryn: nec4param on the raw axis")
  set.seed(333)
  m7_scale_raw <- bnec(fvfm ~ crf(concentration, model = "nec4param"),
                       data = ametryn, seed = 333)
  save_fit(m7_scale_raw, "m7_scale_raw")
}

# --- the candidate set -------------------------------------------------------
targets <- file.path(out_dir, c("m7_am_reduced.RData", "m7_am_fit.RData"))
if (!FORCE && all(file.exists(targets))) {
  message("  skipping, both candidate sets already saved")
} else {
  # Below the defaults on purpose. bnec() takes chains = 4 and iter = 1e4, and
  # sets warmup to floor(iter / 5) * 4, so it retains 8000 draws; this call
  # retains 1600.
  message("  ametryn: reduced settings")
  m7_am_reduced <- bnec(fvfm ~ crf(log(concentration), model = "decline"),
                        data = ametryn, family = Beta(link = "identity"),
                        iter = 4000, chains = 2, seed = SEED)
  save_fit(m7_am_reduced, "m7_am_reduced")

  # bnec()'s defaults for iter and chains, with both control arguments set.
  # Step 3 of the module says which failure each one answers.
  message("  ametryn: bnec() defaults, adapt_delta = 0.99, max_treedepth = 12")
  m7_am_fit <- bnec(fvfm ~ crf(log(concentration), model = "decline"),
                    data = ametryn, family = Beta(link = "identity"),
                    seed = SEED,
                    control = list(adapt_delta = 0.99, max_treedepth = 12))
  save_fit(m7_am_fit, "m7_am_fit")
}

# --- the dispersion sub-model ------------------------------------------------
# One equation refitted with the dispersion free to vary along the predictor, so
# module 7 can show what repairing the control does rather than only naming the
# remedy. The equation has to be the one pull_best() returns from the screened
# set, so that this is a like-for-like comparison against it and the baseline
# needs no separate fit.
#
# disp(~ log(concentration)) is used rather than disp("power") because it fits
# these data better. Measured 2026-09-17, the control sd_ratio is 0.924 against
# 0.717 and one group of eight falls outside the posterior predictive interval
# against two.
if (!exists("m7_am_fit")) {
  load(file.path(out_dir, "m7_am_fit.RData"))
}
best_name <- suppressMessages(
  pull_best(screen_models(m7_am_fit, quiet = TRUE))
)$model
if (!identical(best_name, BEST_MODEL)) {
  stop("pull_best() returns ", best_name, ", and module 7 names ", BEST_MODEL,
       ". Change both together: the equation is written out in the module's ",
       "fit-am-disp chunk and in the prose beside it.")
}
message("  pull_best() returns ", best_name)

disp_target <- file.path(out_dir, "m7_am_disp.RData")
if (FORCE || !file.exists(disp_target)) {
  message("  ametryn: ", BEST_MODEL, " with a dispersion sub-model")
  m7_am_disp <- bnec(fvfm ~ crf(log(concentration), model = BEST_MODEL) +
                       disp(~ log(concentration)),
                     data = ametryn, family = Beta(link = "identity"),
                     seed = SEED)
  save_fit(m7_am_disp, "m7_am_disp")
} else {
  message("  skipping, dispersion fit already saved")
}

# --- provenance -------------------------------------------------------------
ver <- bnec_version(m7_am_fit)
writeLines(c(
  "Generated by scripts/generate_module7_walkthrough.R",
  paste("date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste("elapsed:", format(round(difftime(Sys.time(), t0), 1))),
  paste("seed:", SEED),
  paste("series: ametryn,", nrow(ametryn), "observations,",
        length(unique(ametryn$concentration)), "concentrations"),
  paste("R:", getRversion()),
  paste("bayesnec:", ver$bayesnec[1], "from", ver$source[1],
        "at", ver$commit[1]),
  paste("brms:", as.character(packageVersion("brms"))),
  paste("cmdstanr:", as.character(packageVersion("cmdstanr"))),
  "scale fits: nec4param on the raw axis; nec4param, ecx4param and ecxll4",
  "            on log(concentration), bnec() defaults, seed = 333",
  "reduced fit: iter = 4000, chains = 2 (1600 retained draws)",
  "default fit: bnec() defaults (8000 retained draws),",
  "              control = list(adapt_delta = 0.99, max_treedepth = 12)",
  paste0("dispersion fit: ", BEST_MODEL,
         " + disp(~ log(concentration)), bnec() defaults")
), "vignettes/data/module7_provenance.txt")

message("done: ", format(Sys.time()))
