# ---------------------------------------------------------------------------
# Fits the grouped and factor-covariate models used by module 8 and writes the
# compact artefacts that module reads.
#
# None of this runs at render time. The `bnec_group()` calls alone are complete
# model sets fitted at each level of a factor, and the joint refit adds to that.
# A workshop participant waiting for a chunk has stopped learning, so the
# fitting happens here and the module reads the results.
#
# Run with:
#   Rscript scripts/generate_grouping_fits.R
#
# Expect this to take hours. Run it deliberately, not as part of a render.
#
# One fit is not made here. The copper-against-zinc `bnec_group()` call is the
# call the `bayesnec` grouping article makes, and it is run on the AIMS HPC. Set
# LUM31_TOX_FIT to the saved `.rds` and this script reads it instead of
# sampling; leave it unset and the call is fitted here, which takes many hours
# on one machine.
# ---------------------------------------------------------------------------

suppressMessages({
  library(bayesnec)
  library(brms)
  library(dplyr)
  library(purrr)
})

# The backend is set here rather than left to whatever profile happens to be
# active. Under the `rstan` default every fit below compiles a good deal more
# slowly, and on 2026-09-17 one of the two runs made that day produced nothing.
options(brms.backend = "cmdstanr", mc.cores = 4)
in_dir  <- "vignettes"
out_dir <- "vignettes/data"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

SEED <- 70

# `bnec_version()` on the copper-against-zinc fit records no commit, because the
# HPC container installs `bayesnec` from a local source tree. Set these from the
# HPC run's own record whenever that fit is replaced.
TOX_FIT_COMMIT <- "91cf023d"
TOX_FIT_ENV <- "brms 2.23.0, CmdStan 2.39.0, AIMS HPC container"

# No future plan is set, and that is deliberate. `bnec()` fits a model set under
# whatever plan is active (bayesnec #184), and under `multisession` on this
# machine on 2026-09-17 the copper plate set deadlocked with no Stan process
# running. Every fit below therefore runs in sequence, with its four chains in
# parallel through `mc.cores`.

# Resumability. Each section below is skipped where the artefacts it writes are
# already present, so correcting one part of the module costs that part rather
# than the whole script. Pass --force to redo everything.
FORCE <- "--force" %in% commandArgs(trailingOnly = TRUE)
need <- function(...) {
  targets <- file.path(out_dir, c(...))
  if (FORCE || !all(file.exists(targets))) return(TRUE)
  message("  skipping, already present: ", paste(c(...), collapse = ", "))
  FALSE
}

# Checked here rather than at the call, because the first section takes minutes
# and the failure would otherwise arrive after it. `data()` returns the name it
# loaded whether or not it found anything, so the test is on the object.
if (!"lum31" %in% data(package = "bayesnec")$results[, "Item"]) {
  stop("this bayesnec has no `lum31` data set; install 3.0.0 or later.",
       call. = FALSE)
}

message("fitting: ", format(Sys.time()))
t0 <- Sys.time()

# Compares fits of the same data by a leave-one-out score computed over
# observations, and returns the elpd difference and the model weights as one row
# per fit. Both quantities are reported because they answer different questions:
# the weight says how much of an averaged prediction each fit would contribute,
# and the elpd difference says by how much and with what standard error.
#
# This score leaves out one observation at a time whatever group-level term the
# fit has. The module says so where it reads the table, because `bnec()` weights
# a model *set* by leaving out each level whole where the levels sit one to a
# concentration.
#
# `fits` is a named list, and the names are what the module's table reports, so
# they name the term rather than the object holding it.
compare_fits <- function(fits) {
  brmsfits <- lapply(fits, pull_brmsfit)
  wts <- do.call(brms::loo_model_weights,
                 c(unname(brmsfits), list(method = "pseudobma")))
  loos <- lapply(brmsfits, brms::loo)
  # loo_compare() is handed the named list rather than the objects one by one.
  # Supplied individually it labels its rows from the deparsed arguments, which
  # here are `unname(loos)[[1]]` and not the term being compared; from a named
  # list the names become the row names and survive the sort by elpd.
  cmp <- as.data.frame(loo::loo_compare(loos))
  cmp$fit <- rownames(cmp)
  # Pareto k is reported rather than assumed acceptable. A censored Gamma
  # likelihood with a group-level term over sixteen levels is the shape that
  # produces influential observations, and an elpd difference computed over
  # unreliable pointwise values is not a comparison.
  bad_k <- vapply(loos, function(l) sum(l$diagnostics$pareto_k > 0.7), numeric(1))
  data.frame(
    fit = names(fits),
    weight = round(as.numeric(wts), 3),
    elpd_diff = round(cmp$elpd_diff[match(names(fits), cmp$fit)], 1),
    se_diff = round(cmp$se_diff[match(names(fits), cmp$fit)], 1),
    pareto_k_over_0.7 = as.integer(bad_k)
  )
}

# The plotting frame behind `autoplot()`, stacked over several fits with a
# column naming which fit each row came from. The module draws its own figures
# from these, because it does not hold the fitted objects at render time.
#
# `ggbnec_data()` returns the predictor on the scale it was recorded on, having
# already inverted a transformation written inside `crf()`, so a figure drawn
# from this frame is already in the recorded units and the axis is transformed
# instead. The curve and band it returns are the population curve, with every
# group-level deviation at zero.
#
# `obs = FALSE` drops the observation rows, for a frame whose observations are
# written once in a file of their own.
curve_frame <- function(fits, group = NULL, obs = TRUE) {
  keep <- c("x_e", "y_e", "y_ci", "x_r", "y_r", "nec_vals", "group", "panel")
  if (!obs) keep <- setdiff(keep, c("x_r", "y_r"))
  do.call(rbind, Map(function(f, nm) {
    d <- if (is.null(group)) ggbnec_data(f) else ggbnec_data(f, group = group)
    if (!obs) d <- d[!is.na(d$x_e), ]
    data.frame(fit = nm, d[, intersect(names(d), keep)])
  }, fits, names(fits)))
}

# The toxicity estimates a module reports, with the number of censored draws
# behind each.
#
# `xform` is applied to the estimate on the scale `ecx()` and `nsec()` return,
# which is the recorded predictor. Pass it only for a fit whose predictor was
# logged in the data frame; for one written `crf(log(conc), ...)` the inverse
# has already been applied and `xform` would exponentiate a concentration.
#
# `ecx_vals` is a vector because one comparison needs an EC50: @luter2025 report
# EC50s for these data and nothing else, so an EC50 is what the published values
# can be read against. Each additional value is another pass of `ecx()` over
# every equation of the set, which is the cost bayesnec #306 measured, so the
# default asks for one.
estimate_frame <- function(fits, xform = NULL, ecx_vals = 10) {
  one_row <- function(est, nm, what) {
    cs <- attr(est, "censored_summary")
    data.frame(fit = nm, estimate = what, t(est),
               censored_below = if (is.null(cs)) 0L else as.integer(cs$n_below),
               censored_above = if (is.null(cs)) 0L else as.integer(cs$n_above),
               draws = if (is.null(cs)) NA_integer_ else as.integer(cs$n_draws))
  }
  do.call(rbind, Map(function(f, nm) do.call(rbind, c(
    list(one_row(nsec(f, xform = xform), nm, "NSEC")),
    lapply(ecx_vals, function(v)
      one_row(ecx(f, ecx_val = v, xform = xform), nm, paste0("EC", v)))
  )), fits, names(fits)))
}

# Sampler diagnostics of one `brms` fit, written for the module to print rather
# than for a number to be copied into its prose.
sampling_record <- function(bfit, path) {
  np <- brms::nuts_params(bfit)
  writeLines(c(
    paste("chains:", posterior::nchains(brms::as_draws_array(bfit))),
    paste("post-warmup draws:", sum(np$Parameter == "divergent__")),
    paste("divergences:", sum(np$Parameter == "divergent__" & np$Value == 1)),
    paste("max rhat:", round(max(brms::rhat(bfit), na.rm = TRUE), 4))
  ), path)
}

# The slowest fits are cached here, so that a change to how a curve is drawn or
# which estimate is reported does not cost a refit. `ignore/` is git-ignored, so
# this is a local cache and not a second copy of the analysis. Delete it after
# any upgrade of `bayesnec`, `brms` or Stan, or the next run reads back fits
# made under the old version.
fit_cache <- "ignore/grouping_fits"
dir.create(fit_cache, showWarnings = FALSE, recursive = TRUE)

# --- 1. deviation on the intercept: coral colour, container offsets ---------
colour <- read.csv(file.path(in_dir, "example_ogl.csv")) |>
  mutate(y = Perc_change / 100,
         groupvar = factor(paste(Replicate, Treatment, sep = "_")),
         x = as.numeric(Treatment)) |>
  na.omit()

if (need("grouping_ogl_compare.csv", "grouping_ogl_curves.csv")) {
  message("  ogl: plain")
  ogl_plain <- bnec(y ~ crf(x, model = "ecxlin"), data = colour, seed = SEED)
  message("  ogl: grouped")
  ogl_group <- bnec(y ~ crf(x, model = "ecxlin") + ogl(groupvar),
                    data = colour, seed = SEED)

  compare_fits(list(`no group term` = ogl_plain, `ogl(groupvar)` = ogl_group)) |>
    write.csv(file.path(out_dir, "grouping_ogl_compare.csv"), row.names = FALSE)

  # The grouped frame carries the grouping, so the figure can mark the mean of
  # each container. The ungrouped fit has no grouping to carry, and its `group`
  # column is filled in afterwards so that the two frames stack.
  rbind(
    transform(curve_frame(list(`no group term` = ogl_plain)),
              group = NA_character_),
    curve_frame(list(`ogl(groupvar)` = ogl_group), group = "groupvar")) |>
    write.csv(file.path(out_dir, "grouping_ogl_curves.csv"), row.names = FALSE)
}

# --- 2. copper against zinc: a factor covariate on the assay ----------------
# Two reference toxicants, run repeatedly to establish that the assay is
# reproducible. They are two contaminants of interest rather than a sample from
# a population of metals, so they are levels and not a grouping, and
# `bnec_group()` fits each separately.
#
# `model = "all"` rather than `decline`, because zinc rises above its control at
# low concentrations and the `decline` set holds only equations whose curves fall
# from the control. Excluding the hormesis equations would be a decision about
# the shape of the zinc curve taken before fitting.
data(lum31)
zn_cu_15 <- droplevels(subset(lum31, minutes == 15))
gfam <- Gamma(link = "identity")

if (need("grouping_tox_weights.csv", "grouping_tox_estimates.csv",
         "grouping_tox_prob_diff.csv", "grouping_tox_posterior.csv",
         "grouping_tox_curves.csv", "grouping_tox_crossed.txt",
         "grouping_tox_record.txt")) {
  store <- Sys.getenv("LUM31_TOX_FIT")
  if (nzchar(store)) {
    message("  toxicant: reading the stored fit from ", store)
    fits_tox <- readRDS(store)
    if (!inherits(fits_tox, "bayesnecgroupfit")) {
      stop("LUM31_TOX_FIT is not a bayesnecgroupfit", call. = FALSE)
    }
  } else {
    # The sampler settings and the seed are the article's rather than this
    # script's SEED, so that a fit made here and the fit read from the HPC are
    # the same call reported under one set of numbers.
    message("  toxicant: bnec_group across copper and zinc")
    fits_tox <- bnec_group(
      rlu_cens | cens(censoring) ~ crf(log(conc), "all") + pgl(plate) +
        hgl(conc_group) + disp("power"),
      data = zn_cu_15, group_var = "toxicant", family = gfam,
      iter = 2e4, warmup = 1.6e4, thin = 2, seed = 228, refresh = 0,
      control = list(adapt_delta = 0.99))
  }
  tox_fits <- setNames(fits_tox$fits, fits_tox$levels)

  # Model weights at each level, which is what says whether the two metals are
  # described by the same equation. `crossed_group_weights()` returns the
  # per-level weights the module tabulates and the crossed weights beside them.
  cw_tox <- crossed_group_weights(fits_tox)
  do.call(rbind, Map(function(w, lev) {
    data.frame(toxicant = lev, model = names(w), wi = round(as.numeric(w), 3))
  }, cw_tox$per_level, names(cw_tox$per_level))) |>
    write.csv(file.path(out_dir, "grouping_tox_weights.csv"), row.names = FALSE)

  # The combination of per-level equations with the highest crossed weight, and
  # the single equation that best describes both metals.
  dg <- sort(cw_tox$diagonal, decreasing = TRUE)
  writeLines(c(
    paste("equations fitted at both levels:", length(cw_tox$common_models)),
    paste("highest-weighted combination:",
          paste(paste(names(cw_tox$best_combination),
                      as.character(cw_tox$best_combination)),
                collapse = ", ")),
    paste("crossed weight of that combination:", round(cw_tox$best_weight, 3)),
    "one equation at both levels, crossed weights rescaled to sum to one:",
    paste0("  ", names(dg), " ",
           round(as.numeric(dg), 3))[seq_len(min(5, length(dg)))]
  ), file.path(out_dir, "grouping_tox_crossed.txt"))

  # The equations `bnec()` excluded before fitting at each level, with the
  # reason, and any it attempted that failed.
  writeLines(unlist(Map(function(f, lev) {
    rec <- bnec_record(f)
    fm <- failed_models(f)
    c(paste0(lev, ": ", length(rec$attempted), " of ", length(rec$requested),
             " equations attempted"),
      if (!is.null(rec$excluded) && nrow(rec$excluded))
        paste0("  excluded ", rec$excluded$model, ": ", rec$excluded$reason),
      if (length(fm)) paste0("  failed to fit: ", paste(fm, collapse = ", ")))
  }, fits_tox$fits, fits_tox$levels)),
  file.path(out_dir, "grouping_tox_record.txt"))

  estimate_frame(tox_fits, ecx_vals = c(10, 50)) |>
    rename(toxicant = fit) |>
    write.csv(file.path(out_dir, "grouping_tox_estimates.csv"), row.names = FALSE)

  cmp_tox <- compare_posterior(fits_tox, comparison = "n(s)ec")
  write.csv(cmp_tox$prob_diff, file.path(out_dir, "grouping_tox_prob_diff.csv"),
            row.names = FALSE)
  # Returned on the recorded scale, mg/L, which is the scale the estimates are
  # reported on, so the module's density figure needs no back-transformation.
  write.csv(cmp_tox$posterior_data,
            file.path(out_dir, "grouping_tox_posterior.csv"), row.names = FALSE)

  write.csv(curve_frame(tox_fits),
            file.path(out_dir, "grouping_tox_curves.csv"), row.names = FALSE)

  rm(fits_tox, tox_fits, cmp_tox)
  invisible(gc())
}

# --- 3. the plate term on the copper arm ------------------------------------
# The recorded bioluminescence, rather than a response normalised to its own
# control. `lum31` holds all sixteen copper plates as recorded.
#
# Copper rather than zinc, and 15 minutes rather than 30. Copper's mean response
# falls below the control at every concentration on every one of the sixteen
# plates, so no hormesis equation is needed; the 15-minute read has 106 of its
# 704 readings at the instrument floor against 197 at 30 minutes, so the
# censoring bound decides less of the answer.
cu15 <- droplevels(subset(lum31, toxicant == "Cu" & minutes == 15))

# The equation is taken from the copper level of the fit above rather than from
# a model set fitted again here. That fit is the same 704 readings with the same
# dispersion sub-model, so a second set would be the same sampling twice.
plate_best <- {
  w <- read.csv(file.path(out_dir, "grouping_tox_weights.csv"))
  w <- w[w$toxicant == "Cu", ]
  w$model[which.max(w$wi)]
}
message("  plate: best copper equation is ", plate_best)

plate_rds <- file.path(fit_cache, "plate_fits.rds")

if (need("grouping_plate_compare.csv", "grouping_plate_curves.csv",
         "grouping_plate_estimates.csv", "grouping_plate_sd.csv",
         "grouping_plate_obs.csv")) {
  if (file.exists(plate_rds)) {
    message("  plate: reading the four fits from ", plate_rds)
    plate_fits <- readRDS(plate_rds)
  } else {
    # One equation, fitted four ways. What is being compared is the group-level
    # term and not the equation, so the equation is held fixed. Comparing two
    # model averages by leave-one-out would confound the two.
    message("  plate: ", plate_best, ", no group term")
    plate_plain <- bnec(rlu_cens | cens(censoring) ~ crf(log(conc), plate_best) +
                          disp("power"),
                        data = cu15, family = gfam, seed = SEED)
    message("  plate: ", plate_best, ", ogl(plate)")
    plate_ogl <- bnec(rlu_cens | cens(censoring) ~ crf(log(conc), plate_best) +
                        ogl(plate) + disp("power"),
                      data = cu15, family = gfam, seed = SEED)
    message("  plate: ", plate_best, ", pgl(plate)")
    plate_pgl <- bnec(rlu_cens | cens(censoring) ~ crf(log(conc), plate_best) +
                        pgl(plate) + disp("power"),
                      data = cu15, family = gfam, seed = SEED)
    # The per-plate gain as a displacement, plus a per-batch deviation on the
    # concentration at which the curve falls. This is the structure the recorded
    # data show, so the section can say what `pgl(plate)` is absorbing rather
    # than asserting it.
    message("  plate: ", plate_best, ", ogl(plate) + (ec50 | batch)")
    plate_batch <- bnec(rlu_cens | cens(censoring) ~ crf(log(conc), plate_best) +
                          ogl(plate) + (ec50 | batch) + disp("power"),
                        data = cu15, family = gfam, seed = SEED)

    plate_fits <- list(`no group term` = plate_plain,
                       `ogl(plate)` = plate_ogl,
                       `pgl(plate)` = plate_pgl,
                       `ogl(plate) + (ec50 | batch)` = plate_batch)
    saveRDS(plate_fits, plate_rds)
  }

  compare_fits(plate_fits) |>
    write.csv(file.path(out_dir, "grouping_plate_compare.csv"), row.names = FALSE)

  estimate_frame(plate_fits) |>
    write.csv(file.path(out_dir, "grouping_plate_estimates.csv"), row.names = FALSE)

  curve_frame(plate_fits, obs = FALSE) |>
    write.csv(file.path(out_dir, "grouping_plate_curves.csv"), row.names = FALSE)

  # The observations, written once. They are the same in all four fits, so
  # repeating them per fit would quadruple the file to say the same thing.
  cu15[, c("conc", "rlu_cens", "plate")] |>
    write.csv(file.path(out_dir, "grouping_plate_obs.csv"), row.names = FALSE)

  # The group-level standard deviations, which `summary()` does not report.
  # `group_level_sd()` gives the posterior median, as `ecx()` does, where
  # `VarCorr()` gives the mean, and puts the equation's weight beside each.
  do.call(rbind, Map(function(f, nm) data.frame(fit = nm, group_level_sd(f)),
                     plate_fits[-1], names(plate_fits)[-1])) |>
    mutate(across(c(Estimate, Q2.5, Q97.5), \(z) round(z, 3))) |>
    select(fit, grouping = group, parameter, Estimate, Q2.5, Q97.5) |>
    write.csv(file.path(out_dir, "grouping_plate_sd.csv"), row.names = FALSE)

  rm(plate_fits)
  invisible(gc())
}

# --- 4. the zinc by hardness factor covariate -------------------------------
# The response is already a percentage of each experiment's own control, so the
# division module 2 warns about has happened before these data were supplied.
# It is divided again by the observed maximum and shifted off 0 and 1, which
# keeps the response strictly inside the support of the Beta likelihood: 25 of
# its values are 0 and one is 1.
zinc <- read.csv(file.path(in_dir, "example_fi.csv")) |>
  na.omit() |>
  mutate(y = (Pcon / max(Pcon) + 0.01) * 0.99,
         x = log(Mean.Zn),
         hardness = factor(round(Hardness))) |>
  select(x, y, hardness)

if (need("grouping_zinc_weights.csv")) {
  message("  zinc: pooled model set")
  zinc_all <- bnec(y ~ crf(x, model = "decline"), data = zinc, seed = SEED)
  zinc_all <- screen_models(zinc_all)

  zinc_all$mod_stats |>
    select(model, waic, wi) |>
    write.csv(file.path(out_dir, "grouping_zinc_weights.csv"), row.names = FALSE)
}

# Read back rather than kept in memory, so that the sections below run whether
# or not the pooled set was refitted on this pass.
zinc_w <- read.csv(file.path(out_dir, "grouping_zinc_weights.csv"))
best_name <- zinc_w$model[which.max(zinc_w$wi)]
message("  zinc: best pooled equation is ", best_name)

# --- 5. each hardness fitted separately, and compared -----------------------
# bnec_group() fits the whole model set within each level, so the shape of the
# curve is free to differ between levels. That is the assumption the joint refit
# below cannot make, and the per-level weights written here are what says
# whether it holds on these data.
#
# A per-level residual root mean square stood here until 2026-09-17, quoted in
# the module and in this comment as two different sets of numbers, neither
# produced by anything that ran. The weights answer the question it stood in for.
zinc_rds <- file.path(fit_cache, "zinc_group.rds")

sec_group <- need("grouping_zinc_ne_posterior.csv", "grouping_zinc_prob_diff.csv",
                  "grouping_zinc_diff.csv", "grouping_zinc_group_weights.csv",
                  "grouping_zinc_group_estimates.csv",
                  "grouping_zinc_group_curves.csv")
sec_joint <- need("grouping_zinc_model_weights.csv",
                  "grouping_zinc_joint_sampling.txt",
                  "grouping_zinc_joint_preds.csv",
                  "grouping_zinc_joint_estimates.csv",
                  "grouping_zinc_joint_prob_diff.csv")

# `bnec_joint()` takes the grouped fit as its argument, so the grouped fit is
# read or made whenever either section runs.
if (sec_group || sec_joint) {
  if (file.exists(zinc_rds)) {
    message("  zinc: reading the grouped fit from ", zinc_rds)
    zinc_group <- readRDS(zinc_rds)
  } else {
    message("  zinc: bnec_group across hardness")
    zinc_group <- bnec_group(y ~ crf(x, model = "decline"), data = zinc,
                             group_var = "hardness", seed = SEED)
    saveRDS(zinc_group, zinc_rds)
  }
}

if (sec_group) {
  post_comp <- compare_posterior(zinc_group, comparison = "n(s)ec")
  post_fitted <- compare_posterior(zinc_group, comparison = "fitted")

  post_comp$posterior_data |>
    write.csv(file.path(out_dir, "grouping_zinc_ne_posterior.csv"),
              row.names = FALSE)
  write.csv(post_comp$prob_diff,
            file.path(out_dir, "grouping_zinc_prob_diff.csv"), row.names = FALSE)
  write.csv(post_fitted$diff_data,
            file.path(out_dir, "grouping_zinc_diff.csv"), row.names = FALSE)

  # Which equation describes each level, which is the question the joint refit
  # cannot ask: it holds the functional form fixed and lets only the parameter
  # values differ.
  cw_zinc <- crossed_group_weights(zinc_group)
  do.call(rbind, Map(function(w, lev) {
    data.frame(hardness = lev, model = names(w), wi = round(as.numeric(w), 3))
  }, cw_zinc$per_level, names(cw_zinc$per_level))) |>
    write.csv(file.path(out_dir, "grouping_zinc_group_weights.csv"),
              row.names = FALSE)

  # The predictor is logged in the data rather than inside crf(), so the
  # estimates come back logged and exp() returns them to concentration.
  estimate_frame(setNames(zinc_group$fits, zinc_group$levels), xform = exp) |>
    rename(hardness = fit) |>
    write.csv(file.path(out_dir, "grouping_zinc_group_estimates.csv"),
              row.names = FALSE)

  # The fitted curves, so the module can put this route's figure beside the
  # joint refit's. These stay on the log scale, so the two axes match.
  write.csv(curve_frame(setNames(zinc_group$fits, zinc_group$levels)),
            file.path(out_dir, "grouping_zinc_group_curves.csv"),
            row.names = FALSE)
}

# --- 6. one equation across the levels: the joint refit ---------------------
# `bnec_joint()` refits the grouped fit as one model in which every curve
# parameter takes a value for each hardness. `disp_by_level = FALSE` keeps one
# dispersion parameter across the levels, so this is the interaction model the
# module built by hand in brms until 2026-12: one equation, one dispersion, and
# the curve parameters free to differ between levels.
if (sec_joint) {
  message("  zinc: joint refit of ", best_name, " across hardness")
  zinc_joint <- bnec_joint(zinc_group, formula = bnf(y ~ crf(x, best_name)),
                           disp_by_level = FALSE, seed = SEED)
  joint_brms <- pull_brmsfit(zinc_joint)

  # Chains are checked rather than assumed. brms returns whatever finished, so
  # a fit that lost three of four chains otherwise reads as a normal result.
  if (posterior::nchains(brms::as_draws_array(joint_brms)) < 4) {
    stop("the joint refit kept fewer than 4 of 4 chains", call. = FALSE)
  }

  sampling_record(joint_brms,
                  file.path(out_dir, "grouping_zinc_joint_sampling.txt"))

  # The joint refit against one curve for every level, on the same observations.
  # The pooled fit is refitted here rather than pulled from section 4, so this
  # section needs the selected equation and nothing else.
  message("  zinc: pooled fit of ", best_name)
  best_one <- bnec(y ~ crf(x, model = best_name), data = zinc, seed = SEED)
  data.frame(
    fit = c("one curve for every level", "one curve per level"),
    weight = round(as.numeric(brms::loo_model_weights(
      pull_brmsfit(best_one), joint_brms, method = "pseudobma")), 3)
  ) |>
    write.csv(file.path(out_dir, "grouping_zinc_model_weights.csv"),
              row.names = FALSE)

  # One row per level, as every estimator returns for a joint refit.
  rbind(
    data.frame(estimate = "NSEC", nsec(zinc_joint, xform = exp)),
    data.frame(estimate = "EC10", ecx(zinc_joint, xform = exp))) |>
    write.csv(file.path(out_dir, "grouping_zinc_joint_estimates.csv"),
              row.names = FALSE)

  # The levels of a joint refit are estimated in one posterior, so each
  # difference is taken between their values at the same draw.
  joint_cmp <- compare_posterior(zinc_joint, comparison = "n(s)ec")
  write.csv(joint_cmp$prob_diff,
            file.path(out_dir, "grouping_zinc_joint_prob_diff.csv"),
            row.names = FALSE)

  write.csv(curve_frame(list(`joint refit` = zinc_joint)),
            file.path(out_dir, "grouping_zinc_joint_preds.csv"),
            row.names = FALSE)
}

# --- provenance -------------------------------------------------------------
tox_store <- Sys.getenv("LUM31_TOX_FIT")
writeLines(c(
  "Generated by scripts/generate_grouping_fits.R",
  paste("date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste("elapsed:", format(round(difftime(Sys.time(), t0), 1))),
  paste("seed:", SEED),
  paste("R:", getRversion()),
  paste0("bayesnec: ", as.character(packageVersion("bayesnec")), " (",
         substr(c(packageDescription("bayesnec")$RemoteSha, "no commit recorded")[1],
                1, 8), ")"),
  paste("brms:", as.character(packageVersion("brms"))),
  paste("cmdstanr:", as.character(packageVersion("cmdstanr"))),
  paste("best copper equation:", plate_best),
  paste("copper plates:", nlevels(cu15$plate), "at 15 minutes,",
        nrow(cu15), "readings,", sum(cu15$censoring == "left"), "left-censored"),
  paste("copper against zinc:",
        if (nzchar(tox_store))
          paste0("read from ", basename(tox_store),
                 ", fitted under bayesnec 3.0.0 (", TOX_FIT_COMMIT, "), ",
                 TOX_FIT_ENV)
        else "fitted here"),
  paste("pooled zinc set: decline,", length(models()$decline), "equations"),
  paste("best pooled equation:", best_name),
  paste("hardness levels:", paste(levels(zinc$hardness), collapse = ", ")),
  "sampler screen: rhat <= 1.01, ess >= 400, divergences <= 10"
), file.path(out_dir, "grouping_provenance.txt"))

message("done: ", format(Sys.time()))
message("wrote to ", out_dir)
