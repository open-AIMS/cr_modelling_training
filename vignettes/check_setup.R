# ---------------------------------------------------------------------------
# Pre-workshop setup check
# Concentration-response modelling course
#
# Run this in a fresh R session AFTER following the setup instructions.
# It installs nothing. It reports what you have and whether it works.
#
# Send the whole output back before the workshop. There is no time to
# diagnose installations on the day.
# ---------------------------------------------------------------------------

# The course is built against bayesnec 3.0.0, installed from the pinned commit
# the setup instructions give. Stage 2 fails anything older, because every
# taught module from 2 to 8 calls at least one function that the CRAN release
# 2.1.3.1 does not export.
COURSE_BAYESNEC <- "3.0.0"

# Stages run in increasing order of expense, so a failure is localised to the
# cheapest stage that shows it. Compilation is stage 4 and sampling stage 5;
# everything before them is inspection only.
results <- new.env(parent = emptyenv())
record <- function(stage, ok, detail = "") {
  assign(stage, list(ok = ok, detail = detail), envir = results)
  cat(sprintf("[%s] %-28s %s\n",
              if (isTRUE(ok)) "PASS" else if (is.na(ok)) "WARN" else "FAIL",
              stage, detail))
}

rule <- function(x) cat("\n", x, "\n", strrep("-", nchar(x)), "\n", sep = "")

# --- Stage 1: R and platform --------------------------------------------------
rule("Stage 1: R and platform")

cat("R version : ", R.version.string, "\n", sep = "")
cat("Platform  : ", R.version$platform, "\n", sep = "")
cat("OS        : ", utils::sessionInfo()$running, "\n", sep = "")
cat("HOME      : ", Sys.getenv("HOME"), "\n", sep = "")
cat("Library   : ", .libPaths()[1], "\n", sep = "")

r_ok <- getRversion() >= "4.4.0"
record("r_version", r_ok,
       if (r_ok) as.character(getRversion())
       else paste0(getRversion(), " is too old; install R 4.4.0 or later"))

# HOME is checked because the CmdStan build fails on paths that are synced by
# OneDrive, contain a space, or contain non-ASCII characters, and the default
# install location is ~/.cmdstan. The failure appears as a compiler error, so
# it is worth naming the cause here rather than leaving it to be diagnosed
# from build output.
home <- Sys.getenv("HOME")
home_problems <- c(
  if (grepl("OneDrive", home, ignore.case = TRUE)) "is inside OneDrive",
  if (grepl(" ", home)) "contains a space",
  if (grepl("[^\x01-\x7f]", home)) "contains non-ASCII characters"
)
record("home_path",
       if (length(home_problems)) NA else TRUE,
       if (length(home_problems))
         paste0("HOME ", paste(home_problems, collapse = " and "),
                "; install CmdStan to a plain path, e.g. ",
                'install_cmdstan(dir = "C:/cmdstan")')
       else "plain path")

# --- Stage 2: packages --------------------------------------------------------
rule("Stage 2: packages")

# rstan must be installed because brms imports it, but it does not have to be
# the sampling backend. The course uses cmdstanr, which is the more reliable
# route on Windows.
#
# extraDistr, future and future.apply are suggested by brms and bayesnec rather
# than required, so neither install brings them. Module 5 needs extraDistr to
# compute LOO for a beta_binomial fit and module 4 needs the other two to fit a
# set in parallel.
needed <- c("bayesnec", "brms", "cmdstanr", "rstan", "posterior", "ggplot2",
            "dplyr", "extraDistr", "future", "future.apply")
versions <- vapply(needed, function(p) {
  tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_)
}, character(1))

for (p in needed) {
  cat(sprintf("  %-12s %s\n", p, if (is.na(versions[[p]])) "NOT INSTALLED" else versions[[p]]))
}

missing <- needed[is.na(versions)]
record("packages", length(missing) == 0,
       if (length(missing)) paste("missing:", paste(missing, collapse = ", "))
       else "all present")

bn <- versions[["bayesnec"]]
bayesnec_ok <- !is.na(bn) && package_version(bn) >= COURSE_BAYESNEC
record("bayesnec_version", bayesnec_ok,
       if (is.na(bn))
         "not installed; see the setup instructions for the install_github line"
       else if (bayesnec_ok) bn
       else paste0(bn, " is older than ", COURSE_BAYESNEC,
                   ", which the course needs; re-run the install_github line",
                   " in the setup instructions"))

# --- Stage 3: C++ toolchain and CmdStan ---------------------------------------
rule("Stage 3: toolchain and CmdStan")

if (is.na(versions[["cmdstanr"]])) {
  record("toolchain", FALSE, "cmdstanr not installed, cannot check")
  record("cmdstan", FALSE, "cmdstanr not installed, cannot check")
} else {
  tc <- tryCatch({ cmdstanr::check_cmdstan_toolchain(quiet = TRUE); TRUE },
                 error = function(e) conditionMessage(e))
  record("toolchain", isTRUE(tc), if (isTRUE(tc)) "ok" else as.character(tc))

  cs <- tryCatch(as.character(cmdstanr::cmdstan_version()),
                 error = function(e) NA_character_)
  record("cmdstan", !is.na(cs),
         if (!is.na(cs)) paste0(cs, " at ", cmdstanr::cmdstan_path())
         else "not found; run cmdstanr::install_cmdstan(overwrite = TRUE, quiet = FALSE)")

  # A check that the CmdStan TBB directory is on PATH was added here and then
  # removed. A compiled Stan program does link against tbb.dll, but CmdStanRun
  # puts that directory on the PATH of the chain process itself, so the entry is
  # not required in the user's environment. Measured on Windows 2026-09-11:
  # sampling succeeded with the directory removed from PATH. The check reported
  # a warning on a correctly installed machine, which is worse than reporting
  # nothing.

  # cmdstanr decides which Rtools to look for from the R minor version, and the
  # mapping changed. 0.9.0 sends R 4.5.x to RTOOLS45_HOME; 0.8.0 sent every R
  # from 4.4 onward to RTOOLS44_HOME. A participant following the setup
  # instructions installs Rtools45, so an older cmdstanr searches for a toolchain
  # they were never told to install and reports it as missing.
  if (!is.na(versions[["cmdstanr"]]) && .Platform$OS.type == "windows") {
    cmdstanr_ok <- utils::packageVersion("cmdstanr") >= "0.9.0"
    record("cmdstanr_version", if (cmdstanr_ok) TRUE else NA,
           if (cmdstanr_ok) as.character(utils::packageVersion("cmdstanr"))
           else paste0(utils::packageVersion("cmdstanr"),
                       " expects Rtools44; install 0.9.0 or later for Rtools45"))
  }
}

# --- Stage 4: compile a Stan model --------------------------------------------
rule("Stage 4: compile (this takes a minute or two)")

# The bundled bernoulli example is used rather than a brms model because it
# isolates the toolchain: if this compiles, any later failure is in brms or
# bayesnec rather than in the C++ setup.
compiled <- NULL
if (isTRUE(get0("cmdstan", envir = results, ifnotfound = list(ok = FALSE))$ok)) {
  stan_file <- file.path(cmdstanr::cmdstan_path(), "examples", "bernoulli", "bernoulli.stan")

  # force_recompile = TRUE because cmdstan_model() otherwise reuses any
  # executable newer than the .stan file, including one built months earlier by
  # a toolchain since removed. Without it this stage reports PASS without
  # invoking the compiler, which is the one thing it exists to test. The price
  # is a compile on every run rather than only the first.
  #
  # A successful build emits several hundred lines of warnings from CmdStan's
  # bundled TBB. They are captured rather than printed, because the participant
  # is asked to return the whole output and it has to stay readable. On a
  # failure they are the diagnosis, so the tail is printed then.
  build_log <- utils::capture.output(
    compiled <- tryCatch(
      cmdstanr::cmdstan_model(stan_file, force_recompile = TRUE, quiet = TRUE),
      error = function(e) conditionMessage(e)),
    type = "message")

  compile_ok <- inherits(compiled, "CmdStanModel")
  record("compile", compile_ok,
         if (compile_ok) "bernoulli example compiled" else as.character(compiled))

  if (!compile_ok && length(build_log)) {
    cat("\n  last 40 lines of compiler output:\n")
    cat(paste0("  | ", utils::tail(build_log, 40)), sep = "\n")
    cat("\n")
  }
} else {
  record("compile", FALSE, "skipped, CmdStan not available")
}

# --- Stage 5: sample ----------------------------------------------------------
rule("Stage 5: sample")

if (inherits(compiled, "CmdStanModel")) {
  fit <- tryCatch(
    compiled$sample(data = list(N = 10, y = c(0,1,0,0,0,0,0,0,0,1)),
                    chains = 1, iter_warmup = 200, iter_sampling = 200,
                    refresh = 0, show_messages = FALSE),
    error = function(e) conditionMessage(e))
  # $sample() does not throw when every chain fails to start: it warns and
  # returns a CmdStanMCMC whose draws cannot be read. Testing with inherits()
  # alone therefore records PASS and then halts the script at the next line,
  # where the summary is read -- on exactly the machines this script exists to
  # diagnose. The result is read inside its own tryCatch so the failure is
  # recorded and the run still reaches the summary.
  theta <- if (inherits(fit, "CmdStanMCMC")) {
    tryCatch(fit$summary("theta")$mean, error = function(e) conditionMessage(e))
  } else NULL

  ok <- is.numeric(theta) && length(theta) == 1L && is.finite(theta)
  record("sample", ok,
         if (ok) sprintf("theta mean %.3f", theta)
         else if (is.character(theta)) theta
         else as.character(fit))

  # A CmdStanMCMC whose chains failed emits "No CmdStan config files found" from
  # its finaliser when the session ends, placing an error after the summary and
  # after the NOT READY line. Dropping the reference keeps it out of the output
  # the participant is asked to return.
  if (!ok) {
    rm(fit)
    invisible(gc())
  }
} else {
  record("sample", FALSE, "skipped, model did not compile")
}

# --- Stage 6: brms handoff ----------------------------------------------------
rule("Stage 6: brms with the cmdstanr backend")

# This is the step that matters for the course: bayesnec calls brms, and brms
# has to hand the model to CmdStan. A toolchain that compiles the bernoulli
# example can still fail here if the backend option is not set.
if (!is.na(versions[["brms"]]) && isTRUE(get0("sample", envir = results,
                                              ifnotfound = list(ok = FALSE))$ok)) {
  options(brms.backend = "cmdstanr")
  set.seed(42)
  d <- data.frame(x = rep(1:5, 4), y = rnorm(20))
  bfit <- tryCatch(
    brms::brm(y ~ x, data = d, chains = 1, iter = 400, refresh = 0, silent = 2),
    error = function(e) conditionMessage(e))
  ok <- inherits(bfit, "brmsfit")
  record("brms", ok, if (ok) "fitted via cmdstanr" else as.character(bfit))
} else {
  record("brms", FALSE, "skipped, earlier stage failed")
}

# --- Stage 7: bayesnec fits a model -------------------------------------------
rule("Stage 7: bayesnec (this takes a minute or two)")

# The bayesnec installation article calls this the decisive check, because it
# exercises the whole path: bnec() builds a brms formula, brm() writes a Stan
# program, CmdStan compiles it and the compiled program samples. Two chains are
# enough to show that the path works; an analysis uses four.
if (isTRUE(get0("brms", envir = results, ifnotfound = list(ok = FALSE))$ok) &&
    isTRUE(get0("bayesnec_version", envir = results,
                ifnotfound = list(ok = FALSE))$ok)) {
  suppressMessages(library(bayesnec))
  data(nec_data)
  # bnec() computes LOO, which warns about Pareto k and p_waic on these data.
  # R holds warnings until the script ends, which would print them after the
  # READY line; warn = 1 keeps them in the stage that raised them.
  old_warn <- options(warn = 1)
  set.seed(333)
  nfit <- tryCatch(
    bnec(y ~ crf(x, model = "nec4param"), data = nec_data,
         family = Beta(link = "identity"), chains = 2, seed = 333,
         refresh = 0, silent = 2),
    error = function(e) conditionMessage(e))
  options(old_warn)
  ok <- inherits(nfit, "bayesnecfit")
  record("bayesnec", ok,
         if (ok) sprintf("nec4param fitted, NEC %.2f", nec(nfit)[["Q50"]])
         else as.character(nfit))
} else {
  record("bayesnec", FALSE, "skipped, earlier stage failed")
}

# --- Stage 8: the fitted models (optional) ------------------------------------
rule("Stage 8: fitted models")

# Optional by design, so it is recorded as a warning rather than a failure. A
# participant without these fits the models instead and the material behaves
# identically; it is only slower, by an amount that depends on the machine.
fits_dir <- if (dir.exists("fits")) "fits" else file.path("vignettes", "fits")
n_fits <- if (dir.exists(fits_dir)) {
  length(list.files(fits_dir, pattern = "\\.RData$"))
} else 0L

if (n_fits == 0) {
  record("fits", NA, paste0(
    "no saved fits found. This is optional. To avoid waiting for the sampler ",
    "during the workshop, run source(\"vignettes/fetch_fits.R\") from the ",
    "cr_modelling_training folder."))
} else {
  found <- paste(n_fits, "saved fits found; modules load rather than sample")
  # fetch_fits.R replaces the objects and not the package, so a participant can
  # hold an archive fitted under one bayesnec with another installed. Each
  # object records the installation that fitted it from 3.0.0 on, so m2_bnec_fit
  # (0.8 MB) answers this without refitting anything.
  m2 <- file.path(fits_dir, "m2_bnec_fit.RData")
  fitted_under <- if (file.exists(m2) && !is.na(bn)) {
    tryCatch({
      e <- new.env()
      nm <- load(m2, envir = e)
      unique(as.character(bayesnec::bnec_version(get(nm[1], envir = e))$bayesnec))
    }, error = function(err) NULL)
  } else NA

  if (identical(fitted_under, NA) || identical(fitted_under, bn)) {
    record("fits", TRUE, found)
  } else {
    record("fits", NA, paste0(
      found, ", but m2_bnec_fit.RData ",
      if (is.null(fitted_under)) "could not be read, so the archive may have arrived incomplete"
      else if (all(is.na(fitted_under)))
        paste0("was fitted under a bayesnec that recorded no version, so ",
               "earlier than 3.0.0, and ", bn, " is installed")
      else paste0("was fitted under bayesnec ",
                  paste(fitted_under, collapse = ", "), " and ", bn,
                  " is installed"),
      ". Run source(\"vignettes/fetch_fits.R\") again for the current archive."))
  }
}

# --- Summary ------------------------------------------------------------------
rule("Summary")

all_stages <- ls(results)
status <- vapply(all_stages, function(s) get(s, envir = results)$ok, logical(1))
n_fail <- sum(!status & !is.na(status))
n_warn <- sum(is.na(status))

if (n_fail == 0 && n_warn == 0) {
  cat("READY. Every check passed.\n")
} else if (n_fail == 0) {
  cat("READY, with ", n_warn, " warning(s) above. Read them, but you can follow along.\n", sep = "")
} else {
  cat("NOT READY. ", n_fail, " check(s) failed:\n", sep = "")
  for (s in all_stages[!status & !is.na(status)]) {
    cat("  - ", s, ": ", get(s, envir = results)$detail, "\n", sep = "")
  }
  cat("\nSend this entire output back before the workshop.\n")
}

cat("\nGenerated ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n", sep = "")
