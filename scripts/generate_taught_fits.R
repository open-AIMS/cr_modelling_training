# ---------------------------------------------------------------------------
# Fits the models the taught modules use, and saves them, so that a participant
# working through the material does not wait for the sampler.
#
# This is the only thing that fits them. The modules show each `bnec()` call and
# the `save()` that keeps it, marked `eval: false`, and execute a `load()`
# instead, which is the workflow an analysis follows. A render therefore samples
# nothing, and the objects have to come from somewhere: here.
#
# Why it matters. Measured on 2026-09-16 on a four-core WSL2 machine, rendering
# the development profile with the modules fitting took 35 minutes; with them
# loading it took 4 minutes 51 seconds and sampled nothing at all. A participant
# running module 5 alongside the presenter would otherwise wait 13 minutes, and
# module 6 nearly 16.
#
# Run with:
#   Rscript scripts/generate_taught_fits.R
#
# Expect roughly half an hour. Run it once, record the versions with
# scripts/write_provenance.R, bundle the result with scripts/bundle_fits.R, and
# distribute that.
# ---------------------------------------------------------------------------

suppressMessages({
  library(bayesnec)
  library(brms)
  library(dplyr)
})

options(brms.backend = "cmdstanr", mc.cores = 4)

FORCE <- "--force" %in% commandArgs(trailingOnly = TRUE)

vig_dir <- "vignettes"
out_dir <- file.path(vig_dir, "fits")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Module 5 is not here. Its fits use datasets shipping with `bayesnec` and are
# made by scripts/generate_module5_fits.R, which prepares each dataset the way
# the module shows rather than re-evaluating the module's chunks. Module 7's
# are made by scripts/generate_module7_walkthrough.R for the same reason.
MODULES <- c(
  "2Fitting-a-CR-model-using-bayesnec",
  "4Model_averaging_and_multimodel_inference",
  "6Priors_and_Bayesian_inference"
)

# `runnable_chunks()` lives in scripts/qmd_chunks.R, shared with the live-script
# generator so that the two cannot read a module differently.
source("scripts/qmd_chunks.R")

message("fitting: ", format(Sys.time()))

for (mod in MODULES) {
  qmd <- file.path(vig_dir, paste0(mod, ".qmd"))
  stopifnot(file.exists(qmd))
  message("\n--- ", mod, " ---")
  m0 <- Sys.time()

  code <- runnable_chunks(qmd)
  targets <- sub('.*file\\s*=\\s*"([^"]+)".*', "\\1",
                 grep('save\\s*\\(.*file\\s*=\\s*"vignettes/fits/', code, value = TRUE))
  message("  ", length(targets), " fit(s) to make")

  # A module whose fits are all on disk is skipped, so that correcting one
  # module costs that module rather than the whole set. --force redoes
  # everything.
  if (!FORCE && length(targets) > 0 && all(file.exists(targets))) {
    message("  skipping, every fit already saved")
    next
  }

  # The chunks are evaluated from the project root, which is the directory a
  # render uses (`execute-dir: project`) and the one a participant has open.
  # Every path in a module is written `vignettes/...` to suit it.
  env <- new.env(parent = globalenv())
  grDevices::pdf(NULL)
  ok <- tryCatch({
    eval(parse(text = code), envir = env)
    TRUE
  }, error = function(e) {
    message("  FAILED: ", conditionMessage(e))
    FALSE
  })
  grDevices::dev.off()

  message("  ", if (ok) "done in " else "stopped after ",
          format(round(difftime(Sys.time(), m0), 1)))
}

saved <- list.files(out_dir, pattern = "\\.RData$", full.names = TRUE)

message("\ndone: ", format(Sys.time()))
message(length(saved), " objects in ", out_dir,
        " (", round(sum(file.size(saved)) / 1024^2, 1), " MB)")
