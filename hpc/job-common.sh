#!/bin/bash
# Shared setup for the course's cluster jobs. Sourced, not executed.
#
# The course fits most of its objects on the presenter's workstation. Two jobs
# are too long for that: the module 5 model screen, which fits every equation to
# each of 13 examples, and the module 8 generator, whose plate section is four
# fits of about half an hour. Both run here instead.
#
# The container is the one the grouping-structures compendium built for the
# bayesnec example8 render. It is bound read-only and is not rebuilt here: its
# package set is recorded in that repository's hpc/image.lock, and the course
# records the versions of each run in its own provenance files.

set -euo pipefail

# `module` returns non-zero where these are already loaded, which under `set -e`
# would end the job before it started.
module load slurm || true
module load singularity || true
command -v singularity > /dev/null || {
  echo "singularity not on PATH after 'module load singularity'" >&2; exit 1; }

STUDY="${CRS_STUDY:-/export/scratch/$USER/cr-course}"
cd "$STUDY"
mkdir -p logs

SIF="${CRS_SIF:-/export/scratch/$USER/grouping-structures/bayesnec-precompile.sif}"
LIB="${CRS_LIB:-$STUDY/lib}"
SRC="${CRS_SRC:-$STUDY/bayesnec-src}"

[ -f "$SIF" ] || { echo "no container at $SIF" >&2; exit 1; }

# singularity bind-mounts $HOME, so without this the container's R reads the
# account's own library and startup files from the host and can load a bayesnec
# that is not the one installed here.
RENV=(--env R_LIBS="$LIB" --env R_LIBS_USER="$LIB" --env R_LIBS_SITE=
      --env R_ENVIRON_USER=/dev/null --env R_PROFILE_USER=/dev/null)

# One Stan program cache per array task. bayesnec writes its priors into the
# Stan source as literals, so two tasks share almost no compiled program, and a
# shared cache would let two of them run make on the same executable path.
CACHE="${CRS_STAN_CACHE:-$STUDY/stan-cache/task-${SLURM_ARRAY_TASK_ID:-single}}"
mkdir -p "$CACHE"

# Run one Rscript inside the container, from the course checkout, with the
# host's R libraries kept out. The course sets execute-dir: project, so every
# path in a script is written from the repository root and the working
# directory must be that root.
crs_r() {
  singularity exec -B "$STUDY":"$STUDY" -B "$(dirname "$SIF")":"$(dirname "$SIF")":ro \
    --pwd "$STUDY/cr_modelling_training" \
    "${RENV[@]}" --env CMDSTAN_CACHE="$CACHE" \
    --env LUM31_TOX_FIT="${LUM31_TOX_FIT:-}" \
    "$SIF" Rscript "$@"
}

# Report the versions every job runs under, into its log. The course quotes
# numbers these jobs produce, so the versions are part of the result.
crs_versions() {
  singularity exec -B "$STUDY":"$STUDY" --pwd "$STUDY" "${RENV[@]}" "$SIF" \
    Rscript -e '
      lib <- normalizePath(Sys.getenv("R_LIBS"))
      p <- find.package("bayesnec")
      if (!identical(normalizePath(dirname(p)), lib))
        stop("bayesnec resolved to ", p, ", not the job library ", lib)
      cat("bayesnec ", as.character(packageVersion("bayesnec")),
          " (", readLines(file.path(lib, ".commit"))[1], ")\n", sep = "")
      cat("brms ", as.character(packageVersion("brms")),
          ", cmdstanr ", as.character(packageVersion("cmdstanr")),
          ", R ", as.character(getRversion()), "\n", sep = "")'
}
