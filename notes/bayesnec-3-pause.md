# Pause of the bayesnec 3.0.0 course update

The update of the course from `bayesnec` 2.1.3.39 to 3.0.0 is paused until
3.0.0 is released. RF stopped it on 2026-12-23 because `bayesnec` is being
reworked in response to Diego Barneche's review of the release, and the rework
removes three of the functions the course teaches. This note records what the
work had reached, what the rework invalidates, and the order to resume in.

The branch is `bayesnec-3.0.0`, based on `33dd784`. The work itself and RF's
rulings of 2026-12-21 are on issues #5, #6 and #7.

## State of the work at the pause

Five agents implemented the three issues on 2026-12-21, one scope each, against
`bayesnec` 3.0.0 at commit `948bba70`. Every module was revised, and 15 of the
course's fitted objects were refitted and verified. Two long jobs ran on the
AIMS HPC: the module 5 model screen and the module 8 table generator.

What was finished:

| Scope | Fits | State |
|---|---|---|
| setup pages, build scripts | the `drc` page's `ecx4param` | revised |
| modules 2, 3, 4, 6 | ten `m2_*`, `m4_*`, `m6_*` objects | revised and refitted |
| module 5 | none | revised; the screen completed on the cluster |
| module 7 | five `m7_*` objects | revised and refitted |
| module 8 | none | revised; the tables generated on the cluster |

What was outstanding when the pause began:

1. Module 5's archive fits. The generator cannot run until the screen's choice
   of equation is read into it.
2. Fifteen passages of module 8 that still quote a 2.1.3.39 table.
3. The archive chain: `measure_fit_times.R`, `write_provenance.R`,
   `bundle_fits.R`, `fits.sha256`, `N_FITS` in `fetch_fits.R`, the count and
   size on the setup page, and the release upload.
4. `generate_live_scripts.R`, which no agent was permitted to run.
5. Clearing `_freeze/`, then both renders.
6. The `CLAUDE.md` sections the change affects, and four files under `notes/`
   that name the deleted `generate_herbicide_fits.R`.
7. The `/dev/` documentation links, which change across modules 1, 5 and 6
   together once 3.0.0 is merged into `master`.

## The rework and its consequences

The `issue-693-single-fitting-function` branch merges the fitting functions
into `bnec()`. It is not yet merged into `predev`, and `predev` itself is ahead
of the pinned `948bba70`.

- `bnec_group(f, group_var = "g")` becomes
  `bnec(y ~ crf(x, model, by = g), factorise = TRUE)`.
- `bnec_hurdle()` becomes `bnec(family = hurdle_gamma(), factorise = TRUE)`,
  with the two-block family named in `family`.
- `bnec_joint()` is renamed `refit_joint()`.
- `refit_failing()` is added, which is the operation modules 4 and 7 teach by
  hand.

The course calls the three removed functions at 52 places across nine files:
modules 1, 5, 6 and 8, and the generators for modules 5 and 8,
`generate_live_scripts.R`, `measure_fit_times.R` and
`screen_module5_models.R`.

Four further changes alter numbers rather than calls, so a fit made under
`948bba70` does not answer the released package:

- Ten equations overflow `exp()` at steep curves, which is the cause of
  divergent transitions in those equations (`bayesnec` #701). Which equations
  pass `check_sampling()` therefore changes, and with it the model screen and
  every model weight.
- `nec()` computes the NSEC on a different grid from `nsec()`
  (`bayesnec` #697), so estimates quoted from a hurdle or model-averaged fit
  change.
- Each level of a grouped fit takes a seed derived from the call's seed and
  stored in `level_seeds` (`bayesnec` #702). Module 8's copper-against-zinc fit
  comes from the HPC store, and its key no longer answers the call.
- `refit_joint()` cannot estimate a separate survival curve for each level of a
  grouped two-block fit, which bears on what module 8 can claim.

## Work that survives the pause

The revised prose stands where it describes behaviour that the rework does not
touch, which is most of it. The register work, the figure replacements, the
deleted herbicide artefacts and the structural changes do not depend on the
function names.

The thirteen model screen results in `notes/module5-model-screen/` are a
complete 3.0.0 screen under `948bba70`, recovered on 2026-12-23 (see the defect
below). They will have to be re-run, because `bayesnec` #701 changes which
equations pass, but they establish that the choice of equation is stable: on
twelve of the thirteen examples the 3.0.0 screen chose the same equation as the
September screen, with a similar weight. The exception is the Poisson example on
*alga* contaminant B, where `ecxwb1` at a weight of 0.456 gives way to `ecxll5`
at 0.883. Expect the re-run to confirm rather than overturn the module's
examples.

Two screen examples are known to be wrong even under `948bba70`, and must be
re-run before their results are used. `gaussian_b_ad` and `beta_disp` hard-code
the equations they fit, which the script's own comment says to take
from the current run of the parent screen. Both ran against the September results.
`gaussian_b_ad` should fit `ecxwb1`, `ecxll5` and `ecxll4`, where `ecxll5` has
displaced `ecx4param`.

## A deploy that reverted a running job's results

`hpc/deploy.sh` copied the working tree to the cluster including the two
directories the cluster writes, so a deploy made while a job was running sent
the workstation's older copies over results that job had already written. On
2026-12-21 a deploy submitted at about 16:32 AWST, immediately before the
module 8 job, reverted seven of the thirteen screen results to the September
run. Every array task had reported success, and nothing in a log recorded the
loss; the seven were identified on 2026-12-23 by testing each file for
`divergent_ratio`, a column `check_sampling()` gained in 3.0.0.

The fitted sets survived, because the script excludes `*.rds`, so the seven
examples were re-run from the cluster's own copies in nine minutes rather than
refitted over five hours. `deploy.sh` now excludes
`notes/module5-model-screen/` and `vignettes/data/`: it ships inputs, not
results. Excluding them also repairs each script's skip of work whose output
exists, which is written to recover a timed-out subset of a job and could not,
because a deployed September result always looked like completed work.

## A defect not yet fixed

`scripts/generate_grouping_fits.R:553` writes the fallback string
`"no commit recorded"` through a `substr()` sized for a commit hash, so
`vignettes/data/grouping_provenance.txt` records `bayesnec: 3.0.0 (no commi)`.
The fallback applies whenever the package was installed from a source tree
rather than from GitHub, which is what the HPC container does.

## Resuming

Wait for 3.0.0 to be released rather than tracking `predev`. The rework is
what the pause is for, and the course cannot be written against a branch whose
exported functions are still changing.

In order:

1. Read the three issues and their rulings. Each ruling was made on the
   behaviour of `948bba70`, so check each against the released package before
   relying on it. The rulings that name a function are the ones to re-read
   first: ruling 2 of #6 on the hurdle fit, and rulings 1 to 4 of #7, which are
   written in terms of `bnec_group()`.
2. Convert the 52 call sites, and the prose that names the three removed
   functions.
3. Re-run the module 5 screen, all thirteen examples, with `gaussian_b_ad` and
   `beta_disp` corrected to the equations the new run chooses.
4. Refit every archive object, and the module 8 tables, under the released
   version.
5. Then the outstanding work listed above, in the order given there.

The five agents each wrote a report giving what changed in each file and why, in
`ignore/bayesnec-3-handover/reports/`. That directory is git-ignored, so those
reports are only on the presenter's machine, and a resumption takes what it
needs from the three issues instead.

## Questions not yet ruled on

Both were raised by the agents on 2026-12-21 and neither is settled.

1. Module 8: whether the regenerated plate table is to be read before the
   conclusion that ruling 3 of #7 asks for is written, and whether the hardness
   response keeps its shift off 0 and 1 now that no `brms` call needs it.
2. Module 7: under the upgraded toolchain `ecxll5` no longer exceeds the
   divergence limit, so the worked screen has no equation that fails on
   divergent transitions. The agent kept the three kinds of failure and drew
   the lesson that a failure to fit can be a property of the software version.
   `bayesnec` #701 changes this again, so the question is better answered after
   the release.
