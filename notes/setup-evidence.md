# Setup requirements: evidence and decisions

Record of what the pre-workshop setup instructions rest on, and how strong each
part of it is. Written 2026-09-11 while rewriting module 1, which had been
unchanged since 2023 and directed participants to Rtools43 and R 4.3.x.

## Decisions

**Native Windows is the primary route. WSL is the documented fallback.** The
`rstan`-era difficulties on Windows were toolchain mismatches between
`StanHeaders` and `RcppEigen`, hand-edited `Makevars` and `-march=native`. The
`cmdstanr` backend removes most of them. WSL means a second R installation, a
second package library, path translation under `/mnt/c/`, and Positron remote
configuration, which is a second operating system to debug alongside the
modelling. It is the right answer only where compilation is blocked or crippled
by endpoint security, where a Linux server or HPC environment has to be matched,
or where the participant already works in a shell.

**The sampling backend is `cmdstanr`, set once with
`options(brms.backend = "cmdstanr")`.** `rstan` still has to be installed,
because `brms` imports it and loads its namespace, but it does not have to be
the backend.

**Two platforms are tested: native Windows and WSL.** macOS cannot be tested on
the available hardware. WSL doubles as the Linux path and as the Windows
fallback, so testing it serves two purposes.

**The verification script is the contract, not the instructions.**
`vignettes/check_setup.R` defines what "ready" means. Platform instructions are
best-effort routes to passing it. A participant on an untested platform who
passes is ready; one who fails sends the output back before the day. This is
what makes "no troubleshooting during the workshop" achievable, since
instructions alone cannot establish who is ready.

## Verified on Linux, 2026-09-11

`vignettes/check_setup.R` was run end to end under WSL2 Debian and passed every
stage: R 4.6.1, `bayesnec` 2.1.3.7, `brms` 2.23.0, `cmdstanr` 0.9.0, `rstan`
2.32.7, CmdStan 2.39.0 at `~/.cmdstan/cmdstan-2.39.0`,
`check_cmdstan_toolchain()` clean, the bundled `bernoulli` example compiled and
sampled, and a small `brms` model fitted through the `cmdstanr` backend. The
`bayesnec` version check reported the expected warning against the placeholder
target of 2.2.0.

This verifies the end state on Linux. It does not verify the instructions,
because the machine was already configured.

## Observed on a fresh Windows machine

RF assisted an installation on a fresh Windows machine shortly before
2026-09-11. One failure occurred and one fix resolved it.

`cmdstanr::install_cmdstan()` failed. `cmdstanr::install_cmdstan(overwrite =
TRUE, quiet = FALSE)` then succeeded. The likely cause is that the first attempt
created the version directory and failed partway through the build; on a second
attempt without `overwrite`, `cmdstanr` declines to clobber the existing
directory, and the resulting error resembles the original failure without being
it. A transient file lock, of the kind antivirus scanning produces on a
freshly written file, is a less likely alternative.

**Consequence for the instructions:** direct participants to
`install_cmdstan(overwrite = TRUE, quiet = FALSE)` on any retry, and tell them
that `quiet = FALSE` only changes how much build output is printed. The default
output is truncated and does not identify which of the three stages —
download, extraction, build — failed.

## Windows verification, 2026-09-11

Two rounds were run on Windows 11 (build 26200). The full account is in
`ignore/windows-checks/windows-setup-report.md`, which is not tracked; the report
was rewritten after the first round and supersedes itself in three places.

### The specified route passes

The combination module 1 instructs was run in full for the first time — R 4.5.1,
Rtools45, `cmdstanr` 0.9.0, CmdStan 2.39.0 at `C:/cmdstan` — and every stage
passed, with only the `bayesnec` 2.2.0 placeholder warning outstanding. No step
beyond the module's own instructions was needed.

### Two defects in module 1, both of which stop a participant

`install_cmdstan(dir = "C:/cmdstan")` fails when the directory does not exist:
`cmdstanr` does not create it. Module 1 now calls `dir.create()` first.

The CmdStan download exceeds R's default `options(timeout)` of 60 seconds. The
archive is 48.6 MB; on a connection delivering about 500 KB/s the download failed
at the default and completed in 4.9 minutes at `options(timeout = 1800)` with
nothing else changed. The `timeout` argument of `install_cmdstan()` does not
govern the download, and its default of 1200 was in force for the failed attempt.
Conference and hotel networks are commonly slower, so this will affect more
participants than it did there. Module 1 now sets the option and says why.

### Changing Rtools invalidates an existing CmdStan

CmdStan builds its own `tbb.dll`, linked against the toolchain that built it. A
CmdStan 2.36.0 built under Rtools44 requires `libgcc_s_seh-1.dll` and
`libstdc++-6.dll` from `C:\rtools44\ucrt64\bin`, which Rtools45 does not
provide. After installing Rtools45 the model still compiled and every chain
exited with `STATUS_DLL_NOT_FOUND`, reported as "No chains finished
successfully". Rebuilding CmdStan resolved it. Anyone upgrading R and Rtools
between installing CmdStan and the workshop will meet this; it is now in module
1's troubleshooting section.

### Two claims retracted

**The TBB PATH entry is not required.** `CmdStanRun` places that directory on the
PATH of the chain process itself, and the passing run above had no TBB entry in
the user PATH. The original evidence came from a test in Git Bash, which supplies
`libwinpthread-1.dll` — that DLL, not `tbb.dll`, was what the stale executable
could not find. The `tbb_path` check has been removed and a comment in stage 3
records why.

**`check_cmdstan_toolchain(fix = TRUE)` is not a required step.** It was reported
as required because `C:\rtools44\ucrt64\bin` was empty on that machine. That
applies only to `cmdstanr` 0.8.0, or to CmdStan older than 2.35.0. In 0.9.0,
`rtools4x_toolchain_path()` selects `x86_64-w64-mingw32.static.posix`, which the
Rtools installer ships populated, and the check passed against a stock Rtools45.
A stock Rtools does have an empty `ucrt64\bin`; current `cmdstanr` does not use
it. Module 1 has been reverted to describing the step as a check.

### The cmdstanr version requirement

`cmdstanr` 0.9.0 maps R 4.5.x to Rtools45 and refuses Rtools44 outright.
`cmdstanr` 0.8.0 maps every R from 4.4 onward to Rtools44 and never looks for
`RTOOLS45_HOME`, so a participant with an older copy who follows module 1 and
installs Rtools45 is told Rtools44 is missing. Module 1 installs from the Stan
r-universe, which serves 0.9.0, so a clean machine is unaffected and the exposure
is to anyone with an existing installation.

`check_setup.R` reports the `cmdstanr` version on Windows as a **warning below
0.9.0, not a failure**. A warning is the right level: an older `cmdstanr` paired
with the Rtools it expects is a working configuration, as the presenter's machine
shows, so the mismatch is with module 1's instructions rather than with the
machine.

## Advice not yet observed here
## Advice not yet observed here
## The bayesnec version the site is built against

**The site tracks the head of `dev`** (RF, 2026-09-11). The 2.2.0 development
work is close enough to settled that further API changes are expected to be few,
so building against a frozen commit would hold the course behind the package for
no benefit.

```r
remotes::install_github("open-AIMS/bayesnec", ref = "dev")
```

The commit each build actually used is recorded here rather than pinned, so a
published page remains attributable to a state of the package.

| Date | commit | Version | Modules rendered |
|---|---|---|---|
| 2026-09-11 | `dev` `fc33ca84` | 2.1.3.33 | 2, 3, 5 |
| 2026-09-11 | PR #321 `3226749` | 2.1.3.34 | 4, 6 |
| 2026-09-16 | `dev` | 2.1.3.35 | 2, 3, 4, 5, 6, 7, 8 |
| 2026-09-17 | `dev` `15c12765` | 2.1.3.37 | 2, 3, 4, 5, 6, 7, 8 |
| 2026-09-17 | `dev`, after #228 merged | 2.1.3.39 | 3, 4, 5, 6, 8 |
| 2026-09-19 | `dev`, the build installed 2026-09-17 | 2.1.3.39 | 2, 6 |
| 2026-09-19 | `dev` `7fd05253`, the same installed build | 2.1.3.39 | 1, 2, 3, 4, 5, 7, 8 |
| 2026-09-19 | `dev` `7fd05253`, the same installed build | 2.1.3.39 | 1, 2, 3, 4, 5, 6, 7, 8 |
| 2026-09-19 | `dev` `7fd05253`, the same installed build | 2.1.3.39 | 5 |

The fourth 2026-09-19 row is module 5 alone, re-rendered after *Preparing the
response* was moved to sit immediately before *Dispersion that changes across the
curve*, which was promoted to a section in its own right, and a posterior
predictive band figure was added to the worked case. Module 5 was the only
document that re-executed; every other page restored from `_freeze/` unchanged,
their sources being untouched since the row above. `dev` had advanced two commits
further, to `91a71a85`, and both change planning notes only, so the package code
is as it was at `fca39e10`. The build was not reinstalled, for the reason given
below, and the whole site remains attributable to `7fd05253`.

The third 2026-09-19 row is module 5 alone, re-rendered after the grouped
`pp_check()` display was replaced by `check_fit()` comparisons for the binomial,
Poisson and Gaussian examples. The build was not reinstalled, for the reason
given below, so the page is attributable to `7fd05253` along with the rest of the
site. Modules 1, 2, 3, 4, 6, 7 and 8 re-executed in the same pass although nothing
in this session touched them, because their sources hold uncommitted edits from
other sessions and `freeze` keys on the source document. The `drc` reference
restored from `_freeze/` unchanged.

The second 2026-09-19 row is the re-render after module 4's screening sections
were trimmed to a pointer at module 7 and the three cross-references into them
were repointed. The stored results for modules 2, 4 and 8 were cleared
deliberately, those being the three edited. Modules 1, 3, 5 and 7 re-executed as
well, which their freeze timestamps record; 1, 3 and 7 hold uncommitted source
edits from other sessions, and why module 5 re-executed was not established.
Module 6 and the `drc` reference restored from `_freeze/` unchanged and remain
attributable to the rows above.

The build was not reinstalled for this pass, although `dev` had advanced
twenty-eight commits past `7fd05253` by 2026-09-19, to `fca39e10`. The rule
below is to track the head of `dev`, and it was set aside here because a partial
upgrade is worse than a lag: `fca39e10` changes where the N(S)EC is censored and
`eab1bc22` changes what a `bayesmanecfit` retains, so modules 2, 4 and 8 would
have reported estimates the rest of the site was not rendered under. Rendering
against `7fd05253` leaves every page attributable to one commit. RF approved this against
the two alternatives, a partial upgrade and a full reinstall with a rebuild of
the fits archive. Taking the upgrade means re-rendering everything and
rebuilding `vignettes/fits/`, which §5 requires after any `bayesnec` upgrade.

The first 2026-09-19 row is modules 2 and 6 alone, re-rendered into `docs/dev/`
after a `compare_posterior()` section was added to module 2 and a section on the
uses of the posterior sample to module 6. `vignettes/fits/m2_ecxll3_fit.RData` was
fitted in the same pass and under the same build, which makes it the only object
in the archive fitted under 2.1.3.39.

The 2026-09-17 row against 2.1.3.39 is the re-render after the four parallel
module revisions were merged. Modules 3, 4, 5, 6 and 8 had their stored results cleared and
re-executed; the rest of the site was restored from `_freeze/` unchanged, so
those pages remain attributable to the row above.

That row was first recorded here as a departure from the rule below that the
site tracks the head of `dev`, on the reasoning that module 8 needs `lum31` and
`lum31` was only on the branch of PR #228. The reasoning was out of date by a few
minutes. PR #228 merged into `dev` at 08:18 UTC on 2026-09-17, and the build
installed in the shared user library was packaged at 08:26 UTC the same day,
reports 2.1.3.39 and contains `lum31`. `dev` head `9c0d478f` also reports
2.1.3.39 and includes `data/lum31.rda` and the `bnec_group()` source. The renders
were therefore made against `dev`, which is what the rule asks for, and no
re-render is needed.

Two consequences. `~/R/m8lib` is redundant now that `lum31` is on `dev`, and
module 8 renders against the ordinary library with no `R_LIBS_USER` set. The
warning in `§4` of `CLAUDE.md` that module 8 needs an unmerged branch is spent,
and that section should be revised the next time it is touched.

The general trap stands even though it did not apply here. Reaching a private
library needs `R_LIBS_USER` set to that directory *followed by* the ordinary
user library: replacing the user library outright leaves `rmarkdown` unavailable
and the render fails before any chunk runs, with "The rmarkdown package is not
available in this R installation".

The row before them is the whole site rendered against one version, which the
note below asked for. It was taken to revise module 7 around the workflow of the `example9`
vignette, and 2.1.3.37 was chosen over the branch of PR #372 that carries that
vignette because the branch is behind `dev`: it lacks `dd052108`, which supports
`dispersion()` on a model set, and the count-hurdle work merged as #225.
Installing it would have regressed the package. PR #372 adds vignette text and no
R code, so the workflow it demonstrates is available on `dev`.

The saved fits in `vignettes/fits/` were made under 2.1.3.35. They were checked
against 2.1.3.37 before the re-render rather than refitted: `m2_bnec_fit`
returned a *NEC* of 1.5353 and an EC10 of 1.5967, and `m5_exp_5` an EC10 of
4.3318, each unchanged from the values the 2.1.3.35 render reported.

The second row departs from `dev`. Module 4 demonstrates model averaging by
combining single fits with `c()` and `amend()`, which is the path on which the
pseudo-BMA weighting default was lost (#320); PR #321 supplies the default
wherever a set is assembled, and RF approved building module 4 against whatever
version works. Module 6 was rendered in the same pass.

Modules 2, 3 and 5 remain frozen against `fc33ca84` and are unaffected: #321
changes only how weights are defaulted when a set is assembled outside `bnec()`,
and none of them does that. Re-render everything once #321 merges to `dev`, so
the whole site reports one version.

Re-check `dev` before a render, reinstall if it has moved, and clear `_freeze/`
for every module that fits a model, because freeze does not notice a package
upgrade. Add a row above when the commit changes.

Module 1 is a separate matter. Participants are told to install a specific
version, and that instruction cannot track a moving branch; its placeholder is
filled from the release once the 2.2.0 work concludes.

Two 2.2.0 changes were confirmed present at `fc33ca84` by rendering module 2
against it: the default `resolution` in `ecx()` and `nsec()` is 200 rather than
1000, and `hormesis_def` is absent from both while `ecnsec()` exists. The
`ne_posterior` and `ne_type` elements of a `bayesnecfit`, and the `ecx()` default
of EC10 and `nsec()` default `sig_val` of 0.01, are unchanged from 2.1.3.7.

## Instruction corrections for module 1

- Rtools must match R: **Rtools45 for R 4.5.x**, Rtools44 for 4.4.x. Module 1
  currently names Rtools43 and R 4.3.x and links to
  `rtools43-5550-5548.exe`. A mismatched Rtools is the most common single
  failure.
- `cmdstanr` is installed from **`https://stan-dev.r-universe.dev`**. Module 1
  uses `https://mc-stan.org/r-packages/` and states that `cmdstanr` "is not on
  CRAN yet".
- Module 1 describes CmdStan with reference to version 2.29.2 and includes a
  build-from-git-clone route. `cmdstanr::install_cmdstan()` replaces all of it.
- Set `CMDSTAN=C:/cmdstan` in `.Renviron` where CmdStan was installed to a
  non-default path, or CmdStan is reported as absent in every new session. This
  bullet gave `options(cmdstanr_cmdstan_path = "C:/cmdstan/cmdstan-x.xx.x")` in
  `.Rprofile` until 2026-12-21, which has no effect, since `cmdstanr` takes the
  path from the `CMDSTAN` environment variable and from no R option. Verified
  under `cmdstanr` 1.0.0 on 2026-12-21 (WSL, R 4.6.1): with `CMDSTAN` unset and
  the option set in `.Rprofile`, `cmdstan_path()` raised "CmdStan path has not
  been set yet"; with `CMDSTAN` naming the directory holding the versioned
  install, it returned that install. `CMDSTAN` can name either the parent
  directory or the versioned one inside it. The `.Renviron` route was read
  correctly by Windows R 4.5.1, where only `cmdstanr` 0.8.0 and no CmdStan are
  installed, so the Windows combination of `cmdstanr` 1.0.0, Rtools and
  `C:/cmdstan` is not itself re-verified.
- Give participants a time box. Thirty minutes for the native route, after
  which the fallback is WSL rather than further configuration.

## Provenance

The Windows material comes from a conversation in which RF assisted the
installation. The observed failure and its fix are first-hand. The four
conditions in "Advice not yet observed here" are from the same conversation but
are general guidance rather than observations from that machine, and are
labelled as such above.

## Module 7 is on hold

**RF, 2026-09-12.** Conversion is written and committed but is not registered on
the site, and the fit-generation run was stopped after a few minutes.

The reason is not the fits. Module 7 fits seven herbicides by splitting the data
and mapping `bnec()` over the pieces, which is what the 2023 analysis did and
what `scripts/generate_herbicide_fits.R` reproduces. `bayesnec` now exports
`bnec_group(formula, data, group_var, family, ...)`, which fits the levels of a
grouping variable in one call and returns one object, together with
`crossed_group_weights`, `compare_estimates` and `compare_fitted`. The
split-and-map pattern is superseded, and teaching it would teach the old way of
working.

The new grouping vignette on PR #228 is the reference for how this should now be
written. Module 7 should be rewritten around `bnec_group()` once that vignette
has settled, and the generation script rewritten with it or dropped.

Module 8 is the grouping and factor-covariate module and is the same PR's
subject, so 7 and 8 should be planned together rather than separately. Module 8
should also no longer need the raw `brms` helpers in `vignettes/functions.R`,
which were written before this functionality existed.
