# DeepPheWAS: notes for Claude Code

DeepPheWAS is an R package for phenotype generation and association testing in phenome-wide association studies. Maintainer: Richard Packer (University of Leicester). See `DEVELOPMENT_PLAN.md` for the full plan and current phase.

## Repository layout

- `R/`: package functions (14 exported; see `NAMESPACE`).
- `inst/extdata/scripts/`: command-line wrappers that call the package functions, one per pipeline step (phenotype generation 01–05, association testing 01–05).
- `inst/extdata/`: phecode maps, PheWAS manifest, concept code lists, composite phenotype map.
- `inst/extdata/worked_example/`: simulated UKB-shaped data (100,000 participants). Source for test fixtures.
- `tests/testthat/`: tests. `tests/testthat/fixtures/`: small synthetic inputs and stored outputs.

## Rules

- **No real participant data in this repo or in any session.** Fixtures are synthetic, derived from `worked_example`. UK Biobank and All of Us data stay on their platforms (ALICE, RAP, All of Us Workbench).
- Run `devtools::test()` before and after every change. Run `devtools::check()` before opening a pull request.
- When a snapshot test changes, say which output changed and why. Do not update snapshots without that explanation.
- One branch per task. Small commits with messages that say what changed in the output, not only in the code.
- Keep the command-line scripts in `inst/extdata/scripts/` working: the WDL tasks call them.
- Use string column names in `dplyr::select()` (for example `select("eid", "date")`), not `.data$` inside `select()`, which is deprecated.

## Platforms

- UK Biobank RAP: WDL compiled with dxCompiler (Nick Shrine's wrappers).
- All of Us: Cromwell.
- ALICE (Leicester HPC): SLURM 24.11, Apptainer 1.1.9 module (pull works without sudo; set `APPTAINER_CACHEDIR`/`APPTAINER_TMPDIR` outside `/local`), R 4.3.1 module, Java 17, Cromwell with a SLURM backend.

## Related repositories

- `legenepi/DeepPheWAS`, branch `regenie`: Nick Shrine's RAP changes, to be merged here (Phase 2).
- `legenepi/deep_phewas_RAP_install`: current WDL and RAP wrappers, to be moved into `workflows/` here (Phase 3).
