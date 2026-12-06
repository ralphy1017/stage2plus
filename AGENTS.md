# Agent guide for stage2plus

Read [README.md](README.md) for user instructions, [CONTEXT.md](CONTEXT.md)
for scientific history, and [DEVELOPMENT.md](DEVELOPMENT.md) for run evidence.

## Stable release behavior

The regular stable preset is Stage2Plus v2.14: `fallback` single-frame 1/f,
`legacy` source-unmasked keep-trend scan, `large` 501-pixel trend, and both
object-masked smooth low-k terms enabled. Stable and Cluster Mode read
`SCI_ORIG` when present and otherwise `SCI`. The scan uses the 40th-percentile
profiles, clips the upper 10% of valid values, and subtracts a running-median
trend while retaining finer profile structure. The primary NMF wisp fit runs
after the scan and before the amplifier-local 2D and detector-wide y
polynomial fits; a residual NMF fit runs after those low-k fits.

`--cluster-mode` selects the reviewed extended-cluster preset:
`fallback`, `masked-continuous`, `vlarge` 101-pixel trend, 8-pixel profile
continuity, and both smooth low-k terms disabled. It still runs primary and
residual NMF wisp fitting and preserves the distinction between sky-retaining
`cal/` and sky-subtracted `cal_sky_renorm/`. This mode was visually reviewed
on program 01208, observation 004; that does not establish broad injected
source-flux recovery.

`--onef-mode auto` is opt-in. It tries a registered-dither scene and applies
any computable model even when optional held-out QC fails; if the fit cannot
be computed, it uses the configured scan. Unexpected processing errors fail
the group. Successful dither fits do not receive the custom amplifier-local
or detector-wide low-k fits. `--onef-scan-mode jumprope` is an explicit
ProFound-port comparison path and reads current `SCI`; it is not the stable
default.

The scan-only `Pro1oF/` intermediate contains corrected SCI plus
`SKY_Pro1oF`, the selected initial scan map. `cal/` subtracts selected 1/f
terms and NMF wisp models while retaining sky. `cal_sky_renorm/` also
subtracts masked median sky, `Background2D`, and the final pedestal. Never
measure absolute sky from `cal_sky_renorm/`.

`stage2plus.py` owns CLI validation, FITS-header grouping, long-wave then
short-wave scheduling, product assembly, metadata, and summary writing.
`steps.py` owns masks, WCS projection, scan and registered-dither fits,
optional low-k fits, sky, NMF, and FITS copying. `figures.py` renders one
step figure per exposure. `templates/` contains 16 NMF basis FITS assets.

## Preserve the science contract

1. Keep the stable default scan source-unmasked. Its distinct amplifier-local
   and detector-wide smooth 1/f fits use the grown Photutils object mask plus
   four extra pixels. The primary NMF fit precedes these smooth terms, and the
   residual NMF fit follows them. Do not move the NMF fit after the smooth
   terms without a reviewed comparison; that order previously let low-k
   models absorb 47–58% of an injected wisp pattern.
2. Cluster Mode changes the scan to masked-continuous and disables both
   smooth low-k terms. Do not add a smooth detector background subtraction to
   Cluster Mode's sky-retaining `cal/`; the purpose is to limit removal of
   diffuse cluster light. Preserve the NMF passes and existing
   `cal_sky_renorm/` sky steps.
3. Keep `Pro1oF/`, `cal/`, and `cal_sky_renorm/` distinct. The scan model is
   stored as `SKY_Pro1oF`. `cal/` does not receive median, `Background2D`, or
   pedestal subtraction; `cal_sky_renorm/` does. Do not measure absolute sky
   from the latter.
4. The exact ProFound-port option uses current `SCI`, dilated DQ bit 0,
   zero/nonfinite SCI, and `WISP_SOURCE_MASK` when present. The stable and
   cluster scans use `SCI_ORIG` when available. Preserve input FITS, PRIMARY,
   ERR, DQ, AREA, VAR_*, ASDF, and available `WISP_SOURCE_MASK` arrays;
   maintain checksums.
5. `large` means `keep_trend=True` / 501 pixels; `vlarge` means
   `keep_trend=True` / 101 pixels; `jumprope` means `keep_trend=False` with
   `trend_block=501` passed but inactive. Visit/module selectors only change
   single-frame scan windows.
6. Group by FITS `PROGRAM`, `OBSERVTN`, `VISIT`, `VISITGRP`, `SEQ_ID`,
   `ACT_ID`, detector, filter, and pupil. Single-frame mode accepts one
   exposure per group; registered-dither mode requires at least two. Run
   long-wave groups first so their masks can be projected to short-wave
   exposures. Do not mix calibration versions or duplicate basenames.
7. The object-mask segmentation uses a 2.8σ/5-pixel initial detection and a
   2.0σ/3-pixel residual detection after a seed-masked 512-pixel coarse
   background. Grown masks are capped at 32 pixels. `Background2D` uses
   256-pixel boxes, 3×3 filtering, biweight location, `SigmaClip()`, and
   `exclude_percentile=50`; photutils' default 10 excluded every box in tested
   grown-mask fields.
8. Missing NMF templates are recorded as `WISPMETH=NONE`; verify that this is
   expected for each detector/filter. Do not infer a wisp correction from a
   successful run when no basis matched or all fitted coefficients were zero.

## Run and verify batches

- Check repository status, current commit, and all input/output paths before
  acting. Do not stage unrelated work or generated diagnostics.
- On this host, use `/home/rzi/Work/pipeline/tools/checks/lease.py` for batch
  CPU leases. Set `--workers` equal to leased CPUs and write each run to a
  separate directory under `/data5/rzi/jp/<run>/`. One process handles one
  dither group and limits BLAS/OpenMP threads to one. Prior process RSS was
  about 1.4 GB; budget for concurrent groups, masks, and I/O cache.
- Start from an immutable input manifest. Run `--plan-only`; record the code
  revision and worktree diff; check group sizes, long-wave mask matches,
  template coverage, output estimate, and free space. For new settings, run
  a small long-wave plus short-wave pilot first. Capture stdout/stderr in
  `run.log`.
- After processing, require `summary.json` to show the intended selected and
  completed counts and no group errors. Count outputs in `Pro1oF/`, `cal/`,
  `cal_sky_renorm/`, `models/`, and `figures/`. Inspect representative
  figures across detectors, filters, NMF availability, and scan/dither paths.
  Reconcile partial output files after any failed group before retrying.
- Check SCI headers (`S2PVER`, `SCIEXT`, `STGORDER`, `ONEFMETH`, `ONEFSTAT`, `ONEFVER`,
  `ONEFAPPL`, `TRNMODE`, `TRNBLOCK`, `KEEPTRND`, `AMPLOWK`, `YLOWK`, `CLMODE`,
  `DITH1F`, optional `DITHQC`, `SKYSUB`, `SKYMED`, `BKG2D`, `SEGNSIG`,
  `SEGNPIX`, `SEGBKG`, `WISPMETH`, `PEDESTAL`). Verify FITS checksums and
  preserved non-SCI arrays. `Pro1oF/SCI` should equal input minus
  `SKY_Pro1oF`; `cal/SCI` should close against the recorded 1/f, low-k and
  NMF models; `cal_sky_renorm/SCI` should additionally close against
  `SKYMED`, `SKYBKG`, and `PEDESTAL` to float32 precision. Check that the
  masked median in the sky-subtracted product is near zero; never force
  `cal/` to a renormalized median.
- Do not infer full-database reliability from the 16-exposure v2 pilot or the
  320-frame 01208/004 cluster comparison. A 100k-frame campaign needs staged
  storage and throughput checks, sharded manifests, recovery planning, and
  sky/source injection checks. The CLI has no built-in resume or input/output
  version guard and can replace files in an existing output directory.

## Documentation and Git hygiene

Keep README as the user guide, CONTEXT as the scientific history, DEVELOPMENT
as the validation record, and this file as the operating contract. Update
them when algorithm order, masks, FITS headers, supported inputs, or resource
needs change. Stage only standalone repository files intended for the
release. Inspect the staged diff and remote branch before pushing; push when
the user has authorized it. Keep machine-specific data paths out of code and
provide clone users with configurable input/output paths.
