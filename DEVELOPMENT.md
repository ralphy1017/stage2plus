# Development brief: default 1/f correction for science imaging

**Audience:** future agents developing the standalone Stage2Plus reducer and
its SKYSURFIR integration.

**Current status (2026-12-06):** v2.14 is the stable default again, with the
reviewed `--cluster-mode` preset included. The regular default uses the
source-unmasked single-frame keep-trend scan (`large`, 501 pixels), then the
primary NMF fit, object-masked amplifier-local and detector-wide y low-k
fits, and residual NMF fit. It reads `SCI_ORIG` when available. Cluster Mode
uses the reviewed masked-continuous `vlarge` 101-pixel scan with 8-pixel
continuity, disables both smooth low-k fits, and retains NMF and sky-product
steps. The 320-frame ProFound-port experiment completed but was visually
judged inferior to the selected v2.14 result; it remains an explicit
comparison option, not the default. Neither comparison establishes
diffuse-cluster-flux recovery by injection.

## 2026-12-06: explicit ProFound-port comparison on 01208/004

The full available observation manifest contained 320 exposures in 120 groups
(24 long-wave groups processed first, followed by 96 short-wave groups). With
16 leased CPUs, the run produced 320 files each in `Pro1oF/`, `cal/`,
`cal_sky_renorm/`, `models/`, and `figures/`; 320/320 1/f models were applied,
with zero group errors. All used `ONEFVER=JPROFND`, `TRNMODE=jumprope`,
`TRNBLOCK=501`, `KEEPTRND=False`, `AMPLOWK=False`, and `YLOWK=False`. NMF
bases were available for 120 frames and 41 frames had at least one nonzero
coefficient. Representative FITS products passed checksums; sequential
float32 arithmetic closed for the scan, sky-retaining, and sky-subtracted
branches. The R/NumPy scan comparison remains limited to synthetic frames.

The before/after comparison uses the completed v2.14
masked-continuous/501-pixel workflow with amplifier-local and detector-wide
y low-k fits enabled. Because more than one estimator setting changed, this is
not a one-parameter comparison. There was no injected cluster-flux recovery
test.

- v2.16 products and step figures: `/tmp/stage2plus-1208004-jumprope-20261206/`
- scaled before/after contact sheets:
  `/tmp/stage2plus-1208004-jumprope-20261206/comparison_to_v214/`
- previous run: `/data5/rzi/jp/stage2plus-1208004-v214-cluster-inspection-20261129/`
- input manifest: `/tmp/stage2plus-1208004-inputs.txt`

The user visually preferred v2.14 and selected it as the stable default.
This scan remains available through explicit settings but is not the default.
The stable-default release and its documentation are pushed to
`ralphy1017/stage2plus` `main` in commit `dbbfc46`.
The local low-k fitter now skips only an amplifier with too few valid tiles,
and model FITS are written with checksums. The default per-frame order remains
keep-trend scan, primary NMF fit/subtraction, object-masked 2D low-k fit, then
a residual NMF fit on the sky-bearing `cal`. `cal/` still excludes median,
`Background2D`, and pedestal subtraction. Those sky steps follow NMF in
`cal_sky_renorm/`. Object segmentation remains a 2.8σ/5-pixel seed plus
2.0σ/3-pixel residual detections after a seed-masked 512-pixel coarse
background. The two-frame template-injection test is in
`diagnostics/wisp-order-mini-20261107/`; the code-path mini-run is in
`/tmp/stage2plus-v211-wisp-order-mini-20261107/`. The tested
low-k-before-NMF order allowed the 1/f model to absorb 47–58% of a known
injected WISP pattern; the revised order reduced that to 3–6%. This is not
broad source-flux or diffuse-light validation, and production outputs were
not changed.

## 2026-11-29: scan-and-wisp-only low-k isolation test on 01208/004

For the extended cluster, a local opt-out `--no-onef-global-y-lowk` was added
to isolate the stripe scan from the detector-wide y-polynomial low-k term.
Used together with `--no-onef-amp-lowk`, the fallback subtracts the masked
continuous keep-trend scan and NMF wisp fits, without either smooth 1/f
surface. The defaults remain unchanged. The sky-retaining `cal/` branch
subtracts only those 1/f and WISP corrections. `cal_sky_renorm/` additionally
subtracts the object-masked global median, one detector-wide Photutils
`Background2D` surface, and the final masked pedestal.

The mini-run covered all six 04101 F150W dithers on NRCB2 and NRCB4 plus six
NRCBLONG F277W mask companions (18 exposures, three groups, two workers).
It completed 18/18 with zero group errors and applied the scan correction to
all 18; the NMF WISP template was available for the six NRCB4 frames. All 36
output SCI extensions passed CHECKSUM/DATASUM verification and record
`AMPLOWK=False`, `YLOWK=False`. The sky-subtracted masked medians are within
1.5e-11 MJy/sr of zero. The 2D background fit excluded 19–47 of 64 boxes in
the short-wave frames, leaving sparse sky constraints in the most crowded
exposures.

- Products and 18 step figures:
  `/data5/rzi/jp/stage2plus-1208004-simple-global-bg-2d-20261129/`
- Default-versus-simple final-product comparisons (four PNGs):
  `/data5/rzi/jp/stage2plus-1208004-simple-global-bg-2d-20261129/comparison_to_default/`
- Input manifest: `/tmp/stage2plus-1208004-simple-global-background-test.txt`

The comparison is visual evidence only, not an injected cluster-flux
recovery test. The sky-subtracted 2D surface is fit from unmasked boxes and
interpolated across the frame; incomplete object masks can still bias that
surface. Keep the absolute-sky `cal/` product separate from this
sky-subtracted branch. These opt-outs are bundled by v2.15 `--cluster-mode`;
standard defaults are unchanged.

## 2026-11-30: vlarge 101-pixel comparison on 01208/004

Reran the same 18-frame cluster sample with only the keep-trend window changed
from `large` 501 pixels to `vlarge` 101 pixels. Both amplifier-local and
detector-wide y-polynomial low-k terms remained disabled; masks, scan
continuity, NMF ordering, global median, and `Background2D` sky subtraction
were held fixed. The run completed 18/18 with zero group errors. All output
SCI headers record `TRNBLOCK=101`, `AMPLOWK=False`, and `YLOWK=False`; all 36
output SCI checksums passed.

- vlarge products and 18 step figures:
  `/data5/rzi/jp/stage2plus-1208004-simple-vlarge-101-20261130/`
- 101-vs-501 comparisons (one sheet per NRCBLONG, NRCB2, NRCB4 group):
  `/data5/rzi/jp/stage2plus-1208004-simple-vlarge-101-20261130/comparison_to_501px/`
- 501-pixel reference products:
  `/data5/rzi/jp/stage2plus-1208004-simple-global-bg-2d-20261129/`

The final image panels are visually close at the shared stretch, while the
difference panels show that the fitted stripe models differ across detector
regions. This is a comparison of these frames, not evidence of unbiased
cluster-flux recovery or a new default selection.

## 2026-11-30: Cluster Mode packaging

The reviewed 101-pixel simple workflow is available as the opt-in
`--cluster-mode` preset. It fixes `onef-mode=fallback`,
`onef-trend-mode=vlarge` (101 px), `onef-scan-mode=masked-continuous`, and
8-pixel continuity, and disables both amplifier-local and detector-wide y
low-k terms. It keeps the existing object segmentation, NMF wisp passes, and
sky branches. The `cal/` branch retains sky; `cal_sky_renorm/` subtracts the
masked median, `Background2D`, and pedestal. Standard defaults are unchanged.
Outputs record `CLMODE=True`, and `summary.json` records `cluster_mode: true`.

The implementation is packaged in v2.15. The 18-frame evidence is at
`/data5/rzi/jp/stage2plus-1208004-simple-vlarge-101-20261130/`. This is a
reviewed workflow for the tested 01208/004 frames, not broad flux validation.

## Historical user goal through 2026-11-30

The standing default is again the source-unmasked per-frame
`keep_trend=True` scan; registered-dither modeling is opt-in via
`--onef-mode auto`. The 01208/004 tests added the source-masked Cluster Mode
preset for extended-source cases. The ProFound-port comparison documented
above did not replace the stable v2.14 default.

The long-term scope is all selected science imaging, including groups with
fewer than four dithers. Instrument-specific adapters and validation are
required: current Stage2Plus supports NIRCam imaging, and its NIRCam masks,
templates, and thresholds must not be applied blindly to NIRISS or MIRI. The
general v2.15 standard default at that time was the source-unmasked scan
followed by NMF and masked low-k corrections. The local code also accepts
`--onef-trend-mode`, `--onef-scan-mode`, `--onef-continuity-px`, and
per-visit `--vlarge-visit-module` overrides. Unsupported or failed exposures
must receive an explicit hold or failure status, never silently pass through
as corrected.

This brief does not authorize a production database run. It records the
requested behavior and the evidence still needed before broad use.

## 2026-11-28: source-masked continuous scan test on 01208/004

The current user reported that the unmasked per-column scan oversubtracts
diffuse galaxy-cluster light and leaves amplifier/background offsets in
observation 01208/004. The code now has the opt-in
`--onef-scan-mode masked-continuous` path. It measures both scan profiles
outside `LOWKMASK` (grown Photutils objects plus four extra dilation pixels),
applies the estimated correction beneath masked pixels, and applies an 8-pixel
Gaussian regularization along detector columns and across amplifier-profile
seams. The option does not change the default `legacy` source-unmasked scan.
`--onef-trend-mode large|vlarge` still chooses the 501- or 101-pixel trend
window independently.

The scan-only comparison used all 320 available NIRCam `cal` exposures. For
the 13 long-wave frames where the grown+dilated mask covered over half the
detector, masked-continuous `large` reduced median RMS of the fitted model
under objects by 57% versus unmasked `large` (0.002471 to 0.001063 MJy/sr).
The median unmasked row-profile RMS improved by 38% (0.001553 to 0.000959),
and the four-amplifier median span improved by 10% (0.001713 to 0.001545).
Masked-continuous `vlarge` preserved slightly more model-scale source
structure (object-region model RMS 0.000972) but left more row residual and a
slightly larger amplifier span. `large` was selected as the better balance
for this observation. These are model/residual diagnostics, not an injected
galaxy-flux recovery test.

The full local run used 16 leased CPUs, all 320 files, and the
`masked-continuous`/501-pixel setting. It completed 320 `cal/`, 320
`cal_sky_renorm/`, 320 model FITS, and 320 figures with zero group errors.
Every exposure records `DITH1F=True`, `ONEFOBJ=True`, `ONEFVER=SCAN-MC1`, and
`TRNBLOCK=501`. The final masked median in `cal_sky_renorm/` was at most
5.9e-11 MJy/sr in absolute value. Exact sequential SCI arithmetic closed for
all 320 `cal/` and `cal_sky_renorm/` files; the two product directories and
all model HDUs have valid FITS checksums.

Nineteen exposures had one amplifier with fewer than 11 unmasked 128-pixel
tiles. The local low-k fit now records and skips only that amplifier instead
of failing the exposure or fitting a surface through the cluster. This avoids
an unsupported local fit but can leave a residual amplifier offset there;
inspect the listed amplifier entries in `summary.json` before downstream use.
The initial attempt stopped at 58/320 because it failed the whole group when
A3 was unmeasurable in `jw01208004001_04101_00006_nrcblong_cal.fits`. Do not
use the partial first attempt.

The successful outputs and comparison figures are under
`/data5/rzi/jp/stage2plus-1208004-masked-continuous-large-rerun-20261128/` and
`/data5/rzi/jp/stage2plus-1208004-scan-comparison-20261128/`. The incomplete
first attempt is under
`/data5/rzi/jp/stage2plus-1208004-masked-continuous-large-20261128/`.
Production outputs were not modified. The opt-in algorithm, 8-pixel
regularization scale, per-amplifier skip rule, and source-flux preservation
still need independent injection and manual validation on this and other
cluster observations before changing the global default.

## Current implementation and pilot evidence

The Stage2Plus code at this document's creation was v2.0, commit `c5dcd92`,
under `stage2plus.py` and `steps.py`. It groups exposures by FITS program,
observation, visit, visit group, sequence, activity, detector, filter, and
pupil. That baseline required at least four dithers. Its dither method aligns
peer images using a translation-only check, forms a median scene, fits
amplifier-row and detector-column residuals, and holds out up to two peers
for QC. A fit exception fails its group. The correction is still written
when `DITHQC=False`.

The user's 2026-11-03 pilot covered 352 NIRCam Stage 2 exposures from visits
1176231, 2738005, and 1727001 (78 groups). The detailed report, manifests,
logs, outputs, figures, and partial-product inventory are in:

[`../../skysurfir/stage2plus-tests/20261103T181509Z-visits-1176231-2738005-1727001/STAGE2PLUS_VISIT_PILOT_REPORT.md`](../../skysurfir/stage2plus-tests/20261103T181509Z-visits-1176231-2738005-1727001/STAGE2PLUS_VISIT_PILOT_REPORT.md)

The baseline run used an isolated copy with full-WCS peer reprojection and
group-level error isolation. It kept Stage2Plus's science estimators and
default object mask. Results:

| Visit ID | Selected | Complete in whole groups | Group errors |
|---|---:|---:|---:|
| 1176231 | 152 | 88 | 16 |
| 2738005 | 120 | 18 | 17 |
| 1727001 | 80 | 0 | 20 |
| **Total** | **352** | **106** | **53 of 78** |

After that pilot, the local v2.1 implementation allows groups with one or
more exposures. Groups of four or more first try the registered-dither model;
groups below four skip to the backup. A dither fit exception or failed
held-out QC discards that candidate and selects one single-frame
`profoundSkyScan`-style model with `keep_trend=True`. The backup uses the
Jumprope settings documented below, the same object/DQ/wisp fit mask, and is
subtracted once in both product branches. It is recorded as `ONEFMETH=SELF`,
`ONEFAPPL=True`, and `ONEFSTAT=REVIEW`; a measurable failed dither QC remains
`DITHQC=False`, while an unavailable check is null in JSON and omitted from
FITS. The v2.1 pilot ran the fallback on all 352 selected exposures with zero
group errors. However, the dither attempts all failed before held-out QC
because that run's `_aligned()` implementation rejected peer WCS differences
that were not a pure shift. The run therefore tested fallback execution and
FITS assembly, not a successful dither model or science quality.
Representative checksums, SCI arithmetic, ERR/DQ arrays, and WCS passed. See
the [v2.1 mini-test report](../../skysurfir/stage2plus-tests/20261103T-v21-auto-fallback/STAGE2PLUS_V21_MINITEST_REPORT.md)
for counts, logs, outputs, and figures.

The v2.1 pilot fallback used the source mask in the 1/f fit. The local v2.2
change passes only detector-invalid and protected bright-wisp masks to the
fallback, so detected/grown sources participate in its profiles. The
90th-percentile high-value clip remains and can still exclude the brightest
source pixels by value. The dither fit remains source-masked by default. The
v2.3 mini-test exercised this fallback on 20 exposures, but this execution
test does not validate its source-flux or diffuse-sky performance.

Of the 106 exposures recorded in `summary.json`, 52 passed and 54 failed the
held-out 1/f QC. There were 40 `Too many masked rows in an amplifier` errors,
11 `Too few sky pixels to fit 1/f` errors, and 2 insufficient dither-overlap
errors. Some failed groups left partial FITS and figure files; those are
listed in `partial-products.json` and are not valid Image3 inputs.

The earlier full-WCS adaptation got past the upstream translation-only WCS
rejection for many groups, but it did not solve missing overlap or low-sky
failures.
A follow-up on 24 exposures tested `--no-onef-object-mask`, one held-out
dither, and a test-only 85% valid-row threshold. It completed 10 exposures,
recorded three group errors, and still had no complete group for 1727001 or
short-wave WISP result for 2738005. **Do not treat an 85% row threshold or
disabling the object mask as an established fix.**

The local v2.3 full-WCS change and its exact mini-test outcomes are documented
in the [full-WCS reprojection mini-test report](../../skysurfir/stage2plus-tests/20261103T-wcs-reprojection-mini/FULL_WCS_REPROJECTION_MINITEST_REPORT.md).
It replaced the pure-shift check with target-grid reprojection and source
centroid matching after WCS mapping. All 20 targets passed the common-overlap
check but failed the retained maximum 0.1-pixel source-centroid tolerance
(median matched residuals 0.63–1.38 px). Thus 6σ fit clipping, amplifier-row
coverage, and held-out RMS gates were not reached. The mini-test completed all
fallback products with zero group errors; it is not a successful dither
validation. Source-centroid scatter may include segmentation variation and
needs confirmation against bright isolated stars or independent image
registration before changing the tolerance.

The v2.4 change removes the bright-wisp region mask from both dither and
single-frame 1/f fitting. Dither fits still exclude detector-invalid and
grown-source pixels by default. The single-frame fallback excludes only
detector-invalid pixels by mask and includes sources and wisps, while its
existing upper-10% value clip remains. The same 20 exposures were rerun with
figures enabled; all 20 products completed, all 20 selected the scan fallback,
and the dither attempts failed at the unchanged source-alignment gate. The
full details and figures are in the [wisp-unmasked rerun report](../../skysurfir/stage2plus-tests/20261103T-wcs-reprojection-mini/WISP_UNMASKED_RERUN_REPORT.md).

The v2.5 implementation removes the 0.1-pixel source-residual rejection and
uses mutual source matches to refine a per-peer translation instead. It uses
all usable peers in the default scene, matches peer backgrounds with a
sigma-clipped overlap median, and fits sigma-clipped amplifier-row medians
from the target-minus-scene residual. Optional held-out row/tile diagnostics
run only with `--dither-diagnostics`; their results never select the scan
backup. A dither fit error or no usable peer still invokes the backup. This is
the multi-exposure component of Williams et al. (2024), §3.6.2; the separate
single-exposure pass and extra PHANGS large-scale pass are omitted to retain
one 1/f model in this workflow.

The default v2.5 mini-run used 20 exposures in four groups (two 4-dither and
two 6-dither groups; both modules and short/long wavelength), with four leased
CPUs. All 20 selected `ONEFMETH=DITHER`; none selected the scan backup. The run
wrote 20 files each in `cal/`, `cal_sky_renorm/`, `models/`, and `figures/`,
with zero group errors. Output checksums passed; non-SCI arrays were preserved
in 280 checked output HDUs; `cal/` arithmetic closed exactly against the saved
`ONEF`, `WISP`, and pedestal models; masked final sky medians were within
7.3e-12 MJy/sr of zero. Products and step figures are under
`/data5/rzi/jp/stage2plus-phangs-v25-mini-20261103/`.

A separate 20-exposure `--dither-diagnostics --no-figures` run used up to two
held-out peers and therefore fit the remaining reduced peer set. It computed
14 dither models (5/14 passed and 9/14 failed the custom 5% row/tile RMS
diagnostic) and selected the scan backup for 6 targets whose reduced scene
could not be fit. Those outcomes did not gate any model in the default run;
they show why this optional diagnostic mode must not be confused with the
all-peer default. Its output is at
`/data5/rzi/jp/stage2plus-phangs-v25-diag-mini-20261103/`. Both are execution
pilots only; visual review and sky/source-flux validation remain necessary.

After the user inspected the v2.5 figures and reported residual 1/f structure,
the v2.6 change made the scan method the CLI default. The 20-exposure
rerun is `/data5/rzi/jp/stage2plus-fallback-default-mini-20261103/`: 20/20
`ONEFMETH=SELF`, 20 applied 1/f models, zero dither attempts, zero group
errors, and 20 figures. Output FITS checksums passed; 280 non-SCI HDUs matched
the input arrays, `cal/` arithmetic closed exactly against the saved models,
and masked final sky medians were within 4.6e-13 MJy/sr of zero. The user
reviewed the figures and requested publication of the scan default.

The local v2.7 candidate adds a 2D amplifier surface to that scan. It bins
the single exposure into 128-pixel median tiles, fits a robust cubic surface
over the detector and a quadratic surface separately in each amplifier, and
adds each local-minus-shared surface to the scan model. The shared surface is
kept in SCI; the local terms and scan are subtracted together once. A median
recenter keeps the input sky pedestal unchanged. The scan and surface fits
use detector-invalid masks only, without dither peers or object masks.

The test used the current production products for
`jw01176341001_02101_00003_nrca2`, `jw01176361001_02103_00001_nrca2`, and
`jw01176241001_02105_00002_nrcb1`. It reconstructed each input from `cal/`
SCI plus saved `ONEF`, optional `WISP`, and pedestal models, then wrote only
three PNGs under `diagnostics/amp-scene-decomposition-20261105/`. The global
median was preserved on all three; the 256-pixel-smoothed image changed by
48.1%, 25.8%, and 1.8% relative to current products. These changes and the
surface model itself need visual review; source-flux and diffuse-light
injection tests have not been run.

The local v2.8 candidate addresses five further examples:
`jw01063001004_02101_00002_nrcb4`,
`jw01063001004_02101_00003_nrcb4`,
`jw01063002002_02101_00009_nrcblong`,
`jw01074004001_02101_00003_nrcb4`, and
`jw01176211001_03103_00002_nrcblong`. It read the original Stage 2 inputs
from `/data3/rzi/skysurfir/w200-v1/nircam/stage2/cal/` and wrote a mini-run to
`/tmp/stage2plus-lowk-masked-mini-20261106/`. All five completed in four
groups with zero errors. The scan model is still fit from invalid-pixel-only
profiles. Low-k surfaces use robust 128-pixel tile medians outside the grown
object mask plus four extra dilation pixels; the fits are evaluated under
source pixels. A quadratic polynomial in detector y, fitted to 64-row medians
pooled across the four amplifiers, models horizontal structure with no x
dependence. With the same new mask measuring old and new `cal/`, centered
amplifier-median range decreased in four of five frames; the 64-row
background-median robust scatter decreased in all five. These diagnostics do
not prove source-flux or diffuse-light preservation; no injection study was
run.

The plan found matching NMF WISP bases in 31 of 78 groups; 47 groups (212
exposures) had no basis. This is a separate correction-coverage gap from 1/f.

The representative output FITS passed arithmetic closure, checksum, WCS, DQ,
ERR, ASDF, and retained-HDU checks. That validates file assembly for those
examples; it does not establish science quality across the database. The
pilot did not run Image3 or perform a complete source-flux injection study.

## Historical v2.15 standard default and optional modes

In v2.15, the default was the single-frame unmasked scan, primary NMF,
object-masked amplifier-local and detector-wide y-only low-k fits, and a
residual NMF pass. Its scan trend window defaulted to 501 (`large`); choosing
`vlarge` changes the window to 101, globally or for listed visit/modules. The dither
workflow described below is opt-in through
`--onef-mode auto`; the user selected per-frame modeling after reviewing
residuals in the dither-default figures.

The four-amplifier local 2D component is enabled by default. Pass
`--no-onef-amp-lowk` to omit only that component in the scan fallback; the
detector-wide y-only polynomial, scan, and NMF steps remain active. `AMPLOWK`
in SCI/model FITS and `onef_amp_lowk` in `summary.json` record the selection.

For every exposure in the frozen science manifest, record exactly one
per-exposure outcome. Do not require a complete four-dither group to attempt
1/f correction.

1. **Optional registered-dither mode.** When `--onef-mode auto` is requested,
   use every usable peer from
   the same calibration release and compatible visit, detector, filter, and
   pupil. Register with the complete WCS and keep a per-pixel coverage map.
   Build the scene only from peers with valid local coverage. One usable peer
   is sufficient to attempt a fit; if none overlap, use the backup.
2. **Record diagnostics without making them prerequisites.** Record peer
   coverage by amplifier and row, WCS/source-match residuals, valid fit
   fraction, model amplitude, and optional held-out row/tile RMS. A missing
   peer footprint is not a measured zero. Do not reject a computable all-peer
   model based on the historical 0.1-pixel or 5% criteria. The optional
   `--dither-diagnostics` mode withholds peers and changes the scene being fit;
   use it to measure transfer to held-out peers, not as the default.
3. **Default per-exposure joint fit.** The scan follows the invalid-pixel-only,
   source-unmasked NEP/JumproPe `scan_1f(..., keep_trend=True)` behavior
referenced by [`../stage2-plus.py`](../stage2-plus.py), with `trend_block=501`
for `large` or 101 for `vlarge`. The CLI defaults to `large`; use repeated
`--vlarge-visit-module PROGRAM:OBSERVTN:VISIT:MODULE` options for selected
fields, or set `--onef-trend-mode vlarge` globally. For low-k fitting,
   use robust tile medians outside the grown source mask plus four pixels.
   Retain the shared cubic surface; add the amplifier-local quadratic minus
   that shared surface, and a detector-wide quadratic in y that is constant
   across x. Evaluate the low-k terms under the objects and subtract their sum
   with the scan once. Preserve the background median. The five-frame test is
   execution/background evidence only; validate source flux and diffuse-sky
   recovery before production deployment.
   In `auto` mode this fit is selected when no usable peer exists or dither
   fitting raises. A failed optional held-out diagnostic does not discard a
   computed dither model. Validate source flux and diffuse-sky recovery before
   treating the local candidate as production-ready.

## Historical v2.15 sky-preserving output semantics

`cal/` is the product for absolute sky measurements. It subtracts the
keep-trend scan, primary NMF model, the default-on masked amplifier-local
low-k component, the detector-wide y-only correction, and a small residual
NMF model. The amplifier-local component can be disabled with
`--no-onef-amp-lowk` while the detector-wide correction remains active. It receives no
median-sky, `Background2D`, or pedestal subtraction. `cal_sky_renorm/`
subtracts the object-masked median, `Background2D` residual, and final
pedestal as well. Final-pair figures use a shared absolute MJy/sr stretch.

The two NRCB4 F200W exposures in the NMF-order test each received a known
0.5-amplitude combination of the first three NMF templates. In the old order,
1/f absorbed 47% and 58%; with scan → NMF → low-k → residual NMF it absorbed
3% and 6%, and the final `cal` retained 1.5% and less than 0.1% of the
injected template projection. Moving NMF ahead of `Background2D` while
leaving it after full 1/f did not fix the 1/f share. The comparison figure
and per-fit summary are in `diagnostics/wisp-order-mini-20261107/`; temporary
intermediate arrays are in `/tmp/stage2plus-wisp-transfer-20261107/`.
Production outputs were untouched. Test other detectors, filters, and fields
before treating this as broadly validated; no source-flux injection test has
been run.
4. **Use a hybrid model only when its parts are explicit.** If the dither fit
   is supported in some amplifier rows and not others, a per-row or
   per-amplifier fallback may be evaluated. Save a method map and provenance
   for each region. Never add a dither model and a fallback model together
   unless that combined estimator has its own derivation and validation.
5. **Keep unsuccessful cases visible.** If neither method meets its tested
   acceptance criteria, label the exposure `HOLD` or `FAILED` and exclude it
   from automatic Image3 input selection. Do not write an unchanged SCI array
   labeled as corrected. The campaign ledger must still account for the
   exposure.

The v2.11 method applies scan, NMF, and low-k corrections to every exposure
with a matching basis; auto dither remains an explicit opt-in. Do not run it
on a full database until the user requests that run after inspecting the
relevant figures.
Keep correction method, fit success, and QC outcome separate. `cal/` must
remain free of median, `Background2D`, and pedestal subtraction so it remains
the sky measurement product.

Suggested provenance fields:

| Field | Meaning |
|---|---|
| `ONEFMETH` | `DITHER`, `SELF`, `HYBRID`, or `NONE` |
| `ONEFSTAT` | `PASS`, `REVIEW`, `HOLD`, or `FAILED` for the selected method |
| `ONEFAPPL` | Whether the selected 1/f model was subtracted |
| `DITHQC` | Optional dither-only held-out result; null in JSON and omitted from FITS when diagnostics were not run or unavailable |
| `DITHN` | Peer count used in the selected dither scene |
| `ONEFCOV` | Valid local coverage summary; detailed maps belong in QA/model products |
| `ONEFVER` | Algorithm version or source revision |

Keep `DITH1F` as the 1/f correction-applied flag; `ONEFMETH` identifies the
selected method. `DITHQC=False` means an applied dither model failed the
optional diagnostic; it never means the fallback was selected. Update
`summary.json` with attempted methods,
fallback reason, thresholds, masks, per-amplifier coverage, before/after
residuals, and the final selected method for every exposure.

## Threshold development

For the optional auto dither mode, the historical 0.1-pixel and held-out 5%
tests are custom diagnostics, not PHANGS acceptance requirements. Treat any
additional feasibility thresholds as measured policy, not a way to make the
error count disappear.

- Parameterize minimum valid fit fraction, peer overlap, valid rows per
amplifier, allowable contiguous row gaps, WCS registration residual, minimum
number of scene peers, and held-out QC tolerances.
- Sweep candidate settings on a stratified sample, including strict v2
settings and the tested 85% row setting. Report product coverage and each
science metric at every setting. Do not select a threshold based only on the
number of groups that finish or visual smoothness.
- Separate dither-fit feasibility from dither-model quality. A fit can be
computable and still leave source-aligned residuals or worsen held-out
striping.
- Evaluate row RMS and tile RMS per held-out peer, per amplifier, and over
common valid coverage. Include source flux, diffuse sky, and overlap
background metrics. Calibrate any acceptance tolerance from these tests.
- Keep a `REVIEW` state for valid models whose QC is borderline. `DITHQC=False`
  must never silently become an unqualified production pass.

## Validation gates before broad science deployment of v2.13

Run small, isolated tests first; leave existing NEP notebooks and live
reductions unchanged.

1. **Synthetic/unit tests:** inject known row/column 1/f patterns, smooth sky,
   point sources, extended sources, DQ defects, NaN edges, partial amplifier
   coverage, and wisp masks. Measure model recovery, sky-level bias, and
   source-flux change.
2. **Method comparison:** compare dither, backup, and any hybrid model on the
   same Stage 2 inputs. Use fixed masks and record why the selected method
   changes. Verify the correction is not absorbing celestial sources or
   large-scale sky.
3. **Stratified JWST pilot:** include the three visits above; 4-, 6-, and
   larger-dither groups; both NIRCam modules; WISP-sensitive and non-WISP
   detectors; groups without matched long-wave masks; sparse and crowded
   fields; and frames with low unmasked-sky fraction. Include NIRISS only
   after a NIRISS-specific adapter and tests exist.
4. **Overlap validation:** compare corrected exposure backgrounds and residual
   stripes in overlaps. Check that mixed dither/fallback methods do not
   introduce visit-dependent zero-point steps.
5. **Publication audit:** require one terminal ledger state per selected
   exposure, atomic per-exposure products, and no untracked partial files.
   Image3 manifests may include only products whose selected method and
   quality state meet the declared policy. Decide separately whether
   registered-dither `auto` mode is useful for a deployment. The published
   default is per-frame scan, primary NMF, masked low-k surfaces, and residual
   NMF. The 101-pixel trend was compared scan-only on 01208/004, but no full
   101-pixel Stage2Plus run or source-flux injection comparison was done;
   broad science validation remains outstanding.
6. **Resource test:** benchmark workers by dither group with single-threaded
   BLAS/OpenMP. Measure peak RSS, read/write throughput, CPU utilization, and
   time by method. Preserve the shared CPU lease and bounded I/O policy.

Do not claim the local candidate is ready until the pilot has no unexplained
missing exposures, source flux and diffuse sky are validated, all method and
QC states are represented in the ledger, and partial outputs cannot be
mistaken for completed products.

## 2026-11-29 — optional amplifier-local low-k correction

Stage2Plus v2.14 adds `--no-onef-amp-lowk`. The four-region amplifier-local
2D correction remains enabled by default; passing this flag skips only that
component in the single-frame scan fallback. The keep-trend scan, primary and
residual NMF fits, and detector-wide y-only low-k correction remain active.
The `AMPLOWK` SCI/model FITS card and `onef_amp_lowk` summary setting record
the selection. Registered-dither mode does not use this fallback component.

The matched test covered all six 04101 F150W dithers on each of NRCB2 and
NRCB4 (12 short-wave target frames) plus six matching NRCBLONG mask frames.
Both v2.14 runs used masked-continuous scan, 501-pixel trend, 8-pixel profile
continuity, and identical masks/NMF/sky steps; only the opt-out flag differed.
Each run completed 18/18 outputs across three groups with zero errors. The
SCI headers and summaries report `AMPLOWK=True` for default-on and `False`
for opt-out. Both sky-subtracted branches had maximum absolute masked median
2.91e-11 MJy/sr.

The four contact sheets compare `cal/` and `cal_sky_renorm/` for both
detectors with a common group stretch and an `OFF - ON` change panel. The
change has both signs: disabling the component does not simply preserve more
flux everywhere. In the correction model, blue/negative values are added to
the SCI when subtracted; this sign is visible in the signed difference maps.
The figures show the effect of the switch but do not establish cluster-flux
recovery or a scientific preference for switching it off. The default stays
on as requested.

- Default-on products: `/data5/rzi/jp/stage2plus-1208004-cluster-sw-amp-lowk-on-v214-20261129/`
- Opt-out products: `/data5/rzi/jp/stage2plus-1208004-cluster-sw-amp-lowk-off-20261129/`
- Comparison figures: `/data5/rzi/jp/stage2plus-1208004-cluster-sw-amp-lowk-comparison-20261129/`
- Input manifest: `/tmp/stage2plus-1208004-cluster-sw-before-fix.txt`

## Implementation order

1. **Implemented in v2.5:** add full-WCS peer SCI reprojection,
   conservative valid/exclusion coverage mapping, robust source-based
   translation refinement, overlap background matching, sigma-clipped
   all-peer scene construction, and sigma-clipped per-amplifier row fits. The
   20-exposure default mini-run selected dither for every target with zero
   group errors; next validate residual striping, source flux, and diffuse-sky
   preservation before broad use.
2. Refactor dither fitting to return structured feasibility and QC results,
   not just a model or exception. Preserve diagnostics for rows and
   amplifiers without peer coverage.
3. **Implemented locally:** the NIRCam code selects dither or scan
   automatically and records method/status provenance. Add a ledger-level
   hold state before connecting it to automatic Image3 selection.
4. Make each exposure write transactional. Reconcile group completion and
   prevent partial files from entering downstream manifests.
5. Run the validation gates above and update `README.md`, `CONTEXT.md`, and
   this brief with actual evidence before any broad deployment.

## Related records

- Current science method and history: [`CONTEXT.md`](CONTEXT.md)
- Operational rules for future agents: [`AGENTS.md`](AGENTS.md)
- Pilot report and results: [`SKYSURFIR visit pilot`](../../skysurfir/stage2plus-tests/20261103T181509Z-visits-1176231-2738005-1727001/STAGE2PLUS_VISIT_PILOT_REPORT.md)
- v2.1 fallback mini-test: [`Stage2Plus v2.1 mini-test`](../../skysurfir/stage2plus-tests/20261103T-v21-auto-fallback/STAGE2PLUS_V21_MINITEST_REPORT.md)
- v2.4 wisp-unmasked rerun: [`Stage2Plus wisp-unmasked mini-test`](../../skysurfir/stage2plus-tests/20261103T-wcs-reprojection-mini/WISP_UNMASKED_RERUN_REPORT.md)
- The v2.6 scan-default change follows the user's review of the 20-exposure
  figures. The v2.7 and v2.8 per-frame candidates are represented by figures
  in `diagnostics/amp-scene-decomposition-20261105/` and
  `diagnostics/masked-lowk-y-poly-mini-20261106/`. These mini-runs establish
  execution and residual diagnostics, not scientific validation.
- The v2.11 NMF-order prototype and paired final-product figures are in
  `diagnostics/wisp-order-mini-20261107/`; broader validation is still needed.
- Parent JumProPe history: [`../handoff.md`](../handoff.md)
