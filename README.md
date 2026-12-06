# stage2plus

Exposure-level cleanup of JWST NIRCam Stage 2 `cal` files before drizzling.
The stable default is the reviewed v2.14 workflow. `--cluster-mode` selects
the reviewed, less aggressive 01208/004 cluster preset. The reducer is
standalone and does not depend on JUMPROPE at runtime.

## Stable default workflow

For each exposure, the stable default follows this order:

1. **Input and object mask.** Use `SCI_ORIG` when present, otherwise `SCI`.
   Photutils builds an object mask with a 2.8σ/5-pixel initial detection,
   followed by a 2.0σ/3-pixel residual detection after a source-masked,
   512-pixel coarse background. The grown mask is capped at 32 pixels.
   Matching long-wave masks are projected onto short-wave exposures.
2. **Single-frame 1/f scan.** Measure source-unmasked 40th-percentile scan
   profiles, clip values above the 90th percentile, and retain structure
   below the running-median trend. The default is `large`: `keep_trend=True`
   with a 501-pixel window. The 1/f scan handles stripes; next, object-masked
   amplifier-local 2D and detector-wide y-polynomial low-k fits model residual
   1/f structure in the four regions and across the detector.
3. **Primary NMF wisp fit.** Fit and subtract the primary wisp model before
   the smooth low-k fits, so the low-k model does not distort the NMF input.
   After the low-k terms, fit and subtract a residual NMF model where a basis
   exists. The fitted models and coefficients are recorded in `models/` and
   `summary.json`.
4. **Sky-retaining `cal/`.** Write the result after 1/f, low-k and both NMF
   corrections. The sky pedestal and astronomical sky remain for sky
   measurements in object-free regions.
5. **Sky-subtracted `cal_sky_renorm/`.** From the same corrected frame,
   subtract the object-masked median, a masked `photutils.Background2D`
   surface (256-pixel boxes, 3×3 filter, biweight, `SigmaClip()`,
   `exclude_percentile=50`), and a final masked pedestal. This is additive
   background removal, not multiplicative photometric renormalization.

The stable scan is the single-frame keep-trend approach used in v2.14. Its
`legacy` name is retained for CLI compatibility; it means source-unmasked
profile measurement, not a deprecated code path. `--onef-mode auto` is an
explicit alternative that first tries registered-dither 1/f modeling and
uses the configured scan if the dither fit cannot be computed.

| Product | SCI content | Intended use |
| --- | --- | --- |
| `Pro1oF/` | Input minus selected 1/f scan model; includes `SKY_Pro1oF` | Inspect scan correction. |
| `cal/` | Input minus 1/f, both low-k terms when enabled, and NMF models | Measure sky in object-free regions. |
| `cal_sky_renorm/` | `cal/` minus masked median, `Background2D`, and pedestal | Sky-subtracted drizzle input. |

Do not use `cal_sky_renorm/SCI` to measure absolute sky surface brightness.
The same input stretch is used for `cal/` and `cal_sky_renorm/` panels, so the
sky-retaining product can look brighter.

## Cluster Mode

Pass `--cluster-mode` for the reviewed extended-cluster preset. It changes the
scan to `masked-continuous`, uses the 101-pixel `vlarge` trend and 8-pixel
profile continuity, and disables both smooth low-k fits. It still performs
the primary and residual NMF wisp fits, then the same sky steps for
`cal_sky_renorm/`. `cal/` keeps the sky. The 1/f scan is measured outside the
grown object mask plus four pixels, then evaluated beneath masked objects.

```bash
python stage2plus.py --input-list cluster-inputs.txt \
  --output-dir cluster-stage2plus --workers 16 --cluster-mode
```

This preset was visually reviewed on 18 frames from program 01208, observation
004. That review is not a broad injected-flux recovery test. FITS headers set
`CLMODE=True`, and `summary.json` records `cluster_mode: true`.

## Optional 1/f modes

- `--onef-scan-mode legacy` is the stable v2.14 source-unmasked scan.
- `--onef-scan-mode masked-continuous` measures scan profiles outside the
  grown object mask plus four pixels and regularizes adjacent profiles. This
  is used by Cluster Mode.
- `--onef-scan-mode jumprope` selects the NumPy port of JUMPROPE's
  `ProFound::profoundSkyScan` on current `SCI`. It is available for explicit
  comparison; it is not the stable default.
- `--onef-trend-mode large` uses a 501-pixel trend (`keep_trend=True`);
  `vlarge` uses 101 pixels. `jumprope` selects the ordinary ProFound policy
  (`keep_trend=False`).
- `--onef-mode auto` opts into registered-dither scene modeling. It uses all
  overlapping peers by default, reprojects with full WCS, matches peer
  backgrounds, forms a sigma-clipped median scene, then measures
  sigma-clipped row medians separately in each amplifier. This follows the
  multi-exposure method in [Williams et al. (2024), §3.6.2](https://arxiv.org/html/2401.15142v3).
  A computed dither model is applied even if optional held-out QC fails. If
  the dither fit cannot be computed, the selected single-frame scan is used;
  unexpected errors fail the group. `--no-onef-object-mask` changes masking
  for the dither fit only.

In `auto` mode, full-WCS reprojection tracks valid-pixel coverage. Source
matches estimate relative translations; residuals are diagnostics, not an
acceptance gate. `--dither-diagnostics` optionally holds out up to two peers
for RMS diagnostics, but those peers are then excluded from the scene fit.
Use it for validation rather than normal production.

For `large` and `vlarge`, repeat `--vlarge-visit-module
PROGRAM:OBSERVTN:VISIT:MODULE` to select individual visits/modules for the
101-pixel setting. Example: `--vlarge-visit-module 01063:001:004:B`.

## Install

Requires Python 3.11 or later. Tested with numpy 2.2–2.5, astropy 7.2–8.0
and photutils 2.3–3.0.

```bash
git clone https://github.com/ralphy1017/stage2plus.git
python3 -m venv stage2plus-venv
stage2plus-venv/bin/python -m pip install -r stage2plus/requirements.txt
```

## Run

List one calibrated `*_cal.fits` path per line, with unique basenames, from a
single calibration version. Include long-wave exposures with their
short-wave partners so the long-wave masks can be projected. Use a separate
output directory.

```bash
CAL=/path/to/stage2/cal
RUN=/path/to/output
mkdir -p "$RUN"
find "$CAL" -maxdepth 1 -name '*_nrc*_cal.fits' | sort > "$RUN/inputs.txt"
stage2plus-venv/bin/python stage2plus/stage2plus.py \
  --input-list "$RUN/inputs.txt" --output-dir "$RUN" --workers 8 --plan-only
stage2plus-venv/bin/python stage2plus/stage2plus.py \
  --input-list "$RUN/inputs.txt" --output-dir "$RUN" --workers 8 > "$RUN/run.log" 2>&1
```

`--plan-only` checks groups, template coverage, long-wave mask matches, and
estimated output size. Run a small long-wave and short-wave pilot before a
large batch.

| Option | Meaning |
| --- | --- |
| `--input-list PATH` | Required list of input `cal` FITS paths. |
| `--output-dir PATH` | Required output root. |
| `--workers N` | Dither groups processed in parallel; default 8. |
| `--template-dir PATH` | NMF wisp bases; default `templates/`. |
| `--bkg-exclude-percentile P` | `Background2D` box masking limit; default 50. |
| `--onef-mode fallback` or `auto` | Stable single-frame scan or opt-in registered-dither scan. |
| `--onef-trend-mode large`, `vlarge`, or `jumprope` | 501-pixel keep-trend, 101-pixel keep-trend, or ordinary ProFound policy. |
| `--onef-scan-mode legacy`, `masked-continuous`, or `jumprope` | Stable scan, object-masked continuous scan, or explicit ProFound scan. |
| `--onef-continuity-px N` | Profile smoothing for masked-continuous mode; default 8. |
| `--no-onef-amp-lowk` | Disable the stable default object-masked amplifier-local 2D fit. |
| `--no-onef-global-y-lowk` | Disable the stable default detector-wide y-polynomial fit. |
| `--cluster-mode` | Select the tested 101-pixel masked-continuous preset and disable both low-k fits. |
| `--vlarge-visit-module KEY` | Apply the 101-pixel trend to selected visits/modules; repeatable. |
| `--dither-diagnostics` | Optional held-out dither RMS diagnostics in `auto` mode. |
| `--no-figures` | Skip per-exposure figures. |
| `--plan-only` | Validate and estimate space without processing. |

Long-wave groups run first, so their masks are ready for short-wave groups. If
a long-wave group fails, short-wave groups are not started. Each worker holds
one dither group in memory; an eight-dither group used about 1.3 GB in prior
tests. A measured eight-dither group took about 1.2 minutes on one CPU,
including figures; actual runtime depends on I/O and mask complexity.

## Outputs

| Path | Contents |
| --- | --- |
| `Pro1oF/` | Scan-corrected exposures with the selected `SKY_Pro1oF` model map. |
| `cal/` | 1/f, low-k and NMF-wisp-corrected exposures with sky retained. |
| `cal_sky_renorm/` | Sky-subtracted exposures for mosaicking. |
| `models/` | Object/sky masks, combined `ONEF` model, `Background2D`, and NMF models. |
| `figures/` | One step figure per exposure. |
| `summary.json` | Settings, per-exposure measurements and group errors. |

Outputs preserve the input PRIMARY, ERR, DQ, AREA, VAR_* and ASDF arrays;
only SCI is replaced, with `SKY_Pro1oF` added to the scan intermediate.
Inputs are never modified. SCI headers record the selected method and
parameters, including `S2PVER`, `ONEFMETH`, `ONEFVER`, `KEEPTRND`, `TRNMODE`,
`TRNBLOCK`, `AMPLOWK`, `YLOWK`, `CLMODE`, `DITH1F`, `SKYSUB`, `SKYMED`,
`BKG2D`, `WISPMETH`, `PEDESTAL`, and `SCIEXT` where applicable.
