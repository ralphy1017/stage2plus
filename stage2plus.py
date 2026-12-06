#!/usr/bin/env python3
"""Stage 2 plus: clean JWST NIRCam dither groups before drizzling.

For each exposure in a dither group (same visit, detector, filter and pupil)
it writes a scan-only ``Pro1oF/`` intermediate and two downstream products.
The stable default is the v2.14 keep-trend scan, followed by NMF wisp and
object-masked low-k fits. Pass ``--cluster-mode`` for the reviewed
masked-continuous 101-pixel workflow with smooth low-k terms disabled. The
exact JUMPROPE ProFound scan remains explicitly selectable with
``--onef-scan-mode jumprope``. The optional auto mode first tries a
registered-dither model using all overlapping peers, then uses the per-frame
fit only when that fit cannot be computed:

  Pro1oF/          input - selected initial 1/f scan; SKY_Pro1oF HDU
  cal/             Pro1oF - NMF wisp model(s); sky retained
  cal_sky_renorm/  cal - masked median sky - Background2D - pedestal

Models and masks go to models/, one step-by-step figure per exposure to
figures/, and per-exposure measurements to summary.json. Long-wave groups run
first so their object masks can be projected onto matching short-wave frames.
"""

from __future__ import annotations

import os

for _key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_key] = "1"

import argparse
import concurrent.futures as futures
import json
import multiprocessing
import re
import shutil
import sys
import traceback
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy import ndimage as ndi

import steps
from figures import BIN, plot_steps

VERSION = "2.14"
MIN_DITHERS = 1
DITHER_MIN_DITHERS = 2
DETECTOR_PATTERN = re.compile(r"^NRC[AB](?:[1-4]|LONG)$")
VISIT_KEYS = ("PROGRAM", "OBSERVTN", "VISIT", "VISITGRP", "SEQ_ID", "ACT_ID")


def header_info(path: str) -> dict:
    header = fits.getheader(path, 0)
    value = lambda key: str(header.get(key, "")).strip().upper()
    return {"visit": tuple(value(k) for k in VISIT_KEYS), "exposure": value("EXPOSURE"),
            "detector": value("DETECTOR"), "filter": value("FILTER"), "pupil": value("PUPIL")}


def group_label(info: dict) -> str:
    program, obs, visit, visitgrp, seq, act = info["visit"]
    return "_".join((f"jw{program}{obs}{visit}", f"{visitgrp}{seq}{act}", info["detector"],
                     info["filter"], info["pupil"])).lower()


def parse_vlarge_selector(value: str) -> tuple[str, str, str, str]:
    """Parse PROGRAM:OBSERVTN:VISIT:MODULE, matching FITS header values."""
    parts = tuple(part.strip().upper() for part in value.split(":"))
    if (len(parts) != 4 or any(not part for part in parts)
            or parts[3] not in {"A", "B"}):
        raise ValueError("expected PROGRAM:OBSERVTN:VISIT:MODULE, with module A or B")
    return parts


def _fallback_fit_mask(scan_mode: str, lowk_enabled: bool) -> str:
    """Describe the distinct scan and low-k fit masks in run provenance."""
    if scan_mode == "masked-continuous":
        scan = "SCAN: INVALID+GROWN SOURCE MASK+DILATED 4PX"
        lowk = "LOW-K: SAME"
    elif scan_mode == "jumprope":
        scan = "SCAN: JUMPROPE DQ/SCI/WISP_SOURCE_MASK"
        lowk = "LOW-K: INVALID+GROWN SOURCE MASK+DILATED 4PX"
    else:
        scan = "SCAN: INVALID ONLY; SOURCE UNMASKED"
        lowk = "LOW-K: INVALID+GROWN SOURCE MASK+DILATED 4PX"
    return f"{scan}; {lowk}" if lowk_enabled else f"{scan}; LOW-K: DISABLED"


def _display_bin(image: np.ndarray) -> np.ndarray:
    """Downsample a model for figures without retaining another full frame."""
    factor = BIN
    ny, nx = image.shape
    cropped = image[:ny // factor * factor, :nx // factor * factor]
    return cropped.reshape(ny // factor, factor, nx // factor, factor).mean(axis=(1, 3))


def _scan_onef(exp: steps.Exposure, fallback_bad: np.ndarray,
               lowk_object_mask: np.ndarray, *,
               trend_mode: str,
               trend_block: int,
               scan_mode: str,
               continuity_sigma: float,
               capture_components: bool,
               dither_attempted: bool, dither_error: str | None,
               selection_reason: str) -> tuple[np.ndarray, dict]:
    """Select the stable keep-trend scan or an explicit alternate scan."""
    if scan_mode == "jumprope":
        raw_model, corrected, scan_meta = steps.profound_sky_scan(
            exp.science, exp.onef_mask, trend_block=trend_block,
            keep_trend=steps.SCAN_KEEP_TREND[trend_mode])
        model = raw_model.copy()
        model[exp.onef_mask] = 0.0
        scan_meta["mask_policy"] = "DILATED_DQ1+SCI_ZERO_NAN+WISP_SOURCE_MASK"
        scan_meta["masked_pixel_policy"] = "RESTORED_TO_INPUT"
        scan_meta["science_source"] = exp.science_ext
        scan_meta["corrected_rms_check"] = float(np.sqrt(np.mean(
            (corrected[~exp.onef_mask] - exp.science[~exp.onef_mask]) ** 2)))
    else:
        protected = (lowk_object_mask if scan_mode == "masked-continuous"
                     else None)
        raw_model, scan_meta = steps.scan_onef(
            exp.science, fallback_bad, trend_block, fit_mask=protected,
            continuity_sigma=(continuity_sigma
                              if scan_mode == "masked-continuous" else 0.0))
        model = raw_model.copy()
        scan_meta["mask_policy"] = (
            "INVALID+GROWN_OBJECT+DILATION" if scan_mode == "masked-continuous"
            else "INVALID_ONLY; SOURCE_UNMASKED")
        scan_meta["masked_pixel_policy"] = "CORRECTION_EVALUATED_UNDER_OBJECTS"
        scan_meta["science_source"] = exp.science_ext
    components = ({"scan": _display_bin(raw_model)} if capture_components else None)
    return model, {"method": "SELF", "status": "REVIEW", "applied": True,
                   "object_mask": scan_mode == "masked-continuous",
                   "scan_mode": scan_mode,
                   "continuity_sigma_px": (continuity_sigma
                                            if scan_mode == "masked-continuous" else 0.0),
                   "fit_mask": (("SCAN: INVALID+GROWN OBJECTS+DILATED 4PX; "
                                 "LOW-K: SAME; PRIMARY NMF BEFORE LOW-K")
                                if scan_mode == "masked-continuous" else
                                "SCAN: INVALID ONLY; SOURCE UNMASKED; "
                                "LOW-K: OBJECT-MASKED" if scan_mode == "legacy" else
                                "SCAN: JUMPROPE DQ/SCI/WISP_SOURCE_MASK; "
                                "LOW-K: CUSTOM TERMS SELECTED SEPARATELY"),
                   "lowk_object_mask": False,
                   "qc_accepted": None,
                   "dither_attempted": dither_attempted,
                   "dither_error": dither_error,
                   "fallback_attempted": True,
                   "fallback_reason": selection_reason,
                   "trend_mode": trend_mode,
                   "trend_block": trend_block,
                   "keep_trend": steps.SCAN_KEEP_TREND[trend_mode]
                   if scan_mode == "jumprope" else True,
                   "fallback": {**scan_meta, "trend_mode": trend_mode,
                                "algorithm": ("PROFOUND_SKYSCAN_XY"
                                              if scan_mode == "jumprope" else
                                              "SCAN_KEEP_TREND"
                                              if scan_mode == "legacy" else
                                              "MASKED_CONTINUOUS_SCAN_KEEP_TREND")},
                   "_components": components,
                   "_pro1of_map": raw_model,
                   "model_rms": scan_meta["model_rms"],
                   "fit_fraction": scan_meta["fit_fraction"]}


def fit_onef(exp: steps.Exposure, peers: list[steps.Exposure], good: np.ndarray,
             fallback_bad: np.ndarray, lowk_object_mask: np.ndarray,
             dither_object_mask: bool,
             capture_components: bool,
             peer_exclusions: list[np.ndarray], target_sources: np.ndarray,
             peer_sources: list[np.ndarray], dither_diagnostics: bool,
             onef_mode: str, trend_mode: str,
             trend_block: int, scan_mode: str,
             continuity_sigma: float) -> tuple[np.ndarray, dict]:
    """Select the scan by default; optionally try dither first in auto mode."""
    if onef_mode == "fallback":
        return _scan_onef(exp, fallback_bad, lowk_object_mask,
                          trend_mode=trend_mode, trend_block=trend_block,
                          scan_mode=scan_mode, continuity_sigma=continuity_sigma,
                          capture_components=capture_components,
                          dither_attempted=False,
                          dither_error=None,
                          selection_reason="selected by default fallback mode")

    dither_meta = None
    dither_error = None
    dither_model = None
    try:
        dither_model, dither_meta = steps.dither_onef(
            exp, peers, good, peer_exclusions, target_sources, peer_sources,
            diagnostics=dither_diagnostics)
        status = "PASS" if dither_meta["qc_accepted"] is True else "REVIEW"
        return dither_model, {**dither_meta, "method": "DITHER",
                              "status": status, "applied": True,
                              "trend_mode": trend_mode, "trend_block": None,
                              "object_mask": dither_object_mask,
                              "dither_attempted": True,
                              "fallback_attempted": False,
                              "fallback_reason": None}
    except (ValueError, FloatingPointError) as exc:
        dither_error = f"{type(exc).__name__}: {exc}"

    # Do not keep the rejected full-frame candidate alive while allocating the
    # scan model; large groups can otherwise have a high peak RSS here.
    del dither_model
    return _scan_onef(exp, fallback_bad, lowk_object_mask,
                      trend_mode=trend_mode, trend_block=trend_block,
                      scan_mode=scan_mode, continuity_sigma=continuity_sigma,
                      capture_components=capture_components,
                      dither_attempted=True,
                      dither_error=dither_error,
                      selection_reason=dither_error or "dither model unavailable")


def process_group(label: str, paths: list[str], cfg: dict) -> dict:
    out = Path(cfg["output_dir"])
    # Keep the v2.14 input policy except for the explicit ProFound comparison,
    # which reads current SCI to match JUMPROPE's call.
    prefer_original = cfg["onef_scan_mode"] != "jumprope"
    exposures = [steps.read_exposure(Path(p), prefer_original=prefer_original)
                 for p in paths]
    detector, band = exposures[0].detector, exposures[0].band
    trend_mode = cfg.get("trend_modes", {}).get(label, cfg["onef_trend_mode"])
    trend_block = steps.SCAN_TREND_BLOCKS[trend_mode]
    template = steps.basis_path(Path(cfg["template_dir"]), detector, band)
    basis = steps.load_basis(template, exposures[0].science.shape) if template else None

    # 1. Object masks: own segmentation plus the matching long-wave mask.
    objects, grown, onef_masks, fallback_bad_masks, lowk_masks = [], [], [], [], []
    for exp in exposures:
        mask = steps.segment(exp)
        lw_models = cfg["lw_models"].get(exp.path.name)
        if lw_models:
            with fits.open(lw_models, memmap=False) as hdul:
                mask |= steps.project_mask(hdul["OBJMASK"].data != 0,
                                           hdul["OBJMASK"].header, exp)
        objects.append(mask)
        grown.append(steps.grow_mask(mask))
        onef = (exp.invalid | grown[-1]) if cfg["onef_object_mask"] else exp.invalid.copy()
        fallback_bad = exp.invalid.copy()
        onef_masks.append(onef)
        fallback_bad_masks.append(fallback_bad)
        lowk_masks.append(ndi.binary_dilation(
            grown[-1], iterations=steps.LOWK_MASK_DILATION))

    records = []
    support = (ndi.binary_dilation(basis[1], iterations=steps.WISP_SUPPORT_GROWTH)
               if basis is not None else None)
    for i, exp in enumerate(exposures):
        # 2. Registered-dither 1/f, with a source-unmasked scan fallback.
        peer_indices = [j for j in range(len(exposures)) if j != i]
        peers = [exposures[j] for j in peer_indices]
        onef, onef_meta = fit_onef(
            exp, peers, ~onef_masks[i], fallback_bad_masks[i],
            lowk_masks[i],
            cfg["onef_object_mask"],
            cfg["figures"],
            [onef_masks[j] for j in peer_indices], objects[i],
            [objects[j] for j in peer_indices], cfg["dither_diagnostics"],
            cfg["onef_mode"], trend_mode, trend_block,
            cfg["onef_scan_mode"], cfg["onef_continuity_px"])
        onef_meta["science_source"] = exp.science_ext
        onef_meta["cluster_mode"] = bool(cfg.get("cluster_mode", False))
        onef_components = onef_meta.pop("_components", None)
        pro1of_map = onef_meta.pop("_pro1of_map", onef.copy())
        pro1of_name = f"{exp.path.stem}_Pro1oF.fits"
        steps.write_fits(
            exp, out / "Pro1oF" / pro1of_name, exp.science - onef,
            cards={"S2PVER": (VERSION, "stage2plus version"),
                   "SCIEXT": (exp.science_ext,
                             "science extension used for processing"),
                   "PRO1OF": (True, "scan-corrected intermediate"),
                   "ONEFMETH": (onef_meta["method"], "selected 1/f method"),
                   "ONEFVER": ("DITH-PH25" if onef_meta["method"] == "DITHER" else
                               "JPROFND" if onef_meta.get("scan_mode") == "jumprope" else
                               "SCAN-KT4" if onef_meta.get("scan_mode") == "legacy" else
                               "SCAN-MC1", "1/f implementation"),
                   "TRNMODE": (onef_meta["trend_mode"], "trend policy"),
                   "TRNBLOCK": (onef_meta["trend_block"] or 0,
                                "running-median trend window"),
                   "KEEPTRND": (bool(onef_meta.get("keep_trend", False)),
                                "smooth trend retained in SCI"),
                   "ONEFAPPL": (onef_meta["applied"], "1/f model subtracted")},
            history=("Pro1oF SCI = input SCI minus SKY_Pro1oF; masked pixels are "
                     "restored according to the selected scan's policy."),
            extra_images={"SKY_Pro1oF": pro1of_map})

        wisp_primary = wisp_residual = wisp = None
        wisp_primary_meta = wisp_residual_meta = wisp_meta = None
        lowk_amp = lowk_y = None
        if onef_meta["method"] == "SELF":
            # Fit the broad WISP basis after the source-unmasked trend scan,
            # before the 2D low-k surfaces can absorb that morphology.
            scan = onef
            after_scan = exp.science - scan
            if basis is not None:
                wisp_primary, wisp_primary_meta = steps.fit_wisp(
                    after_scan, exp.err, exp.invalid | grown[i], *basis, template)
            after_primary = (after_scan - wisp_primary if wisp_primary is not None
                             else after_scan)

            # The low-k terms can be disabled for extended-source tests while
            # retaining the stripe scan and NMF wisp fits.
            amp_lowk_enabled = cfg.get("onef_amp_lowk", True)
            if amp_lowk_enabled:
                try:
                    lowk_amp, amp_meta = steps.fit_amp_local_lowk(
                        after_primary, exp.invalid, lowk_masks[i])
                    amp_meta["enabled"] = True
                except ValueError as exc:
                    # With a cluster filling an amplifier, there may be too few
                    # unmasked tiles to estimate a local detector term. Preserve
                    # that region instead of forcing a fit through source light.
                    lowk_amp = np.zeros_like(after_primary, dtype=np.float32)
                    amp_meta = {"algorithm": "AMP_LOCAL_2D_SKIPPED",
                                "enabled": True,
                                "reason": str(exc), "fit_fraction": float(
                                    (~exp.invalid & ~lowk_masks[i]).mean()),
                                "local_model_rms": 0.0,
                                "skipped_amplifiers": ["ALL"]}
            else:
                lowk_amp = np.zeros_like(after_primary, dtype=np.float32)
                amp_meta = {"algorithm": "AMP_LOCAL_2D_DISABLED",
                            "enabled": False,
                            "reason": "disabled by selected configuration",
                            "fit_fraction": None, "local_model_rms": 0.0,
                            "skipped_amplifiers": []}
            global_y_enabled = cfg.get("onef_global_y_lowk", True)
            onef_meta["amp_local_lowk_enabled"] = bool(amp_lowk_enabled)
            onef_meta["global_y_lowk_enabled"] = bool(global_y_enabled)
            onef_meta["lowk_object_mask"] = bool(amp_lowk_enabled or global_y_enabled)
            onef_meta["fallback"]["amp_local_lowk_enabled"] = bool(amp_lowk_enabled)
            onef_meta["fallback"]["global_y_lowk_enabled"] = bool(global_y_enabled)
            if onef_meta.get("scan_mode") == "jumprope":
                scan_fit_text = "SCAN: JUMPROPE DQ/SCI/WISP_SOURCE_MASK"
            elif onef_meta.get("scan_mode") == "legacy":
                scan_fit_text = "SCAN: INVALID ONLY; SOURCE UNMASKED"
            else:
                scan_fit_text = "SCAN: INVALID+GROWN OBJECTS+DILATED 4PX"
            if onef_meta["lowk_object_mask"]:
                onef_meta["fit_mask"] = (
                    scan_fit_text + "; LOW-K: INVALID+GROWN SOURCE MASK+DILATED 4PX")
            else:
                onef_meta["fit_mask"] = scan_fit_text + "; LOW-K: DISABLED"
            scan_label = ("MASKED_CONTINUOUS_SCAN"
                          if onef_meta.get("scan_mode") == "masked-continuous"
                          else "PROFOUND_SKYSCAN_XY"
                          if onef_meta.get("scan_mode") == "jumprope"
                          else "SCAN_KEEP_TREND")
            after_amp = after_primary - lowk_amp
            if global_y_enabled:
                try:
                    lowk_y, y_meta = steps.fit_global_y_polynomial(
                        after_amp, exp.invalid, lowk_masks[i])
                except ValueError as exc:
                    # A fully masked detector row has no safe sky estimate.
                    lowk_y = np.zeros_like(after_amp, dtype=np.float32)
                    y_meta = {"algorithm": "GLOBAL_Y_POLY_SKIPPED",
                              "reason": str(exc), "fit_fraction": float(
                                  (~exp.invalid & ~lowk_masks[i]).mean()),
                              "model_rms": 0.0}
            else:
                lowk_y = np.zeros_like(after_amp, dtype=np.float32)
                y_meta = {"algorithm": "GLOBAL_Y_POLY_DISABLED",
                          "reason": "disabled by selected configuration",
                          "fit_fraction": None, "model_rms": 0.0}
            lowk_components = []
            if amp_lowk_enabled:
                lowk_components.append("MASKED_AMP_2D")
            if global_y_enabled:
                lowk_components.append("GLOBAL_Y_POLY")
            onef_meta["fallback"]["algorithm"] = (
                f"{scan_label}_THEN_NMF_THEN_"
                + ("_AND_".join(lowk_components) if lowk_components else "SCAN_ONLY"))
            onef = scan + lowk_amp + lowk_y
            after_onef = exp.science - onef
            after_lowk = (after_onef - wisp_primary if wisp_primary is not None
                          else after_onef)

            valid_onef = (~exp.invalid & np.isfinite(exp.science)
                          & (exp.science != 0))
            onef_meta["fallback"].update({
                "amp_lowk": amp_meta, "global_y_lowk": y_meta,
                "model_rms": float(np.sqrt(np.mean(
                    onef[valid_onef].astype(np.float64) ** 2))),
                "lowk_fit_order": "AFTER_PRIMARY_NMF"})
            onef_meta["model_rms"] = onef_meta["fallback"]["model_rms"]
            fit_fractions = [onef_meta["fallback"]["fit_fraction"]]
            if global_y_enabled:
                fit_fractions.append(y_meta["fit_fraction"])
            if amp_lowk_enabled:
                fit_fractions.append(amp_meta["fit_fraction"])
            onef_meta["fit_fraction"] = min(fit_fractions)
            if onef_components is not None:
                onef_components["amp_local"] = (
                    _display_bin(lowk_amp) if amp_lowk_enabled else None)
                onef_components["global_y"] = (
                    _display_bin(lowk_y) if global_y_enabled else None)

            # A second fit only captures template-shaped residuals left by
            # the fitted low-k surfaces; it is usually small or zero.
            if basis is not None:
                wisp_residual, wisp_residual_meta = steps.fit_wisp(
                    after_lowk, exp.err, exp.invalid | grown[i], *basis, template)
            final_cal = (after_lowk - wisp_residual
                         if wisp_residual is not None else after_lowk)
        else:
            # Dither mode has no local 2D low-k surfaces. Keep its single
            # NMF correction after the selected dither model.
            after_onef = exp.science - onef
            after_scan = after_onef
            after_primary = after_onef
            after_lowk = after_onef
            if basis is not None:
                wisp_primary, wisp_primary_meta = steps.fit_wisp(
                    after_onef, exp.err, exp.invalid | grown[i], *basis, template)
            final_cal = (after_onef - wisp_primary
                         if wisp_primary is not None else after_onef)

        if wisp_primary is not None:
            wisp = wisp_primary.copy()
            if wisp_residual is not None:
                wisp += wisp_residual
            primary_amplitudes = np.asarray(wisp_primary_meta["amplitudes"], float)
            residual_amplitudes = (np.asarray(wisp_residual_meta["amplitudes"], float)
                                   if wisp_residual_meta is not None
                                   else np.zeros_like(primary_amplitudes))
            wisp_meta = {**wisp_primary_meta,
                         "amplitudes": (primary_amplitudes + residual_amplitudes).tolist(),
                         "primary_amplitudes": primary_amplitudes.tolist(),
                         "residual_amplitudes": residual_amplitudes.tolist(),
                         "primary_stage": ("AFTER_SCAN_BEFORE_LOWK"
                                           if onef_meta["method"] == "SELF"
                                           else "AFTER_DITHER_1F"),
                         "residual_fit_pixels": (wisp_residual_meta["fit_pixels"]
                                                  if wisp_residual_meta else 0)}

        sky_mask = exp.invalid | grown[i] | ~np.isfinite(final_cal)
        if support is not None:
            sky_mask |= support
        sky_good = ~sky_mask

        # 3. Measure sky after both WISP fits, then fit residual Background2D.
        sky_median = steps.masked_median(final_cal, sky_good)
        skyless = final_cal - np.float32(sky_median)
        background, bkg_meta = steps.background2d(skyless, sky_mask,
                                                  cfg["bkg_exclude_percentile"])
        no_background = skyless - background

        # 6. Pedestal is applied only to the sky-subtracted branch. Keep cal
        # free of median/background/pedestal adjustments for sky measurement.
        pedestal = steps.masked_median(no_background, sky_good)
        final_sky = no_background - np.float32(pedestal)

        name = exp.path.name
        cards = {"S2PVER": (VERSION, "stage2plus version"),
                 "SCIEXT": (exp.science_ext,
                           "science extension used for processing"),
                 "CLMODE": (bool(cfg.get("cluster_mode", False)),
                           "Cluster Mode preset applied"),
                 "ONEFMETH": (onef_meta["method"], "selected 1/f method"),
                 "ONEFSTAT": (onef_meta["status"], "selected method QC status"),
                 "ONEFAPPL": (onef_meta["applied"], "1/f model subtracted"),
                 "TRNMODE": (onef_meta["trend_mode"], "scan trend policy"),
                 "TRNBLOCK": (onef_meta["trend_block"] or 0,
                              "scan trend window; 0 if dither selected"),
                 "ONEFVER": ("DITH-PH25" if onef_meta["method"] == "DITHER"
                             else ("JPROFND" if onef_meta.get("scan_mode") == "jumprope"
                                   else "SCAN-KT4" if onef_meta.get("scan_mode") == "legacy"
                                   else "SCAN-MC1"),
                             "selected 1/f implementation"),
                 "KEEPTRND": (bool(onef_meta.get("keep_trend", False)),
                              "smooth trend retained in SCI"),
                 "DITH1F": (onef_meta["applied"], "1/f correction applied"),
                 "ONEFOBJ": (onef_meta["object_mask"],
                             "objects masked in selected 1/f fit"),
                 "LOWKOBJ": (bool(onef_meta.get("lowk_object_mask", False)),
                             "objects masked while fitting low-k terms"),
                 "AMPLOWK": (bool(onef_meta.get("amp_local_lowk_enabled", False)),
                             "amplifier-local low-k enabled for scan fallback"),
                 "YLOWK": (bool(onef_meta.get("global_y_lowk_enabled", False)),
                           "detector-wide y low-k enabled"),
                 "LOWKDIL": (steps.LOWK_MASK_DILATION
                             if onef_meta.get("lowk_object_mask", False) else 0,
                             "extra low-k object mask dilation (pixels)"),
                 "SEGNSIG": (steps.SEGMENT_NSIGMA,
                             "faint-outskirt detection threshold sigma"),
                 "SEGNPIX": (steps.SEGMENT_MIN_PIXELS,
                             "minimum faint-segment connected pixels"),
                 "SEGBKG": (steps.SEGMENT_BACKGROUND_BOX[0],
                            "coarse segmentation background box pixels"),
                 "SKYMED": (sky_median, "masked median sky (MJy/sr)"),
                 "WISPMETH": ("NMF" if wisp is not None else "NONE", "wisp model"),
                 "WISPPASS": (2 if wisp_residual is not None else
                              1 if wisp_primary is not None else 0,
                              "primary plus residual NMF fits"),
                 "PEDESTAL": (pedestal, "skyless branch only (MJy/sr)")}
        if onef_meta["qc_accepted"] is not None:
            cards["DITHQC"] = (onef_meta["qc_accepted"],
                               "held-out dither 1/f check passed")
        if onef_meta["method"] == "DITHER":
            cards["DITHN"] = (len(onef_meta["scene_dithers"]),
                              "dithers in selected 1/f scene")
        if onef_meta["method"] == "SELF":
            cal_order = "PRO1OF-NMF"
            sky_order = "PRO1OF-NMF-MED-BKG-PED"
            cal_terms = ["Pro1oF scan", "primary NMF"]
            if onef_meta.get("amp_local_lowk_enabled", False):
                cal_terms.append("amplifier-local low-k")
            if onef_meta.get("global_y_lowk_enabled", False):
                cal_terms.append("detector-wide y low-k")
            cal_terms.append("residual NMF")
            cal_history = "SCI = input - " + " - ".join(cal_terms)
            sky_history = (cal_history + " - median sky - Background2D - pedestal")
        else:
            cal_order = "MASK-DITHER-NMF"
            sky_order = "MASK-DITHER-NMF-MED-BKG-PED"
            cal_history = "SCI = input - dither 1/f - NMF wisp"
            sky_history = ("SCI = input - dither 1/f - NMF wisp - median sky"
                           " - Background2D - pedestal")
        steps.write_fits(exp, out / "cal_sky_renorm" / name, final_sky,
                         cards={**cards, "STGORDER": (sky_order, "steps"),
                                "SKYSUB": (True, "median sky and Background2D removed"),
                                "BKG2D": (True, "Background2D residual sky removed")},
                         history=sky_history)
        steps.write_fits(exp, out / "cal" / name, final_cal,
                         cards={**cards, "STGORDER": (cal_order, "steps"),
                                "SKYSUB": (False, "sky retained")},
                         history=cal_history + "; sky, median, Background2D, pedestal retained")
        write_models(exp, out / "models" / name, objects[i], lowk_masks[i],
                     sky_mask, onef,
                     background, wisp, sky_median, pedestal, onef_meta,
                     wisp_primary, wisp_residual)

        noise = steps.robust_sigma(final_sky[sky_good][::40])
        if cfg["figures"]:
            trend_label = (f"{onef_meta['trend_mode']} / {onef_meta['trend_block']} px"
                           if onef_meta["trend_block"] else
                           f"{onef_meta['trend_mode']} / scan not used")
            if onef_meta["method"] != "SELF":
                amp_panel_label = "Amplifier-local low-k model (not used in dither mode)"
            elif onef_meta.get("amp_local_lowk_enabled", False):
                amp_panel_label = "Masked amplifier-local low-k model (enabled)"
            else:
                amp_panel_label = "Amplifier-local low-k model (disabled)"
            y_panel_label = ("Masked detector-wide y polynomial"
                             if onef_meta.get("global_y_lowk_enabled", False)
                             else "Detector-wide y polynomial (disabled)")
            plot_steps(out / "figures" / (Path(name).stem + "_steps.png"),
                       f"{name} | {detector} {band} | 1/f {onef_meta['method']} "
                       f"({onef_meta['status']}; trend {trend_label})",
                       [("Input SCI", exp.science, "sky"),
                        (("Scan + low-k object mask; sky mask"
                          if onef_meta["method"] == "SELF" and onef_meta["object_mask"] else
                          "Mask for low-k fits (scan stays unmasked); sky mask"
                          if onef_meta["method"] == "SELF" else
                          "Object mask (black), sky mask (grey)"),
                         sky_mask.astype(np.uint8) + lowk_masks[i], "mask"),
                        (("JUMPROPE ProFound scan model"
                          if onef_meta.get("scan_mode") == "jumprope" else
                          "Stable keep-trend scan model"
                          if onef_meta.get("scan_mode") == "legacy" else
                          "Masked-continuous scan model"),
                         None if onef_components is None else onef_components["scan"], "model_binned"),
                        ("After Pro1oF (sky retained)", after_scan, "sky"),
                        ("Primary fitted NMF wisp model", wisp_primary, "model"),
                        (("After Pro1oF + primary NMF" if onef_meta["method"] == "SELF"
                          else "After dither 1/f + NMF"), after_primary, "sky"),
                        (amp_panel_label,
                         None if onef_components is None else onef_components["amp_local"], "model_binned"),
                        (y_panel_label,
                         None if onef_components is None else onef_components["global_y"], "model_binned"),
                        (f"{onef_meta['method']} 1/f model ({trend_label})", onef, "model"),
                        (("After scan + primary NMF"
                          if onef_meta["method"] == "SELF"
                          and not onef_meta.get("amp_local_lowk_enabled", False)
                          and not onef_meta.get("global_y_lowk_enabled", True)
                          else "After low-k + primary NMF" if onef_meta["method"] == "SELF"
                          else "After selected 1/f + NMF"), after_lowk, "sky"),
                        ("Residual NMF wisp model", wisp_residual, "model"),
                        ("Final cal (sky retained; correction only)", final_cal, "absolute"),
                        (f"After median sky ({sky_median:.4f})", skyless, "skyless"),
                        ("Background2D model", background, "model"),
                        ("After Background2D", no_background, "skyless"),
                        (f"Final cal_sky_renorm (pedestal {pedestal:+.2e})", final_sky, "absolute"),
                        ("Total NMF wisp model", wisp, "model")],
                       exp.invalid, sky_median, noise)

        records.append({"input": str(exp.path), "file": name, "group": label,
                        "detector": detector, "filter": band, "dithers": len(exposures),
                        "science_source": exp.science_ext,
                        "object_fraction": float(objects[i].mean()),
                        "sky_mask_fraction": float(sky_mask.mean()),
                        "longwave_mask": cfg["lw_models"].get(name),
                        "onef": onef_meta,
                        "sky_median": sky_median, "background2d": bkg_meta,
                        "wisp": wisp_meta, "pedestal": pedestal,
                        "final_masked_median": float(np.median(final_sky[sky_good])),
                        "noise": noise})
        if onef_components is not None:
            del onef_components
    return {"group": label, "records": records}


def write_models(exp, path: Path, objects, lowk_mask, sky_mask, onef, background, wisp,
                 sky_median: float, pedestal: float, onef_meta: dict,
                 wisp_primary: np.ndarray | None = None,
                 wisp_residual: np.ndarray | None = None) -> None:
    primary = fits.PrimaryHDU()
    primary.header["SKYMED"] = (sky_median, "masked median sky (MJy/sr)")
    primary.header["SCIEXT"] = (exp.science_ext,
                                  "science extension used for processing")
    primary.header["PEDESTAL"] = (pedestal, "post-wisp masked median (MJy/sr)")
    primary.header["ONEFMETH"] = (onef_meta["method"], "selected 1/f method")
    primary.header["ONEFSTAT"] = (onef_meta["status"], "selected method QC status")
    primary.header["ONEFAPPL"] = (onef_meta["applied"], "1/f model subtracted")
    primary.header["CLMODE"] = (bool(onef_meta.get("cluster_mode", False)),
                                  "Cluster Mode preset applied")
    primary.header["ONEFVER"] = ("DITH-PH25" if onef_meta["method"] == "DITHER"
                                  else ("JPROFND" if onef_meta.get("scan_mode") == "jumprope"
                                        else "SCAN-KT4" if onef_meta.get("scan_mode") == "legacy"
                                        else "SCAN-MC1"),
                                  "selected 1/f implementation")
    primary.header["ONEFOBJ"] = (onef_meta["object_mask"],
                                  "objects masked in selected 1/f fit")
    primary.header["LOWKOBJ"] = (bool(onef_meta.get("lowk_object_mask", False)),
                                  "objects masked while fitting low-k terms")
    primary.header["AMPLOWK"] = (bool(onef_meta.get("amp_local_lowk_enabled", False)),
                                  "amplifier-local low-k enabled for scan fallback")
    primary.header["YLOWK"] = (bool(onef_meta.get("global_y_lowk_enabled", False)),
                                "detector-wide y low-k enabled")
    primary.header["LOWKDIL"] = (steps.LOWK_MASK_DILATION
                                  if onef_meta.get("lowk_object_mask", False) else 0,
                                  "extra low-k object mask dilation (pixels)")
    primary.header["SEGNSIG"] = (steps.SEGMENT_NSIGMA,
                                  "faint-outskirt detection threshold sigma")
    primary.header["SEGNPIX"] = (steps.SEGMENT_MIN_PIXELS,
                                  "minimum faint-segment connected pixels")
    primary.header["SEGBKG"] = (steps.SEGMENT_BACKGROUND_BOX[0],
                                 "coarse segmentation background box pixels")
    primary.header["WISPPASS"] = (2 if wisp_residual is not None else
                                    1 if wisp_primary is not None else 0,
                                    "primary plus residual NMF fits")
    primary.header["TRNMODE"] = (onef_meta["trend_mode"],
                                  "large or vlarge scan trend policy")
    primary.header["TRNBLOCK"] = (onef_meta["trend_block"] or 0,
                                   "scan trend window; 0 if dither selected")
    primary.header["KEEPTRND"] = (bool(onef_meta.get("keep_trend", False)),
                                    "smooth trend retained in SCI")
    primary.header["DITH1F"] = (onef_meta["applied"], "1/f correction applied")
    if onef_meta["qc_accepted"] is not None:
        primary.header["DITHQC"] = (onef_meta["qc_accepted"], "dither QC passed")
    hdus = [primary,
            fits.ImageHDU(objects.astype(np.uint8), exp.sci_header, name="OBJMASK"),
            fits.ImageHDU(lowk_mask.astype(np.uint8), exp.sci_header, name="LOWKMASK"),
            fits.ImageHDU(sky_mask.astype(np.uint8), exp.sci_header, name="SKYMASK"),
            fits.ImageHDU(onef.astype(np.float32), exp.sci_header, name="ONEF"),
            fits.ImageHDU(background.astype(np.float32), exp.sci_header, name="SKYBKG")]
    if wisp_primary is not None:
        hdus.append(fits.ImageHDU(wisp_primary.astype(np.float32), exp.sci_header,
                                  name="WISP1"))
    if wisp_residual is not None:
        hdus.append(fits.ImageHDU(wisp_residual.astype(np.float32), exp.sci_header,
                                  name="WISPRES"))
    if wisp is not None:
        hdus.append(fits.ImageHDU(wisp.astype(np.float32), exp.sci_header, name="WISP"))
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + ".writing")
    fits.HDUList(hdus).writeto(temp, overwrite=True, checksum=True,
                               output_verify="silentfix")
    temp.replace(path)


def run_groups(groups: dict[str, list[str]], cfg: dict, workers: int, phase: str):
    results, errors = [], []
    if not groups:
        return results, errors
    context = multiprocessing.get_context("spawn")
    with futures.ProcessPoolExecutor(max_workers=min(workers, len(groups)),
                                     mp_context=context) as pool:
        pending = {pool.submit(process_group, label, paths, cfg): label
                   for label, paths in groups.items()}
        for job in futures.as_completed(pending):
            label = pending[job]
            try:
                result = job.result()
            except Exception as exc:
                errors.append({"group": label, "error": repr(exc),
                               "traceback": traceback.format_exc()})
                print(f"{phase} FAILED {label}: {exc}", file=sys.stderr, flush=True)
                continue
            results.append(result)
            qc_checked = sum(r["onef"]["qc_accepted"] is not None
                             for r in result["records"])
            dither_selected = sum(r["onef"]["method"] == "DITHER"
                                  for r in result["records"])
            fallbacks = sum(r["onef"]["method"] == "SELF"
                            for r in result["records"])
            print(f"{phase} {len(results)}/{len(groups)} {label}: dither models "
                  f"{dither_selected}/{len(result['records'])}; scan models "
                  f"{fallbacks}; optional QC checked {qc_checked}", flush=True)
    return results, errors


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input-list", type=Path, required=True,
                        help="text file with one calibrated NIRCam *_cal.fits path per line")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--template-dir", type=Path,
                        default=Path(__file__).resolve().parent / "templates")
    parser.add_argument("--workers", type=int, default=8,
                        help="dither groups processed in parallel (one CPU each)")
    parser.add_argument("--bkg-exclude-percentile", type=float, default=50.0,
                        help="Background2D exclude_percentile: skip boxes with more than "
                             "this percent masked (default 50; photutils default 10)")
    parser.add_argument("--no-onef-object-mask", action="store_true",
                        help="disable source masking for registered-dither fits; scan profiles stay unmasked and their low-k fits stay masked")
    parser.add_argument("--dither-diagnostics", action="store_true",
                        help="hold out up to two peers for optional RMS diagnostics; diagnostics never gate model use")
    parser.add_argument("--cluster-mode", action="store_true",
                        help="use the tested cluster workflow: masked continuous 101-pixel scan, 8-pixel continuity, no smooth low-k terms, then NMF and existing sky steps")
    parser.add_argument("--onef-mode", choices=("fallback", "auto"),
                        default=None,
                        help="fallback (default): stable single-frame keep-trend scan, then NMF and masked low-k fits; "
                             "auto: try registered dithers and use the per-frame fit only if fitting fails")
    parser.add_argument("--onef-trend-mode", choices=("jumprope", "large", "vlarge"),
                        default=None,
                        help="large (stable default) uses keep_trend=True/501; vlarge uses keep_trend=True/101; jumprope uses keep_trend=False/501")
    parser.add_argument("--onef-scan-mode", choices=("legacy", "masked-continuous", "jumprope"),
                        default=None,
                        help="legacy (stable default) is the v2.14 source-unmasked scan; masked-continuous is the source-masked scan; jumprope opts into the exact ProFound scan")
    parser.add_argument("--onef-continuity-px", type=float, default=None,
                        help="Gaussian regularization sigma in pixels for masked-continuous scan profiles (default 8)")
    amp_group = parser.add_mutually_exclusive_group()
    amp_group.add_argument("--onef-amp-lowk", dest="onef_amp_lowk", action="store_true",
                           help="enable the masked amplifier-local 2D fit (stable default)")
    amp_group.add_argument("--no-onef-amp-lowk", dest="onef_amp_lowk", action="store_false",
                           help="disable the amplifier-local 2D fit")
    y_group = parser.add_mutually_exclusive_group()
    y_group.add_argument("--onef-global-y-lowk", dest="onef_global_y_lowk", action="store_true",
                         help="enable the detector-wide y-polynomial fit (stable default)")
    y_group.add_argument("--no-onef-global-y-lowk", dest="onef_global_y_lowk", action="store_false",
                         help="disable the detector-wide y-polynomial fit")
    parser.set_defaults(onef_amp_lowk=True, onef_global_y_lowk=True)
    parser.add_argument("--vlarge-visit-module", action="append", default=[],
                        metavar="PROGRAM:OBSERVTN:VISIT:MODULE",
                        help="apply vlarge to this visit/module; repeat as needed, e.g. 01063:001:004:B")
    parser.add_argument("--no-figures", action="store_true")
    parser.add_argument("--plan-only", action="store_true")
    args = parser.parse_args()
    normal_defaults = {"onef_mode": "fallback", "onef_trend_mode": "large",
                       "onef_scan_mode": "legacy", "onef_continuity_px": 8.0}
    cluster_settings = {"onef_mode": "fallback", "onef_trend_mode": "vlarge",
                        "onef_scan_mode": "masked-continuous",
                        "onef_continuity_px": 8.0}
    if args.cluster_mode:
        for key, value in cluster_settings.items():
            requested = getattr(args, key)
            if requested is not None and requested != value:
                parser.error(f"--cluster-mode sets --{key.replace('_', '-')} {value}; "
                             f"conflicting value {requested!r} was supplied")
            setattr(args, key, value)
        args.onef_amp_lowk = False
        args.onef_global_y_lowk = False
    else:
        for key, value in normal_defaults.items():
            if getattr(args, key) is None:
                setattr(args, key, value)
    if args.workers < 1:
        parser.error("--workers must be positive")
    if args.onef_continuity_px < 0:
        parser.error("--onef-continuity-px must be nonnegative")
    if args.dither_diagnostics and args.onef_mode != "auto":
        parser.error("--dither-diagnostics requires --onef-mode auto")

    paths = [str(Path(line.strip()).resolve()) for line in
             args.input_list.read_text().splitlines() if line.strip()]
    if not paths or len(paths) != len(set(paths)) or any(not Path(p).is_file() for p in paths):
        parser.error("input list is empty, duplicated, or has missing files")
    if len({Path(p).name for p in paths}) != len(paths):
        parser.error("duplicate basenames would collide in the output")
    output_dir = args.output_dir.resolve()
    if output_dir in {Path(p).parent for p in paths}:
        parser.error("output directory must differ from the input directories")

    infos = {p: header_info(p) for p in paths}
    unsupported = [p for p, i in infos.items() if not DETECTOR_PATTERN.fullmatch(i["detector"])]
    if unsupported:
        parser.error(f"not NIRCam imaging detectors: {unsupported[:5]}")
    groups = defaultdict(list)
    for path, info in infos.items():
        groups[group_label(info)].append(path)
    try:
        vlarge_selectors = {parse_vlarge_selector(value)
                            for value in args.vlarge_visit_module}
    except ValueError as exc:
        parser.error(f"invalid --vlarge-visit-module: {exc}")
    trend_modes = {}
    matched_vlarge_selectors = set()
    for label, group_paths in groups.items():
        info = infos[group_paths[0]]
        selector = (*info["visit"][:3], info["detector"][3])
        if selector in vlarge_selectors:
            trend_modes[label] = "vlarge"
            matched_vlarge_selectors.add(selector)
        else:
            trend_modes[label] = args.onef_trend_mode
    trend_mode_group_counts = dict(Counter(trend_modes.values()))
    small = sorted(label for label, files in groups.items() if len(files) < MIN_DITHERS)
    if small:
        parser.error(f"{len(small)} groups have fewer than {MIN_DITHERS} dithers: {small[:10]}")
    long_groups = {k: sorted(v) for k, v in sorted(groups.items()) if "long" in k}
    short_groups = {k: sorted(v) for k, v in sorted(groups.items()) if "long" not in k}

    # Short-wave exposures use the object mask of the same long-wave exposure.
    longwave = {(i["visit"], i["exposure"], i["detector"][3]): Path(p).name
                for p, i in infos.items() if i["detector"].endswith("LONG")}
    lw_models = {}
    for path, info in infos.items():
        match = longwave.get((info["visit"], info["exposure"], info["detector"][3]))
        if match and not info["detector"].endswith("LONG"):
            lw_models[Path(path).name] = str(output_dir / "models" / match)

    with_wisp = sorted(k for k, v in groups.items()
                       if steps.basis_path(args.template_dir, infos[v[0]]["detector"],
                                           infos[v[0]]["filter"]))
    if args.plan_only:
        with fits.open(paths[0], memmap=True, lazy_load_hdus=True) as hdul:
            kept = sum(h._data_size + h._data_offset - h._header_offset
                       for h in hdul if h.name.upper() in steps.KEEP_HDUS)
            npix = hdul["SCI"].data.size
        print(json.dumps({"exposures": len(paths), "groups": len(groups),
                          "longwave_groups": len(long_groups),
                          "shortwave_groups": len(short_groups),
                          "dithers_per_group": dict(Counter(len(v) for v in groups.values())),
                          "dither_eligible_groups": sum(len(v) >= DITHER_MIN_DITHERS
                                                        for v in groups.values()),
                          "scan_fallback_groups": sum(len(v) < DITHER_MIN_DITHERS
                                                       for v in groups.values()),
                          "wisp_template_groups": len(with_wisp),
                          "shortwave_with_longwave_mask": len(lw_models),
                          "workers": args.workers,
                          "cluster_mode": args.cluster_mode,
                          "onef_mode": args.onef_mode,
                          "default_trend_mode": args.onef_trend_mode,
                          "onef_scan_mode": args.onef_scan_mode,
                          "onef_continuity_px": args.onef_continuity_px,
                          "onef_amp_lowk": args.onef_amp_lowk,
                          "onef_global_y_lowk": args.onef_global_y_lowk,
                          "trend_mode_group_counts": trend_mode_group_counts,
                          "vlarge_visit_module_overrides": sorted(vlarge_selectors),
                          "unmatched_vlarge_visit_module_overrides": sorted(
                              vlarge_selectors - matched_vlarge_selectors),
                          "estimated_output_bytes": len(paths) * (3 * kept + 14 * npix),
                          "free_bytes": shutil.disk_usage(output_dir.parent).free}, indent=2))
        return 0

    output_dir.mkdir(parents=True, exist_ok=True)
    cfg = {"output_dir": str(output_dir), "template_dir": str(args.template_dir.resolve()),
           "figures": not args.no_figures,
           "bkg_exclude_percentile": args.bkg_exclude_percentile, "lw_models": lw_models,
           "onef_object_mask": not args.no_onef_object_mask,
           "dither_diagnostics": args.dither_diagnostics,
           "onef_mode": args.onef_mode,
           "onef_trend_mode": args.onef_trend_mode,
           "onef_scan_mode": args.onef_scan_mode,
           "onef_continuity_px": args.onef_continuity_px,
           "onef_amp_lowk": args.onef_amp_lowk,
           "onef_global_y_lowk": args.onef_global_y_lowk,
           "cluster_mode": args.cluster_mode,
           "trend_modes": trend_modes}
    print(f"Starting {len(paths)} exposures in {len(groups)} dither groups "
          f"({len(long_groups)} LW, {len(short_groups)} SW); up to {args.workers} workers",
          flush=True)
    results, errors = run_groups(long_groups, cfg, args.workers, "LW")
    if not errors:
        short_results, errors = run_groups(short_groups, cfg, args.workers, "SW")
        results += short_results
    records = sorted((r for result in results for r in result["records"]),
                     key=lambda r: r["file"])
    lowk_terms = []
    if args.onef_amp_lowk:
        lowk_terms.append("object-masked amplifier-local 2D")
    if args.onef_global_y_lowk:
        lowk_terms.append("masked detector-wide y polynomial")
    scan_method = ("MASKED_CONTINUOUS_SCAN" if args.onef_scan_mode == "masked-continuous"
                   else "PROFOUND_SKYSCAN_XY" if args.onef_scan_mode == "jumprope"
                   else "SCAN_KEEP_TREND")
    fallback_method = (scan_method + "_THEN_NMF_THEN_"
                       + ("_AND_".join(
                           (["MASKED_AMP_2D"] if args.onef_amp_lowk else [])
                           + (["GLOBAL_Y_POLY"] if args.onef_global_y_lowk else []))
                          or "NO_LOWK"))
    if args.onef_mode == "fallback":
        scan_description = ("masked continuous keep-trend scan using the grown+dilated object mask"
                            if args.onef_scan_mode == "masked-continuous" else
                            "JUMPROPE ProFound NIRCam scan (0-90% clip, 512x2048 block, JUMPROPE mask)"
                            if args.onef_scan_mode == "jumprope" else
                            "stable v2.14 source-unmasked keep-trend scan")
        method_description = (scan_description
                              + f" (trend policy {args.onef_trend_mode}; window "
                              f"{steps.SCAN_TREND_BLOCKS[args.onef_trend_mode]} px) -> "
                              "primary NMF wisp -> "
                              + (" and ".join(lowk_terms) if lowk_terms
                                 else "no extra 1/f low-k surfaces")
                              + " -> residual NMF fit; PHANGS-style multi-exposure dither is opt-in")
    else:
        method_description = ("object mask -> PHANGS-style multi-exposure dither 1/f "
                              "or Jumprope-style scan fallback")
    if args.cluster_mode:
        method_description = "Cluster Mode: " + method_description
    summary = {"stage2plus": VERSION,
               "method": (method_description
                          + "; cal/ retains sky and subtracts 1/f plus NMF; "
                            "cal_sky_renorm/ also subtracts masked median, Background2D, and pedestal"),
               "settings": {"min_dithers": MIN_DITHERS, "workers": args.workers,
                            "cluster_mode": args.cluster_mode,
                            "dither_min_dithers": DITHER_MIN_DITHERS,
                            "onef_mode": args.onef_mode.upper(),
                            "default_trend_mode": args.onef_trend_mode.upper(),
                            "default_trend_block": steps.SCAN_TREND_BLOCKS[args.onef_trend_mode],
                            "onef_scan_mode": args.onef_scan_mode,
                            "onef_continuity_px": args.onef_continuity_px,
                            "onef_amp_lowk": args.onef_amp_lowk,
                            "onef_global_y_lowk": args.onef_global_y_lowk,
                            "keep_trend": steps.SCAN_KEEP_TREND[args.onef_trend_mode],
                            "trend_mode_group_counts": trend_mode_group_counts,
                            "vlarge_visit_module_overrides": sorted(vlarge_selectors),
                            "unmatched_vlarge_visit_module_overrides": sorted(
                                vlarge_selectors - matched_vlarge_selectors),
                            "fallback_method": fallback_method,
                            "dither_diagnostics": cfg["dither_diagnostics"],
                            "onef_object_mask": cfg["onef_object_mask"],
                            "fallback_object_mask": args.onef_scan_mode == "masked-continuous",
                            "fallback_lowk_object_mask": bool(lowk_terms),
                            "lowk_mask_growth_cap_px": steps.MASK_GROWTH_CAP,
                            "lowk_mask_dilation_px": steps.LOWK_MASK_DILATION,
                            "global_y_poly_degree": steps.GLOBAL_Y_POLY_DEGREE,
                            "global_y_poly_enabled": args.onef_global_y_lowk,
                            "dither_fit_mask": ("INVALID+SOURCE; WISP INCLUDED"
                                                if cfg["onef_object_mask"]
                                                else "INVALID ONLY; SOURCES+WISP INCLUDED"),
                            "fallback_fit_mask": _fallback_fit_mask(
                                args.onef_scan_mode, bool(lowk_terms)),
                            "fallback_wisp_order": (
                                "SCAN->NMF_PRIMARY->"
                                + ("+".join(((["MASKED_AMP2D"] if args.onef_amp_lowk else [])
                                            + (["GLOBAL_Y"] if args.onef_global_y_lowk else []))
                                           ) + "->" if lowk_terms else "")
                                + "NMF_RESIDUAL"),
                            "dither_wisp_mask": False,
                            "fallback_wisp_mask": False,
                            "dither_reprojection": "full WCS plus matched-source translation",
                            "dither_scene": "sigma-clipped median of all overlapping peers by default",
                            "dither_row_model": "sigma-clipped row median per amplifier",
                            "reproject_valid_coverage_min": steps.REPROJECT_VALID_COVERAGE,
                            "source_alignment_tolerance_px": steps.SOURCE_ALIGNMENT_TOL_PIXELS,
                            "source_match_radius_px": steps.SOURCE_MATCH_RADIUS_PIXELS,
                            "min_source_alignment_matches": steps.MIN_SOURCE_ALIGNMENT_MATCHES,
                            "segment_method": "INITIAL_MASKED_BG512_RESIDUAL_SEGMENT",
                            "segment_nsigma": steps.SEGMENT_NSIGMA,
                            "segment_min_pixels": steps.SEGMENT_MIN_PIXELS,
                            "segment_background_box_px": steps.SEGMENT_BACKGROUND_BOX[0],
                            "segment_background_exclude_percentile": steps.SEGMENT_BACKGROUND_EXCLUDE_PERCENTILE,
                            "segment_initial_nsigma": steps.SEGMENT_INITIAL_NSIGMA,
                            "segment_initial_min_pixels": steps.SEGMENT_INITIAL_MIN_PIXELS,
                            "mask_growth_cap": steps.MASK_GROWTH_CAP,
                            "wisp_support_growth": steps.WISP_SUPPORT_GROWTH,
                            "max_heldout": steps.MAX_HELDOUT,
                            "template_dir": cfg["template_dir"]},
               "selected": len(paths), "completed": len(records),
               "onef_applied": sum(r["onef"]["applied"] for r in records),
               "onef_dither_selected": sum(r["onef"]["method"] == "DITHER"
                                           for r in records),
               "onef_fallback_selected": sum(r["onef"]["method"] == "SELF"
                                             for r in records),
               "onef_qc_passed": sum(r["onef"]["qc_accepted"] is True for r in records),
               "onef_qc_failed": sum(r["onef"]["qc_accepted"] is False for r in records),
               "onef_qc_unavailable": sum(r["onef"]["qc_accepted"] is None for r in records),
               "results": records, "errors": errors}
    temp = output_dir / "summary.json.writing"
    temp.write_text(json.dumps(summary, indent=2, default=str) + "\n")
    temp.replace(output_dir / "summary.json")
    print(f"Done: {len(records)}/{len(paths)} exposures, {len(errors)} group errors", flush=True)
    return 0 if not errors else 1


if __name__ == "__main__":
    sys.exit(main())
