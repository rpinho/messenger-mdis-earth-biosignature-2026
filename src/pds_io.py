#!/usr/bin/env python3
"""PDS3 MESSENGER MDIS WAC CDR I/F reader and disk-integrated spectrum extractor."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Dict, Tuple

import numpy as np
from scipy.ndimage import binary_dilation

# Canonical wavelength-sorted order of the 11 MDIS WAC narrowband filters
SORTED_FILTERS = ("F", "C", "D", "E", "A", "G", "L", "J", "H", "I", "K")
WAVELENGTHS_NM = np.array(
    [433.2, 479.9, 558.9, 628.8, 698.8, 748.7, 828.4, 898.8, 947.0, 996.2, 1012.6],
    dtype=np.float64,
)
BANDWIDTHS_NM = np.array(
    [18.1, 10.1, 5.8, 5.5, 5.3, 5.1, 5.2, 5.1, 6.2, 14.3, 33.3],
    dtype=np.float64,
)


def parse_pds3_header(path: Path) -> Dict[str, str]:
    """Read attached PDS3 ASCII label up to END statement."""
    raw = path.read_bytes()[:32768]
    text = raw.decode("latin1", errors="ignore")
    out: Dict[str, str] = {}
    for key in (
        "RECORD_BYTES",
        "LABEL_RECORDS",
        "^IMAGE",
        "LINES",
        "LINE_SAMPLES",
        "SAMPLE_BITS",
        "SAMPLE_TYPE",
        "UNIT",
        "TARGET_NAME",
        "CENTER_FILTER_WAVELENGTH",
        "BANDWIDTH",
        "PHASE_ANGLE",
        "INCIDENCE_ANGLE",
        "EMISSION_ANGLE",
        "START_TIME",
        "SEQUENCE_NAME",
        "SATURATED_PIXEL_COUNT",
        "DARK_STRIP_MEAN",
    ):
        esc = re.escape(key)
        m = re.search(rf"^\s*{esc}\s*=\s*(.+)$", text, re.M)
        if m:
            out[key] = m.group(1).strip().strip('"').strip()
    return out


def read_pds3_image(path: Path) -> Tuple[np.ndarray, Dict[str, str]]:
    """Read PDS3 MDIS WAC CDR I/F image as float64 array with ISIS3 specials set to NaN."""
    hdr = parse_pds3_header(path)
    rec_bytes = int(hdr["RECORD_BYTES"])
    img_rec = int(hdr["^IMAGE"])
    lines = int(hdr["LINES"])
    samples = int(hdr["LINE_SAMPLES"])
    sample_type = hdr.get("SAMPLE_TYPE", "IEEE_REAL")
    if sample_type == "IEEE_REAL":
        dtype = ">f4"
    elif sample_type == "PC_REAL":
        dtype = "<f4"
    else:
        raise ValueError(f"Unsupported SAMPLE_TYPE={sample_type} in {path}")

    offset = (img_rec - 1) * rec_bytes
    with path.open("rb") as fh:
        fh.seek(offset)
        arr = np.fromfile(fh, dtype=dtype, count=lines * samples)
    if arr.size != lines * samples:
        raise ValueError(f"Short read in {path}: got {arr.size}, expected {lines*samples}")
    img = arr.reshape((lines, samples)).astype(np.float64)

    # Mask ISIS3 special pixels (CORE_NULL ~ -3.4e38, saturation flags) and non-physical values
    bad = (~np.isfinite(img)) | (img < -0.05) | (img > 5.0)
    img[bad] = np.nan
    return img, hdr


def extract_frame_photometry(
    img: np.ndarray,
    sky_thresh: float = 0.005,
    disk_thresh: float = 0.01,
    dilate_px: int = 10,
) -> Dict[str, float]:
    """Extract unbiased disk-integrated flux (or full-frame mean I/F) from one calibrated frame.

    Regime A (disk-in-space, sky_fraction >= 0.15):
      - Estimate sky background b_lambda from exterior outside dilated disk mask.
      - Integrate sky-subtracted flux Phi = sum(img - b_lambda) over dilated disk mask.
      - Translation-invariant for any disk fully inside the frame.
    Regime B (full-frame / close-up, sky_fraction < 0.15):
      - Compute mean I/F over all valid positive pixels (0 < img < 2.0).
    """
    valid = np.isfinite(img)
    n_valid = int(np.sum(valid))
    if n_valid == 0:
        raise ValueError("No valid pixels in frame")

    vals = img[valid]
    sky_mask_init = valid & (img < sky_thresh)
    sky_fraction = float(np.sum(sky_mask_init)) / float(n_valid)

    if sky_fraction >= 0.15:
        b_init = float(np.median(img[sky_mask_init]))
        core_disk = valid & ((img - b_init) > disk_thresh)
        n_core = int(np.sum(core_disk))
        if n_core < 20:
            # Fallback for very faint/small target: top 1% of valid pixels
            p99 = float(np.percentile(vals, 99.0))
            core_disk = valid & (img > max(b_init + 0.002, p99 * 0.25))
            n_core = int(np.sum(core_disk))

        struct = np.ones((2 * dilate_px + 1, 2 * dilate_px + 1), dtype=bool)
        ap_mask = binary_dilation(core_disk, structure=struct) & valid
        ext_sky = valid & (~ap_mask)
        if int(np.sum(ext_sky)) >= 100:
            sky_vals = img[ext_sky]
        else:
            sky_vals = img[sky_mask_init]
        bg = float(np.median(sky_vals))
        mad = float(np.median(np.abs(sky_vals - bg)))
        sigma_sky = 1.4826 * mad

        ap_vals = img[ap_mask] - bg
        n_ap = int(ap_vals.size)
        flux = float(np.sum(ap_vals))
        flux_err = float(np.sqrt(n_ap) * max(sigma_sky, 1e-5))
        mean_disk_if = float(np.mean(img[core_disk] - bg)) if n_core > 0 else float(np.mean(ap_vals))

        # Check if core disk touches frame edges (within 2 pixels)
        edge_contact = bool(
            np.any(core_disk[:2, :])
            or np.any(core_disk[-2:, :])
            or np.any(core_disk[:, :2])
            or np.any(core_disk[:, -2:])
        )
        return {
            "regime": "disk_integral",
            "signal": flux,
            "signal_err": flux_err,
            "mean_disk_if": mean_disk_if,
            "bg": bg,
            "sigma_sky": sigma_sky,
            "sky_fraction": sky_fraction,
            "n_core_px": n_core,
            "n_ap_px": n_ap,
            "edge_contact": float(edge_contact),
        }
    else:
        illum = valid & (img > 0.0) & (img < 2.0)
        iv = img[illum]
        n_illum = int(iv.size)
        mean_if = float(np.mean(iv))
        std_if = float(np.std(iv))
        se_if = std_if / np.sqrt(max(n_illum, 1))
        return {
            "regime": "full_frame_mean",
            "signal": mean_if,
            "signal_err": max(se_if, 1e-5),
            "mean_disk_if": mean_if,
            "bg": 0.0,
            "sigma_sky": 0.0,
            "sky_fraction": sky_fraction,
            "n_core_px": n_illum,
            "n_ap_px": n_illum,
            "edge_contact": 1.0,
        }


def extract_stack_spectrum(
    stack_files: Dict[str, Path],
    sigma_cal: float = 0.015,
) -> Dict:
    """Extract mean-normalized 11-filter reflectance spectrum R(lambda) and sigma_R(lambda)."""
    raw_sig = np.zeros(len(SORTED_FILTERS), dtype=np.float64)
    raw_err = np.zeros(len(SORTED_FILTERS), dtype=np.float64)
    per_filter = {}
    regimes = set()
    edge_any = False

    for i, flt in enumerate(SORTED_FILTERS):
        img, hdr = read_pds3_image(stack_files[flt])
        phot = extract_frame_photometry(img)
        raw_sig[i] = phot["signal"]
        raw_err[i] = phot["signal_err"]
        regimes.add(phot["regime"])
        edge_any = edge_any or bool(phot["edge_contact"] > 0.5)
        per_filter[flt] = phot

    # Guard against mixed regimes within one stack: if mixed, re-evaluate using mean_disk_if
    if len(regimes) > 1:
        raw_sig = np.array([per_filter[f]["mean_disk_if"] for f in SORTED_FILTERS], dtype=np.float64)
        raw_err = np.full(len(SORTED_FILTERS), 1e-3, dtype=np.float64)
        regime_used = "mixed_mean_disk_if"
    else:
        regime_used = next(iter(regimes))

    scale = float(np.mean(raw_sig))
    if scale <= 0:
        raise ValueError(f"Non-positive mean signal ({scale}) across 11 filters")
    R = raw_sig / scale
    # Quadrature sum of propagated photometric error + relative radiometric calibration floor
    sigma_phot = raw_err / scale
    sigma_R = np.sqrt(sigma_phot ** 2 + (sigma_cal * np.maximum(R, 0.05)) ** 2)

    return {
        "filters": list(SORTED_FILTERS),
        "wavelengths_nm": WAVELENGTHS_NM.tolist(),
        "R": R.tolist(),
        "sigma_R": sigma_R.tolist(),
        "raw_signal": raw_sig.tolist(),
        "regime": regime_used,
        "edge_contact": edge_any,
        "median_sky_fraction": float(np.median([per_filter[f]["sky_fraction"] for f in SORTED_FILTERS])),
        "median_core_px": float(np.median([per_filter[f]["n_core_px"] for f in SORTED_FILTERS])),
        "sigma_cal": sigma_cal,
    }
