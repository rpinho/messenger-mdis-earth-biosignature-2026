"""Permanent pytest regression suite for MESSENGER MDIS WAC biosignature pipeline."""

from __future__ import annotations

import struct
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from controls import (
    THRESHOLDS,
    add_realistic_noise,
    generate_abiotic_null,
    generate_planted_earth,
    is_detected,
)
from models import (
    ENDMEMBERS,
    KAPPA_H2O,
    WAVELENGTHS_NM,
    score_all_models,
    score_model_a,
    score_model_b,
    score_model_c,
)
from pds_io import extract_frame_photometry, read_pds3_image


def _write_synthetic_pds3(path: Path, data: np.ndarray, inject_null: bool = True) -> None:
    """Create a synthetic big-endian PDS3 IEEE_REAL file matching MSGRMDS_2001/CDR layout."""
    lines, samples = data.shape
    rec_bytes = 4096
    label = (
        "PDS_VERSION_ID = PDS3\r\n"
        f"RECORD_BYTES = {rec_bytes}\r\n"
        "LABEL_RECORDS = 1\r\n"
        "^IMAGE = 2\r\n"
        f"LINES = {lines}\r\n"
        f"LINE_SAMPLES = {samples}\r\n"
        "SAMPLE_BITS = 32\r\n"
        "SAMPLE_TYPE = IEEE_REAL\r\n"
        'UNIT = "I over F"\r\n'
        'TARGET_NAME = "TEST"\r\n'
        "END\r\n"
    ).encode("ascii")
    assert len(label) < rec_bytes
    header_pad = label + b" " * (rec_bytes - len(label))

    arr = data.astype(">f4").copy()
    if inject_null:
        # Inject ISIS3 CORE_NULL = 16#FF7FFFFB# (big-endian float32 ~ -3.4028226e38)
        raw_bytes = bytearray(arr.tobytes())
        raw_bytes[0:4] = struct.pack(">I", 0xFF7FFFFB)
        img_bytes = bytes(raw_bytes)
    else:
        img_bytes = arr.tobytes()

    path.write_bytes(header_pad + img_bytes)


def test_pds3_big_endian_and_isis3_special_pixel_masking(tmp_path: Path) -> None:
    """Regression test: big-endian IEEE_REAL decoding and ISIS3 CORE_NULL masking (ASSUMPTIONS A6)."""
    img = np.full((64, 64), 0.25, dtype=np.float32)
    img[10:20, 10:20] = 0.80
    fpath = tmp_path / "test_if.IMG"
    _write_synthetic_pds3(fpath, img, inject_null=True)

    loaded, hdr = read_pds3_image(fpath)
    assert hdr["SAMPLE_TYPE"] == "IEEE_REAL"
    assert np.isnan(loaded[0, 0]), "ISIS3 CORE_NULL pixel must be masked as NaN"
    assert np.isclose(loaded[15, 15], 0.80, atol=1e-6)
    assert np.isclose(loaded[50, 50], 0.25, atol=1e-6)


def test_disk_integral_translation_invariance() -> None:
    """Regression test: disk-integrated flux is invariant to spacecraft slew/pointing shift (A2)."""
    yy, xx = np.mgrid[0:256, 0:256]

    def make_disk(cy: float, cx: float, bg: float = 0.0005) -> np.ndarray:
        r2 = (yy - cy) ** 2 + (xx - cx) ** 2
        img = np.full((256, 256), bg, dtype=np.float64)
        img[r2 <= 25 ** 2] = 0.35 + bg
        return img

    p1 = extract_frame_photometry(make_disk(100, 100))
    p2 = extract_frame_photometry(make_disk(137, 71))
    assert p1["regime"] == "disk_integral"
    assert p2["regime"] == "disk_integral"
    assert p1["edge_contact"] == 0.0
    assert np.isclose(p1["signal"], p2["signal"], rtol=1e-6)


def test_model_b_rejects_shifted_hematite_and_steep_silicate() -> None:
    """Permanent regression test for Model B continuum-misspecification bug caught in blind nulls."""
    wl = WAVELENGTHS_NM
    # 1. Steep Mercury silicate (alpha = 1.05) + 1 um band
    r_merc = ((wl / 550.0) ** 1.05) * (1.0 - 0.18 * np.exp(-0.5 * ((wl - 990.0) / 110.0) ** 2))
    r_merc /= np.mean(r_merc)
    s_merc = 0.015 * np.maximum(r_merc, 0.05)
    sc_merc = score_all_models(r_merc, s_merc, n_perm=500, seed=42)
    det_merc = is_detected(sc_merc)
    assert not det_merc["model_a"]
    assert not det_merc["model_b"]
    assert not det_merc["model_c"]

    # 2. Shifted Mars hematite edge (center 610 nm, width 25 nm, 880 nm dip)
    r_mars = (0.15 + 0.85 / (1.0 + np.exp(-(wl - 610.0) / 25.0))) * (
        1.0 - 0.15 * np.exp(-0.5 * ((wl - 880.0) / 75.0) ** 2)
    )
    r_mars /= np.mean(r_mars)
    s_mars = 0.015 * np.maximum(r_mars, 0.05)
    sc_mars = score_all_models(r_mars, s_mars, n_perm=500, seed=43)
    det_mars = is_detected(sc_mars)
    assert not det_mars["model_a"]
    assert not det_mars["model_b"]
    assert not det_mars["model_c"]

    # 3. Shifted Venus UV absorber edge (center 495 nm)
    r_ven = 0.25 + 0.75 / (1.0 + np.exp(-(wl - 495.0) / 20.0))
    r_ven /= np.mean(r_ven)
    s_ven = 0.015 * np.maximum(r_ven, 0.05)
    sc_ven = score_all_models(r_ven, s_ven, n_perm=500, seed=44)
    det_ven = is_detected(sc_ven)
    assert not det_ven["model_a"]
    assert not det_ven["model_b"]
    assert not det_ven["model_c"]


def test_wet_abiotic_earth_rejected_by_all_models() -> None:
    """Regression test: sterile ocean+cloud+H2O planet (zero VRE) must be rejected (ASSUMPTIONS A4)."""
    rng = np.random.default_rng(12345)
    for _ in range(30):
        R, sR = generate_abiotic_null("wet_abiotic_earth", rng)
        sc = score_all_models(R, sR, n_perm=300, seed=int(rng.integers(1, 2**31 - 1)))
        det = is_detected(sc)
        assert not det["model_a"], f"Wet abiotic FP in Model A: {sc['model_a']}"
        assert not det["consensus_2of3"], f"Wet abiotic FP in 2-of-3: {sc}"


def test_planted_earth_biosignature_recovered() -> None:
    """Verify planted Earth-like VRE + H2O (f_veg=0.20, SNR=66.7) is cleanly recovered."""
    rng = np.random.default_rng(999)
    hits_a, hits_b, hits_2of3 = 0, 0, 0
    n = 15
    for _ in range(n):
        R, sR, _ = generate_planted_earth(f_veg_eff=0.20, snr=66.7, rng=rng, tau_h2o=0.30, f_cloud=0.40)
        sc = score_all_models(R, sR, n_perm=500, seed=int(rng.integers(1, 2**31 - 1)))
        det = is_detected(sc)
        hits_a += int(det["model_a"])
        hits_b += int(det["model_b"])
        hits_2of3 += int(det["consensus_2of3"])
    assert hits_a >= 14
    assert hits_b >= 14
    assert hits_2of3 >= 14


def test_model_c_no_runtime_warnings() -> None:
    """Regression test: Model C permutation step must not emit Apple Accelerate matmul warnings."""
    rng = np.random.default_rng(7)
    R, sR, _ = generate_planted_earth(f_veg_eff=0.15, snr=66.7, rng=rng)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        sc = score_model_c(R, sR, n_perm=500, seed=7)
    assert np.isfinite(sc["t_c"])
    runtime_warns = [w for w in caught if issubclass(w.category, RuntimeWarning)]
    assert len(runtime_warns) == 0, f"Unexpected RuntimeWarnings: {runtime_warns}"
