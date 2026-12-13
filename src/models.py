#!/usr/bin/env python3
"""Three genuinely independent 11-filter MDIS WAC biosignature estimators.

Filter order (indices 0..10):
  0: F (433.2 nm)   1: C (479.9 nm)   2: D (558.9 nm)   3: E (628.8 nm)
  4: A (698.8 nm)   5: G (748.7 nm)   6: L (828.4 nm)   7: J (898.8 nm)
  8: H (947.0 nm)   9: I (996.2 nm)  10: K (1012.6 nm)

Models:
  Model A: Continuum-removed 698.8->748.7->828.4 nm VRE slope-jump & VREI + 947 nm H2O IUT.
  Model B: Bayesian spectral-mixing BIC model comparison (Biotic vs Dry-Abiotic & Wet-Abiotic priors).
  Model C: Permutation-calibrated multi-filter matched-filter anomaly detector in log-step space.
"""

from __future__ import annotations

from typing import Dict, Tuple

import numpy as np

WAVELENGTHS_NM = np.array(
    [433.2, 479.9, 558.9, 628.8, 698.8, 748.7, 828.4, 898.8, 947.0, 996.2, 1012.6],
    dtype=np.float64,
)

# Band indices
IDX_433, IDX_480, IDX_559, IDX_629 = 0, 1, 2, 3
IDX_699, IDX_749, IDX_828, IDX_899 = 4, 5, 6, 7
IDX_947, IDX_996, IDX_1013 = 8, 9, 10


# =============================================================================
# Physical Endmember Basis for Model B (and synthetic forward simulator)
# =============================================================================
def build_endmembers(wl: np.ndarray = WAVELENGTHS_NM) -> Dict[str, np.ndarray]:
    """Construct physically grounded abiotic & vegetation endmember templates on MDIS WAC grid."""
    x = wl / 550.0

    # 1. Neutral white cloud (H2O / H2SO4 Mie scatterer)
    e_cloud = np.ones_like(wl)

    # 2. Blue Rayleigh + ocean scattering (steep blue rise, dark NIR)
    e_rayleigh = 0.08 + 0.92 * (wl / 433.2) ** (-3.2)
    e_rayleigh /= np.mean(e_rayleigh)

    # 3. Space-weathered silicate red slope (Mercury / Moon analog)
    e_silicate = x ** 0.70
    e_silicate /= np.mean(e_silicate)

    # 4. Venusian H2SO4 cloud + UV absorber (< 520 nm steep drop, flat VIS-NIR)
    e_venus = 0.25 + 0.75 / (1.0 + np.exp(-(wl - 465.0) / 22.0))
    e_venus *= 1.0 - 0.06 * ((wl - 550.0) / 500.0)
    e_venus /= np.mean(e_venus)

    # 5. Ferric oxide / hematite-like mineral (steep 530-640 nm edge + broad 880 nm dip)
    e_hematite = 0.18 + 0.82 / (1.0 + np.exp(-(wl - 585.0) / 28.0))
    e_hematite *= 1.0 - 0.14 * np.exp(-0.5 * ((wl - 880.0) / 85.0) ** 2)
    e_hematite /= np.mean(e_hematite)

    # 6. Basaltic pyroxene/olivine (broad 1 um crystal-field absorption)
    e_basalt = (x ** 0.35) * (1.0 - 0.30 * np.exp(-0.5 * ((wl - 980.0) / 110.0) ** 2))
    e_basalt /= np.mean(e_basalt)

    # Biotic vegetation reflectance template (chlorophyll blue/red absorption,
    # green 559 nm bump, sharp red-edge 700->745 nm, high NIR plateau 749-1013 nm)
    e_veg = (
        0.06
        + 0.06 * np.exp(-0.5 * ((wl - 555.0) / 35.0) ** 2)
        + 0.44 / (1.0 + np.exp(-(wl - 718.0) / 10.5))
    )
    e_veg /= np.mean(e_veg)

    # Narrowband atmospheric H2O vapor absorption profile (strong 947 nm, weak 828 nm wing)
    kappa_h2o = (
        1.00 * np.exp(-0.5 * ((wl - 944.0) / 16.0) ** 2)
        + 0.18 * np.exp(-0.5 * ((wl - 822.0) / 14.0) ** 2)
    )
    # Normalize so kappa_h2o at 947.0 nm = 1.0
    kappa_h2o /= kappa_h2o[IDX_947]

    return {
        "cloud": e_cloud,
        "rayleigh": e_rayleigh,
        "silicate": e_silicate,
        "venus": e_venus,
        "hematite": e_hematite,
        "basalt": e_basalt,
        "vegetation": e_veg,
        "kappa_h2o": kappa_h2o,
    }


ENDMEMBERS = build_endmembers()
# Smooth abiotic continuum basis (Chebyshev/Legendre-like smooth basis in log-wavelength)
# Captures arbitrary smooth silicate slopes, Rayleigh curvature, broad 1 um bands, and
# shifted UV/ferric edges WITHOUT a sharp 50 nm red-edge discontinuity at 699->749 nm.
_LN_U = (np.log(WAVELENGTHS_NM) - np.log(698.8)) / (np.log(1012.6) - np.log(433.2))
# Smooth degree-3 polynomial basis + broad shifted sigmoids (at 470 nm UV & 585 nm ferric)
SMOOTH_ABIOTIC_DESIGN = np.column_stack(
    [
        np.ones_like(_LN_U),
        _LN_U,
        _LN_U ** 2,
        _LN_U ** 3,
        1.0 / (1.0 + np.exp(-(WAVELENGTHS_NM - 465.0) / 25.0)),   # Venus UV absorber edge
        1.0 / (1.0 + np.exp(-(WAVELENGTHS_NM - 585.0) / 30.0)),   # Hematite/ferric edge
    ]
)

# Orthogonalized localized VRE step template (sharp 699->749 nm step minus its smooth projection)
_VRE_RAW = ENDMEMBERS["vegetation"]
# Keep both raw vegetation template (for physical f_veg estimate) and smooth-basis biotic matrix
BIOTIC_DESIGN = np.column_stack([SMOOTH_ABIOTIC_DESIGN, _VRE_RAW])
ABIOTIC_MATRIX = np.column_stack(
    [
        ENDMEMBERS["cloud"],
        ENDMEMBERS["rayleigh"],
        ENDMEMBERS["silicate"],
        ENDMEMBERS["venus"],
        ENDMEMBERS["hematite"],
        ENDMEMBERS["basalt"],
    ]
)
KAPPA_H2O = ENDMEMBERS["kappa_h2o"]


# =============================================================================
# Model A: Continuum-Removed VRE Slope-Jump + VREI + 947 nm H2O IUT
# =============================================================================
def score_model_a(R: np.ndarray, sigma_R: np.ndarray) -> Dict[str, float]:
    """Model A: Continuum-removed 698.8->748.7->828.4 nm VRE slope-jump & VREI + 947 nm H2O IUT."""
    R = np.asarray(R, dtype=np.float64)
    s = np.asarray(sigma_R, dtype=np.float64)

    r629, r699, r749, r828 = R[IDX_629], R[IDX_699], R[IDX_749], R[IDX_828]
    s629, s699, s749, s828 = s[IDX_629], s[IDX_699], s[IDX_749], s[IDX_828]

    # NIR plateau average (748.7 & 828.4 nm)
    r_nir = 0.5 * (r749 + r828)
    s_nir = 0.5 * np.sqrt(s749 ** 2 + s828 ** 2)

    # 1. Normalized VRE step index: VREI = (R_nir - R_699) / (R_nir + R_699)
    denom = max(r_nir + r699, 1e-6)
    vrei = (r_nir - r699) / denom
    dv_dnir = 2.0 * r699 / (denom ** 2)
    dv_d699 = -2.0 * r_nir / (denom ** 2)
    sigma_vrei = np.sqrt((dv_dnir * s_nir) ** 2 + (dv_d699 * s699) ** 2)
    z_vrei = vrei / max(sigma_vrei, 1e-9)

    # 2. Continuum-removed VRE local slope jump: Delta_S = S_VRE - S_red (per 100 nm)
    dl_red = (WAVELENGTHS_NM[IDX_699] - WAVELENGTHS_NM[IDX_629]) / 100.0  # 0.700
    dl_vre = (0.5 * (WAVELENGTHS_NM[IDX_749] + WAVELENGTHS_NM[IDX_828]) - WAVELENGTHS_NM[IDX_699]) / 100.0  # 0.8975
    s_red = (r699 - r629) / dl_red
    s_vre = (r_nir - r699) / dl_vre
    delta_s = s_vre - s_red

    # Exact linear error propagation: delta_s = (1/dl_vre)*r_nir - (1/dl_vre + 1/dl_red)*r699 + (1/dl_red)*r629
    c_nir = 1.0 / dl_vre
    c_699 = -(1.0 / dl_vre + 1.0 / dl_red)
    c_629 = 1.0 / dl_red
    sigma_ds = np.sqrt((c_nir * s_nir) ** 2 + (c_699 * s699) ** 2 + (c_629 * s629) ** 2)
    z_ds = delta_s / max(sigma_ds, 1e-9)

    # 3. Atmospheric H2O 947 nm band depth relative to 898.8-996.2 nm linear continuum
    r899, r947, r996 = R[IDX_899], R[IDX_947], R[IDX_996]
    s899, s947, s996 = s[IDX_899], s[IDX_947], s[IDX_996]
    alpha = (WAVELENGTHS_NM[IDX_947] - WAVELENGTHS_NM[IDX_899]) / (
        WAVELENGTHS_NM[IDX_996] - WAVELENGTHS_NM[IDX_899]
    )
    c947 = (1.0 - alpha) * r899 + alpha * r996
    c947_safe = max(c947, 1e-6)
    d_h2o = 1.0 - r947 / c947_safe
    dd_dr947 = -1.0 / c947_safe
    dd_dc = r947 / (c947_safe ** 2)
    s_c947 = np.sqrt(((1.0 - alpha) * s899) ** 2 + (alpha * s996) ** 2)
    sigma_h2o = np.sqrt((dd_dr947 * s947) ** 2 + (dd_dc * s_c947) ** 2)
    z_h2o = d_h2o / max(sigma_h2o, 1e-9)

    # Intersection-Union Test (IUT) statistics
    t_vre = min(z_vrei, z_ds)
    t_iut = min(z_vrei, z_ds, z_h2o)

    return {
        "vrei": float(vrei),
        "sigma_vrei": float(sigma_vrei),
        "z_vrei": float(z_vrei),
        "delta_s": float(delta_s),
        "sigma_ds": float(sigma_ds),
        "z_ds": float(z_ds),
        "d_h2o": float(d_h2o),
        "sigma_h2o": float(sigma_h2o),
        "z_h2o": float(z_h2o),
        "t_vre": float(t_vre),
        "t_iut": float(t_iut),
    }


# =============================================================================
# Model B: Bayesian Spectral-Mixing BIC Model Comparison
# =============================================================================
def _fit_wls_chi2(
    A: np.ndarray, y: np.ndarray, sigma: np.ndarray, nonneg_last: bool = False
) -> Tuple[np.ndarray, float]:
    """Weighted least squares (unconstrained smooth continuum; optionally non-negative last column for vegetation)."""
    inv_s = 1.0 / np.maximum(sigma, 1e-6)
    Aw = A * inv_s[:, None]
    yw = y * inv_s
    # Ridge regularization (tiny 1e-6) for numerical stability
    w, _, _, _ = np.linalg.lstsq(Aw, yw, rcond=None)
    if nonneg_last and w[-1] < 0.0:
        # Constrain vegetation amplitude w[-1] = 0 -> refit abiotic columns only
        w_sub, _, _, _ = np.linalg.lstsq(Aw[:, :-1], yw, rcond=None)
        w = np.append(w_sub, 0.0)
    res = Aw @ w - yw
    return w, float(np.dot(res, res))


def _fit_with_h2o(
    A: np.ndarray, y: np.ndarray, sigma: np.ndarray, nonneg_last: bool = False
) -> Tuple[np.ndarray, float, float]:
    """Profile likelihood over tau_h2o >= 0 with exact WLS for each tau."""
    best_chi2 = np.inf
    best_w = None
    best_tau = 0.0

    for tau in np.linspace(0.0, 1.0, 21):
        trans = np.exp(-tau * KAPPA_H2O)
        w, chi2 = _fit_wls_chi2(A * trans[:, None], y, sigma, nonneg_last=nonneg_last)
        if chi2 < best_chi2:
            best_chi2 = chi2
            best_w = w
            best_tau = float(tau)

    lo = max(0.0, best_tau - 0.05)
    hi = min(1.5, best_tau + 0.05)
    for tau in np.linspace(lo, hi, 11):
        trans = np.exp(-tau * KAPPA_H2O)
        w, chi2 = _fit_wls_chi2(A * trans[:, None], y, sigma, nonneg_last=nonneg_last)
        if chi2 < best_chi2:
            best_chi2 = chi2
            best_w = w
            best_tau = float(tau)

    return best_w, best_tau, float(best_chi2)


def score_model_b(R: np.ndarray, sigma_R: np.ndarray) -> Dict[str, float]:
    """Model B: Bayesian spectral-mixing BIC comparison (Biotic vs flexible smooth Dry-Abiotic & Wet-Abiotic priors).

    Uses a 6-basis smooth abiotic continuum (cubic log-wavelength polynomial + Venus UV edge +
    ferric 585 nm edge) so arbitrary smooth mineral/cloud slopes cannot trigger false positives;
    the biotic alternative adds non-negative localized chlorophyll VRE (699->749 nm) + H2O 947 nm.
    """
    R = np.asarray(R, dtype=np.float64)
    s = np.asarray(sigma_R, dtype=np.float64)
    ln_n = np.log(float(R.size))

    # H0_dry: flexible smooth abiotic continuum, tau_h2o = 0
    _, chi2_dry = _fit_wls_chi2(SMOOTH_ABIOTIC_DESIGN, R, s, nonneg_last=False)

    # H0_dry_veg: flexible smooth abiotic continuum + non-negative VRE, tau_h2o = 0
    _, chi2_dry_veg = _fit_wls_chi2(BIOTIC_DESIGN, R, s, nonneg_last=True)

    # H0_wet: flexible smooth abiotic continuum + free atmospheric H2O (zero vegetation)
    _, tau_wet, chi2_wet = _fit_with_h2o(SMOOTH_ABIOTIC_DESIGN, R, s, nonneg_last=False)

    # H1_bio: flexible smooth abiotic continuum + non-negative VRE + atmospheric H2O
    w_bio, tau_bio, chi2_bio = _fit_with_h2o(BIOTIC_DESIGN, R, s, nonneg_last=True)

    w_veg = float(max(w_bio[-1], 0.0))
    f_veg_est = float(np.clip(w_veg, 0.0, 1.0))

    # BIC(H0) - BIC(H1) = (chi2_0 - chi2_1) - delta_k * ln(N)
    delta_bic_vs_dry = (chi2_dry - chi2_bio) - 2.0 * ln_n
    delta_bic_vre = (chi2_wet - chi2_bio) - 1.0 * ln_n       # evidence for VRE given H2O
    delta_bic_h2o = (chi2_dry_veg - chi2_bio) - 1.0 * ln_n   # evidence for H2O given VRE

    # Goodness-of-fit adequacy: dof = 11 - 8 = 3; wild scrambled spectra have chi2_bio >> 24
    chi2_red_bio = float(chi2_bio / 3.0)

    # Bayesian IUT statistic: requires BOTH VRE over wet-abiotic AND H2O over dry-veg
    t_b = min(delta_bic_vs_dry, delta_bic_vre, delta_bic_h2o)

    return {
        "chi2_dry": float(chi2_dry),
        "chi2_dry_veg": float(chi2_dry_veg),
        "chi2_wet": float(chi2_wet),
        "chi2_bio": float(chi2_bio),
        "chi2_red_bio": chi2_red_bio,
        "tau_h2o_wet": float(tau_wet),
        "tau_h2o_bio": float(tau_bio),
        "f_veg_est": float(f_veg_est),
        "delta_bic_vs_dry": float(delta_bic_vs_dry),
        "delta_bic_vs_wet": float(delta_bic_vre),
        "delta_bic_h2o": float(delta_bic_h2o),
        "t_b": float(t_b),
    }


# =============================================================================
# Model C: Permutation-Calibrated Multi-Filter Matched-Filter Detector
# =============================================================================
def _build_step_template() -> Tuple[np.ndarray, np.ndarray]:
    """Orthonormalized VRE+H2O and VRE-only templates in 10-element log-reflectance step space.

    Adjacent steps (index 0..9):
      0: 433->480   1: 480->559   2: 559->629   3: 629->699
      4: 699->749 (VRE sharp jump!)
      5: 749->828 (VRE NIR continuation)
      6: 828->899
      7: 899->947 (H2O 947 nm absorption drop!)
      8: 947->996 (H2O 947 nm recovery!)
      9: 996->1013
    """
    d_ln_wl = np.diff(np.log(WAVELENGTHS_NM))
    # Any power-law slope R ~ lambda^alpha produces d = alpha * d_ln_wl
    # Orthogonalize templates against d_ln_wl so ALL power-law slopes score exactly 0!
    slope_dir = d_ln_wl / np.linalg.norm(d_ln_wl)

    # VRE-only template: sharp jump at 699->749 (+1.0), slight dip/flat at 629->699 (-0.35), mild +0.25 at 749->828
    u_vre = np.array([0.0, 0.0, 0.0, -0.35, 1.0, 0.25, 0.0, 0.0, 0.0, 0.0], dtype=np.float64)
    u_vre = u_vre - np.dot(u_vre, slope_dir) * slope_dir
    u_vre /= np.linalg.norm(u_vre)

    # Joint VRE + H2O template: VRE jump + 947 nm H2O V-shaped dip (-0.85 into 947, +0.85 out of 947)
    u_joint = np.array([0.0, 0.0, 0.0, -0.30, 1.0, 0.20, 0.0, -0.85, 0.85, 0.0], dtype=np.float64)
    u_joint = u_joint - np.dot(u_joint, slope_dir) * slope_dir
    u_joint /= np.linalg.norm(u_joint)

    return u_vre, u_joint


U_VRE_STEP, U_JOINT_STEP = _build_step_template()


def score_model_c(
    R: np.ndarray,
    sigma_R: np.ndarray,
    n_perm: int = 2000,
    seed: int = 20261213,
) -> Dict[str, float]:
    """Model C: Non-parametric wavelength-step permutation matched-filter detector."""
    R = np.maximum(np.asarray(R, dtype=np.float64), 1e-4)
    s = np.asarray(sigma_R, dtype=np.float64)

    # Log-reflectance adjacent steps, normalized by propagated step uncertainty
    ln_r = np.log(R)
    d = np.diff(ln_r)
    sigma_ln = s / R
    sigma_d = np.sqrt(sigma_ln[:-1] ** 2 + sigma_ln[1:] ** 2)

    # Remove best-fit power-law slope from d so pure red/blue slopes yield 0 residual
    d_ln_wl = np.diff(np.log(WAVELENGTHS_NM))
    alpha_hat = np.dot(d, d_ln_wl) / np.dot(d_ln_wl, d_ln_wl)
    d_detrend = d - alpha_hat * d_ln_wl

    # SNR-weighted step vector (prevents pure noise from masquerading as high cosine similarity)
    d_snr = d_detrend / np.maximum(sigma_d, 1e-6)
    norm_snr = float(np.linalg.norm(d_snr))

    s_vre_obs = float(np.dot(U_VRE_STEP, d_snr))
    s_joint_obs = float(np.dot(U_JOINT_STEP, d_snr))

    # Wavelength-step permutation null: permute the 10 detrended SNR steps
    rng = np.random.default_rng(seed)
    # Vectorized permutation draws
    idx = np.argsort(rng.random((n_perm, d_snr.size)), axis=1)
    d_perm = d_snr[idx]
    null_vre = np.sum(d_perm * U_VRE_STEP, axis=1)
    null_joint = np.sum(d_perm * U_JOINT_STEP, axis=1)

    p_vre = float((1 + np.sum(null_vre >= s_vre_obs)) / (n_perm + 1))
    p_joint = float((1 + np.sum(null_joint >= s_joint_obs)) / (n_perm + 1))

    z_vre_perm = float((s_vre_obs - np.mean(null_vre)) / max(np.std(null_vre), 1e-9))
    z_joint_perm = float((s_joint_obs - np.mean(null_joint)) / max(np.std(null_joint), 1e-9))

    # Conservative Model C statistic: requires BOTH strong SNR-weighted projection AND permutation significance
    # Use min(s_vre_obs, s_joint_obs) gated by permutation z-score
    t_c = min(s_vre_obs, z_joint_perm)

    return {
        "s_vre_obs": s_vre_obs,
        "s_joint_obs": s_joint_obs,
        "p_vre_perm": p_vre,
        "p_joint_perm": p_joint,
        "z_vre_perm": z_vre_perm,
        "z_joint_perm": z_joint_perm,
        "norm_snr": norm_snr,
        "t_c": float(t_c),
    }


def score_all_models(
    R: np.ndarray,
    sigma_R: np.ndarray,
    n_perm: int = 2000,
    seed: int = 20261213,
) -> Dict[str, Dict[str, float]]:
    return {
        "model_a": score_model_a(R, sigma_R),
        "model_b": score_model_b(R, sigma_R),
        "model_c": score_model_c(R, sigma_R, n_perm=n_perm, seed=seed),
    }
