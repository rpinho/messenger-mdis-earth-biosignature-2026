# Pre-Registration & Blind Analysis Freeze (`FREEZE.md`)

**Freeze Timestamp (UTC):** 2026-12-13T21:28:00Z  
**Blinding Status:** **100% BLIND** — Zero real NASA PDS pixel arrays or target reflectance spectra have been read or scored prior to this commit. Only PDS3 attached observation metadata (target name, filter wavelength, sequence name, dimensions) were inspected to select complete 11-filter stacks and compute SHA-256 checksums.

---

## 1. Research Question
Does a blind 11-filter vegetation red-edge (VRE) & reflectance biosignature pipeline on real NASA PDS **MESSENGER MDIS WAC** (`MSGRMDS_2001/CDR`, `MESS-E/V/H-MDIS-4-CDR-CALDATA-V1.0`) calibrated `I/F` frames cleanly detect Earth's vegetation red-edge (`698.8 → 748.7 → 828.4 nm`) + atmospheric H₂O (`947.0 nm`) while returning `0%` false positives on real MESSENGER **Venus** (`2007` flyby), **Mercury** (`2008` flyby 1), and **Moon** (`2005` cal) abiotic control frames — and what is the exact planted-NIR-excess, SNR, and cloud-fraction detection threshold?

---

## 2. Frozen Dataset Manifest (`data/metadata/manifest.json`)
- **Source:** NASA PDS Imaging Node (`https://planetarydata.jpl.nasa.gov/img/data/messenger/MSGRMDS_2001/CDR/`)
- **Total Files:** `231` real calibrated `CW*_IF_5.IMG` files (`833.2 MB`), all verified with exact SHA-256 checksums in `data/metadata/manifest.json`.
- **11 Official Narrowband Filters (sorted by $\lambda_c$):**
  `433.2 (F), 479.9 (C), 558.9 (D), 628.8 (E), 698.8 (A), 748.7 (G), 828.4 (L), 898.8 (J), 947.0 (H), 996.2 (I), 1012.6 (K)` nm.
  *(Note per `ASSUMPTIONS.md` A1: MDIS WAC has no 760 nm O₂-A filter; `G` is at `748.7 nm` [BW 5.1 nm], while `H` at `947.0 nm` [BW 6.2 nm] directly samples Earth's 940 nm H₂O vapor band.)*
- **Selected Complete 11-Filter Stacks (`N = 21`):**
  - **EARTH (`2005_214`, 2005 Earth Flyby):** `6` stacks (`phase = 51.1°–110.8°`, `66` files)
  - **VENUS (`2007_156`, 2007 Venus Flyby 2):** `6` stacks (`phase = 28.0°–101.4°`, `66` files)
  - **MERCURY (`2008_014`, 2008 Mercury Flyby 1):** `6` stacks (`phase = 57.5°–121.9°`, `66` files)
  - **MOON (`2005_212`, 2005 Radiometric Cal, extra airless abiotic control):** `3` stacks (`33` files)

---

## 3. Frozen Photometry & Uncertainty Model (`src/pds_io.py`)
- Big-endian `>f4` IEEE_REAL read starting at `(^IMAGE - 1) * RECORD_BYTES`; ISIS3 special pixels (`~isfinite | val < -0.05 | val > 5.0`) masked to `NaN`.
- **Disk-in-space regime (`sky_fraction >= 0.15`):** Translation-invariant sky-subtracted flux integral over 10-px dilated disk mask, mean-normalized across the 11 filters to $R(\lambda)$.
- **Full-frame regime (`sky_fraction < 0.15`):** Mean valid positive `I/F` (`0 < I/F < 2.0`), mean-normalized across the 11 filters.
- **Primary radiometric calibration uncertainty floor:** $\sigma_{\text{cal}} = 0.015$ (`1.5%`, $\text{SNR} \approx 66.7$) added in quadrature with propagated sky/pixel error. Sensitivity checks pre-registered at $\sigma_{\text{cal}} = 0.010$ and $0.025$.

---

## 4. Three Independent Frozen Biosignature Models (`src/models.py`)
1. **Model A (Continuum-Removed VRE Slope-Jump + VREI + 947 nm H₂O IUT):**
   - $\text{VREI} = (R_{\text{NIR}} - R_{699})/(R_{\text{NIR}} + R_{699})$, $R_{\text{NIR}} = \tfrac{1}{2}(R_{749} + R_{828})$
   - $\Delta S_{\text{VRE}} = S_{699\to789} - S_{629\to699}$ (rejects smooth red silicate & hematite slopes)
   - $D_{\text{H2O}} = 1 - R_{947}/C_{899\text{--}996}(947)$
   - Statistic: $T_A = \min(z_{\text{VREI}}, z_{\Delta S}, z_{\text{H2O}})$. **Frozen threshold:** $T_A > 2.5$.
2. **Model B (Bayesian Flexible-Continuum Spectral-Mixing IUT):**
   - Compares $\mathcal{H}_1$ (6-basis smooth abiotic continuum + non-negative VRE + $\exp(-\tau_{\text{H2O}} \kappa_{\text{H2O}})$) against $\mathcal{H}_{0,\text{dry}}$, $\mathcal{H}_{0,\text{wet}}$ (abiotic + H₂O, zero VRE), and $\mathcal{H}_{0,\text{dry,veg}}$ (abiotic + VRE, zero H₂O).
   - Statistic: $T_B = \min(\Delta\text{BIC}_{\text{vs dry}}, \Delta\text{BIC}_{\text{VRE}}, \Delta\text{BIC}_{\text{H2O}})$.
   - **Frozen thresholds:** $T_B > 6.0$ AND $\chi^2_{\text{red,bio}} < 8.0$.
3. **Model C (Non-Parametric 10-Step Wavelength-Permutation Matched Filter):**
   - Power-law-detrended SNR-weighted adjacent log-reflectance steps projected onto orthonormalized VRE and VRE+H₂O templates, calibrated via `2,000` wavelength-step permutations.
   - Statistic: $T_C = \min(s_{\text{VRE,obs}}, z_{\text{joint,perm}})$.
   - **Frozen thresholds:** $T_C > 2.8$ AND $p_{\text{joint,perm}} < 0.02$.
4. **Primary Pre-Registered Decision Rule:** **Consensus 2-of-3** (`>= 2` of Models A, B, C triggered). All 3 individual model scores and VRE-only vs H₂O-only diagnostics are reported transparently.

---

## 5. Pre-Unblinding Synthetic Control Verification (`results/synthetic_controls.json`, `N = 5,006` trials)
Executed on M4 (`seed = 20261213`) BEFORE touching real data:
- **Physical Abiotic Planet Nulls (`N = 2,500`, 500 each of Mercury silicate, Venus cloud, Mars hematite, Wet Abiotic Earth [ocean+cloud+H₂O, zero VRE], Random Abiotic Mix):**
  - **Model A FPR:** `0 / 2,500` (`0.00%`)
  - **Model B FPR:** `1 / 2,500` (`0.04%`, 1 marginal wet abiotic Earth at $T_B = 6.56$)
  - **Model C FPR:** `0 / 2,500` (`0.00%`)
  - **Consensus 2-of-3 FPR:** `0 / 2,500` (`0.00%`)
  - **Consensus 3-of-3 FPR:** `0 / 2,500` (`0.00%`)
- **Wavelength-Scrambled Stress Null (`N = 500`):**
  - Model A: `46/500`, Model B: `5/500`, Model C: `0/500` (`0.00%`), Consensus 2-of-3: `4/500` (`0.80%`), Consensus 3-of-3: `0/500` (`0.00%`).
- **Planted-NIR-Excess & Cloud-Fraction Thresholds (`N = 2,006` injections, `SNR = 66.7`):**
  - **Consensus 2-of-3:** `50%` recovery at `f_cloud ≈ 51%` (`f_veg_vis ≈ 10.8%`, `NIR_excess ≈ +5.0%`); `90%+` recovery at `f_cloud <= 36%` (`f_veg_vis >= 14.1%`, `NIR_excess >= +7.6%`).
  - **Model B alone:** `62%` recovery at `f_cloud = 60%` (`NIR_excess = +3.4%`), `85%` at `f_cloud = 50%` (`+5.1%`), `98%` at `f_cloud = 40%` (`+6.8%`).
  - **Model C limitation recorded before unblinding:** Permuting 10 steps caps $z_{\text{joint,perm}}$ near `2.6–2.8`, limiting Model C power (`<= 22%` at $T_C > 2.8$) despite `0.00%` FPR across all `3,000` nulls.

---

## 6. Unblinding Plan
After committing this `FREEZE.md`, code, `pytest` suite, `manifest.json`, and `synthetic_controls.json` to git:
1. Run `src/run_unblinded.py` on M4 against all `21` real NASA PDS stacks.
2. Record exact numbers in `RESULTS.md`, attack our own result in `GRIEF.md`, verify fresh-clone reproducibility, and summarize in `STATUS.md`, `README.md`, and `LAUNCH_FACTS.md`.
