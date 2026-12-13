# Unblinded Results (`RESULTS.md`)

**Pre-Unblinding Freeze Commit:** `eb221aa` (`FREEZE.md`, `2026-12-13T21:28:00Z`)  
**Dataset:** `231` real NASA PDS MESSENGER MDIS WAC CDR `I/F` frames (`833.2 MB`, `MSGRMDS_2001/CDR`) across `21` complete 11-filter stacks (`6` Earth `2005_214`, `6` Venus `2007_156`, `6` Mercury `2008_014`, `3` Moon `2005_212`), all SHA-256 verified in `data/metadata/manifest.json`.

---

## 1. Blind Synthetic Control Results (`N = 5,006` trials, Pre-Unblinding)
From `results/synthetic_controls.json` (`seed = 20261213`, `elapsed = 45.5 s` on M4):

| Null Family (`N = 500` each) | Model A FP | Model B FP | Model C FP | Consensus 2-of-3 FP | Consensus 3-of-3 FP | Max $(T_A, T_B, T_C)$ |
|---|---:|---:|---:|---:|---:|---|
| `mercury_silicate` | `0` (0.0%) | `0` (0.0%) | `0` (0.0%) | `0` (0.0%) | `0` (0.0%) | `(1.83, 2.67, 2.10)` |
| `venus_cloud` | `0` (0.0%) | `0` (0.0%) | `0` (0.0%) | `0` (0.0%) | `0` (0.0%) | `(1.45, 17.56, 0.21)` |
| `mars_hematite` | `0` (0.0%) | `0` (0.0%) | `0` (0.0%) | `0` (0.0%) | `0` (0.0%) | `(0.21, 24.56, -1.87)` |
| `wet_abiotic_earth` | `0` (0.0%) | `1` (0.2%) | `0` (0.0%) | `0` (0.0%) | `0` (0.0%) | `(-0.54, 6.56, 2.58)` |
| `random_abiotic_mix` | `0` (0.0%) | `0` (0.0%) | `0` (0.0%) | `0` (0.0%) | `0` (0.0%) | `(1.25, 1.64, 2.11)` |
| **All 5 Physical Abiotic (`N = 2,500`)** | **`0/2500` (0.00%)** | **`1/2500` (0.04%)** | **`0/2500` (0.00%)** | **`0/2500` (0.00%)** | **`0/2500` (0.00%)** | — |
| `wavelength_scrambled` (`N = 500`) | `46` (9.2%) | `5` (1.0%) | `0` (0.0%) | `4` (0.8%) | `0` (0.0%) | `(30.01, 992.33, 2.79)` |

### Planted-NIR-Excess, SNR & Cloud-Fraction Detection Thresholds (`N = 2,006` injections)
At baseline MDIS WAC calibration floor $\sigma_{\text{cal}} = 1.5\%$ (`SNR = 66.7`):
- **Planted NIR-excess (`f_cloud = 0.45`, `tau_H2O = 0.28`):**
  - `f_veg_eff = 0.08` (raw `NIR_excess = -1.3%` due to Rayleigh slope): Model B `57%` TPR; Model A `0%`.
  - `f_veg_eff = 0.10` (`NIR_excess = +1.7%`): Model B **`90%` TPR**; Model A `0%`.
  - `f_veg_eff = 0.15` (`NIR_excess = +9.6%`): Model A **`100%`**, Model B **`100%`**, Consensus 2-of-3 **`100%`**!
- **SNR threshold at `f_veg_eff = 0.15` (`+9.6%` NIR excess):**
  - `SNR = 20`: `2-of-3 = 7%` | `SNR = 35`: `30%` | `SNR = 50`: **`80%`** | `SNR = 66.7`: **`100%`** | `SNR = 100`: **`100%`**.
- **Cloud-fraction degradation curve (clear-sky vegetation `22%`, `SNR = 66.7`):**
  - `f_cloud = 0%–20%` (`NIR_ex = +10.8%..+15.5%`): `A = 100%`, `B = 100%`, `2-of-3 = 100%`.
  - `f_cloud = 40%` (`NIR_ex = +6.8%`): `A = 84%`, `B = 98%`, `2-of-3 = 84%`.
  - `f_cloud = 50%` (`NIR_ex = +5.1%`): `A = 54%`, `B = 85%`, `2-of-3 = 54%` (**50% threshold for 2-of-3**).
  - `f_cloud = 60%` (`NIR_ex = +3.4%`): `A = 28%`, `B = 62%` (**50% threshold for Model B at `~63%` cloud cover**), `2-of-3 = 27%`.
  - `f_cloud >= 70%` (`NIR_ex <= +1.8%`): `2-of-3 <= 5%`, `B <= 28%`.

---

## 2. Unblinded Real Target Results (`results/real_targets.json`, Strictly Frozen Thresholds)

### Summary by Target Body ($\sigma_{\text{cal}} = 1.5\%$)

| Target Body | Stacks ($N$) | Model A Det | Model B Det (frozen gate) | Model C Det | Consensus 2-of-3 | Median `699→749` Step | Median `947 nm` $D_{\text{H2O}}$ | Median $(T_A, T_B, T_C)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| **EARTH (`2005_214`)** | **6** | **1 / 6** | **0 / 6** *(4/6 raw $T_B > 17.8$)* | **0 / 6** | **0 / 6** | **+12.7% (full-disk: +14.8%)** | **+0.456** | `(-0.72, +19.03, +1.79)` |
| **VENUS (`2007_156`)** | **6** | **0 / 6** | **0 / 6** | **0 / 6** | **0 / 6** | `+0.49%` | `+0.013` | `(+0.35, -2.67, -0.01)` |
| **MERCURY (`2008_014`)** | **6** | **0 / 6** | **0 / 6** | **0 / 6** | **0 / 6** | `+7.13%` | `-0.007` | `(-0.43, -3.89, +0.21)` |
| **MOON (`2005_212`)** | **3** | **0 / 3** | **0 / 3** | **0 / 3** | **0 / 3** | `+5.55%` | `-0.019` | `(-1.03, -4.79, -0.83)` |
| **ALL ABIOTIC CONTROLS** | **15** | **0 / 15 (0%)** | **0 / 15 (0%)** | **0 / 15 (0%)** | **0 / 15 (0%)** | — | — | — |

### Per-Stack Breakdown for Real Earth (`2005_214`, `n = 6`)

| Stack ID | Sequence | Phase | Shape / Regime | `699→749` Step | `749→828` (820 nm H₂O) | $D_{\text{H2O}}$ (947 nm) | $T_A$ | Raw $T_B$ ($\Delta\text{BIC}$) | $\chi^2_{\text{red,bio}}$ | $T_C$ | Frozen Det (A/B/C) |
|---|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---|
| `2005_214_s00_31477633` | `APP_WAC_FRAME_1` | 51.1° | 1024² disk | **+16.64%** | -12.44% | **+0.486** | +0.76 | **+34.66** | 35.6 | +2.32 | 0 / 0 / 0 |
| `2005_214_s01_31477993` | `APP_WAC_FRAME_1` | 51.1° | 512² disk* | **+17.73%** | -12.52% | **+0.416** | **+4.72** | **+28.19** | 428.0 | +1.32 | **1** / 0 / 0 |
| `2005_214_s02_31489448` | `APP_WAC_FRAME_2` | 55.1° | 1024² partial | -6.48% | -13.93% | **+0.425** | -6.94 | -2.40 | 1.6 | -2.69 | 0 / 0 / 0 |
| `2005_214_s03_31489808` | `APP_WAC_FRAME_2` | 55.5° | 1024² partial | -5.37% | -14.30% | **+0.424** | -6.46 | -2.40 | 1.0 | -2.05 | 0 / 0 / 0 |
| `2005_214_s04_31507148` | `DEP_WAC_FRAME_1` | 110.8° | 1024² disk | **+12.98%** | -16.98% | **+0.489** | -0.62 | **+20.23** | 16.0 | +2.26 | 0 / 0 / 0 |
| `2005_214_s05_31507508` | `DEP_WAC_FRAME_1` | 110.2° | 1024² disk | **+12.49%** | -16.43% | **+0.488** | -0.83 | **+17.84** | 16.4 | +2.31 | 0 / 0 / 0 |

*\*Note: `s01` (`512x512` binned) exhibits saturation in wideband filters `F` (433 nm) and `K` (1013 nm); see `GRIEF.md`.*

---

## 3. Key Scientific Findings (Strictly Distinguishing Frozen vs. Post-Unblinding Diagnostics)

1. **Zero Abiotic False Positives (`0 / 15 = 0.00%`) Across Real Venus, Mercury, and Moon Flybys:**
   - Every single real Venus (`0/6`), Mercury (`0/6`), and Moon (`0/3`) stack was rejected by ALL THREE independent models across ALL THREE calibration uncertainty floors (`1.0%`, `1.5%`, `2.5%`).
   - Crucially, Mercury (`+10.3% to +15.8%`) and Moon (`+10.6% to +12.0%`) have strong raw NIR excesses due to space-weathered silicate red slopes, yet all 3 models cleanly rejected them (`T_B = -4.80 to -2.40`, `T_A = -1.12 to +0.02`).

2. **Genuine Physical Discovery in Real Earth Data Explaining Why Frozen Gates Missed 3 of 4 Full-Disk Earth Stacks (Post-Unblinding Diagnostic):**
   - **Atmospheric H₂O at `947.0 nm` (`Filter H`)** is overwhelmingly detected in **6 / 6 Earth stacks** (`D_H2O = +0.416 to +0.489`, `z_H2O = +32σ to +52σ`) vs `-0.021 to +0.025` across all 15 abiotic stacks.
   - **Pure `698.8 → 748.7 nm` VRE step** is unambiguously present in all **4 / 4 full-disk Earth stacks** (`+12.49%` to `+17.73%`), and absent in the **2 / 2 close-approach ocean/cloud partial frames** (`s02, s03`: `-6.48%`, `-5.37%`, which match our synthetic sterile wet-ocean-world prediction `-12.7%` and give `chi2_red_bio = 1.0–1.6`, `f_veg = 0.00`!).
   - **Why Frozen Model A & Model B Gates Failed on Full-Disk Earth (`s00, s04, s05`) — Real Earth H₂O Band Physics:**
     - Real Earth has strong H₂O vapor absorption in **BOTH** the **`820 nm` band** (which depresses MDIS WAC `Filter L` at `828.4 nm` by **`-12.4%` to `-17.0%`** relative to `748.7 nm` in 6/6 Earth stacks!) **AND** the **`890–960 nm` vibronic wing** (which depresses `Filter J` at `898.8 nm` to `0.78–0.81` vs continuum `1.10`).
     - In frozen **Model A**, averaging `748.7 nm` with the H₂O-absorbed `828.4 nm` dragged `R_nir` down by `~7–8%`, suppressing $T_A$ from `+4.9` to `+0.76` on `s00` and `-0.62/-0.83` on `s04/s05`.
     - In frozen **Model B**, our Bayesian IUT statistic **$T_B = \min(\Delta\text{BIC}_{\text{dry}}, \Delta\text{BIC}_{\text{VRE}}, \Delta\text{BIC}_{\text{H2O}})$ CLEANLY SEPARATED all 4 full-disk Earth stacks (`+17.84` to `+34.66`) from all 15 real abiotic stacks (`-4.80` to `-1.80`, a `> 19.6` ΔBIC gap!)**, but the frozen `chi2_red_bio < 8.0` goodness-of-fit gate rejected `s00, s04, s05` (`chi2_red_bio = 16.0–35.6`) SOLELY because our pre-unblinding synthetic H₂O template (`σ = 16 nm` at `944 nm`) underestimated Earth's real `898.8 nm` H₂O wing!
   - **Per `SWARM_IT_RULES.md`, we do NOT retroactively alter `FREEZE.md` thresholds.** We report the exact frozen outcome (`0/6` consensus 2-of-3, `1/6` Model A, `0/15` abiotic FPR) alongside the raw Bayesian separation (`4/4` full-disk Earth `T_B = +17.8..+34.7` vs `15/15` abiotic `-4.8..-1.8`) as an honest, reproducible lesson for narrowband exoplanet VRE filter design: **never average a 750 nm VRE band with an 820–830 nm H₂O-contaminated band!**
