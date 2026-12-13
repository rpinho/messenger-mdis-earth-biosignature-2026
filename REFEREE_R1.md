# Blind Clean-Room Referee Report — Round 1 (`REFEREE_R1.md`)

- **Target Repository:** `rpinho/messenger-mdis-earth-biosignature-2026` (Lead #28)
- **Reviewed Commit:** `a2817352afd9e787054869ea3e6178aebe08185d`
- **Pre-Unblinding Freeze Commit:** `eb221aa329234d80418c0e58c98c80fdedb6d74f`
- **Verification Environment:** Clean-room Apple Silicon macOS environment (Python 3.9.6, pytest 8.4.2)
- **Review Date (UTC):** `2026-12-13`
- **VERDICT:** **`VERDICT: ACCEPT`**

---

## 1. Executive Summary

This lane executes a rigorous, strictly pre-registered, blind 11-filter vegetation red-edge (VRE) and atmospheric H₂O biosignature benchmark on **231 real NASA PDS MESSENGER MDIS WAC calibrated `I/F` frames** (`833.22 MB`, `MSGRMDS_2001/CDR`) spanning **21 complete planetary flyby stacks** (6 Earth, 6 Venus, 6 Mercury, 3 Moon). Every hard verification gate passed:

1. **Pre-registration integrity:** Commit `eb221aa` (`2026-12-13 16:28:35 -0500`) froze `FREEZE.md`, `ASSUMPTIONS.md`, `data/metadata/manifest.json`, `results/synthetic_controls.json`, all 6 `src/*.py` modules, and `tests/test_pipeline.py` prior to unblinding at `a281735` (`2026-12-13 16:37:38 -0500`). `git diff eb221aa..a281735` across `src/`, `tests/`, `FREEZE.md`, `ASSUMPTIONS.md`, `data/`, and `results/synthetic_controls.json` is empty (zero post-freeze code, threshold, or manifest modifications).
2. **Fresh-clone tests & bit-for-bit reproduction:** A clean clone from a git bundle in an isolated clean-room environment passed **`6/6` pytest** (`1.82 s`) and reproduced `results/real_targets.json` **bit-for-bit** (`exact_match == True`, excluding wall-clock `elapsed_s`) across all `21` stacks (`231` files) and all `3` calibration uncertainty floors (`1.0%`, `1.5%`, `2.5%`).
3. **Real NASA PDS provenance:** All `231/231` `.IMG` files matched `data/metadata/manifest.json` SHA-256 checksums and exact byte sizes (`833,220,608` bytes), with `0` PDS3 header issues (`SAMPLE_TYPE = IEEE_REAL`, `UNIT = "I over F"`, `TARGET_NAME` counts `EARTH=66, VENUS=66, MERCURY=66, MOON=33`). Live HTTP `HEAD` check against `planetarydata.jpl.nasa.gov` returned `HTTP/2 200` with matching `content-length: 4206592`.
4. **Scientific honesty & physical diagnosis:** Rather than moving goalposts after unblinding, the authors report the exact frozen outcome (`0/6` 2-of-3 consensus on Earth; `0/15` abiotic FP across Venus, Mercury, and Moon at all three calibration floors) and trace the frozen full-disk Earth misses to real Earth atmospheric H₂O physics (`820 nm` H₂O depression of Filter `L` at `828.4 nm` by `-12.44%` to `-16.98%`, and the `898.8 nm` Filter `J` wing inflating `chi2_red_bio` to `16.0–35.6` above the frozen `8.0` gate), while documenting the `> 19.6` ΔBIC raw Bayesian IUT separation (`T_B = +17.84..+34.66` on `4/4` full-disk Earth stacks vs `-4.80..-1.80` on `15/15` abiotic controls).

---

## 2. Detailed Verification Audit

### 2.1 Git History & Pre-Registration Check
- `eb221aa`: 13 files created (code, tests, `FREEZE.md`, `ASSUMPTIONS.md`, `manifest.json`, `pds_candidates.json`, `synthetic_controls.json`).
- `a281735`: 7 files added (`RESULTS.md`, `GRIEF.md`, `STATUS.md`, `README.md`, `LAUNCH_FACTS.md`, `results/real_targets.json`, `figures/fig1_messenger_vre.png`).
- `git diff --stat eb221aa..a281735 -- src/ tests/ FREEZE.md ASSUMPTIONS.md data/ results/synthetic_controls.json`: **0 files changed**.
- Working tree at review time: clean (`git status --short` empty).

### 2.2 Fresh-Clone `pytest` & Bit-for-Bit Rerun (Clean-Room Environment)
- Fresh clone created via `git bundle` into an isolated temporary directory with `data/raw` linked and all `231` files SHA-256 verified.
- `pytest -v`: **`6 passed in 1.82s`** (all 6 regression tests in `tests/test_pipeline.py`).
- `python src/run_unblinded.py`: Completed all 3 calibration-floor passes (`0.015`, `0.010`, `0.025`) and produced `results/real_targets.json` with **`BIT-FOR-BIT MATCH (excluding elapsed_s): True`** against the committed artifact.

### 2.3 Real NASA PDS Provenance & Header Audit
- `231 / 231` SHA-256 hashes matched `data/metadata/manifest.json`.
- `231 / 231` file byte lengths matched (`833,220,608` bytes = `833.22 MB`).
- `231 / 231` PDS3 attached headers confirmed `SAMPLE_TYPE = IEEE_REAL`, `UNIT = "I over F"`, and target counts `EARTH: 66`, `VENUS: 66`, `MERCURY: 66`, `MOON: 33`.
- Independent check of PDS3 `SATURATED_PIXEL_COUNT` on Earth stacks directly confirmed `GRIEF.md` Attack 2:
  - `2005_214_s01_31477993` (`512×512`): `F=37084`, `K=29680`, `I=5313`, `C=4804`, `D=1`, others `0` — confirming severe cloud saturation in the wideband `F` (433 nm) and `K` (1013 nm) filters that inflated `chi2_red_bio = 427.97` and altered the `629→699 nm` slope (`-6.78%`).
  - `2005_214_s00_31477633` (`1024×1024`): `C=7985` (~2.8% of the `281,647`-px core disk), `0` in all other 10 filters (including all VRE/H₂O bands).
  - `2005_214_s02`, `s03`, `s04`, `s05`: `0` saturated pixels across all 11 filters.

### 2.4 Independent Numeric Verification of Key Claims
- **Synthetic controls (`results/synthetic_controls.json`, `N = 5,006`):**
  - Physical abiotic planet nulls (`N = 2,500`): Model A `0`, Model B `1`, Model C `0`, Consensus 2-of-3 `0`, Consensus 3-of-3 `0`.
  - `wavelength_scrambled` (`N = 500`): Model A `46`, Model B `5`, Model C `0`, Consensus 2-of-3 `4`, Consensus 3-of-3 `0`.
  - Cloud-degradation curve (`SNR = 66.7`): `f_cloud = 0.50` gives `A = 53.7%`, `B = 85.4%`, `2-of-3 = 53.7%` (`NIR_ex = +5.05%`); `f_cloud = 0.60` gives `B = 62.2%` (`NIR_ex = +3.39%`). Matches `FREEZE.md` and `RESULTS.md`.
- **Real abiotic controls (`N = 15`):**
  - Venus (`0/6`), Mercury (`0/6`), Moon (`0/3`) -> **`0/15` (`0.00%`) FP** across Models A, B, C, and 2-of-3 at `sigma_cal = 1.0%`, `1.5%`, and `2.5%`.
  - Mercury (`+10.34%` to `+15.80%` NIR excess) and Moon (`+10.64%` to `+11.95%`) rejected with `T_B = -4.80 to -2.40` and `T_A = -1.12 to +0.02`; all 15 abiotic stacks span `T_B = -4.80 to -1.80`, `T_A = -1.12 to +0.71`, `T_C = -1.59 to +0.58`, `D_H2O = -0.021 to +0.025`.
- **Real Earth (`N = 6`) & H₂O Band Diagnosis:**
  - `4/4` full-disk Earth stacks (`s00, s01, s04, s05`): `698.8 → 748.7 nm` step `+16.64%, +17.73%, +12.98%, +12.49%`; `748.7 → 828.4 nm` (`820 nm` H₂O depression of Filter `L`) `-12.44%, -12.52%, -16.98%, -16.43%`; `947.0 nm` `D_H2O = +0.486, +0.416, +0.489, +0.488` (`z = +38.8σ..+51.9σ`); raw Bayesian IUT `T_B = +34.66, +28.19, +20.23, +17.84` (`19.64` ΔBIC above the highest abiotic stack `-1.80`).
  - `2/2` close-approach ocean/cloud partial frames (`s02, s03`): `698.8 → 748.7 nm` `-6.48%, -5.37%`; `748.7 → 828.4 nm` `-13.93%, -14.30%`; `D_H2O = +0.425, +0.424`; `f_veg = 0.000`; `T_B = -2.40`; `chi2_red_bio = 1.59, 0.97`.

---

## 3. Non-Blocking Minor Notes (Advisory Only)

None of the following affect any numerical result, pre-registration gate, or scientific conclusion; they are recorded for completeness if a future v2 polish is ever cut:

1. **`src/controls.py:29` stale comment:** Comment reads `verified to achieve 0/3000 = 0.00% empirical FPR on all 6 abiotic null families`, whereas `FREEZE.md:56-62`, `RESULTS.md:11-19`, and `results/synthetic_controls.json` accurately report `0/2,500` 2-of-3 FPR on the 5 physical abiotic families (`1/2,500` Model B) and `4/500` (`0.80%`) 2-of-3 FPR on the `wavelength_scrambled` stress null (`0/500` Model C / 3-of-3). All prose and tables report the exact numbers truthfully.
2. **`GRIEF.md:21` precision note on `s00`:** `GRIEF.md:21` refers to `2005_214_s00_31477633` as "unsaturated". PDS3 header inspection shows `s00` is unsaturated (`0` saturated pixels) in 10 of 11 filters including every VRE/H₂O band, with `7,985` saturated pixels (~2.8% of disk) in blue Filter `C` (`479.9 nm`) only. (`s04` and `s05` have `0` saturated pixels in all 11 filters.)
3. **`src/models.py:208` comment mismatch:** Comment mentions `Ridge regularization (tiny 1e-6)` while `src/models.py:209` runs standard `np.linalg.lstsq(Aw, yw, rcond=None)` without a ridge term. The 6- and 7-column design matrices are well-conditioned, so this is harmless.

---

## 4. Final Verdict

**`VERDICT: ACCEPT`**

All pre-registration, provenance, unit-test, bit-for-bit reproducibility, abiotic false-positive (`0/15`), and physical diagnostic checks pass without exception.
