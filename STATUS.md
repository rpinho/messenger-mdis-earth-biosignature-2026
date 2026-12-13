# Lane Status (`STATUS.md`)

- **Lane:** `alien_messenger_mdis_earth` (Lead #28 — Blind 11-Filter VRE & Reflectance Biosignature Pipeline on Real NASA PDS MESSENGER MDIS WAC Flybys)
- **Last Updated (UTC):** `2026-12-13T21:40:00Z`
- **State:** **VERDICT: ACCEPT (Blind Clean-Room Referee Round 1)**
- **Pre-Unblinding Freeze Commit:** `eb221aa` (`FREEZE.md`, `ASSUMPTIONS.md`, `data/metadata/manifest.json`, `results/synthetic_controls.json`, `6/6` pytest)
- **Compute Environment:** Apple Silicon macOS (Python 3.9.6)

## Exact Headline Numbers
- **Real NASA PDS Dataset:** `231` calibrated `CW*_IF_5.IMG` files (`833.2 MB`, `MSGRMDS_2001/CDR`, SHA-256 verified) across `21` complete 11-filter stacks: `6` Earth (`2005_214`), `6` Venus (`2007_156`), `6` Mercury (`2008_014`), `3` Moon (`2005_212`).
- **Blind Synthetic Controls (`N = 5,006` trials: `3,000` nulls + `2,006` planted):**
  - Physical abiotic planet FPR (`N = 2,500`, 5 families including wet abiotic Earth): **Model A `0/2500` (0.00%)**, **Model B `1/2500` (0.04%)**, **Model C `0/2500` (0.00%)**, **Consensus 2-of-3 `0/2500` (0.00%)**.
  - Wavelength-scrambled FPR (`N = 500`): Model A `46/500`, Model B `5/500`, Model C `0/500` (0.00%), 2-of-3 `4/500` (0.80%), 3-of-3 `0/500` (0.00%).
  - Planted-NIR-excess & cloud-fraction threshold (`SNR = 66.7` / `1.5%` cal floor): 2-of-3 reaches `50%` TPR at `f_cloud ≈ 51%` (`+5.0%` NIR excess) and `100%` at `f_veg >= 0.15` (`+9.6%` NIR excess); Model B reaches `62%` at `f_cloud = 60%` (`+3.4%`) and `90%` at `f_veg = 0.10` (`+1.7%`).
- **Real Target Unblinded Outcomes (`sigma_cal = 1.5%`, strictly frozen `FREEZE.md` rules):**
  - **Abiotic Controls (`0%` FPR across ALL 15 stacks & ALL 3 calibration floors `1.0%, 1.5%, 2.5%`):** Venus `0/6`, Mercury `0/6`, Moon `0/3` across Models A, B, C, and 2-of-3.
  - **Earth (`n = 6`):** Strictly frozen gates yielded `Model A = 1/6` (`s01`, `T_A = +4.72`, flagged for 512×512 saturation in `GRIEF.md`), `Model B = 0/6` (gated by `chi2_red_bio < 8.0`), `Model C = 0/6`, `Consensus 2-of-3 = 0/6`.
  - **Crucial Physical Discovery (Post-Unblinding Diagnostic):** All `4/4` full-disk Earth stacks (`s00, s01, s04, s05`) exhibit a strong `698.8 → 748.7 nm` VRE step (`+12.49%` to `+17.73%`), strong `947.0 nm` H₂O absorption (`D_H2O = +0.416 to +0.489`), AND massive raw Bayesian IUT evidence **`T_B = +17.84` to `+34.66`** (vs **`-4.80` to `-1.80`** across all 15 Venus/Mercury/Moon stacks — a `> 19.6` ΔBIC gap!), while the `2/2` close-approach ocean/cloud Earth stacks (`s02, s03`) give `f_veg = 0.00`, `T_B = -2.40`. Frozen Model A and Model B's `chi2_red` gate missed `s00, s04, s05` because real Earth's **`820 nm` (`828.4 nm` Filter L, `-12.4%` to `-17.0%`)** and **`898.8 nm` (`Filter J`)** H₂O vapor wings were stronger than our pre-unblinding synthetic H₂O template.
- **Unit Tests:** `6/6` pytest passing (`100%`).
