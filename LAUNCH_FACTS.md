# Launch Facts (`LAUNCH_FACTS.md`)

- **Lane:** `alien_messenger_mdis_earth` (Lead #28)
- **Date (UTC):** `2026-12-13`
- **Data Source:** Public NASA PDS Imaging Node `MSGRMDS_2001/CDR` (`MESS-E/V/H-MDIS-4-CDR-CALDATA-V1.0`), `231` calibrated `I/F` `.IMG` files (`833.2 MB`), SHA-256 verified in `data/metadata/manifest.json`.
- **Target Stacks (`N = 21`):** `6` Earth (`2005_214`, phase `51°–111°`), `6` Venus (`2007_156`, phase `28°–101°`), `6` Mercury (`2008_014`, phase `58°–122°`), `3` Moon (`2005_212`).
- **Pre-Unblinding Freeze Commit:** `eb221aa` (`FREEZE.md`).
- **Blind Synthetic Controls (`N = 5,006`):** `0 / 2,500` (`0.00%`) physical abiotic 2-of-3 FPR; `50%` cloud-degradation threshold at `~51%` cloud cover (`+5.0%` NIR excess, `SNR = 66.7`); `100%` recovery at `f_veg >= 0.15` (`+9.6%` NIR excess, `SNR >= 66.7`).
- **Unblinded Real Abiotic Controls:** **`0 / 15` (`0.00%`) FPR** (Venus `0/6`, Mercury `0/6`, Moon `0/3`) across all 3 models and all 3 calibration floors (`1.0%`, `1.5%`, `2.5%`).
- **Unblinded Real Earth (`n = 6`):**
  - Strictly frozen gates: `Model A = 1/6` (`s01`, saturated 512×512), `Model B = 0/6` (gated by `chi2_red < 8.0`), `Model C = 0/6`, `2-of-3 = 0/6`.
  - Raw Bayesian IUT separation (post-unblinding diagnostic): `4/4` full-disk Earth stacks show `T_B = +17.84 to +34.66` and `698.8 → 748.7 nm` VRE step `+12.49% to +17.73%` with `947 nm` H₂O band depth `+0.416 to +0.489`, vs `15/15` abiotic stacks at `T_B = -4.80 to -1.80` and `2/2` close-approach ocean/cloud Earth stacks at `T_B = -2.40` (`f_veg = 0.00`).
  - Root cause of frozen miss: real Earth's `820 nm` H₂O band depresses `Filter L` (`828.4 nm`) by `-12.4%` to `-17.0%`, and the `898.8 nm` H₂O wing inflates `chi2_red_bio` to `16–36`.
- **Tests:** `6 / 6` pytest passing (`tests/test_pipeline.py`).
- **Figure:** `figures/fig1_messenger_vre.png`.
- **GitHub:** `https://github.com/rpinho/messenger-mdis-earth-biosignature-2026`
- **Zenodo DOI:** `10.5281/zenodo.25167507` (Concept DOI: `10.5281/zenodo.25167506`)
- **Status:** **`VERDICT: ACCEPT`** (Round 1 blind `CLEAN_ROOM` referee, audited commit `a281735`); honest negative-for-frozen-gate / strong-physical-diagnostic result with zero goalpost-moving.
