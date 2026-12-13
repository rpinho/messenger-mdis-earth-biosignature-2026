# Adversarial Self-Critique (`GRIEF.md`)

Following `SWARM_IT_RULES.md` Rule #6 ("Grief your own result: attack your own result as the harshest referee would; fix or disclose everything that breaks"), here are the five sharpest referee attacks against our pipeline and results.

---

## Attack 1: "Your frozen 2-of-3 consensus detected `0 / 6` real Earth stacks! Doesn't that mean your blind pipeline FAILED to detect life on Earth?"
- **Verdict: TRUE under the strictly frozen `FREEZE.md` gates (`0/6` 2-of-3 consensus; `1/6` Model A; `0/6` Model B gated; `0/6` Model C).** We disclose this upfront and refuse to move goalposts post-unblinding.
- **Exact Physical Diagnosis (why it happened, and why it is scientifically valuable):**
  1. **Model A (`1/6`):** Our frozen formula defined $R_{\text{NIR}} = \tfrac{1}{2}(R_{748.7} + R_{828.4})$, assuming `828.4 nm` sits on a clean NIR vegetation plateau. In real NASA PDS Earth frames, `Filter L` (`828.4 nm`, BW `5.2 nm`) sits directly inside Earth's **`820 nm` atmospheric H₂O band**, dropping by `-12.4%` to `-17.0%` relative to `748.7 nm` in all 6 Earth stacks! That single unmodeled H₂O band erased half the VRE step in `s00, s04, s05`.
  2. **Model B (`0/6` gated, despite `4/4` full-disk Earth having raw $T_B = +17.84$ to $+34.66$ vs all 15 abiotic stacks $-4.80$ to $-1.80$):** Our frozen `chi2_red_bio < 8.0` adequacy gate (added to reject `wavelength_scrambled` nulls) rejected real Earth (`chi2_red_bio = 16.0–35.6` on `s00, s04, s05`) because real Earth's `890–960 nm` H₂O band absorbs `~25%` at `898.8 nm` (`Filter J`), whereas our synthetic `16 nm` Gaussian H₂O template had almost zero opacity at `898.8 nm`.
  3. **Model C (`0/6`):** As already identified *before* unblinding in `FREEZE.md` §5, permuting only 10 wavelength steps imposes a Cauchy-Schwarz ceiling near `~2.6–2.8`, capping real Earth `s00, s04, s05` at `T_C = 2.26–2.32` (vs `-1.59..+0.58` for all 15 abiotic stacks) just below the frozen `2.8` threshold.
- **Takeaway for Exoplanet Biosignature Missions:** A blind pipeline calibrated solely on idealized synthetic spectra fails when narrowband NIR filters (`828 nm`, `899 nm`) overlap real planetary H₂O wings. Future VRE instruments must anchor the post-VRE continuum strictly at `745–755 nm` (outside both O₂-A at `760 nm` and H₂O at `820 nm`) and model realistic HITRAN-width H₂O absorption wings.

---

## Attack 2: "The ONE Earth stack that passed frozen Model A (`2005_214_s01_31477993`) is a `512×512` binned stack with severe saturation at `433 nm` and `1013 nm`!"
- **Verdict: VALID AND CRITICAL DISCLOSURE.**
- Look at `s01`'s spectrum: `R(433) = 0.489`, `R(1013) = 0.406`, `chi2_red_bio = 428.0` — the two widest-bandwidth filters (`F`: 18.1 nm, `K`: 33.3 nm) saturated on bright Earth clouds in 2×2 binned mode, masking saturated cloud pixels to `NaN` and depressing those two endpoints.
- Although the `699 → 749 nm` VRE step in `s01` (`+17.73%`) closely agrees with the unsaturated `1024×1024` companion stack `s00` taken 6 minutes earlier (`+16.64%`), `s01` should **NOT** be cited as a clean uncorrupted detection because its `629 → 699 nm` slope (`-6.78%` vs `+5.18%` in `s00`) was altered by partial saturation/edge-clipping (`edge_contact = True`), which artificially boosted `z_ds` in Model A!
- **The cleanest, unsaturated full-disk Earth stack is `2005_214_s00_31477633` (`1024×1024`, `edge_contact = False`)**, which shows `+16.64%` (`699→749 nm`), `D_H2O = +0.486`, and `T_B = +34.66` (Bayesian IUT).

---

## Attack 3: "Two of your six Earth stacks (`s02`, `s03`) showed `-13%` NIR excess and `f_veg = 0.00`! Doesn't that show Earth's VRE isn't globally persistent?"
- **Verdict: TRUE — and physically expected!**
- `2005_214_s02` and `s03` (`05214_APP_WAC_FRAME_2`, `core_px ≈ 808,000`, `edge_contact = True`) are close-approach partial frames viewing open ocean and clouds with negligible continental vegetation.
- Remarkably, our blind pipeline fit `s02` and `s03` with `chi2_red_bio = 1.6` and `1.0`, `f_veg = 0.00`, `dBIC_vre = -2.40`, and `dBIC_h2o = +502.5` — confirming in **real NASA spacecraft data** that an ocean+cloud hemisphere of Earth behaves spectrally identically to our synthetic `wet_abiotic_earth` null (`NIR_ex = -12.7%` predicted vs `-13.0% / -12.1%` observed!).

---

## Attack 4: "How sensitive are your results to the assumed `1.5%` radiometric calibration floor?"
- **Checked explicitly in `results/real_targets.json` at `1.0%`, `1.5%`, and `2.5%`:**
  - **Abiotic FPR (`Venus`, `Mercury`, `Moon`):** **`0 / 15` (`0.00%`) at ALL THREE calibration floors (`1.0%`, `1.5%`, `2.5%`)** across ALL THREE models!
  - **Earth raw Bayesian IUT $T_B$:** Median $T_B$ across all 6 Earth stacks (including the 2 ocean stacks) scales from **`+45.82`** at `1.0%` → **`+19.03`** at `1.5%` → **`+5.32`** at `2.5%`. At `2.5%` calibration uncertainty (`SNR = 40`), disk-integrated VRE becomes marginal — quantitatively matching our blind SNR degradation grid (`SNR = 35` gives `30%` TPR at `f_veg = 0.15`).

---

## Attack 5: "Does MDIS WAC actually measure O₂-A at 760 nm?"
- **Verdict: NO.** As documented in `ASSUMPTIONS.md` A1 and `FREEZE.md` §2 before unblinding, MDIS WAC's `Filter G` is at `748.7 nm` (`BW = 5.1 nm`) — `11.3 nm` blueward of O₂-A (`759–768 nm`). Our pipeline therefore tests **VRE (`698.8 → 748.7 nm`) + atmospheric H₂O (`947.0 nm`)** and makes zero claim of O₂-A detection.
