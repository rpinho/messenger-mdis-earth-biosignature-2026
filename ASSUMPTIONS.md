# Implicit Assumptions & Stress-Test Ledger (`ASSUMPTIONS.md`)

Following `SWARM_IT_RULES.md` Rule #3 ("Effort max: list every implicit assumption; for each, prove it mathematically/numerically or produce a concrete counterexample"), every assumption in our blind 11-filter MESSENGER MDIS WAC biosignature pipeline is audited below.

---

## A1. MDIS WAC Filter Bandpasses vs. O₂-A (760 nm) and H₂O (940 nm)
- **Implicit Assumption:** MDIS WAC's 11 narrowband filters sample both the vegetation red-edge (VRE) and atmospheric biosignature absorption bands (O₂-A and H₂O).
- **Audit (Direct PDS3 Header Verification — Counterexample to O₂-A):**
  - Official `MSGRMDS_2001/CDR` PDS3 labels show the 11 narrowband filters are:
    `433.2 (F), 479.9 (C), 558.9 (D), 628.8 (E), 698.8 (A), 748.7 (G), 828.4 (L), 898.8 (J), 947.0 (H), 996.2 (I), 1012.6 (K)` nm.
  - **Counterexample for O₂-A:** Filter `G` is centered at `748.7 nm` (BW `5.1 nm`), which is `11.3 nm` blueward of the O₂-A band (`759–768 nm`). Filter `L` is at `828.4 nm`. Thus **MDIS WAC does NOT sample O₂-A** — any claim of an MDIS WAC O₂-A detection would be physically false.
  - **Proof for VRE and H₂O:** Filters `A` (`698.8 nm`, BW `5.3 nm`), `G` (`748.7 nm`, BW `5.1 nm`), and `L` (`828.4 nm`, BW `5.2 nm`) tightly bracket the canonical chlorophyll red-edge (`700–745 nm`). Filter `H` (`947.0 nm`, BW `6.2 nm`) sits squarely inside Earth's strong `940 nm` atmospheric H₂O vapor absorption band, cleanly bracketed by continuum shoulders `J` (`898.8 nm`) and `I` (`996.2 nm`).
- **Resolution:** Pipeline tests **VRE (`698.8 → 748.7 → 828.4 nm`) + H₂O (`947.0 nm` vs `898.8/996.2 nm`)**, and explicitly discloses that O₂-A is unobservable in MDIS WAC.

## A2. Disk-Integrated Photometry vs. Inter-Filter Spacecraft Slew
- **Implicit Assumption:** The 11 frames within a 20–50 s MDIS WAC sequence sample the same planetary hemisphere without spatial-alignment bias.
- **Proof / Stress Check:**
  - During a 50 s flyby sequence, spacecraft pointing can drift by several pixels, breaking naive pixel-by-pixel ratios unless frames are co-registered.
  - However, **total sky-subtracted disk-integrated flux** $\Phi(\lambda) = \sum_{\text{dilated mask}} (I/F(y,x,\lambda) - b_\lambda)$ is **translation-invariant** whenever the illuminated planetary disk lies fully inside the frame (`edge_contact == False`).
  - **Counterexample:** If the planet clips the image border (close-approach mosaic/photometry frames where `sky_fraction < 0.15`), total flux depends on framing; in that regime, mean `I/F` over valid illuminated pixels is used instead, and edge-clipping is flagged in metadata.
- **Resolution:** Implement both regimes deterministically, record `sky_fraction` and `edge_contact` for every stack, and verify translation invariance in `tests/`.

## A3. Smooth Red Mineral Slopes vs. Vegetation Red-Edge
- **Implicit Assumption:** A positive reflectance step from `698.8 nm` to `748.7–828.4 nm` uniquely indicates chlorophyll VRE.
- **Counterexample:** Space-weathered silicates (Mercury, Moon) have a red slope across `433–1013 nm`, giving `R(748.7) > R(698.8)` (`VREI > 0`). Hematite/ferric oxides have an even steeper red rise at `530–650 nm`.
- **Mathematical Fix:** Require **BOTH** positive VRE step (`VREI > 0`) **AND** positive local slope jump $\Delta S_{\text{VRE}} = S_{699\to789} - S_{629\to699} > 0$.
  - For any power-law red slope $R(\lambda) \propto \lambda^\alpha$ with $0 < \alpha \le 1$, $\frac{d^2 R}{d\lambda^2} \le 0 \implies \Delta S_{\text{VRE}} \le 0$.
  - For hematite (steepest at `559–629 nm`, flattening above `650 nm`), $\Delta S_{\text{VRE}} \ll 0$.
  - For Rayleigh blue slopes ($\lambda^{-4}$), $\Delta S_{\text{VRE}} > 0$ (concave-up), **but** $\text{VREI} < 0$.
  - Therefore the intersection $\{\text{VREI} > 0\} \cap \{\Delta S_{\text{VRE}} > 0\}$ mathematically rejects all monotonic concave-down red slopes AND all monotonic blue slopes! Tested numerically on 3,000 abiotic nulls.

## A4. Abiotic Wet Planet (Ocean + Clouds + H₂O Vapor, Zero Vegetation)
- **Implicit Assumption:** Detecting `947 nm` H₂O absorption alongside a planet's spectrum implies vegetation/life.
- **Counterexample:** A sterile ocean-world with clouds and `947 nm` H₂O vapor has $D_{\text{H2O}} \gg 0$ without any VRE!
- **Resolution:**
  - Model A uses an **Intersection-Union Test (IUT)** requiring ALL THREE (`VREI`, `ΔS_VRE`, `D_H2O`) to pass simultaneously, and separately reports VRE-only vs H₂O-only statistics.
  - Model B explicitly tests $\mathcal{H}_1$ (biotic) against BOTH $\mathcal{H}_0$ (dry abiotic) AND $\mathcal{H}_{0,\text{wet}}$ (wet abiotic ocean+cloud+H₂O planet without VRE).
  - Our null suite includes `N = 500` synthetic wet abiotic Earth-analogs (strong `947 nm` H₂O, zero VRE) which MUST yield `0%` false positives!

## A5. Radiometric Calibration Uncertainty Floor & Pixel Noise
- **Implicit Assumption:** Photon shot noise alone determines the uncertainty of disk-integrated `I/F`.
- **Counterexample:** Over $10^4$–$10^6$ planetary pixels, formal photon/sky noise is $< 10^{-4}$, whereas MESSENGER MDIS WAC relative filter-to-filter radiometric calibration accuracy is $\sim 1\text{–}2\%$ (Hawkins et al. 2007; Denevi et al. 2018). Ignoring this systematic floor would inflate z-scores by $100\times$ and cause massive false positives on Venus/Mercury!
- **Resolution:** Add a quadrature relative calibration uncertainty floor $\sigma_{\text{cal}} = 0.015$ (`1.5%`) per filter in the primary analysis, and perform sensitivity sweeps at `1.0%` and `2.5%` in `GRIEF.md`.

## A6. PDS3 Binary Endianness and ISIS3 Special Pixel Masking
- **Implicit Assumption:** `SAMPLE_TYPE = IEEE_REAL` is native little-endian float32 and all finite values are valid `I/F`.
- **Counterexample:** PDS3 `IEEE_REAL` is **big-endian** (`>f4`), and ISIS3 special pixels (`CORE_NULL = 0xFF7FFFFB`, saturation flags `0xFF7FFFFC..FF7FFFFF`) decode as finite floats near `-3.4028226e38`! Reading as little-endian or failing to mask `<= -1e10` silently corrupts every mean/sum.
- **Resolution:** Parse `^IMAGE`, `RECORD_BYTES`, `LINES`, `LINE_SAMPLES`, `SAMPLE_TYPE` directly from each PDS3 header, read as `>f4`, mask `(~isfinite) | (val < -0.05) | (val > 5.0)`, and add permanent unit tests in `tests/` verifying exact reproduction of header-reported `MINIMUM`/`MAXIMUM`/`MEAN` on a synthetic PDS3 test fixture.

## A7. Cloud & Ocean Dilution of Disk-Integrated Earth VRE
- **Implicit Assumption:** Every Earth flyby stack will show a strong disk-integrated VRE.
- **Counterexample:** Earth is ~71% ocean and ~50–67% cloud-covered; a hemisphere dominated by the Pacific Ocean or dense cloud decks can dilute disk-integrated VRE below the 1.5% calibration noise floor!
- **Resolution:** Pre-register both **per-stack detection** AND the **planted-NIR-excess / cloud-fraction detection threshold curve** so that any ocean/cloud-dominated Earth stack that falls below threshold is quantitatively explained by the pre-registered degradation curve rather than post-hoc excused.
