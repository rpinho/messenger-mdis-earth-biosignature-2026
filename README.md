# Blind 11-Filter MESSENGER MDIS WAC Vegetation Red-Edge & Biosignature Benchmark

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25167507.svg)](https://doi.org/10.5281/zenodo.25167507)

An independent, strictly pre-registered, blind 11-filter biosignature benchmark on **231 real NASA PDS MESSENGER MDIS WAC calibrated `I/F` files** (`MSGRMDS_2001/CDR`, `833.2 MB`, SHA-256 verified) spanning **21 complete 11-filter planetary flyby stacks** across **Earth (`6` stacks, 2005)**, **Venus (`6` stacks, 2007)**, **Mercury (`6` stacks, 2008)**, and the **Moon (`3` stacks, 2005)**.

![MESSENGER MDIS WAC Biosignature Benchmark](figures/fig1_messenger_vre.png)

---

## Authorship & AI-Assistance Disclosure

- **Author:** Ricardo Pinho ([ORCID: 0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))
- **Disclosure:** Directed by Ricardo Pinho; pipeline implementation, NASA PDS MESSENGER MDIS WAC ingestion, pre-unblinding synthetic control calibration (`N = 5,006`), statistical analysis, and independent blind `CLEAN_ROOM` refereeing (Round 1) were performed with AI assistance. All headline numbers are reproduced bit-for-bit from public NASA PDS data (`MSGRMDS_2001/CDR`, 231/231 SHA-256 verified in [`data/metadata/manifest.json`](data/metadata/manifest.json)) and locked by **6 permanent `pytest` regression tests**. Not externally peer-reviewed.
- **Independent Blind Audit:** **`VERDICT: ACCEPT`** in Round 1 ([`REFEREE_R1.md`](REFEREE_R1.md), audited commit `a281735`, pre-unblinding freeze commit `eb221aa`).

---

## Headline Results

- **Zero Real Abiotic False Positives (`0 / 15 = 0.00%`):** Across all `6` Venus, `6` Mercury, and `3` Moon 11-filter stacks, **all 3 independent models** (Model A IUT, Model B Bayesian spectral-mixing IUT, Model C permutation matched filter) and **all 3 calibration uncertainty floors (`1.0%`, `1.5%`, `2.5%`)** produce **`0 / 15` false positives** — cleanly rejecting strong red silicate slopes on Mercury (`+10.3% to +15.8%`) and the Moon (`+10.6% to +12.0%`).
- **Pre-Unblinding Blind Synthetic Controls (`N = 5,006` = `3,000` nulls + `2,006` planted):** `0 / 2,500` (`0.00%`) 2-of-3 consensus FPR across 5 physical abiotic planet families (including sterile wet ocean + cloud + H₂O worlds with zero vegetation). At MDIS WAC's `1.5%` calibration floor (`SNR = 66.7`), 2-of-3 consensus achieves `50%` recovery at `~51%` cloud cover (`+5.0%` NIR excess) and `100%` at `f_veg >= 0.15` (`+9.6%` NIR excess).
- **Real Earth Physical Signal & Honest Frozen-Gate Outcome (`6` Earth stacks):**
  - All **`4 / 4` full-disk Earth stacks** (`s00`, `s01`, `s04`, `s05`) exhibit a strong **`+12.5%..+17.7%` `698.8 → 748.7 nm` VRE step**, **`+32σ..+52σ` `947 nm` H₂O absorption** (`D_H2O = +0.416..+0.489`), and massive **raw Bayesian IUT evidence `T_B = +17.84..+34.66`** vs **`-4.80..-1.80`** across all `15 / 15` abiotic stacks (`> 19.6` ΔBIC gap), while the `2 / 2` close-approach ocean/cloud partial frames (`s02`, `s03`) yield `f_veg = 0.00` and `T_B = -2.40`.
  - Under the **strictly frozen** `FREEZE.md` gates (commit `eb221aa`, zero post-freeze threshold changes), **2-of-3 consensus missed `0 / 6` Earth stacks** (`Model A = 1/6`, `Model B = 0/6`, `Model C = 0/6`). Post-unblinding diagnostics ([`GRIEF.md`](GRIEF.md), [`RESULTS.md`](RESULTS.md)) trace this cleanly to real Earth atmospheric H₂O physics: Earth's **`820 nm` H₂O vapor band depresses Filter L (`828.4 nm`) by `-12.4%..-17.0%`** (dragging down Model A's `748.7 + 828.4 nm` NIR average) and the `898.8 nm` H₂O wing inflates `chi2_red_bio` to `16.0–35.6` above Model B's frozen `8.0` gate.

---

## Repository Layout

- [`FREEZE.md`](FREEZE.md) — Pre-unblinding protocol frozen at commit `eb221aa` prior to reading real target pixels.
- [`ASSUMPTIONS.md`](ASSUMPTIONS.md) — Audit of 7 implicit physical/statistical assumptions (including proof that MDIS WAC lacks a `760 nm` O₂-A filter).
- [`RESULTS.md`](RESULTS.md) & [`GRIEF.md`](GRIEF.md) — Exact frozen numbers, sensitivity sweeps, and adversarial self-critique.
- [`REFEREE_R1.md`](REFEREE_R1.md) — Independent blind `CLEAN_ROOM` Round 1 referee report (`VERDICT: ACCEPT`).
- [`STATUS.md`](STATUS.md) & [`LAUNCH_FACTS.md`](LAUNCH_FACTS.md) — Audited provenance, checksums, and headline facts.
- [`data/metadata/manifest.json`](data/metadata/manifest.json) — Exact NASA PDS URLs, byte sizes, and SHA-256 checksums for all `231` `.IMG` files (`833.2 MB`).
- [`results/`](results/) — `synthetic_controls.json` (`5,006` trials) and `real_targets.json` (`21` real stacks × `3` calibration floors).
- [`figures/fig1_messenger_vre.png`](figures/fig1_messenger_vre.png) — Summary benchmark figure.
- [`src/`](src/) — `pds_catalog.py`, `download_pds.py`, `pds_io.py`, `models.py`, `controls.py`, `run_unblinded.py`.
- [`tests/test_pipeline.py`](tests/test_pipeline.py) — Permanent `pytest` regression suite (`6/6` passing).

---

## Reproduction

Raw NASA PDS `.IMG` frames (`833.2 MB`) are excluded from this repository and fetched directly from NASA PDS with SHA-256 verification against `data/metadata/manifest.json`.

```bash
pytest -v                        # Runs 6 permanent regression tests
python3 src/download_pds.py      # Downloads 231 NASA PDS files (~833 MB) & verifies SHA-256
python3 src/controls.py          # Runs 5,006 blind synthetic control trials
python3 src/run_unblinded.py     # Scores all 21 real stacks & regenerates fig1_messenger_vre.png
```

---

## Citation

If you use this code, protocol, or results, please cite:

> Pinho, R. (2026). *Blind 11-Filter MESSENGER MDIS WAC Vegetation Red-Edge & Atmospheric H2O Biosignature Benchmark on NASA PDS Earth, Venus, Mercury, and Moon Flyby Stacks* (v1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25167507 (Concept DOI: `10.5281/zenodo.25167506`).

See [`CITATION.cff`](CITATION.cff) for machine-readable citation metadata.

---

## License

Released under **CC-BY-4.0** ([`LICENSE`](LICENSE)).
