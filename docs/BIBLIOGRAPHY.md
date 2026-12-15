# Annotated bibliography

Papers, software and data with insights we use, for citing in the eventual paper. Started 2026-12-14 (Rae).

## How to maintain this
- **Add an entry whenever a source informs a decision, a design choice, a number we quote, or a comparison.** Do it in the same commit as the work that used it.
- **Each entry has:** the full citation (with DOI or arXiv ID), what we used, where in the source it came from (section, table, figure or equation), what it was used for (task ID and decision), and how much of it was read.
- **Be honest about read depth:** "full text", "sections X–Y", "abstract only", or "secondary" (cited by another paper and not read by us). Upgrade the depth before the paper cites a source read only partly.
- **Don't write citations from memory.** Check authors, journal, volume and DOI against arXiv, ADS, Crossref or the publisher.
- **Keep sections in alphabetical order by first author.** When a later task uses a source again, add a line under "Used for" rather than a new entry.
- Sources not yet obtained or verified go in the last section until they are.

## Our method and data

**Holcomb, R. J., Robertson, P., Hartigan, P., Oelkers, R. J., et al. 2022, ApJ, 936, 138.** "SpinSpotter: An Automated Algorithm for Identifying Stellar Rotation Periods with Autocorrelation Analysis." [doi:10.3847/1538-4357/ac8990](https://doi.org/10.3847/1538-4357/ac8990)
- **Used:** the original SpinSpotter method that this project rewrites.
- **Used for:** the whole project.
- **To fill in:** which sections of the method we keep, change or drop. Not yet annotated.

**Claytor, Z. R., van Saders, J. L., Llama, J., Sadowski, P., et al. 2022, ApJ, 927, 219.** "Recovery of TESS Stellar Rotation Periods Using Deep Learning." [doi:10.3847/1538-4357/ac498f](https://doi.org/10.3847/1538-4357/ac498f), arXiv:2104.14566
- **Used:** the SMARTS simulation recipe (Sec. 2.1.1–2.1.3, Eqs. 3–8, Table 1).
  - Spot emergence rate scales with the activity level A, at a fixed rate per day through the activity cycle (Sec. 2.1.1).
  - A single spot's peak flux drop is 3×10⁻⁴ A (Δβ/⟨Δβ⟩)² (Eq. 7).
  - Spot decay time is τ_spot × P_eq, and growth time is max(2 d, τ_spot P_eq / 5) (Eqs. 3, 8; Sec. 2.1.3).
  - Period and activity are drawn independently (Sec. 2.2).
- **Used for:**
  - The SMARTS parameter reference (`docs/SMARTS_REFERENCE.md`).
  - P77: we keep the 2-day minimum growth time.
  - P81: estimated SMARTS spot counts and covering fractions grow with period, because spots appear at a fixed daily rate but last a fixed number of rotations.
  - P77: no burn-in is mentioned in Sec. 2.1–2.3.
- **Read:** Sec. 1–2.3 and the start of Sec. 3, as full text.

**Claytor, Z. R., van Saders, J. L., Cao, L., Pinsonneault, M. H., et al. 2024, ApJ, 962, 47.** "TESS Stellar Rotation up to 80 Days in the Southern Continuous Viewing Zone." [doi:10.3847/1538-4357/ad159a](https://doi.org/10.3847/1538-4357/ad159a), arXiv:2307.05664
- **Used:** SMARTS-TESS uses the same parameter distributions as Claytor et al. 2022 (Sec. 3.1.1). Each one-year light curve is split into 13 sectors of 27 days (Sec. 3.1.3). No burn-in is mentioned.
- **Used for:** the SMARTS training set; P77 burn-in check.
- **Read:** Sec. 1–3.1.2 and the start of 3.1.3, as full text.

**Boyle, A., Bouma, L., & Mann, A. 2026 (accepted).** "TESS All-Sky Rotation Survey (TARS)." Data: [doi:10.5281/zenodo.19917941](https://doi.org/10.5281/zenodo.19917941)
- **Used:** decided to use TARS for training and validation sets (P79, D3; Rae, 2026-12-14).
- **To fill in:** the journal reference once published, and what we take from it. Author initials have not been checked.

## Software

**Claytor, Z. R., Lucas, M., & Llama, J. 2021, butterpy** (Zenodo, v0.1.0). [doi:10.5281/zenodo.4722052](https://doi.org/10.5281/zenodo.4722052). We use v1.1.0 (GitHub tag).
- **Used:**
  - Spot emergence (`Surface.emerge_regions`: Schrijver & Harvey 1994 rates, emergence probability per latitude strip and per day).
  - The light-curve formula (`calc_i`).
  - `alpha_med`, documented as spot area × contrast (`evolve_spots` docstring).
- **Used for:** P77 simulator (`claude_files/spot_sim.py`). We set spot counts directly by stretching butterpy's clock (P77, 2026-12-14). Its quirks are listed in `reports/2026-12-14_noise-free-experiment-plan/`.
- **Read:** source code of v1.1.0.

**Foreman-Mackey, D., Agol, E., Ambikasaran, S., & Angus, R. 2017, AJ, 154, 220.** "Fast and Scalable Gaussian Process Modeling with Applications to Astronomical Time Series." [doi:10.3847/1538-3881/aa9332](https://doi.org/10.3847/1538-3881/aa9332), arXiv:1703.09710
- **Used:** celerite, the O(N) Gaussian process method behind celerite2.
- **Used for:** P34 `romrot_v0`: every Roman rotator's spot signal is a draw from celerite2's `RotationTerm` (v0.3.2, pinned).
- **Read:** not read. We checked our kernel against celerite2's own code (to 1e-8, `tests/test_make_roman_rotators.py`). Read it before the paper cites it.

**Foreman-Mackey, D. 2018, RNAAS, 2, 31.** "Scalable Backpropagation for Gaussian Processes using Celerite." [doi:10.3847/2515-5172/aaaf6c](https://doi.org/10.3847/2515-5172/aaaf6c), arXiv:1801.10156
- **Used:** the celerite2 software citation that its documentation asks for.
- **Used for:** P34, as above.
- **Read:** not read.

**Morris, B. M. 2020, JOSS, 5, 2103.** "fleck: Fast approximate light curves for starspot rotational modulation." [doi:10.21105/joss.02103](https://doi.org/10.21105/joss.02103)
- **Used:** an independent spotted-star light-curve code with quadratic limb darkening.
- **Used for:** P77: `spot_flux` matches fleck to <1e-9. Limb darkening (0.4, 0.2) enlarges the signal by 14% (`reports/2026-12-14_noise-free-experiment-plan/fleck_check.py`).
- **Read:** package code and documentation.

## Roman Galactic Bulge Time Domain Survey

**Penny, M. T., Gaudi, B. S., Kerins, E., Rattenbury, N. J., et al. 2019, ApJS, 241, 3.** "Predictions of the WFIRST Microlensing Survey. I. Bound Planet Detection Rates." [doi:10.3847/1538-4365/aafb69](https://doi.org/10.3847/1538-4365/aafb69), arXiv:1808.02490
- **Used:**
  - Star counts brighter than W149 = 15, 17, 19, 21, 23 and 25 (AB) over the 1.96 deg² survey area (Table 2).
  - The 3×3-pixel photometric aperture (Sec. 3) and 0.11″ pixels (Table 1).
  - Most simulated microlensing sources are heavily blended, f_s < 0.5 (Sec. 4.2).
  - The 1 mmag per-point floor (via the P49 noise survey).
- **Used for:** P34 `romrot_v0`: the per-star blend fraction that dilutes each rotator's signal (P56; `tools/make_roman_rotators.py`), and its sanity check.
- **Read:** Tables 1–2 and the passages above, in the ar5iv HTML, as full text. The rest only through a machine summary.

**Wilson, R. F., Barclay, T., Powell, B. P., Schlieder, J., et al. 2023, ApJS, 269, 5.** "Transiting Exoplanet Yields for the Roman Galactic Bulge Time Domain Survey Predicted from Pixel-level Simulations." [doi:10.3847/1538-4365/acf3df](https://doi.org/10.3847/1538-4365/acf3df), arXiv:2305.16204
- **Used:**
  - The ~1.3 ppt per-exposure systematic floor for bright stars (noise model section).
  - Table 1 star counts, used only as a cross-check.
  - Their catalogue overpredicts stars by 77% at I = 14–24 (Sec. 2.2.4), the reason we used Penny's counts instead.
  - Crowding at fixed magnitude varies by a factor of 2–4 (Sec. 3.6).
- **Used for:**
  - P34 `romrot_v0`: white-noise floor σ² = σ_WG6² + (0.9 mmag)² (Rae, 2026-11-19).
  - The choice of blending counts.
- **Read:** the passages above and Table 1, in the ar5iv HTML, as full text. The rest only through a machine summary (in P34) and the P49 survey.

**Iwanek, P., Soszyński, I., Stępień, K., Kozłowski, S., et al. 2024, AcA, 74, 1.** "The OGLE Collection of Variable Stars: Over 18 000 Rotating Variables toward the Galactic Bulge." [doi:10.32023/0001-5237/74.1.1](https://doi.org/10.32023/0001-5237/74.1.1), arXiv:2406.18728
- **Used:** the OGLE `rot.dat` catalogue (periods, I amplitudes, magnitudes).
- **Used for:** the P34 scoping: OGLE bulge rotators are mostly giants and too bright for Roman, so they are the wrong training population.
- **Read:** secondary for this entry: the catalogue was used in `reports/2026-11-13_p34-roman-rotators/`, and the backfill should check the read depth.

## Spot growth and lifetime: the Sun

**Norton, A. A., Jones, E. H., Linton, M. G., & Leake, J. E. 2017, ApJ, 842, 3.** "Magnetic Flux Emergence and Decay Rates for Preceder and Follower Sunspots Observed with HMI." [doi:10.3847/1538-4357/aa7052](https://doi.org/10.3847/1538-4357/aa7052), arXiv:1705.02053
- **Used:**
  - The mean signed flux emergence rate is 7.1×10¹⁹ Mx h⁻¹, for a mean peak flux of 5.9×10²¹ Mx (abstract). Our arithmetic gives about 3.5 days to reach peak.
  - The emergence rate scales with peak flux to the 0.36 power (abstract; Sec. 1 lists earlier rates).
- **Used for:** P77: keep the 2-day minimum growth time (Rae, 2026-12-14).
- **Read:** abstract and introduction.

**Weber, M. A., Schunker, H., Jouve, L., & Işık, E. 2023, Space Sci. Rev., 219, 63.** "Understanding Active Region Origins and Emergence on the Sun and Other Cool Stars." [doi:10.1007/s11214-023-01006-5](https://doi.org/10.1007/s11214-023-01006-5), arXiv:2306.06536
- **Used:**
  - Active regions keep gaining flux for 1.7 ± 0.1 days on average, longer for stronger regions (Sec. 2, Fig. 2; method in Appendix A).
  - Citing Harvey (1993, Ch. 3, Table III): rise times of 1–2 days for small active regions and 3–4 days for large ones.
- **Used for:** P77: keep the 2-day minimum growth time (Rae, 2026-12-14).
- **Read:** Sec. 1–2 as full text; other sections searched.

## Spot growth and lifetime: other stars

**Barnes, J. R., Jeffers, S. V., Haswell, C. A., Jones, H. R. A., et al. 2017, MNRAS, 471, 811.** "Surprisingly different star-spot distributions on the near equal-mass equal-rotation-rate stars in the M dwarf binary GJ 65 AB." [doi:10.1093/mnras/stx1482](https://doi.org/10.1093/mnras/stx1482)
- **Used:** Doppler images of M dwarfs rotating in 0.23–0.31 d show spot patterns that persist over about 3 days (abstract).
- **Used for:** P77: lifetimes in days at 0.3 and 1 d.
- **Read:** abstract only.

**Basri, G., Streichenberger, T., McWard, C., Edmond IV, L., et al. 2022, ApJ, 924, 31.** "A New Method for Estimating Starspot Lifetimes Based on Autocorrelation Functions." [doi:10.3847/1538-4357/ac3420](https://doi.org/10.3847/1538-4357/ac3420)
- **Used:**
  - Faster rotators have spots that last more rotations, but not more days.
  - Cooler stars have longer physical spot lifetimes (abstract).
  - The first-ACF-peak height maps to lifetime in rotations: below 0.4 means 1–4 rotations; above 0.7 means 15 or more.
- **Used for:** P77: lifetimes set in days at short periods. Also relevant to ACF-based features and the lifetime-scatter result (P77 analysis).
- **Read:** abstract only. Worth reading in full for the ACF method.

**Ioannidis, P., & Schmitt, J. H. M. M. 2020, A&A, 644, A26.** "Keeping up with the cool stars: one TESS year in the life of AB Doradus." [doi:10.1051/0004-6361/202038175](https://doi.org/10.1051/0004-6361/202038175), arXiv:2010.16273
- **Used:** typical spot lifetimes on AB Dor (P ≈ 0.51 d) are 10–20 days, or about 20–40 rotations (abstract; Sec. 4.3, which models lifetimes of 6, 12 and 24 days).
- **Used for:** P77: a standard decay time of 5 days, with 2–50 days tested, at 0.3 and 1 d (Rae, 2026-12-14).
- **Read:** abstract and Sec. 4.3.

**Kumbhakar, R., Mondal, S., Ghosh, S., Ram, D., et al. 2025, ApJ, 994, 150.** "Probing Starspot Dynamics on the Active M Dwarf TIC 272272592: A Multiyear TESS Study." [doi:10.3847/1538-4357/ae072c](https://doi.org/10.3847/1538-4357/ae072c)
- **Used:** on an M dwarf rotating in 1.22 d, spot groups persist for years, with a mean total spot size of 4.4–5.7% per sector (abstract; unit as reported, check before quoting).
- **Used for:** P77: long spot lifetimes in days on fast-rotating M dwarfs. It is also a real-star covering fraction for comparison with our simulated stars (0.13% standard, 1.2% at 200 spots).
- **Read:** abstract only.

**Namekata, K., Maehara, H., Notsu, Y., Toriumi, S., et al. 2019, ApJ, 871, 187.** "Lifetimes and Emergence/Decay Rates of Star Spots on Solar-type Stars Estimated by Kepler Data in Comparison with Those of Sunspots." [doi:10.3847/1538-4357/aaf471](https://doi.org/10.3847/1538-4357/aaf471), arXiv:1811.10782
- **Used:**
  - 56 starspots on Kepler solar-type stars (P = 2–16 d) have lifetimes of 10–350 days, with maximum areas of 0.1–2.3% of the solar hemisphere (Table 1; Sec. 3).
  - Emergence rates follow the solar scaling and are similar to decay rates, unlike on the Sun (Sec. 3.2–3.4, Fig. 8).
  - From Table 1 (peak flux ÷ emergence rate), we derived growth times of about 20–70 days, with one near 220, for the 9 rows shown in the arXiv HTML. This is our arithmetic, not the paper's.
- **Used for:** P77: kept growth at a fifth of the decay time, which matches these large spots.
- **Read:** full text, but only 10 rows of Table 1, 9 of them with growth rates. The full table is in the journal version.

**Wolter, U., Schmitt, J. H. M. M., & van Wyk, F. 2005, A&A, 435, 261.** "Doppler imaging of Speedy Mic using the VLT: fast spot evolution on a young K-dwarf star." [doi:10.1051/0004-6361:20042239](https://doi.org/10.1051/0004-6361:20042239), arXiv:astro-ph/0504104
- **Used:**
  - On Speedy Mic (P = 0.38 d), several spot groups are preserved after 13 rotations (about 5 days), while others weaken or reshape (Discussion).
  - Spots about 10° across on AB Dor emerge and decay over a few days (secondary, citing Donati & Collier Cameron 1997 and Donati et al. 1999).
- **Used for:** P77: lifetimes in days at 0.3 and 1 d.
- **Read:** Introduction and Discussion, as full text.

## Not yet obtained or verified (don't cite until checked)
- **Harvey, K. L. 1993**, PhD thesis (cited by Weber et al. 2023 for active-region rise times, Ch. 3, Table III). Full reference not checked; not read.
- **van Driel-Gesztelyi, L., & Green, L. M. 2015, Living Rev. Solar Phys., 12, 1**, "Evolution of Active Regions" ([doi:10.1007/lrsp-2015-1](https://doi.org/10.1007/lrsp-2015-1)). This is the standard review of active-region growth and decay. The publisher page needs a login, so it wasn't read. Get an open copy and check its emergence-duration numbers.
- **Schrijver, C. J., & Harvey, K. L. 1994**, the solar emergence-rate and size distribution behind butterpy (via Claytor et al. 2022 and the butterpy code). Not read.
- **Backfill:** sources behind earlier decisions in `docs/SMARTS_REFERENCE.md`, `docs/METHODOLOGY_NOTES.md`, `claude_files/FEATURE_DOCUMENTATION.txt` and the reports (e.g. the Lomb-Scargle and ACF methods, Rossby-number and amplitude references, and the coverage library sources). The coordinator will add these.
