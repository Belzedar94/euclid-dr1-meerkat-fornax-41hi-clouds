# Wave-6D Round-5 (v5): ESA Euclid DR1 and Blanco DECam Census of 41/44 MeerKAT Fornax Survey VI HI Clouds

- **Bundle slug:** `p2_mfs_fornax_41hi_clouds_euclid_dr1_v5`
- **SkyDex hunt context:** Extends Song Huang's official SkyDex hunt *Optically dark galaxies and starless HI halos* (`hi-dark-galaxies`, which names ALFALFA, FASHI, and WALLABY) to interferometrically localized MeerKAT Fornax Survey VI HI clouds inside ESA Euclid DR1.
- **Source HI catalog:** Kleiner, Serra et al. (2025), *The MeerKAT Fornax Survey. VI. The collapse of the galaxy H I Mass Function in Fornax*, A&A 704, A350 (`arXiv:2511.15795`, Table 1 galaxies and Table 2 clouds parsed verbatim from separated LaTeX source files).
- **Calibrated classification:**
  - **Primary census & conditional delivered-BGSUB scope:** `A . E2 . [NULL]`
  - **Narrow fixed-sample 10" measurement alone:** `B . E2 . [NULL]`
  - **Prospective population reference hypothesis:** `S . E1 . [NULL]` (prospective only)
  - **Single domain tag:** `[NULL]`
- **Certification decision:** `CERTIFIED_NULL` (all 10/10 offline scientific and provenance acceptance criteria pass with exit code `0` and `0`-byte `stderr`).

## Key Results (Verified Offline from 282 Externally Anchored Raw Inputs)

1. **Footprint coverage and raw validity:** 41/44 (`93.18%`) MFS VI HI clouds lie inside ESA Euclid DR1 (Clouds `#3`, `#4`, `#9` fall outside). Exact raw pixel validity minima across all 41 cutouts are `91.43%` for VIS inside `r <= 1"` (`86.49%` inside `0.35"`, Cloud `#19`), `96.69%` for LS-DR10 `g` `invvar > 0`, and `98.07%` for LS-DR10 `r` `invvar > 0` inside `r <= 10"` (Cloud `#10`).
2. **Strictly pixel-isolated target-blind population null (`N = 31/41` = `75.61%`, `31/44` = `70.45%`, `N_eff = 16.77` at `10"`):**
   - All selection and off-source sky/mask/control quantities strictly zero-isolate the entire `r <= 10.0"` central target disk (`0.0` bit-exact delta across all 41 clouds when negating every pixel inside `r <= 10.0"`), preserving fixed angular slot indices across controls.
   - Exogenous/off-source rules exclude `#41` (ESA `VIS-FLAG` bit 5 GHOST inside `10"`), `#22` and `#38` (Gaia DR3 `G < 20.0` foreground stars `4859922277594424576` and `4859848167934837632` inside `10"`), and 7 high-noise/masked halo fields (`#2, #10, #19, #23, #28, #30, #42`).
   - **Science `N = 31` weighted stacks (4 primary metrics):** Euclid VIS `10"` `Z_emp = +0.494` (`Z_prop = +0.884`, refitted leave-one-out `[+0.083, +0.848]`), VIS `5"` `Z_emp = +2.449`, Blanco DECam LS-DR10 `g` `10"` `Z_emp = +0.385`, `r` `10"` `Z_emp = +0.479`. Complete two-sided `|Z| >= 3` excursion inventory across all 4 primary metrics captures **5 science clouds** (`#5`, `#8`, `#21`, `#27`, `#36`) and **3 fresh skies** (`F02`, `F12`, `F40`), while raw positive joint `VIS 10" & r 10" >= 3` detections remain `1/31` (`#36`, extended `I_E = 20.52`, `phz_median = 0.21` neighbor at `4.47"`, `0/31` unexplained conditional on the `6"` MER neighbor rule) and `0/30` on fresh skies.
   - **Matched observables and proportional model:** Individual LS-DR10 `r`-band `5-sigma` (`r = 10"`) median `M_r = -9.479` (41 clouds) / `-9.398` (31 clouds, range `-10.101` to `-8.736`); weighted VIS `10"` `3-sigma` noise scale `M_VIS = -7.289` (`mu = 30.485`, `5.625e4 L_sun`) at matched-weight mean `M_HI = 2.230e6 M_sun` (`M_HI / L_3sig = 39.6`). Conditional proportional fit `L_VIS = beta * M_HI` gives `beta = -0.000958 L_sun / M_sun` (`3-sigma` nominal common ratio `> 45.7`, direct control-contrast slope scatter `> 53.2`).
3. **41 genuinely fresh disjoint comparison fields (`>= 101.5"` / `> 100"` clear of all 4 named sets: `106.70"` from all 44 clouds, `101.51"` from all 243 R1 trials, `103.68"` from all 41 v2 fields, and `103.57"` pairwise; 3 fields `F07, F17, F42` lie within `100"` of Astra's separate R2 128-field stress pool) with matched VIS, VIS-FLAG, LS-DR10 `g, r + invvar`, MER+PHZ, and Gaia DR3:**
   - Uninjected fresh-sky null (`N = 30` eligible): `VIS 10"` `Z_emp = -4.099` (refitted LOO `[-4.523, -3.271]`, blank re-estimated bootstrap `0/490`), `VIS 5"` `-2.202` (`0/493`), `LS g 10"` `+0.558`, `LS r 10"` `-0.257`, `0/30` joint `VIS + r` hits, MER on/off `p = 0.6530` (all) and `0.4081` (point-like `>= 0.80`).
   - Conditional delivered-BGSUB injection recovery on these 41 fresh skies (explicitly scoped to delivered ESA DR1 BGSUB mosaics with `25.6"` MER cells per Romelli et al. 2025; Marleau et al. 2025 Q1 dwarf census): centered stacks reach `+6.05` (`r_e = 2"`, `M_VIS = -7.0`, `2/30` ind, `439/491` boot), `+6.33` (`r_e = 4"`, `-8.0`, `1/30` ind, `469/491`), `+6.22` (`r_e = 8"`, `-8.5`, `1/30` ind, `474/497`), with exact per-index intrinsic pre-PSF Sersic `mu_0` computed separately for `n = 0.5, 1.0, 1.5` and all `2.5"` offset, `0.25"` PSF, and `n = 0.5/1.5` variants `+4.98` to `+6.91`. At `5.0"` offset, `r_e = 4"` (`+4.18`, `303/490`) and `8"` (`+3.35`, `202/493`) remain above `3-sigma`, whereas compact `r_e = 2"` placed on the `5.0"` aperture perimeter drops to `+1.16` (`4/489`, explicitly documented offset limitation). Bright `M = -10.5` injection on all 41 science cutouts retains `31/31` eligibility and `31/31` detection.
4. **MER catalog-only on/off spatial excess audit (exact 64-bit signed-integer `object_id` verified against live ESA TAP and Euclid DR1 Eq. 10 on all `5,653` science + `5,698` fresh rows = `11,351/11,351`, spherical separations recomputed from `RA, Dec`; intrinsic GC and equal-completeness claims withheld):**
   - Science `N = 31` (`22.0 <= I_E <= 26.5`, median `5-sigma` depth `25.471/25.486`, `0` inner rows at `26.5`; faintest passing rows `25.738` inner `< 10"`, `25.907` outer `18"-32"`, `25.923` at `11.71"` in the gap): all entries `123` on vs `875` off (`125.0` expected, exact one-sided binomial `p = 0.5808`, Bayesian Poisson 95% UL `0.7601`, rounded upward `<= 0.761 / cloud`, `115/123` `phz > 0.1`).
   - Consistent primary point-like cut (`point_like_prob >= 0.80`): **`2` on vs `15` off (`2.143` expected, `p = 0.6458`, Poisson 95% UL `0.1547`, rounded upward `<= 0.155 / cloud`, `2/2` `phz > 0.1`)**. Secondary `point_like_prob > 0.50` sensitivity (`3` vs `27`, `p = 0.7421`, `0.1647`, `<= 0.165`) also reported.
5. **Cloud `#41` pipeline-flagged optical ghost veto (matched peak-search calibration and covariance-adjusted):**
   - ESA `VIS-FLAG` bit 5 (`value 32 = GHOST`) marks `6,937` px inside `10"` of the HI center (`7,306/11,277` inside `6"` of peak, `10,075/31,397` inside `10"` of peak, `0/80,396` in the full `626 x 625` Cloud `#41` mosaic peak `12"-20"`), with `0` bit-5 px inside `r <= 10"` of HI centers across all other 40 clouds (`#18`, `#30`, `#39` carry bit-5 flags elsewhere outside `10"`).
   - Independently confirmed across `4/4` long (`560.52 s`) exposures within single-visit Observation `006091` (`2025-01-28 UTC`, 6 distinct exposure timestamps, not 6 nights) spanning 3 detector quadrants (`6-2.E`, `5-2.H`, `5-2.G`); each `301x301` sealed exposure stamp covers `56.28%-56.47%` of the `12"-20"` annulus (`0` flagged pixels inside the sampled stamp).
   - Matched-mask 10-band photometry gives VIS `6"` `+9680 +/- 322 nJy` (`+30.08 sigma` local peak-refit score; `+28.93` first-pass score before peak refit). Applying the **exact same peak-refit `6"` extraction** across Cloud `#41` (`626 x 625`) and all 41 fresh disjoint skies (`625 x 625`) yields `19/41` (`11/30` eligible) `>= +3` and **`7/41` (`4/30` eligible: `F11, F17, F18, F42`) `>= +30.08`** (median `2.78`, 95th pct `270.78`; matched first-pass calibration gives `6/41` / `3/30 >= +28.93`, median `2.69`, 95th pct `311.81`), with explicit finite-stamp control-edge diagnostics (`40/180` eligible controls cross crop edge, `5/180 < 40%` geometric disk area, min `30.60%`). Accounting for DES `r`-`i` off-source control correlation (`r = +0.789`), the conditional steady flat-`f_nu` `VIS vs DES r+i` contrast is `+12.32 sigma` (`+15.48` independent-error nominal), with explicit `~555 nm` passband-gap and `2014-2019` vs `2025-01-28` epoch caveats; parent star remains unconfirmed.

## Directory Layout

- `verify_offline.py` : Zero-network offline verifier with embedded `TRUSTED_INPUTS_MANIFEST_SHA256` covering all 282 input files, 55-receipt Gate V0 validator (including 14 sealed Zenodo parent records & 1-to-1 offline scan of 69 nested members), exact signed-integer & Euclid DR1 Eq. 10 MER `object_id` verification, bit-exact pixel-isolated photometry, complete two-sided 4-metric excursion inventory, exact per-index Sersic `mu_0` recovery, matched Cloud `#41` peak-search calibration, and deterministic output generation.
- `scripts/test_fail_closed_regressions.py` : Standalone 70-case adversarial fail-closed and pixel-isolation regression suite.
- `data/` : 279 sealed raw inputs (lossless bit-exact FITS `GZIP_2` `.fits.fz` float32 cutouts, `.fits.gz` integer flag/exposure cubes, separated Table 1/2 TeX, exact signed-integer science + fresh-sky MER+PHZ catalogs, exact 64-bit Gaia DR3 catalogs, IRSA dust XMLs, indices, `inputs_manifest.json`).
- `v0_receipts/` : Immutable sealed archives (`v0_raw_payloads.tar.gz` with 55 HTTP-200 receipts, `zenodo_nested_members.tar.gz` with 69 text members, `gate_v0_manifest.json`).
- `tables/` : `mfs6_41clouds_euclid_census_v5.csv`, `fresh_sky_conditional_recovery_v5.csv`, `cloud41_multiband_and_flag_audit_v5.csv`.
- `figures/` : `fig1_mfs6_target_blind_stack_and_fresh_sky_v5.png`, `fig2_fresh_sky_recovery_and_mer_audit_v5.png`, `fig3_cloud41_vis_flag_exposures_and_multiband_v5.png`.
- `verification_summary.json`, `EVIDENCE_SUMMARY.md`, `RED_TEAM_AUDIT.md`, `manifest.sha256`.

## Offline Reproduction

```powershell
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
$env:MKL_NUM_THREADS='1'
$env:PYTHONHASHSEED='0'
python -B -W error::RuntimeWarning verify_offline.py
python -B scripts/test_fail_closed_regressions.py
```
