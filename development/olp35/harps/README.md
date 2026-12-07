# Wobble-OLP 3.5: expanded retrospective HARPS reconstruction

Adrian Dunkley. Development research, 6 December 2026 (Jamaica).

This run reconstructs the radial velocities of the previously opened HARPS cohorts from the original public archive, then applies the corrected OLP-3.4 detector. It does not open the reserved stellar pool. All result counts must be read from the completed `summary.json`; a period match alone is not a planet detection.

## Data population and reconstruction

The whitelist is the union of every name in the three supplied historical metadata tables: 551 targets, including 27 development stars and 12 targets the old preparation rejected. The old preparation retained 539. The new preparation retains all 551 under its frozen quality rules. It uses 136,232 valid exposures to form 52,198 nightly measurements. The files preserve all nightly rows. A deterministic cap selects 50,220 rows for the screen, reducing 22 stars to 250 chronological-rank-spaced nights. Every method sees the same selected rows.

These stars are a retrospective convenience sample. Their historical selection and earlier use restrict population-level inference, even though the new within-star quality cuts do not use velocity magnitudes. The three cohort metadata tables do not define a fresh test set. The 12 formerly rejected stars also lack some historical catalogue crossmatches; the annotation explicitly marks that gap.

The raw source is `HARPS_RVBank_ver02.csv.zip`, downloaded from the [HARPS RVBank repository](https://github.com/3fon3fonov/HARPS_RVBank). Its SHA-256 is `9218ebd833f8971dcf304c7a6d9835de1c988dc5faae131f3eb939c7b9682586`, exactly the digest recorded by the earlier project. The archive's repository identifies the underlying data product with Trifonov et al. (2020), [A&A 636, A74](https://doi.org/10.1051/0004-6361/201936686). A later HARPS catalogue is not silently substituted. The bundled source licence is CC0.

`prepare.py` accepts only the whitelist, then requires the archive quality flag to equal zero, finite barycentric time and SERVAL velocity, and a finite positive formal error. It applies no radial-velocity clipping, error ceiling, or residual-based rejection. It forms inverse-variance weighted means within integer-BJD bins, with formal nightly error `sqrt(1/sum(weights))`. This changes the historical bin boundary from `floor(BJD-0.2)` to `floor(BJD)`. Both are declared analysis choices; the new grouping does not infer jitter from the observed scatter.

Eleven candidate covariates cover activity indicators, barycentric velocity and signal-to-noise ratio. A column needs at least 70% finite nightly coverage. Missing values receive its median, and the complete column is centred and scaled by its standard deviation. Constant columns are removed. This transformation uses covariates, including test-time covariates, without using radial velocities. It is transductive preprocessing rather than a forecast pipeline. Eligibility requires at least 35 valid nights, a span of 30 days and a varying covariate.

The era indicator uses BJD 2457170, matching the recovered original configuration. The first protocol version incorrectly supplied 2457163. Recovering the original code identified the discrepancy before candidate interpretation. Twelve nightly rows in twelve stars changed era; GJ798 and HD103720 did not change. The initial protocol, amendment, affected-target list and both protocol hashes are retained. Completed calculations with identical input hashes were reused, and changed inputs were recomputed. No threshold, learner or candidate rule changed in response to a result.

## Detector and scoring

The screen imports the unchanged `real_harps.py`, `nested.py` and `full_library.py` from `development/olp34`. It compares GLS, linear decorrelation, corrected nested OLP and a split detector that uses OLP below 200 days and GLS at longer periods. The OLP library contains 15 covariate learners. Outer and inner stacking fits exclude the relevant temporal groups and a ten-day purge region. Recorded source hashes identify the exact implementation.

Each method scans periods from two days to the observing baseline, with frequency oversampling three and one maximum in each of eight period bands. For each of three plug-in null covariance families it generates 20 reference draws and 59 separate calibration draws, refitting the smoother and scan. The final rank score uses the worst null family and the maximum across bands. The earlier seed rule is retained. Catalogue labels enter only the later annotation.

The resulting `p_model` is an exploratory, model-based score. Covariance parameters are estimated from the observed velocities; all three covariance families can miss real activity or instrument effects. These scores have not been independently calibrated as real-star false-alarm probabilities. The minimum is 1/60. That resolution is inadequate for a 551-star, four-method survey-wide claim. The report therefore gives the explicit arithmetic adjustment `min(1, p_model * successful_stars * 4)` and shows whether it passes 0.05. An adjusted value of one is a consequence of the finite resolution and chosen family, not a measurement that a planet is absent. Valid multiple-testing control would also require valid individual null scores.

The catalogue annotation uses the unchanged NASA Exoplanet Archive composite snapshot supplied with OLP-3.4, with a strict 2% relative period tolerance. It flags available catalogue harmonics and aliases, literature and indicator rotation periods, annual periods, long periods with few cycles, and indicator counterparts. This is a diagnostic catalogue, not an exhaustive astrophysical false-positive classifier. Absence of a catalogue planet is never used as a planet-free label. An apparently unlabelled peak may still be a known signal missed by the crossmatch or a stellar/instrumental effect.

`posthoc_followup` requires an unlabelled peak, an unadjusted score at most 0.05, and descriptive half-series phase/amplitude agreement at the full-series-selected period. These conditions organise further checks. They do not provide independent confirmation, and inspection across stars makes this list post hoc.

## Original preparation independently reproduced

The original `prep.py`, `prep2.py`, `prep3.py` and configuration were subsequently recovered from the author's source archive. `verify_legacy_preparation.py` applies those exact scripts only to the historical whitelist. It reproduces all 551 kept/rejected decisions, all 539 retained nightly counts, and every array in all 30 NPZ inputs supplied with OLP-3.4 exactly. The verification table includes source hashes and per-array comparisons.

The old preparation clipped radial velocities and indicators at five robust standard deviations, required errors below 10 m/s, allowed at most 10% missing values per indicator and centred indicators within instrument era. The new reconstruction deliberately differs as described above. The comparison table records where the supplied 30 stars gain nights or covariates. This raw-input reproduction closes the earlier preparation-level access gap for the named cohorts. It does not reproduce historical neural training, validate a previous planetary claim or remove the earlier stacking defect.

The inherited detector's four substantive numerical tests pass: direct and indirect outer-group exclusion, the fixed-smoother amplitude identity, agreement of GLS with a zero smoother and rank-score arithmetic, and the full 15-learner version of the perturbation/amplitude checks. Tests were invoked directly because the runtime did not include pytest.

## Reproduction and files

Install `requirements.txt`. The recorded run uses Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and pandas 2.2.3. Runtime and platform may affect floating-point results.

From this directory, after downloading the exact raw archive to a chosen local path:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python prepare.py --raw /absolute/path/HARPS_RVBank_ver02.csv.zip --metadata metadata --out work/prepared
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python run_screen.py --prepared work/prepared --out work/results --workers 3
python analyse_screen.py --results work/results/screen_results.json --metadata metadata --out work/results
python verify_legacy_preparation.py --raw /absolute/path/HARPS_RVBank_ver02.csv.zip --metadata /absolute/path/original-OLP34/data --legacy-code legacy_source --out work/legacy_verification.json
```

The legacy check uses the original OLP-3.4 NPZ files only for the 30 exact array comparisons; without them it still compares the metadata decisions and retained nightly counts. The new screen can start from `prepared_inputs.zip` instead of reconstructing the archive. That ZIP includes full and selected nightly arrays and preparation provenance. The complete result JSON retains every band/method peak, source and input hashes, per-star runtimes and failures. CSV files support independent recounts. Supplementary source data retain their original attribution and licence.

AI assistance: ChatGPT assisted with data recovery, code, calculations and documentation. Scientific interpretations remain subject to author review. This development result is not an externally reviewed publication.
