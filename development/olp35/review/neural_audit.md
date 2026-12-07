# Independent neural and ESPRESSO audit

Audit date: 6 December 2026 (Jamaica). **The v2 correction fixes the identified track-rank and label-task defects, but its fresh simulation validation fails to transfer the nominal 5% null acceptance target: both fusion and logistic accept 57/216 null series (26.39%).** The completed experiment should remain a research result, with no claim of a calibrated deployment model or planetary confirmation.

This audit independently inspected code, recomputed labels and metrics from saved rows, reloaded all five neural members from numeric arrays, and repeated outer-group outcome perturbations. It did not train or tune models, select a new threshold, or use the reserved stellar pool. V1 is preserved in `neural/initial_run`, including code, protocol, numeric weights, feature arrays, scored rows and original results. Large arrays are retained in the deliverable even though Git excludes them. No v1 outcome was erased.

## V2 correction and independent validation

The authorised correction was reviewed **before** generation and training. The amended protocol SHA-256 is `84c98ce72e82eab61e4714b46458ee13a1cb05da73c2e8295d5041c8698ee539`. Architecture, training hyperparameters, ensemble seeds and the calibration-threshold rule remain fixed. A new simulation-seed salt regenerates the scenarios. The six previously inspected test star groups are explicitly retrospective regression groups; they are not reused as fresh validation.

Independent reproduction of the frozen SHA-256 name ordering over the 522 eligible, previously opened prepared cadences selects exactly HD457, HD221638, HD87109, HD89839, GJ9527 and GJ9201. These six names have no overlap with training, tuning, calibration, regression or the GJ798/HD103720 inference-only targets. This is new simulation validation on held-out cadences, not a new astrophysical blind pool. Evidence: `neural_v2_selection_check.json`.

`train_vetter.py::joint_track` now projects out one global transformed nuisance design and jointly fits all segment sine/cosine columns. It requires full residualised track-design rank and positive residual degrees of freedom, and masks an invalid track. Before training, independent comparison against direct joint WLS gave maximum coefficient and standard-error differences of 8.44×10^-15 and 6.11×10^-16. A deliberately rank-deficient design was correctly masked. All **4,752 realised v2 candidates** have valid full-rank track designs and at least **22 residual degrees of freedom**. Their errors remain working WLS features, conditional on the fitted smoother and candidate period; they do not include smoother-learning or correlated-noise uncertainty. Evidence: `neural_v2_track_precheck.json` and `neural_v2_audit_checks.json`.

Every selected candidate now has label 1 only if it matches the injected period within 2%; otherwise it has label 0, including wrong-period peaks from injected series. Independent recalculation found **zero mismatches**. All 864 fresh-test candidates enter AUC/AP/Brier, including 175 matched positives and 689 negatives. The test has 216 null and 216 injected series, with all injection misses retained in recovery denominators.

| Fresh v2 test diagnostic | Fusion | Logistic |
|---|---:|---:|
| Null series with any accepted candidate | 57/216 (26.39%) | 57/216 (26.39%) |
| Injected series with an accepted correct period | 161/216 (74.54%) | 159/216 (73.61%) |
| Injected series with any accepted wrong period | 76/216 (35.19%) | 80/216 (37.04%) |
| Injected series accepting both correct and wrong periods | 54/216 | 56/216 |
| Injected series accepting only wrong periods | 22/216 | 24/216 |
| Accepted wrong-period candidates | 84/257 | 90/257 |
| AUC on all selected candidates | 0.945146 | 0.931022 |

The fusion-versus-logistic AUC difference is not evidence that either model meets the desired false-acceptance rate. The v2 sham AUC is 0.648111 and **fails even the original one-sided ≤0.6 diagnostic rule**. Its true-label tuning-based checkpoint selection remains a limitation. Do not present it as a clean leakage-control success.

The fresh test cadences contain 41, 42, 54, 86, 88 and 90 nights, whereas all training and calibration cadences contain 90 nights. This documents a distribution difference; the audit does not establish that cadence size alone caused the calibration failure. For fusion, the six-star bootstrap gives descriptive 95% percentile ranges of 5.09%–48.15% for null acceptance and 60.65%–83.80% for recovery. Independent vectorised group resampling reproduces all three models' reported intervals within 5.6×10^-17. These broad intervals condition on the trained weights and estimated thresholds and have only six groups. Evidence: `neural_v2_bootstrap_check.json`.

All split intersections remain empty. The training-only scalar means and scales reproduce exactly. Reloading all five numeric-only model states reproduces every saved ensemble score within 2.98×10^-8, and logistic scores within 1.12×10^-16. A fresh replay of the five outer-group outcome perturbations again gives zero changes in the corresponding out-of-group predictions. `neural_v2_audit_checks.json` records exact code, protocol, weight and result hashes. The originally audited numerical result is preserved as `results_as_executed.json`; subsequently added interpretation fields in `results.json` leave model metrics, training records and provenance unchanged, which was checked directly. `audit_neural.py --run-dir <neural-dir> --replay-dir <neural-work-v2> --output-name neural_v2_audit_checks.json` reproduces these checks; its default run directory checks preserved v1.

**Audit disposition:** correctness repair executed and verified; scientific calibration/transfer validation remains **REVISE**. Preserve this single corrected run and its failed operating point. Any future redesign needs a new explicit experiment and unused validation outcomes. Do not quietly alter the threshold or select a new model using these six stars.

## V1 conclusion: execution integrity passes; scientific use requires revision

The star split, training-only scaler, injected-period labels, saved weights and reported metric denominators are internally consistent. Three substantive limitations prevent treating this run as a validated candidate or alias classifier: the local track regressions are underidentified, wrong-period peaks in injected series are excluded from supervised training and candidate AUC, and the shuffled-label diagnostic is strongly reversed rather than chance-like. The neural model also exceeds its nominal calibration target on the six held-out simulated test star groups.

### Isolation, labels and chronology

`neural/train_vetter.py::simulate_star` reads only `t`, `erv` and `era` from the real cadence NPZ when generating simulations. Velocities and activity covariates used for training are newly simulated. There is no real-host/nonhost label substitution. Deterministic seeds depend on target names, and all scenarios and templates from a target remain in one split.

The actual CSVs have 14 training, 3 tuning, 4 calibration and 6 test stars, with no pairwise overlap and no overlap with GJ798 or HD103720. Each star contributes 72 series and 144 candidates. All generated series have 90 selected nights. The 3,888 candidate rows belong to 1,944 series; every series has exactly two candidates. All 27 completed cadence hashes are recorded in `generation_report.json`.

Independent recalculation found **zero label mismatches**. A positive label requires an injected signal and a selected period within 2% of the true injected period. Other candidates from injected series have label `-1`; candidates from null series have label `0`. The `candidate_match` case flags also reproduce exactly.

`train()` fits the scalar `StandardScaler` only on labelled training rows. The independently recomputed mean and scale match the saved arrays exactly. Spectrum, phase and track transformations use fixed clipping/scaling, not fitted calibration/test statistics. Per-series indicator standardisation is transductive within that series and uses no planetary truth. Constant training features include `log_nights` and `half_comparison_valid`; the 65-night GJ798 and 85-night HD103720 applications therefore include a cadence-size shift not represented in this simulation test.

`train_member()` chooses checkpoints from tuning-star BCE only, from epochs 11–45; the five selected epochs are 24, 18, 14, 11 and 16. No calibration/test labels enter the loss or checkpoint rule. Predictions on all rows are computed after each trained member is fixed. `train()` then sets separate model thresholds using calibration null-series maxima and finally calculates test metrics. `run.log` shows all generation completions before training. Protocol hash verification is enforced on entry. These code paths and local logs support the stated order; they are not an externally timestamped preregistration and cannot prove that no earlier unrecorded experimentation occurred.

`full_library.py::library` builds its 15 learners from covariates only. `nested.py::Nested.smoother` excludes each outer group and its purge interval during both inner fitting and final prediction. Independently perturbing the outcomes of each of five outer groups in the saved GJ776 replay changed that group's refitted out-of-group prediction by **0.0** in every case. This verifies the tested leakage pathway, not every possible scientific bias.

### Material issues and their consequences

**1. Local track fits have no residual degrees of freedom.** In `Features.one`, `self.X[ii]` plus a sine/cosine pair has 15 columns, but the representative 90-point series is divided into six 13-point blocks and one 12-point block. Independent rank checks give rank equal to row count in every block and residual degrees of freedom zero. The least-squares solution is nonunique in coefficient space; a pseudoinverse plus numerical variance floor does not turn its local amplitudes or error estimates into identifiable physical measurements. This affects track features, not the already-verified star split. A correction requires a newly frozen experiment, such as a single joint fit with global nuisance terms and segment-specific sinusoidal coefficients, with explicit rank and residual-degree-of-freedom checks.

**2. High candidate AUC excludes the wrong-period peaks that a vetter must reject.** The test AUC uses 612 labelled candidates: 180 period-matched positives and 432 null-series negatives. It excludes 252 selected wrong-period peaks from injected series. That follows the frozen v1 protocol, but it does not establish alias discrimination. At the frozen thresholds:

| Test diagnostic | Fusion | Logistic |
|---|---:|---:|
| Null series with any accepted candidate | 21/216 (9.72%) | 7/216 (3.24%) |
| Injected series with an accepted correct period | 171/216 (79.17%) | 165/216 (76.39%) |
| Injected series with any accepted wrong period | 136/216 (62.96%) | 71/216 (32.87%) |
| Injected series accepting both correct and wrong periods | 123/216 | 62/216 |
| Injected series accepting only wrong periods | 13/216 | 9/216 |
| Accepted wrong-period candidates | 145/252 | 74/252 |
| AUC on the restricted labelled candidates | 0.986407 | 0.986484 |

The series-level recovery denominator does correctly include missed injections. However, recovery does not require rejecting every other candidate, so it can coexist with frequent wrong-period acceptance. These extra audit counts are post hoc diagnostics, not a new selected operating point. They support revising the task labels in a future frozen correction while preserving v1.

**3. The shuffled control does not demonstrate no information.** `train()` sets `shuffled_control_pass` when AUC ≤0.6. The observed shuffled AUC is 0.251710, equivalent to 0.748290 after reversing the ranking. The one-sided flag therefore cannot be read as a chance-level leakage pass. The sham was also selected using true tuning labels, as declared; it is a diagnostic run, not a clean permutation-test distribution. Preserve the numeric outcome and flag it as inconclusive/reversed. Do not change a threshold or choose a new sham seed after seeing this test result.

### Metrics, uncertainty and saved inference

Independent recomputation reproduces all reported candidate AUC/AP/Brier values, calibration thresholds and series counts to floating-point precision. Thresholds strictly exceed each model's 95th higher quantile over 144 calibration null-series maxima. Calibration achieves 7/144 accepted null series by construction; this is not a guarantee on new stars. The test fusion result is 21/216, so its nominal 5% calibration target did not transfer at the point estimate. No neural superiority follows from nearly equal AUCs.

`boot_group()` resamples whole star groups, correctly preserving repeated scenarios and templates within a selected star. It has only six groups and holds trained models and estimated calibration thresholds fixed. Its percentile intervals describe this simulation sample conditional on the fitted procedure; they do not include training, threshold or simulator-model uncertainty and are not precision estimates for a real-star survey. Candidate-level AUC does not have a separately reported uncertainty interval.

All 245 saved NPZ arrays load with `allow_pickle=False`; none has an object dtype. Independent loading of all five members and re-scoring all 3,888 candidates reproduces saved fusion scores within 2.98×10^-8; logistic predictions agree within 1.12×10^-16. This checks safe numeric serialisation and feature/scaler consistency. It does not validate the scientific model. Requested-period scores are correctly marked post hoc, outside the calibrated automatic two-candidate selection rule, and not planet probabilities.

## ESPRESSO positive control: consistency checks pass

`espresso/espresso_control.py` imports the corrected `FixedScan`, `FullNested`, `grid` and `scan` helpers from `development/olp34`. Its explicit nuisance design has an intercept, common linear and quadratic trends, and **two independent segment dummies**: rank 5 for three segment offsets, rather than a single numeric era slope. The linear FWHM model has rank 6. FWHM is centred within segment using the covariate alone. The nested smoother is refitted on every simulated outcome.

Independent re-binning exactly reproduces the saved tables from all 114 published quality-selected spectra: 97 nightly rows, with ESP18/ESP19/ESP21 counts 42/15/40. Inverse-variance means and `1/sqrt(sum(w))` errors match the declared rule. The calculation assumes independent formal errors within a night; it does not estimate correlated exposure noise or model FWHM measurement uncertainty beyond binning.

All four methods recover the known approximately 11.2-day signal. Template-matching nested/split yields 11.1858635 days and amplitude 1.34333 m/s. The reported 0.005 score is the **1/(199+1) Monte Carlo floor**, with no exceedances under each tested conditional null family; it is not a measured real-star false-alarm probability or a significance beyond that resolution. Calibration takes maxima over searched bands and the worst covariance family, but is not a survey-wide adjustment over stars, methods and reductions. No nominal regression parameter-count distribution is used to obtain these scores.

TM and CCF are correctly analysed as alternative reductions of the same spectra. They are not independent confirmations. This is a retrospective known-host control, not evidence about GJ798 or a blind discovery. One measured FWHM covariate plus conditional noise simulations does not reproduce Faria et al.'s joint RV/FWHM Gaussian-process inference. This audit independently checked source hashes, binning, design ranks, imports and saved results; it did not repeat the entire Monte Carlo calculation. Evidence: `espresso_audit_checks.json` and `audit_espresso.py`.
