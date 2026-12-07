# Wobble-OLP 3.5: expanded HARPS analysis, ESPRESSO control and neural audit

**Adrian Dunkley. Research checkpoint, 6 December 2026, Jamaica.**

**Study types:** empirical retrospective analysis and labelled simulation. **Disposition:** REVISE. The reserved stellar pool remains unopened; the main branch remains on publication hold.

## 1. What this checkpoint establishes

The work extends the earlier 30-star exercise to all 551 target names in the three previously opened HARPS cohorts, recovers and verifies the original preparation from the raw archive, tests the detector on published ESPRESSO observations of Proxima, fits conditional Keplerian models to GJ798, and rebuilds the neural vetter from its recovered architecture. These tasks produce reproducible research results and identify specific failure modes. They do not establish a new planet or a general advantage over the baseline periodograms.

The central question is whether the corrected detector and vetter retain catalogue-period signals while rejecting activity and sampling effects when the analysis expands beyond the small OLP3.4 sample. The empirical comparison measures catalogue-period matches, exploratory simulation scores and descriptive candidate diagnostics. The neural comparison measures recovery and false-positive behaviour in a specified simulator, including incorrect-period peaks. Neither estimand is the real-world probability that an unmatched signal is a planet.

The most useful advances are the exact raw-data reproduction and the external-instrument positive control. GJ798 weakens under the rebuilt activity preparation. The neural work exposes a misleading initial evaluation, repairs its implementation and label definition, and preserves the failed run alongside the corrected results. The evidence supports continued development with the limitations stated below. All numerical claims in this report map to the output files in Section6 and the claim-evidence table.

## 2. HARPS preparation and the expanded search

### Exact reproduction of the earlier inputs

The downloaded HARPS RVBank ZIP has SHA-256 `9218ebd833f8971dcf304c7a6d9835de1c988dc5faae131f3eb939c7b9682586`, matching the source recorded by the earlier study. The original v3 preparation code was recovered from the research folder and run against that archive. It reproduced all 551 kept/rejected decisions, all 539 retained nightly counts and every array in the 30 supplied OLP3.4 NPZ files exactly. This closes the missing-raw-input preparation check for these cohorts. It does not retroactively validate the earlier leaking stacker, its neural weights or its planet classifications. Evidence: [legacy preparation verification](harps/verification/legacy_preparation_verification.json).

The new reconstruction intentionally differs from the historical one. It uses the published quality flags, finite values and positive formal uncertainties; it removes the previous velocity clipping and formal-error ceiling. Indicators must satisfy the frozen coverage rule and are centred/scaled using indicator values. Nightly means use inverse formal variance, with the night identified by floor(BJD). All 551 previously named targets meet the new minimum of 35 nights and a 30-day span. Their full prepared series contain52,198 nightly rows. These targets include27 historical development stars and12 previously rejected targets; the enlarged denominator must therefore be kept separate from the539 historically retained stars.

For computation, the screen uses at most250 nights per star, chosen at evenly spaced chronological ranks without inspecting velocities. The cap affects22 stars. Every method uses the same selected nights for a given target; the full series are retained in the input archive. The cap reduces information and is part of this checkpoint's scope. It is not presented as equivalent to analysing every available night. Exact per-star counts, exclusions, hashes and covariate names are in [preparation.csv](harps/preparation.csv) and [preparation.json](harps/preparation.json).

The initial reconstruction used BJD2457163 for the HARPS fibre-change boundary. Comparing it with the recovered source identified a discrepancy on12 nights in12 stars. The boundary was corrected to 2457170 before interpreting survey candidates. The initial protocol, explicit amendment and corrected protocol are retained. Completed calculations were reused only when their exact input hash still matched; affected stars were recomputed. GJ798 and HD103720 were unaffected by this boundary correction. This is a documented implementation amendment, not an untouched prospective registration.

### Detector comparison and what its scores mean

The four methods are GLS, simultaneous linear activity decorrelation (LIN), the corrected15-learner nested OLP, and a split detector using nested OLP below200days and GLS above it. The nested implementation excludes each outer time group and its purge region from the base learners and from the inner stacking fits that predict that group. Outcome perturbation tests check this property directly. The transformation is applied to the velocities, nuisance design and sinusoidal design. Some fitted stacking weights can be zero; when the whole smoother is zero the method reduces to GLS, rather than failing numerically.

Each method selects one peak in each of eight period bands from2days to the target baseline. The methods see no catalogue periods during scanning. A subsequent2% relative-period match uses the same archived NASA Exoplanet Archive snapshot as OLP3.4. Catalogue matching remains incomplete for undetectable planets, aliases, near periods and multi-planet systems, and a period agreement alone does not identify the physical cause of a signal. The sample itself consists of stars already used by the project and is not a fresh blind population sample.

The complete screen produced17,556peak rows from50,220selected nights, with551successful targets and no numerical failures. Eight targets had no nonzero stacking folds and therefore used an identity residualisation. The pooled denominator includes385eligible catalogue planets.

| Method | Period matches /385 | Matches at model p<=0.05 | Unlabelled peaks at p<=0.05 |
|---|---:|---:|---:|
| GLS | 200 | 110 | 29 |
| LIN | 197 | 115 | 38 |
| Nested OLP | 184 | 102 | 45 |
| Split OLP/GLS | 184 | 100 | 40 |

On the524non-development targets, the eligible denominator is353planets. The corresponding period-match/threshold-match counts are180/96forGLS,179/103forLIN,167/90fornestedOLP and166/87for the split detector. The comparisons do not support overall superiority of the corrected OLP methods. "Unlabelled" means the fixed annotation did not assign a catalogue or activity label; it does not mean previously unknown or planetary. Post-scan checks include a known HD103720 alias, literature activity signals, revised published periods and at least one binary-scale amplitude.

Evidence: [full survey summary](harps/summary.json), [annotated peak table](harps/candidates.csv), [eligible catalogue periods](harps/eligible_planets.csv), and [survey reproduction notes](harps/README.md). Matched-period and threshold counts are descriptive results of this specified retrospective screen. They are not occurrence rates or a test of population-wide superiority.

Per star, the exploratory score uses three fitted conditional null families: white noise, a quasi-periodic covariance and a persistent periodic covariance. Each family has20reference draws and59calibration draws. The smoother and scan are refitted on each simulated series; the statistic includes the maximum over period bands. The worst-family rank score has a minimum of1/60. The null covariances and nuisance parameters are estimated from the same observed series and may all miss real stellar or instrumental behaviour. The score therefore remains model-based and is not an independently established real-star false-alarm probability.

The report also computes Bonferroni values over2,204star-method combinations. At this simulation resolution, even the smallest possible score becomes1 after the adjustment is capped at1. Thus no survey-wide discovery follows from these scores. Increasing the number of simulations would improve numerical resolution, but would not by itself validate a misspecified null. The peak tables remain a documented follow-up list.

## 3. An independent instrument and the missing GJ798 measurements

### Proxima provides a concrete ESPRESSO control

The published Faria et al.2022 CDS table supplies114quality-selected ESPRESSO observations of Proxima. Its authors had already excluded three spectra for instrumental problems. This checkpoint applies no further clipping, then forms97inverse-variance nightly means for each reduction. The input retains the authors' ESP18, ESP19 and ESP21 segment labels and fits separate velocity offsets, plus common linear and quadratic time terms. The activity covariate is FWHM, centred within instrument segment using FWHM alone. The exact data and its provenance are bundled in [ESPRESSO inputs](espresso/inputs/proxima_espresso_metadata.json). [1]

The primary series uses template-matching radial velocities. CCF velocities provide a sensitivity analysis of the same spectra. They are never concatenated or counted as another independent dataset. The search uses the full2-day-to-baseline grid and the same detector definitions; catalogue information is used only after peak selection. For this one known-star control, each null family has 59 reference draws and 199 calibration draws.

| Method | Template-matching period, days | Fitted amplitude, m/s | Exploratory model score |
|---|---:|---:|---:|
| GLS | 11.183372 | 1.4108 | 0.005 |
| LIN | 11.182257 | 1.3828 | 0.005 |
| Nested OLP | 11.185864 | 1.3433 | 0.005 |
| Split OLP/GLS | 11.185864 | 1.3433 | 0.005 |

All four methods recover a peak near the archived11.184650-day period of Proxima b. The CCF analysis also recovers this period, with fitted values between11.1874 and11.1905days. The value0.005 is the Monte Carlo floor here, not a claim of99.5% planet probability. This is a useful known-planet recovery using another instrument. It neither confirms GJ798 nor reproduces Faria et al.'s joint Bayesian Gaussian-process analysis. Evidence: [ESPRESSO candidates](espresso/results/espresso_candidates.csv) and [complete control output](espresso/results/espresso_results.json).

### GJ798 has a published PFS lead but no recovered epoch table

Tuomi et al.2019 list25PFS measurements for GJ798, together with27HARPS measurements, in Table8. The paper and its source archive were inspected, but the actual PFS epochs, velocities and uncertainties were not recovered from the public files or targeted searches. The independent GJ798 test is therefore DATA BLOCKED. This finding concerns access to a usable series; it does not mean that independent observations do not exist. [2]

The bounded archive checks found FEROS and XSHOOTER data, each confined to one observing night. The16measurements recovered from a Gaia radial-velocity standards catalogue all have the HARPS instrument code and are not an independent instrument. An inaccessible HARPS-N endpoint is recorded as an access failure. Other negative catalogue and position searches are kept with their actual query scope. The sources, returned rows, checksums and access distinctions are in [external evidence](external/GJ798_external_evidence.json) and [data-access notes](external/README.md).

## 4. GJ798 orbital sensitivity and the HD103720 alias

### The tentative GJ798 orbit depends on the activity model

The reconstructed GJ798 input retains the same65times, velocities, formal errors and era labels as the original prepared input. Its activity-covariate preparation differs. In the full screen, LIN selects27.132572days with amplitude1.5815m/s and exploratory score0.10, compared with the earlier score0.05. Nested OLP instead selects approximately26.7088days with score0.25; split OLP has score0.2667. This is sensitivity to preparation and modelling of the same observations, rather than a new independent test. The RHKp counterpart flag is heuristic and does not establish a stellar-activity origin.

Separate orbital fits profile the nuisance coefficients jointly with the sinusoidal or Keplerian coefficients and estimate a nonnegative additional Gaussian jitter term in every model, including the null. The local period search is restricted to24-30days around the previously selected signal. Circular models are compared with eccentric models limited to e<=0.3 and e<=0.8. Optimiser starts, fitted parameters, BIC values and residuals are retained. The checks include the circular limit of Kepler's equation and recovery of a supplied orbit from its linear coefficients.

| Rebuilt HARPS fit | Period, days | Amplitude, m/s | Eccentricity | Interpretation |
|---|---:|---:|---:|---|
| Circular, no activity coefficients | 26.700349 | 1.5907 | 0, fixed | Alternative local frequency |
| Circular, with activity coefficients | 27.126832 | 1.6088 | 0, fixed | Conditional activity model |
| Eccentric, with activity coefficients | 27.104233 | 1.8994 | 0.5438 | Sensitivity fit; eccentricity unconfirmed |
| Circular, pre-upgrade nights only | 29.942188 | 1.4558 | 0, fixed | Sampling and nuisance sensitivity |

![GJ798 model sensitivity](orbits/figures/GJ798_model_sensitivity.png)

Removing the two post-upgrade nights changes the preferred local period even though the fixed27.13-day amplitude remains similar. The eccentric fit adds flexibility, but its BIC is less favourable than the circular activity model after the parameter penalty. Both findings argue against reporting a uniquely determined orbit. BIC itself is descriptive here: the frequency region was selected after the earlier survey, residual correlation is simplified, and eccentricity and jitter have boundary behaviour. Evidence: [model comparison](orbits/results/orbit_model_comparison.csv) and [complete orbital output](orbits/results/orbit_results.json).

At the old fixed27.131893-day period, the rebuilt activity fit gives K=1.6032m/s. Its499draw parametric bootstrap gives amplitude percentiles1.110,1.656and2.237m/s at2.5%,50%and97.5%. These quantify sampling under the fitted diagonal Gaussian-plus-jitter model at a fixed, selected frequency. They are not a search-adjusted interval and do not account for model uncertainty. Leave-one-night-out fitted amplitudes range from1.261to1.690m/s.

If that signal were a planet, adopting Luck2018's stellar mass of0.57solar masses gives a circular-orbit minimum mass of about5.18Earth masses and semimajor axis0.1465au. The full-period circular fit gives approximately5.20Earth masses. These are conditional dynamical conversions, not a measured new planet mass. The source's0.56-0.58solar-mass model values are a model range, not a Gaussian measurement error. The Gaia parallax in the recovered target row gives a simple inverse-parallax distance of12.3414pc, about40.25light-years, before parallax-systematic corrections. [3,4]

The literature rotation constraint also leaves an activity interpretation open. Houdebine et al.2016 give a projected P/sin(i) estimate of21.70days with asymmetric3-sigma bounds of-6.60/+15.00days. It derives from rotational line broadening and radius, not a measured photometric period. It cannot exclude activity near27days. [5]

### The HD103720 extra peak collapses after the known orbit

The rebuilt HD103720 data give a known-orbit fit near4.555789days, with amplitude87.38m/s and a fitted eccentricity near0.093. Conditioning on that orbit's nonlinear shape while jointly refitting the remaining linear terms and jitter reduces the prior5.435125-day peak from54.05to1.79m/s. The original preparation gives the same qualitative result,49.83to2.66m/s. These amplitudes differ from the earlier fixed-error sinusoidal check because the current fits include estimated jitter and an eccentric known-orbit model. Evidence: [HD103720 diagnostic](orbits/results/HD103720_alias.json).

The collapse supports treating the5.435-day feature as leakage or an alias of the known signal in this analysis. It provides a useful adverse case for the neural vetter. The added-peak fit holds the known orbit's period, eccentricity and reference anomaly fixed; it is a diagnostic rather than a fully marginalised multi-planet inference.

## 5. Neural retraining, failed controls and the corrected run

### The first rebuild exposed a misleading evaluation

The original v3 code was recovered, including its five-member fusion architecture with periodogram and phase convolutional branches, a bidirectional recurrent amplitude-track branch and scalar features. Fresh training used corrected nested-OLP candidate views, rather than loading the historical weights. The original architecture was retained, while invalid analytic-FAP features and the training data generation were changed. This is a rebuilt experiment, not an exact replay of the old checkpoint.

The first run generated1,944simulated series on27development-star cadences and selected3,888candidate peaks. Star identities were separated into14training,3tuning,4calibration and6test groups. The feature scaler used training rows only. Null series combined a specified range of white, correlated and persistent activity-like signals; positive series added simulated planetary signals. These are simulator labels, not classifications of real catalogue nonhosts as planet-free.

Its headline candidate AUC of0.9864 concealed failures. On216null test series the fusion model accepted21, a9.72%false-positive fraction, while logistic regression accepted7, or3.24%. Fusion recovered171of216injected signals, compared with165for logistic regression. However, incorrect-period peaks from injected series had label-1 and were excluded from training and AUC. The audit found that fusion accepted a wrong-period candidate in136of216injected series. This omitted task is directly relevant to alias rejection.

The audit also found underdetermined local amplitude-track fits: blocks with12or13points could contain15fit columns. Their pseudoinverse-derived uncertainty features lacked a defensible interpretation. Finally, a shuffled-label control had AUC0.2517. It met the frozen one-sided rule AUC<=0.6, but reversing its ranking produces0.7483. That result is not evidence of chance-level information. The real HD103720 alias received a score near0.99982. All initial code, arrays, weights, scores and failure assessments are preserved in [initial run](neural/initial_run/).

### The repair was frozen before a second evaluation

The corrected run replaces the local track regressions with one global joint nuisance-and-segment fit. It checks rank and residual degrees of freedom and masks unidentifiable cases. Independent calculations reproduced the joint fit and its standard errors to floating-point precision, including a deliberately rank-deficient test. Every selected incorrect-period peak is now a negative example; a selected peak is positive only when a planet was injected and the selected period lies within2%of its injected period.

The network architecture, training settings and threshold rule were kept fixed. The27original development cadences retain their original roles, with the old test now explicitly a regression check. Six additional cadences were chosen deterministically from the already opened non-development targets before generating their new simulated outcomes: HD457, HD221638, HD87109, HD89839, GJ9527 and GJ9201. They exclude GJ798 and HD103720 and do not touch the reserved stellar pool. These groups test transfer within the simulator; they are not a new blind sample of real planet discoveries.

The corrected experiment generated2,376simulated series and4,752fully labelled selected peaks across33cadences. All4,752track fits passed the rank check, with at least22residual degrees of freedom. Its fresh test has216null and216injected series on the six held-out cadence groups.

| Fresh-cadence test metric | Fusion network | Logistic baseline |
|---|---:|---:|
| Candidate ROC AUC | 0.9451 | 0.9310 |
| Correct-period recovery | 161/216 (74.54%) | 159/216 (73.61%) |
| Null series with an accepted peak | 57/216 (26.39%) | 57/216 (26.39%) |
| Injected series accepting a wrong period | 76/216 (35.19%) | 80/216 (37.04%) |

Both models exceed the nominal5%calibration target on the fresh cadences. For fusion, the star-bootstrap95%percentile interval for the null acceptance fraction is5.09%-48.15%, based on only six groups. The fresh series have41-90nights, whereas the training and calibration groups all use90; the observed failure therefore includes transfer to more sparsely sampled cadences. This identifies a domain-shift concern, not proof that cadence alone causes the error.

The corrected shuffled-label control has AUC0.6481 and fails its frozen<=0.6rule. Because it uses one shuffled training replicate with true tuning-label checkpoint selection, it is a diagnostic rather than an exchangeable permutation test. The repaired model rejects the specific HD103720 alias, scoring it0.000471against its0.096912simulation threshold, while the known4.5557-day signal scores0.99951. That local success does not outweigh the failed transfer and control results. The initial and corrected AUCs are not directly comparable because the label task and test groups changed. No further outcome-driven tuning was performed.

Evidence: the corrected [neural results](neural/results.json), its frozen [protocol](neural/protocol.json), [validation assessment](neural/validation_assessment.json), and the independent [audit](review/neural_audit.md). Candidate AUC, series-level recovery, null-series false-positive fraction and incorrect-period acceptance answer different questions and are reported separately. Group bootstrap intervals use stars as the resampling unit; six fresh groups provide limited information about transfer.

Neural scores remain uncalibrated as real planet probabilities. A simulated periodic component with a known label is easier to define than a weak real RV signal mixed with unmodelled activity, instrumental systematics or another planet. The known-alias check therefore remains a required adverse case, irrespective of simulator AUC. No weights from either run are promoted as a validated discovery classifier.

## 6. Reproduction, evidence and the remaining decision

The package preserves code, configuration hashes, per-star input hashes, prepared full and capped inputs, all peak tables, orbital fits, ESPRESSO source rows, simulation labels, safe-array neural weights, predictions, figures, run logs and audits. The initial protocol and amended versions remain visible. Historical results in the earlier directories were not rewritten.

The source and small outputs are versioned on `olp-3.2-development`. Complete packages and the simulation views are supplied in the existing research Drive folder. The full raw archive can be reacquired from its recorded public URL and checked against its digest. The scripts fail when required input files are missing; they do not replace observed data with invented values. [Reproduction instructions](REPRODUCE.md) give commands relative to this checkpoint. The environment record identifies the executed Python, NumPy, SciPy, pandas, Matplotlib, scikit-learn and PyTorch versions.

Verification includes exact legacy preparation recovery, nested outer-group perturbation checks, a repeated single-star screen, input-hash consistency, Keplerian identity and coefficient-recovery checks, an independent ESPRESSO rebin, separated neural star groups, train-only scaling and safe-weight replay. These checks establish specified computational properties. They do not supply external peer review or validate all astrophysical assumptions. The audit and editorial records distinguish executed checks from planned work.

The practical next input for GJ798 is the published PFS epoch table, including timestamps and their time system, velocities, formal errors, instrument configurations and available activity indicators. A fixed-frequency transfer test should be declared before inspecting those measurements. Without it, this checkpoint supplies conditional modelling and an explicit data-access gap. The next pipeline release also requires a null-calibration design with adequate survey-wide resolution and validation against activity patterns outside the training simulator. Opening the reserved stellar pool now would spend that independent evaluation on an unfinished detector.

**AI-use statement.** ChatGPT and cooperating AI agents assisted with retrieval, coding, execution, code review and documentation. These reviews are internal computational checks. Adrian Dunkley remains responsible for scientific claims, authorship and any external submission. No manuscript or discovery claim was submitted in this task.

### Sources

[1] Faria, J. P., et al.2022. *A candidate short-period sub-Earth orbiting Proxima Centauri*. Astronomy & Astrophysics658,A115. [Paper DOI](https://doi.org/10.1051/0004-6361/202142337); [official ESO manuscript](https://www.eso.org/public/archives/releases/sciencepapers/eso2202/eso2202a.pdf); [CDS dataset](https://doi.org/10.26093/cds/vizier.36580115). Section2 documents instrument offsets and exclusions. The published table supplies the114epochs.

[2] Tuomi, M., et al.2019. *Frequency of planets orbiting M dwarfs in the Solar neighbourhood*. [arXiv:1906.04644v2](https://arxiv.org/abs/1906.04644v2), Table8. The count of25PFS observations is a published observation inventory; the epoch data were not recovered.

[3] Luck, R. E.2018. *Abundances in the Local Region. III. Southern F, G, and K Dwarfs*. The Astronomical Journal155,111. [DOI](https://doi.org/10.3847/1538-3881/aaa9b5), Table2, HD196877; CDS J/AJ/155/111/table2. The extracted row is retained.

[4] Gaia DR3 catalogue, CDS I/355/gaiadr3, source6471497502884511232. The exact query and returned row are retained in [Gaia source data](external/gaia_dr3_gj798.tsv). [SIMBAD target record](https://simbad.idia.ac.za/simbad/sim-id?Ident=HD%20196877) verifies aliases and the EDR3 parallax attribution.

[5] Houdebine, E. R., et al.2016. *Rotation-Activity Correlations in K and M Dwarfs. I. Stellar Parameters and Compilations of v sin i and P/sin i for a Large Sample of Late-K and M Dwarfs*. The Astrophysical Journal822,97. [DOI](https://doi.org/10.3847/0004-637X/822/2/97), Table7; the catalogue identifies the quoted bounds as3-sigma.

[6] Trifonov, T., et al.2020. *A public HARPS radial velocity database corrected for systematic errors*. Astronomy & Astrophysics636,A74. [DOI](https://doi.org/10.1051/0004-6361/201936686); [author manuscript](https://arxiv.org/abs/2001.05942); [data repository](https://github.com/3fon3fonov/HARPS_RVBank). This checkpoint identifies its actual source bytes by the recorded ZIP hash and does not claim to have downloaded a different newer velocity release.

[7] NASA Exoplanet Archive. *Planetary Systems Composite Parameters*. [Dataset DOI](https://doi.org/10.26133/NEA13). The supplied snapshot was retrieved on6December2026 at18:21:24UTC and has SHA-256 `97ccfd3bfbfa30bdd77c7713d9ecf8220fec1e5a183f87dc3cc57f578114838b`. Matching uses this snapshot, not an unversioned assertion about current planet status.

[8] Hara, N. C., and Ford, E. B.2023. *Statistical Methods for Exoplanet Detection with Radial Velocities*. Annual Review of Statistics and Its Application10,623-649. [DOI](https://doi.org/10.1146/annurev-statistics-033021-012225). Methodological context for uneven sampling, correlated signals and detection versus parameter estimation.

[9] Hara, N. C., Boue, G., Laskar, J., and Delisle, J.-B.2019. *Bias and robustness of eccentricity estimates from radial velocity data*. Monthly Notices of the Royal Astronomical Society489,738-762. [DOI](https://doi.org/10.1093/mnras/stz1849). Context for noise-model and eccentricity-estimation limits; the present fitted values are this checkpoint's own results.
