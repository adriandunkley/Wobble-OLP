# OLP-3.3: full nested learner library and band-calibrated detection

Development experiment by Adrian Dunkley, 6 December 2026. Not a neural-vetter release or a blind stellar evaluation. Original records and main branch remain untouched. Code and results are experimental.

## Implementation

The prototype restores the original 15 learner configurations: four raw ridge, four raw-plus-GP-feature ridge, three raw RBF, three GP-feature RBF, and one 200-unit random-feature map. All velocity-based inner nuisance fits, stack estimation and outer prediction exclude the outer group and its purge region. Indicator smoothing is covariate-only and transductive. The historical iterative search, fitted jitter, data-dependent preprocessing and OLP-3 neural ensemble have not been ported or validated.

Two frequency-band alternatives standardise the peak within each of eight period bands using independent reference simulations. The joint detector selects among GLS, linear decorrelation and nested OLP. The split detector uses nested OLP below 200 days and GLS at or above 200 days. Monte Carlo calibration accounts for the entire selection and takes the largest p-value across three null families. Conditional validity requires exchangeability with at least one calibration family. The fourth family is an intentionally uncalibrated chirp stress test, not evidence of distribution-free control.

## Reproduce

From this directory, using Python 3.13.5:

```sh
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m pytest -q
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python band_experiment.py
OPENBLAS_NUM_THREADS=1 python harps_check.py /path/to/original/archive > harps_development.json
```

Four unit tests passed. The full library passed 15 perturbation checks across three prior HARPS development stars (487 nights), and 15 checks across three synthetic designs (208 nights). Max observed difference was zero. Fourteen of fifteen real-star folds and all synthetic folds had nonzero stacking coefficients. Fixed-smoother amplitude test passed; no claim is made about refitted amplitude.

## Experiment

Three fixed sampling designs of 48, 64, 96 nights. For each design, 80 reference and 199 independent calibration draws per each of three null families; 80 evaluation draws per each of four families. Evaluation phases and noise seeds differ from reference and calibration. Families share random seeds across scenarios/designs, so pooled counts are descriptive, not independent binomial trials. Four outcome rows per family: null, off-grid circular 17.3 d/2 m/s, near-rotation circular 41.7 d/2.5 m/s, eccentric giant at 0.35 baseline/6 m/s/e=0.4. Each injection fully refits the smoother. Highest-ranked peak only; frequency tolerance max(1.5/T, 2% of injected frequency). All methods use nominal family-wise alpha 0.05; realised false-alarm rates differ. This is a development comparison, not a comparison at exactly equal observed false-alarm rates.

Aggregate counts, denominator 960 per row (3 designs x 4 families x 80 draws):

| Outcome | GLS | LIN | Full nested OLP | Joint bands | Split bands |
|---|---:|---:|---:|---:|---:|
| Null acceptance | 11 | 12 | 5 | 24 | 21 |
| Short recovery | 0 | 0 | 0 | 305 | 300 |
| Near-rotation recovery | 6 | 7 | 4 | 0 | 0 |
| Giant recovery | 97 | 32 | 42 | 895 | 911 |

The split detector recovers 94.9% of the injected giants and 31.25% of short-period injections, with 2.19% pooled null acceptance. The uncalibrated chirp family has 9/240 null acceptances, 50/240 short and 225/240 giant recoveries. These are synthetic-only results, not a comparison against the published HARPS recovery rates. The global-max baselines are conservative because the simulated persistent activity can dominate one frequency band and thereby suppress genuine signals elsewhere. The near-rotation case remains unresolved; no method reliably recovers it. In the absence of independent activity information, a stable stellar sinusoid can be observationally indistinguishable from a circular planet at the same frequency.

## Remaining release gates

- Evaluate equal observed false-alarm operating points on fresh simulations, varying cadence, amplitudes, noise, periods, instrument eras and multi-planet systems. Add band-calibrated GLS-only and nested-only controls to isolate the contribution of band normalisation from detector choice.
- Test independent activity indicators or spectral information and an explicit abstention region for rotation/aliases. Do not force planet classification when evidence is insufficient.
- Port complete search and guard; validate full-pipeline nulls, including stopping and multiple candidates. Obtain enough simulations for a 0.001 target.
- Rebuild and retrain neural vetter with distinct star-level training, epoch selection, calibration and test partitions. Run a genuinely fresh evaluation only after external freeze and data provenance verification. Original 25–39-night proposed pool remains sealed.

No original manuscript numbers have been changed. No new planet, calibrated real-star false-alarm rate, or validated neural vetter is claimed.
