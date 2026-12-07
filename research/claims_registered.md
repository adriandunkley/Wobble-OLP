# Registered claims: orthogonal-learner periodogram (OLP)

Fixed before any test star was opened. The code, the settings, the label tables and this file are hashed in
`results/FREEZE.json`. Test stars are the 134 HARPS RVBank targets with at least 100 raw nights whose name hash is
not a development star (`config.is_dev`). Simulation claims use fresh seeds 5000 to 5199, never run before the freeze.

Methods compared (all through one least-squares engine, detection at Baluev false-alarm probability below 0.001):
GLS; LIN (indicators and observing covariates as linear terms); GP (quasi-periodic Gaussian process, time scales
learned from activity indicators); OLP (cross-fitted stacked learner of indicators, velocities and trial sinusoids both
residualised); OLP+GP (OLP followed by the GP); NAIVE (same learner fitted in-sample and subtracted from the
velocities only).

Statistics are those of `code/analyse.py`. Intervals are 95 % bootstraps over stars (10,000 resamples).

| Id | Claim | Statistic | Passes if |
|---|---|---|---|
| C1 | OLP recovers more injected planets than linear decorrelation | mean per-star difference in recovery rate, OLP minus LIN, frozen grid | lower bound of interval above 0 |
| C2 | OLP recovers more injected planets than GLS | same, OLP minus GLS | lower bound above 0 |
| C3 | Adding the learner in front of a GP recovers more injected planets than the GP alone | same, OLP+GP minus GP | lower bound above 0 |
| C4 | The orthogonal estimator returns injected amplitudes; the naive plug-in shrinks them | median over stars of the per-star median amplitude response, refit mode | OLP within 0.97 to 1.03 and NAIVE below 0.95 |
| C5 | OLP keeps the archive planets that GLS finds | distinct uncontroversial archive planets detected, OLP divided by GLS | ratio at least 0.90 |
| C6 | OLP reports fewer activity-labelled signals than GLS | detections labelled refuted, rotation, annual or long-term, OLP divided by GLS | ratio at most 0.75 |
| C7 | OLP lowers the unexplained scatter | median over stars of fitted extra white noise, OLP divided by GLS | upper bound of interval below 1 |
| C8 | On synthetic active stars without planets OLP rarely raises a false alarm | share of 200 null simulations with at least one detection | OLP at most 0.10 and at most a quarter of the GLS share |
| C9 | On synthetic active stars OLP recovers planets at least as well as linear decorrelation (non-inferiority, margin 0.05) | mean paired difference in recovery, OLP minus LIN | lower bound above -0.05 |

## Known weakness seen in development (reported whatever the test shows; not a pass or fail claim)

On the 27 development stars OLP returned more signals with no literature label (14) than GLS (9) or linear
decorrelation (6). These cannot be adjudicated with the data used here. The test-set counts will be reported for
every method next to the claims.

## Development rehearsal (27 stars; not evidence)

Recovery rate: GLS 0.713, LIN 0.704, GP 0.672, OLP 0.756, OLP+GP 0.718, NAIVE 0.662.
OLP minus LIN +0.051 (0.036 to 0.069). Response: OLP 0.996, NAIVE 0.873.

Why C9 is a non-inferiority claim: in the synthetic stars the activity velocity is close to a linear function of the
simulated indicators by construction, so linear decorrelation is near its best there. Two development batches gave
OLP minus LIN of +0.13 (45 stars, before cross-fitted stacking) and +0.03 (40 stars, final code).
Development simulations with the final code (40 stars): share of null data sets with a detection GLS 0.68, LIN 0.05,
GP 0.10, OLP 0.08, OLP+GP 0.03.

## Rules

1. No change to code, settings or label tables after the freeze. Any change is an amendment, logged with time and
   reason in `logs/deviations.md`, and voids the affected claim unless made before the test output was read.
2. A star whose run fails is listed in `results/failures_*.txt` and counted.
3. All nine outcomes are printed in the paper, passed or failed.
4. Analyses not listed above are labelled exploratory.
