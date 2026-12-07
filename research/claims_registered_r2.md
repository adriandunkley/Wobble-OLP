# Registered claims, rounds 2 and 3 (OLP-2 and OLP-3)

Written on 2026-12-06 before any star of the fresh pool was opened. The hash of this file is stored in
`results/FREEZE2.json` together with the hashes of the code, the trained networks and the training set.

## What is frozen

- **OLP-2**: round-1 orthogonal-learner periodogram, plus (i) a guard that switches the learner off for a star
  when it does not lower the fitted white-noise term, (ii) four physics tests on every signal below a false-alarm
  level of 0.001 (indicator counterpart, strict periodicity, planet-protected Gaussian-process evidence,
  rotation harmonic), (iii) a rule with thresholds `BIC_MIN = 20`, `COH_P_MIN = 0.001`,
  `COUNTERPART_MAX = 1.25`; the rotation-harmonic veto is off (`ROT_TOL = 0`) because on the development
  candidates it removed more planets than false positives, (iv) a final pass that tests every strong signal again
  with the other strong signals in the model.
- **OLP-3**: candidates down to a false-alarm level of 0.05; each is scored by an ensemble of five multimodal
  networks (periodogram CNN, phase-fold CNN, coherence-track GRU, physics-scalar MLP, fusion layer); accepted
  when the mean score is at least tau = 0.6555. tau was set on candidates from seven held-out development stars so
  that OLP-3 accepts one quarter of the known negatives that the round-1 threshold alone accepts.
- Training set: 6,932 candidates from the 27 development stars and synthetic stars (`gen_train.py`), no other star.

## Data roles

| Pool | Stars | Role |
|---|---|---|
| Development | 27 | all tuning, training, operating points, controls |
| Fresh | 174 (57 to 98 nights) | **blind test**; never opened before the freeze |
| Round-1 test | 134 | second check, **not blind**: their round-1 results were read before OLP-2 and OLP-3 were designed; nothing was tuned on them |
| Synthetic, seeds 9000 to 9199 | 200 | blind synthetic test (round-1 generator, unused seeds) |

## Claims and pass marks

Recovery = share of added planets recovered with everything re-learned on the data that contain the planet
(4 periods x amplitudes of 0.5, 0.75, 1.0 and 1.5 times the scatter, one phase per star). Intervals: 95 %, bootstrap
over stars, 10,000 resamples. "OLP" is the round-1 detector, unchanged.

| Id | Pool | Claim | Pass mark |
|---|---|---|---|
| R1 | fresh | Activity-proxy null: share of stars with at least one accepted signal, OLP-2 relative to OLP | ratio <= 0.60 |
| R2 | fresh | OLP-2 pays a bounded price in recovery: OLP-2 minus OLP | >= -12 points |
| R3 | fresh | Activity-proxy null: OLP-3 relative to OLP | ratio <= 0.60 |
| R4 | fresh | OLP-3 does not lose recovery against OLP | lower bound of the interval >= -3 points |
| R5 | fresh | OLP-3 recovers more than OLP-2 | lower bound of the interval > 0 |
| R6a | fresh | Archive planets found at the round-1 threshold that OLP-2 confirms | >= 0.70 |
| R6b | fresh | The same planets, accepted by OLP-3 | >= 0.80 |
| R7a | synthetic | Share of planet-free stars with a false alarm: OLP-2 and OLP-3 | each <= OLP |
| R7b | synthetic | Recovery, OLP-3 minus OLP | >= -3 points |
| R8 | round-1 test | Activity-labelled signals accepted (round 1: GLS 40, OLP 32; round-1 mark was 30) | OLP-2 <= 20 and OLP-3 <= 20 |
| R9 | fresh + round-1 test | OLP-3 score separates archive planets from activity-labelled signals | AUC >= 0.85 |

The activity-proxy null: one activity indicator of the star (H-alpha, else dLW, else R'HK) is scaled to the
velocity scatter and searched as if it were the velocity series, with the remaining indicators as covariates. No
planet can be in it, so every accepted signal is a false positive on real stellar activity.

## What would count against the method

- R4 failing means the networks buy their false-positive rejection with lost planets, as the Gaussian process did
  in round 1.
- R1 or R3 failing means the vetting does not transfer from development stars and synthetic activity to real
  activity on unseen stars.
- R8 failing leaves the round-1 failure (C6) open.

## Not registered (reported as description only)

Per-amplitude recovery; which test set a signal aside; signals without a literature label; single famous cases;
the embedding analysis (nearest neighbours, linear probe, comparison with other embeddings).
