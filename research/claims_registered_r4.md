# Registered claims, round 4 (OLP-3.1)

Written on 2026-12-06 before any star of the third pool was opened. The hash of this file is stored in
`results/FREEZE3.json` together with the hashes of the code, the retrained networks and the new training candidates.

## What is frozen

- **OLP-3.1**: the architecture and training recipe of OLP-3, trained on the 6,932 candidates of round 3 plus 5,001 new
  ones (`gen_train3.py`): planets with periods up to one baseline, design signal-to-noise 3 to 600, eccentricity up to
  0.7, two-planet systems; steady rotators (active regions that last for the whole baseline) as a new kind of
  negative; series thinned to between 35 and 100 nights. Development stars and synthetic stars only.
- Threshold tau = 0.609, set on held-out candidates of seven development stars by the rule of round 3 (one quarter of
  the negatives that the round-1 threshold alone accepts), counting only candidates inside the trained range.
- **Range guard, part of the detector**: for periods up to the baseline the networks decide; beyond it a signal is
  accepted only if it is below the round-1 false-alarm threshold and the OLP-2 rule confirms it.
- OLP (round 1), OLP-2 and OLP-3 (round 3) are run unchanged on the same candidates for comparison.

## Data roles

| Pool | Stars | Role |
|---|---|---|
| Development | 27 | training, tuning, controls |
| **Third** | 204 (35 to 59 nights; 68 archive hosts, 106 planets) | **blind test**; never opened before the freeze |
| Fresh (round 2) | 174 | check, **not blind**: its round-2 results led to the retraining |
| Round-1 test | 134 | check, **not blind** |
| Synthetic spot-model stars, seeds 9200 to 9399 | 200 | blind synthetic test |
| Synthetic steady rotators, seeds 9400 to 9599 | 200 | blind synthetic test (the generator is the one used in training, other seeds) |

## Claims and pass marks

Short-period grid: 4 periods x amplitudes of 0.75, 1.0, 1.5 and 3.0 times the scatter. Giant grid: 2 periods between a
twentieth of the baseline (at least 200 days) and two thirds of it x amplitudes of 5 and 20 times the scatter; the
first orbit circular, the second with eccentricity 0.4. Everything is re-learned on the data that contain the planet.
Intervals: 95 %, bootstrap over stars, 10,000 resamples. Activity-labelled = refuted, rotation, annual or long-term
(the round-1 definition).

| Id | Pool | Claim | Pass mark |
|---|---|---|---|
| U1 | third | Archive planets found at the round-1 threshold that OLP-3.1 accepts (the claim OLP-3 failed in round 3) | >= 0.80 |
| U2 | third | The same planets: OLP-3.1 accepts more than OLP-3 | strictly more |
| U3 | third | Activity-proxy null: share of stars with a false positive, OLP-3.1 relative to OLP | ratio <= 0.60 |
| U4 | third | Recovery, short-period grid, OLP-3.1 minus OLP | lower bound of the interval >= -3 points |
| U5 | third | Recovery, giant grid, OLP-3.1 minus OLP | >= -5 points |
| U6 | synthetic | Steady rotators: share of planet-free stars with a false alarm, OLP-3.1 | <= OLP and <= OLP-3 |
| U7a | synthetic | Spot-model stars: false-alarm share, OLP-3.1 | <= OLP |
| U7b | synthetic | Spot-model stars: recovery, OLP-3.1 minus OLP | >= -3 points |
| U8 | third | Recovery, giant grid, OLP-3.1 minus OLP-3 | lower bound of the interval > 0 |

## What would count against the retraining

- U1 failing again means the fault of round 3 was not the training range alone.
- U3 or U6 failing means the wider training set bought the giants at the price of the false positives.
- U4 failing means it bought them at the price of small planets.

## Not registered (description only)

The reruns on the fresh pool and on the round-1 stars, including the single cases AD Leo, HD 41248 c, GJ 581 d and
AU Mic; per-amplitude recovery; signals without a literature label; anything about the OLP-2 rule on the giant grid.
