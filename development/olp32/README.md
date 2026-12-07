# OLP-3.2 development core

**Development only — do not treat as a release, frozen protocol, or validated neural ensemble.** Research by Adrian Dunkley. Original v3 archive and the main branch's audit remain unchanged.

This is a reduced six-learner (three ridge, three RBF) prototype of the detector, not a port of all 15 original learners, jitter fitting, adaptive iterative search, GP, or neural vetting stages. It corrects the particular held-out outcome dependency by fitting inner models, nuisance base regressions and stacking coefficients exclusively outside each outer group and its purge buffer. The guarantee is conditional on fixed covariates, errors, time stamps and base design; it does not cover data-dependent clipping, candidate selection, or later global fits.

## Reproduce

Python 3.13.5. From this directory:
```sh
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 python -m pytest -q
OPENBLAS_NUM_THREADS=1 python benchmark.py > reproduced.json
# Optional: original prepared data root, using three development stars only
OPENBLAS_NUM_THREADS=1 python benchmark.py /path/to/wobble > reproduced_with_dev.json
```

Actual outputs are recorded in results.json. Three unit tests passed. All 15 outer-fold perturbation checks passed across GJ514, HD20003 and GJ436 (487 nights in total). No new blind stellar pool was accessed. No model checkpoints loaded or retrained.

## Calibration experiments

One fixed synthetic 64-night sampling design, one short circular injection (approximately 17 d, 2 m/s) and one giant circular injection (approximately 480 d, 6 m/s), 299 calibration draws per family and 120 evaluation draws per scenario. Each null and injection refits the smoother. Frequencies are snapped to the grid for this pilot. Target family-wise alpha 0.05, not 0.001.

| Scenario | Method | Null detections /120 | Short recovery /120 | Giant recovery /120 |
|---|---|---:|---:|---:|
| Matched | GLS | 1 | 0 | 120 |
| Matched | Nested OLP | 3 | 77 | 120 |
| Matched | Raw max of both | 1 | 4 | 120 |
| Matched | Multi-family Bonferroni | 0 | 0 | 120 |
| Extra steady rotation | GLS | 11 | 0 | 95 |
| Extra steady rotation | Nested OLP | 119 | 0 | 120 |
| Extra steady rotation | Raw max of both | 81 | 0 | 116 |
| Extra steady rotation | Multi-family Bonferroni | 4 | 0 | 56 |

Single-family calibration catastrophically fails on omitted persistent rotation. Taking the largest empirical p-value across two simulated null families per detector, and applying Bonferroni at 0.025 per detector, reduces null acceptances in this specific scenario but destroys short-period recovery. This was explored after the first pilot, not a blind independent validation of the revised design. These are fixed-sampling, synthetic, illustrative results, not estimated HARPS detection or false-alarm rates. The smallest p-value available with 299 draws is 1/300; 0.001 cannot be resolved. No method should be certified at that level.

## Decisions and release gate

1. Port the nested construction to the full original learner library. Fix all outcome-dependent preprocessing, global residual/weight tuning, adaptive search and guard paths or explicitly restrict the claim. Test held-out perturbations end to end on pre-specified designs and test a broken twin.
2. Investigate independent short/long-period candidate channels; compare calibrated detection on identical false-alarm targets. Extend nulls to different sampling patterns, activity cycles, unseen rotation periods and amplitudes, instrumental offsets, correlated noise and multi-planet injections. Distinguish genuine identifiability limits from calibration shortcomings.
3. Retrain the multimodal vetter on corrected candidates. Separate training, epoch selection, threshold calibration and an untouched test set by star. Repeat the shuffled-label control on an independent partition. Use tensor-only checkpoints.
4. Reconstruct raw archive and training data, pin dependencies, preserve original manifests. Run regression checks on previously opened cohorts; they cannot be called blind.
5. Register and externally timestamp the complete corrected pipeline before opening any new pool. Do not open the proposed 25–39 raw-night pool until the release gate is met. In addition to sparse HARPS, seek an independent instrument/sample. See proposed_protocol.md.

No numerical result in the original manuscript has been replaced. The main branch is still under its original publication hold.
