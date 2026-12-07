# OLP 3.5 research checkpoint

Adrian Dunkley · 6 December 2026 · **REVISE**

This checkpoint expands the corrected detector to 551 previously opened HARPS targets, verifies the historical input preparation, runs an ESPRESSO positive control, fits conditional orbital models and rebuilds the neural vetter. It does not establish a new planet or an overall advantage over the baseline methods.

Start with [the research report](RESEARCH_REPORT.md), then use [the reproduction guide](REPRODUCE.md). The [claim–evidence table](claims_evidence.csv) maps the central findings to saved outputs. Protocols, amendments and failed experiments remain in the package.

| Workstream | Executed outcome | Evidence |
|---|---|---|
| HARPS reconstruction | All 551 historical eligibility decisions, 539 retained nightly counts and every array in 30 supplied historical inputs reproduced exactly | `harps/verification/legacy_preparation_verification.json` |
| Expanded survey | All 551 targets completed; 17,556 selected peaks; no survey-wide adjusted pass | `harps/summary.json`, `harps/numerical_outputs.zip` |
| ESPRESSO control | All four methods recovered the published Proxima b period from 97 nightly means | `espresso/results/espresso_results.json` |
| GJ798 | Same HARPS velocities; the linear model score weakened from 0.05 to 0.10 under the changed covariate preparation | `harps/summary.json`, `orbits/results/orbit_results.json` |
| Independent GJ798 observations | Published inventory lists 25 PFS observations; no usable epoch RV table recovered | `external/GJ798_external_evidence.json` |
| Neural rebuild | Wrong-period labels and track fits repaired; fresh-cadence null acceptance still 57/216 (26.39%) against a nominal 5% target | `neural/results.json`, `neural/validation_assessment.json` |

The reserved stellar pool remains unopened. No weights are promoted as a validated discovery classifier. Original study records are preserved, and the main branch remains on publication hold.

## Files and access

- [Main research folder](https://drive.google.com/drive/folders/1iZfwfoGTB3lR2ipD8CwwXFKQ6VLcWZPu)
- [OLP 3.5 follow-up folder](https://drive.google.com/drive/folders/10F9jK_qVEspkle5ES9HpEJS-j7_VgMcn)
- [Development branch](https://github.com/adriandunkley/Wobble-OLP/tree/olp-3.2-development/development/olp35)

Download both `Wobble_OLP35_analysis_and_models.zip` and `Wobble_OLP35_source_inputs.zip` and extract them into the same directory. Together they include the large simulation arrays, replay inputs, prepared full and capped HARPS series, and complete numerical outputs. Large reproducible archives are excluded from the Git index. SHA-256 manifests identify the saved bytes. Public third-party source data retain their original attribution and terms; papers are linked rather than repackaged.

## Scope of checks

The `review` directory records computational checks of nested exclusion, input reconstruction, orbital calculations, independent ESPRESSO binning, neural group separation, scaling and checkpoint replay. These checks are internal reviews, not external peer review. Scientific limitations and remaining data needs are stated in the report.
