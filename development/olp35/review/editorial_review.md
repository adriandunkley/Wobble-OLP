# Final report copy-edit review

Reviewed `RESEARCH_REPORT.md` against the saved numerical outputs on 6 December 2026 (Jamaica). The exact pre-edit source is retained in `editorial-before-source.md`. The research skill's scanner produced `editorial_before.json` before editing and `editorial_after.json` afterwards using the comparison option. These are editorial diagnostics, not authorship tests or validated quality scores.

## Changes

Repaired missing spaces between numbers, units and words throughout; regularised inequalities, ranges, table references, bibliographic spacing and version identifiers; retained UK English. Replaced a few opaque or repetitive phrases while preserving the distinctions between observed data, simulations, conditional fits and confirmed planets. The circular fit with a free period is now named accurately; its values are unchanged. The Tuomi source is explicitly described as a preprint.

Added N. Unger to the Hara et al. 2019 author list and restored the accent in Boué. The complete author list was verified against the publisher and arXiv: <https://academic.oup.com/mnras/article/489/1/738/5529403> and <https://arxiv.org/abs/1907.02048>. Added source markers where the HARPS archive, catalogue snapshot and orbital-inference limitations are discussed. Replaced the missing direct candidate-table link with `harps/numerical_outputs.zip`, explicitly identifying its internal `candidates.csv`.

## Fidelity and scope

Cross-checks agree with the small JSON/CSV outputs and the candidate table inside the ZIP: 551 targets; 17,556 peaks; 385/353 catalogue denominators; the survey's method counts; GJ798's screen and orbital values, bootstrap, conditional masses and distance; HD103720's amplitude collapse; ESPRESSO control values; and both neural experiments' counts and failed validation results. No scientific numerical value, threshold or conclusion was changed.

The report repeats some restrictions because they apply to different evidence: survey null scores, the external known-host control, conditional orbital estimates and neural validation. These repetitions retain useful scientific scope. The source text has no em dashes, and the repaired tables remain intact. This pass checked source text and relative links; it does not claim a separate rendered-page inspection, live Drive phrase-tracker synchronisation or numerical Humanizer Gate 2 score. The lead agent will complete the final semantic review.

At this check, `REPRODUCE.md` was the only unresolved relative link; the lead agent reports that it is being written. No other editorial blocker was found. Separately, the authorised portability edit makes `review/audit_espresso.py` derive its root from its own location and read the bundled ESPRESSO input. The bundled input hash matches the original exactly; numerical logic and previously verified output are unchanged.

Final edited report SHA-256: `b778b5f9dae3bc09df9befa64353baee23cbd4e65b610f03be564c1c40edfa54`.
