# Wobble-OLP

Research by Adrian Dunkley on the detection of exoplanets from stellar radial velocities using orthogonal-learner periodograms (OLP), physics-based signal vetting (OLP-2), and multimodal neural vetting (OLP-3 and OLP-3.1).

**Status, 6 December 2026: research under revision; not validated for scientific publication or operational planet detection.**

The original study reports three held-out HARPS RVBank cohorts of 134, 174 and 204 stars. Its saved result tables passed independent numerical recounts, but the audit identified a within-star information leak in the stacking implementation. The theoretical fixed-smoother proposition is sound under its stated rank and fixed-weight assumptions; the implementation does not establish leakage-free cross-fitting. All empirical claims remain provisional.

## Records

- [OLP 3.5 expanded analysis, ESPRESSO control and neural audit](development/olp35/RESEARCH_REPORT.md): corrected implementation and exact historical preparation recovery; scientific status remains **REVISE**.
- [Complete research files on Google Drive](https://drive.google.com/drive/folders/1iZfwfoGTB3lR2ipD8CwwXFKQ6VLcWZPu)
- [Technical audit and verification results](audit/2026-12-06-vetting.md)
- [Round 1 registration](research/claims_registered.md)
- [Rounds 2 and 3 registration](research/claims_registered_r2.md)
- [Round 4 registration](research/claims_registered_r4.md)
- [Minimal stacking diagnostic](audit/stacking_counterexample.py)

The registration records are historical hypotheses and thresholds, not certified findings. Frozen manuscript, source archives, checkpoints and data remain in the original research archive pending a corrected method, a new freeze and an independent evaluation. No prior experimental record has been rewritten.

The repository retains its existing licence. Third-party data and models are subject to their own terms.
