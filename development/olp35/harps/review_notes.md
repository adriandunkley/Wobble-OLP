# What the expanded screen establishes

The raw reconstruction completed for 551 targets without numerical failures. All 551 recorded input hashes match the final, corrected files. It produced 17,556 band/method rows from 50,220 selected nightly measurements, with 52,198 nightly measurements retained in full. Some shorter baselines do not populate every period band, so the row count is smaller than 551 times 32.

The fixed catalogue comparison contains 385 eligible planets across the pooled sample. GLS matches 200 periods and has 110 matches at the exploratory cutoff; linear decorrelation gives 197 and 115; nested OLP gives 184 and 102; the split detector gives 184 and 100. These are period coincidences within the declared catalogue tolerance, not 110, 115, 102 or 100 newly confirmed planets. The 27 development stars are also reported separately in `summary.json`. Across the other 524 previously opened stars, the corresponding cutoff counts are 96, 103, 90 and 87 out of 353 eligible catalogue planets. This run does not support a superiority claim for OLP.

Every across-star/method Bonferroni value is one because the rank-score floor is 1/60 and the family contains 2,204 star/method combinations. The arithmetic cannot establish survey-wide significance at this simulation resolution. Eight stars have no positive stacking coefficients; for those stars the OLP smoother is zero. This is a possible model output, not a numerical failure.

## Literature checks change the meaning of unlabelled peaks

The frozen, automated annotations produce 95 descriptive follow-up rows across four methods, spanning 38 stars. The split detector contributes 21 rows at 19 stars. That list is deliberately retained for audit. It is not a list of new planet candidates. A separate `posthoc_review.csv` records the following checks without rewriting the fixed comparison:

| Target and approximate period | Why the raw label needs qualification | Source |
|---|---|---|
| HD26965, 42.36 days | Published evidence attributes this signal to stellar activity. It was absent from the supplied short refuted-signal table. | Burrows et al. (2024), [AJ 167, 243](https://doi.org/10.3847/1538-3881/ad34d5); [primary abstract](https://arxiv.org/abs/2404.17494). |
| HD107148, 77.15 days | Published work revised the known planet's preferred period to about 77 days. The bundled NASA snapshot still lists 48.056 days, so a 2% match misses that revision. | Rosenthal et al. (2021), [ApJS 255, 8](https://doi.org/10.3847/1538-4365/abe23c), Appendix A.6. |
| GJ654, 15.37 days | A 15.35-day candidate was already published. Its recovery here is not a new candidate. | Mignon et al. (2024), [A&A 689, A32](https://doi.org/10.1051/0004-6361/202346570), section 6.2.7; [preprint posted 2025](https://arxiv.org/abs/2502.06513). |
| HD103720, 5.435 days | The earlier conditional fit identified substantial leakage from the known 4.5557-day orbit. The new raw scan does not supersede that follow-up calculation. | OLP-3.4 `followup.json` and `followup.py`. |
| BD-022880, 14.77 days | The fitted semi-amplitude is about 15.6 km/s. Stellar/substellar multiplicity needs explicit checking before any planetary interpretation. Amplitude alone does not establish the companion class. | This run's retained periodogram fit. |

The remaining rows still need source-by-source vetting, multi-signal fits, activity checks and independent observations. Their inclusion means only that the declared automatic filters did not label them. Neither a missing catalogue entry nor a coherent split-series sinusoid proves novelty or a planetary origin.

## GJ798 becomes less persuasive under the new preparation

GJ798 retains the same 65 nightly velocities. Its linear-decorrelation peak remains near 27.13 days, but the exploratory score changes from 0.05 in the earlier preparation to 0.10 here. The new semi-amplitude is 1.58 m/s. The nested and split peaks occur near 26.709 days, with scores 0.25 and 0.267. These scores share the same underlying observations and are not independent evidence.

The new covariate preparation also triggers the declared relative-power flag for RHKp. Its power near 27.13 days is 0.0629 against its largest power 0.1066, near 55.05 days, giving a ratio 0.590. This heuristic ratio has no independently established significance. It must not be described as proof that activity causes the radial-velocity signal. The sensitivity of the candidate to the preparation remains a reason to withhold a planet claim.

The original-input reproduction is a firmer result: the recovered historical scripts reproduce all 551 metadata decisions, all 539 retained-night counts and every array in the 30 supplied old NPZs exactly. That evidence closes a preparation reproducibility gap while leaving the scientific validation questions explicit.
