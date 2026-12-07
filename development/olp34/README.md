# Wobble-OLP 3.4 — Retrospective HARPS radial-velocity evaluation

Adrian Dunkley — 6 December 2026 (Jamaica). Development research, not a new-planet discovery or validated release.

## Result

Thirty previously accessed stars, 3,149 nightly observations, zero failed runs. A deterministic SHA-256 selection took four catalogue hosts and four non-hosts from each of three previously opened cohorts (24 stars; first cohort limited to <=160 prepared nights). Six illustrative previously opened systems are reported separately; GJ 436 was a development star. No reserved fourth stellar pool was opened. No synthetic planet was added to the observed velocities. Model-based null simulations were used to calibrate exploratory scores.

The split detector uses the corrected 15-learner nested OLP below 200 days and GLS above it. Each method selects one peak per period band, over a 2-day to baseline grid. The detector scans observations without catalogue periods; after scoring, a strict 2% relative period crossmatch identifies matches to previously published periods. The sampled stars were not unknown to the wider project, and the sample was stratified using catalogue host status. The 25 eligible catalogue planets are non-controversial entries with periods inside the search grid; not all are necessarily detectable in these data. A match is not proof of a planet, and aliases/harmonics may contaminate it.

| Method | Catalogue periods matched /25 | Matches at exploratory p<=0.05 /25 | Accepted peaks | Unlabelled accepted peaks |
|---|---:|---:|---:|---:|
| GLS | 16 | 7 | 13 | 1 |
| Linear decorrelation | 15 | 9 | 17 | 2 |
| Nested OLP | 17 | 6 | 14 | 0 |
| Split OLP/GLS | 17 | 6 | 14 | 0 |

On the 24-star stratified sample alone, eight of 15 eligible periods matched for each method; GLS passed 3, LIN 5, nested and split 2. No claim of superiority is supported. Pooled results include the illustrative stars and must not be treated as a population estimate.

Six split-band matches passed the threshold: GJ 436 b, GJ 581 b, HD 103720 b, GJ 674 b, GJ 876 c and HD 210277 b. Proxima b matched at 11.189868 d versus 11.184650 d but did not pass (p=0.6667). GJ 876 b matched at 61.041787 d versus 61.116600 d but did not pass (p=0.0667).

Two distinct unlabelled baseline-only peaks passed the exploratory cutoff. The HD 103720 5.435125 d peak dropped from 57.82 to 2.60 m/s when the known 4.5557 d orbit and first harmonic were included; it is consistent with spectral-window leakage, not an independent planet. GJ 798 (HD 196877) at 27.131893 d, 1.47 m/s, LIN p=0.05, is a weak follow-up target. Neither half independently selected that period as its strongest peak, and nested OLP selected 26.2798 d (p=0.4) rather than 27.1319 d. No new planet is claimed; neither unlabelled peak is accepted by split OLP.

## Statistical limits

Per star, three plug-in null families (white, quasi-periodic and persistent-periodic residual covariance) condition on the observed indicators and use nuisance parameters fitted to the same velocities. For each family, 20 reference draws standardise band maxima and 59 separate calibration draws refit the complete single-pass smoother and scan. The worst-family rank score compares to the maximum across bands. It is an exploratory model-based p, not an exact or independently calibrated real-star false-alarm probability. Its minimum is 1/60; no across-star or across-method adjustment was made. Unknown real activity and instrumental effects may violate every null family. Single-peak-per-band scans are not a complete multi-planet search. The half-series check uses a full-series selected frequency and is descriptive, not independent confirmation. Sinusoidal fits are not full eccentric Keplerian solutions; use no derived masses from these fits. The data had already undergone the prior study's outcome-dependent cuts; cross-fitting guarantees are conditional on these prepared inputs. Raw archive reconstruction, independent instrument observations, retrained neural vetter and a frozen prospective blind evaluation remain outstanding.

## Reproduce

This package contains the exact prepared NPZ inputs for the 30 selected targets, all original selection metadata tables, the catalogue snapshot, source notes and refuted-signal list; it does not contain the full raw HARPS archive. The selection can be regenerated from the supplied metadata without reading other stellar velocities. Python 3.13.5. Install requirements, then:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python real_harps.py data --out real_results.json --workers 4
python analyse_real.py data
OPENBLAS_NUM_THREADS=1 python followup.py data > followup.json
OPENBLAS_NUM_THREADS=1 python make_figures.py data
```

Outputs: selection.json, real_results.json (all 960 band/method peaks, star hashes, timings and failures), candidates.csv, eligible_planets.csv, summary.json, followup.json, figures/ and run.log. Runtime and platform differences can affect floating-point results. Original OLP-3.3 source is retained; no historical results were changed.

Sources:
- Perdelwitz et al., A&A 683, A125 (2024), https://doi.org/10.1051/0004-6361/202348263; https://github.com/3fon3fonov/HARPS_RVBank (CC0, see data/raw/RVBank_LICENSE).
- NASA Exoplanet Archive Planetary Systems Composite Parameters, https://doi.org/10.26133/NEA13, snapshot 2026-12-06 18:21:24 UTC (supplied in original research package; SHA-256 97ccfd3bfbfa30bdd77c7713d9ecf8220fec1e5a183f87dc3cc57f578114838b).
- Hara & Ford, Annual Review of Statistics and Its Application 10 (2023), https://doi.org/10.1146/annurev-statistics-033021-012225.
- Moutou et al., A&A 576 A48 (2015), https://doi.org/10.1051/0004-6361/201424965.

AI assistance: ChatGPT assisted with coding, experiment execution and documentation; all claims remain subject to author review.
