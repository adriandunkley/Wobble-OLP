# Orbital implementation review

Two AI-agent read-only reviews found no material algebraic defect in `orbit_followup.py` or `alias_followup.py`. This is a code review, not external peer review.

The eccentric basis is `[cos(nu)+e, sin(nu)]`. Its linear coefficients recover K with their Euclidean norm and omega with atan2(-B,A). The mass calculation includes sqrt(1-e^2), converts periods from days to seconds, and reports Earth-mass coefficients in the small-companion limit. The semimajor-axis formula uses the same stellar-mass assumption. The BIC count includes all fitted linear coefficients, one jitter parameter, and the appropriate free period/eccentricity/mean-anomaly parameters.

Executed checks include the circular limit, a trigonometric identity across eccentricities through0.8, recovery of a supplied linear Keplerian signal, a one-year/one-solar-mass semimajor axis and a Jupiter-scale radial-velocity amplitude. The independent trigonometric identity residual was at most1.3e-15; the one-year semimajor-axis calculation returned0.99999749au with the stated rounded constants.

The review retains these limits:

- BIC is descriptive after the original period search, and boundary or correlated-noise behaviour weakens regular BIC assumptions.
- The fixed-period parametric bootstrap conditions on estimated diagonal Gaussian noise and jitter. It does not give a search-adjusted confidence interval or validate the noise model.
- The HD103720 alias diagnostic holds the known orbit's nonlinear parameters fixed when refitting the added sinusoid and linear coefficients.
- The selected frequency bounds, activity covariates and sparse sampling can change the fitted orbit. An eccentric fit is not a confirmed physical eccentricity.

No orbit model or threshold was tuned using the review's desired outcome. The plotted original and reconstructed HARPS series share observations and are not independent confirmations.
