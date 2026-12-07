"""Shared settings for the orthogonal-learner periodogram study (OLP).

Every adjustable number lives here so a run can be reproduced or changed in one place.
"""
import hashlib
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "data", "raw")
STARS = os.path.join(ROOT, "data", "stars")
RESULTS = os.path.join(ROOT, "results")

# ---- data preparation -------------------------------------------------------
RV_COL, ERV_COL = "RV_mlc_nzp", "e_RV_mlc_nzp"      # SERVAL velocities, nightly-zero-point corrected
INDICATORS = ["CRX", "dLW", "Halpha", "NaD1", "NaD2", "FWHM_DRS", "CONTRAST_DRS", "BIS", "RHKp"]   # stellar activity
OBS_COVARIATES = ["BERV", "SNR_DRS", "AIRMASS"]   # observing conditions: barycentric velocity, signal to noise, airmass
FIBRE_UPGRADE_BJD = 2457170.0     # HARPS fibre change (late May 2015): velocities before and after get separate offsets
MAX_RV_ERR = 10.0                 # m/s, drop spectra with larger formal error
CLIP_SIGMA = 5.0                  # robust (MAD) clipping of velocities and indicators
MAX_MISSING_FRAC = 0.10           # an indicator missing in more than this share of nights is dropped for that star
MIN_NIGHTS_RAW = 100              # selection on the raw archive (before cuts)
MIN_NIGHTS = 80                   # selection after cuts and nightly binning

# ---- development / test split ----------------------------------------------
DEV_MODULUS = 6                   # a star is a development star when sha256(name) mod 6 == 0


def is_dev(name: str) -> bool:
    return int(hashlib.sha256(name.encode()).hexdigest(), 16) % DEV_MODULUS == 0


# ---- periodogram ------------------------------------------------------------
P_MIN = 2.0                       # days, shortest trial period
OVERSAMPLE = 5                    # frequency samples per 1/T
P_MAX_FRAC = 1.0                  # longest trial period as a fraction of the time span
FAP_DETECT = 1e-3                 # analytic (Baluev) false-alarm probability required for a detection
MAX_SIGNALS = 8                   # stop the iterative search after this many signals

# ---- orthogonal learner -----------------------------------------------------
CHUNK_GAP = 20.0                  # days: a gap longer than this starts a new chunk
CHUNK_MAX = 60.0                  # days: longer chunks are split
CHUNK_BUFFER = 10.0               # days: training nights this close to the held-out chunk are dropped
RIDGE_LAMBDAS = [0.1, 1.0, 10.0, 100.0]
KERNEL_SCALES = [1.0, 2.0, 4.0]   # RBF length scale in units of sqrt(n_features)
KERNEL_LAMBDA = 1.0
RFF_UNITS = 200                   # hidden units of the random-feature tanh network
RFF_LAMBDA = 10.0
BACKFIT_ITERS = 2
STACK_GROUPS = 5                  # chunk groups for cross-fitted stacking weights

# ---- Gaussian-process reference -------------------------------------------
GP_TRAIN_INDICATORS = 3           # indicators tried when learning the rotation period and evolution time
SEED = 20261206
