"""
Global configuration for the unfolding study.

At this stage, the project uses toy data by default.
Later, real data loading can be attached without changing
the unfolding core.
"""

from pathlib import Path

# ----------------------------------------------------------------------
# Paths
# ----------------------------------------------------------------------
BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"
OUTPUT_DIR = BASE_DIR / "output"
OUTPUT_DIR.mkdir(exist_ok=True)

# ----------------------------------------------------------------------
# Input mode
# ----------------------------------------------------------------------
# "toy"  : internally generated test data
# "real" : load from DATA_PATH (ROOT or HDF5)
INPUT_MODE = "real"

# Data source: "single" or "angled_tests"
# - single: use DATA_PATH + DATA_PATTERN
# - angled_tests: use ANGLED_TESTS_DIR + ANGLES + THRESHOLDS
DATA_SOURCE = "single"

# For DATA_SOURCE == "single"
DATA_PATH = BASE_DIR.parent / "tred" / "JS" / "datas" / "data_2407100936"
DATA_PATTERN = "*hits*.root"
DATA_USE_EFFQ = False

# For DATA_SOURCE == "angled_tests"
# 5ke: TREDsim (no threshold in filename).  10ke: TRED_10ke
ANGLED_TESTS_DIR = BASE_DIR.parent / "tred" / "JS" / "datas" / "angled_tests"
ANGLES = ["0deg", "30deg", "60deg"]  # ["0deg", "30deg", "60deg"]
THRESHOLDS = ["5ke", "10ke"]  # ["5ke", "10ke"]

# ----------------------------------------------------------------------
# Histogram settings
# NOTE:
# For toy data: Q in electrons, set QMAX=10000.
# For real data (TRED hits/effq): Q in ke, typically 0-100.
# ----------------------------------------------------------------------
QMIN = 0.0
QMAX = 50.0
NBINS = 120

# Unit of Q in data (and thus bin_centers): "ke" or "electrons"
# ke = kilo-electrons (1 ke = 1000 electrons)
Q_UNIT = "ke"

# ----------------------------------------------------------------------
# Response model
# ----------------------------------------------------------------------
# Gaussian width of response, in electrons (document initial guess: 800)
SIGMA = 800.0  # electrons
SIGMA_TUNE = [100, 150, 200, 250, 300, 350, 400, 450, 500, 550, 600, 650, 700, 750, 800, 850, 900, 950, 1000]  # electrons; when set, auto-tune searches sigma too
NORMALIZE_RESPONSE = "column"   # recommended: "column"

# ----------------------------------------------------------------------
# Lasso settings
# ----------------------------------------------------------------------
ALPHA = 0.3
MAX_ITER = 100000  # Increased for sigma grid search (was 20k, hit convergence limit)
TOL = 1e-6

# Alpha scan: when set, run unfold for each value and log. None/[] = single ALPHA only.
# Used also as search grid for AUTO_TUNE.
ALPHA_TUNE = [0.001, 0.005, 0.01, 0.02, 0.03]

# Auto-tune: find (alpha, sigma) that minimizes M vs M_pred discrepancy.
AUTO_TUNE = True
AUTO_TUNE_ALPHA = False  # When False, only tune sigma (use config.ALPHA)
AUTO_TUNE_METRIC = "mse"

# ----------------------------------------------------------------------
# Toy data settings
# ----------------------------------------------------------------------
TOY_RANDOM_SEED = 42
TOY_N_SAMPLES = 40000
TOY_TRUE_LOW = 2500.0
TOY_TRUE_HIGH = 7000.0

# ----------------------------------------------------------------------
# Plot / save controls
# ----------------------------------------------------------------------
SAVE_FIGURE = True
FIGURE_NAME = "unfold_result.png"
SHOW_PLOT = True

# Append each run to docs/tuning_log.md
LOG_TUNING = True