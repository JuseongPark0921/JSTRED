# unfold_threshold

This repository contains a prototype implementation of a **1D unfolding method** for studying detector charge thresholds.

The unfolding is implemented using a **Lasso-based solver** and a **Gaussian response matrix model**.

---

# Project Structure

unfold_threshold/

run_unfold.py  
config.py  

unfolding/

- histogram.py
- response.py
- lasso_unfold.py
- diagnostics.py
- plotting.py

data/

---

# Requirements

Install dependencies:

pip install -r requirements.txt

Required packages:

- numpy
- matplotlib
- scikit-learn

---

# Running the Code

Run the unfolding pipeline:

python run_unfold.py

By default the script runs with **toy data**.

The workflow performs:

1. generate or load charge samples
2. build measured histogram M
3. construct response matrix R
4. perform Lasso unfolding
5. refold R @ S for validation
6. plot results

---

# Configuration

All tunable parameters are defined in

config.py

Main parameters include:

- histogram range
- number of bins
- response width (sigma)
- Lasso regularization strength (alpha)

---

# Output

The script produces:

- unfolding plots
- diagnostic information
- saved figures in the output directory

---

# Notes

This repository currently contains a **prototype implementation**.

The unfolding model and parameter tuning are described in:

analysis_plan.md

Experimental results are recorded in:

tuning_log.md