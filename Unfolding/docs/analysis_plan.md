# Analysis Plan

This document describes the analysis strategy for estimating the detector charge threshold.

---

# Objective

Determine the detector threshold by unfolding the measured charge distribution.
The threshold is expected to correspond to the **left rising edge of the unfolded charge distribution**.

---

# Physical Model

Measured charge distribution:

M(Q)

is modeled as a convolution of the true distribution with the detector response.

M(Q) = R * S

Where

- S : true charge distribution
- M : measured distribution
- R : detector response

---

# Response Model

The detector response is approximated by a Gaussian smearing.
R(Q − Q') = exp(-(Q − Q')² / (2σ²))

Initial estimate:
σ ≈ 800 electrons

---

# Matrix Representation

After discretization:

M = R S

Where

- M : measured histogram
- S : true histogram
- R : response matrix

The response matrix has a **Toeplitz structure**.

---

# Unfolding Method

We solve the inverse problem

M ≈ R S

using **Lasso regularization**.

Optimization:

min ||M − R S||² + α |S|

subject to

S ≥ 0

Implementation:

sklearn.linear_model.Lasso

---

# Expected Behavior

Measured distribution M is smeared.
Unfolded distribution S should show a **steeper left rising edge**.
Comparing M and S should reveal the threshold more clearly.

---

# Analysis Pipeline

Step 1

Build measured histogram M from hit charge.

Step 2

Construct response matrix R.

Step 3

Solve M = R S using Lasso.

Step 4

Validate unfolding by comparing

R @ S ≈ M

Step 5

Identify the threshold from the **left rising edge of S**.

---

# Tunable Parameters

## Response width

sigma

Initial guess:

800 electrons

---

## Lasso regularization

alpha

Controls smoothness of S.

---

## Histogram settings

- binning
- histogram range

These should match the binning used in the main analysis.

---

# Validation Criteria

A successful unfolding should satisfy:

1. Forward consistency

R @ S should reproduce M.

2. Physical plausibility

S must satisfy:

- S ≥ 0
- smooth behavior
- identifiable rising edge

3. Stability

Threshold estimate should be stable under parameter scans.

---

# Planned Studies

Sigma scan

400  
600  
800  
1000  
1200 electrons

---

Alpha scan

1e-4  
1e-3  
1e-2  
1e-1

---

Angle subsets

Compare results for different track angles.