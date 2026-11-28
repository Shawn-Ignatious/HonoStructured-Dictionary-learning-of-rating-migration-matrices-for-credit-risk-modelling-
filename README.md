# Structured-Dictionary-learning-of-rating-migration-matrices-for-credit-risk-modelling-

**Replication & extension of Allouche et al. (2024) in SAS**

A SAS/IML implementation of a **structured dictionary learning** model that
decomposes monthly credit-rating migration matrices into a small number of
economically constrained "atoms" with AR(1) weighting — and benchmarks it
against the one-factor Gaussian copula model.

---

## 👤 Author

| Name & Surname | Student Number |
|---|---|
| Shawn Cloete | 41142276 |

---

## 📖 Project Overview

A **rating migration matrix** gives the probabilities that an obligor moves
from one credit rating to another (including default) over a fixed horizon.
These matrices are core inputs to credit-risk pricing and stress testing — but
they are **not stable over time**.

Banks typically describe the time-variation with the **one-factor Gaussian
copula model** (Li, 2000). It is parsimonious but was heavily criticised after
the 2007–09 financial crisis for its restrictive Gaussian dependence structure.

Allouche, Coqueret & Ky (2024) propose an alternative that **learns the
variation from the data**: each observed matrix is approximated by a
non-negative combination of a few learned, **economically constrained**
migration matrices ("atoms") whose weights follow an **AR(1) process**.

This project:

1. **Implements** their structured dictionary-learning model in **SAS 9.4
   (PROC IML)** — with a custom Mehrotra predictor–corrector QP solver.
2. **Replicates** their published results on 192 monthly BNP Paribas matrices
   (Jan 2004 – Dec 2019, 52 European sectors).
3. **Compares** the reconstruction accuracy against the Gaussian copula
   benchmark on both real and synthetic data.
4. **Interprets** the learned atoms and codings economically.

---

## 📊 Data

| Item | Value |
|---|---|
| Source | Public repo of Allouche et al. (2024) |
| Universe | 52 sectors of BNP Paribas, large European firms |
| Frequency | Monthly |
| Period | Jan 2004 – Dec 2019 |
| Observations `T` | **192** monthly matrices |
| Rows per matrix | `R − 1 = 10` (non-default initial ratings) |
| Columns per matrix | `R = 11` (final ratings; last = default) |
| Vectorised length | `d = (R−1)·R = 110` |
| Data matrix `P` | **110 × 192** |
| Chronological split | 80 / 20 → **154 train** / **38 test** months |

Each row of every matrix sums to 1; about **40% of entries are zero**.

---

## 🧮 Model

### Approximation

$$
P \approx DA, \qquad \text{vec}(P^t) \approx \sum_{k=1}^{K} \alpha_k^t \, d_k
$$

- **`D ∈ ℝ^{d×K}`** — dictionary of `K` atoms
- **`A ∈ ℝ^{K×T}`** — non-negative codings (weights) at each month `t`

### Constraints on each atom

**Stochastic (M^S):** non-negative entries, rows sum to one.

**Economic ordering (M^E):** for every destination rating `j`, the probability
of ending in `j` or worse does **not decrease** as the initial rating worsens.

$$
M^E = \{M : \bar{M}_{i,j} \le \bar{M}_{i+1,j}, \; i=1,\dots,R-2,\; j=2,\dots,R\}
$$

where `M̄_{i,j} = M_{i,j} + … + M_{i,R}` is the cumulative row sum.

→ 10 equality + 90 inequality constraints per atom.

### Objective

$$
\min_{D \in \Omega,\; A \ge 0,\; w} \|P - DA\|_F^2 \;+\; \lambda \sum_{k=1}^{K}\sum_{t=1}^{T-1}
\left(\alpha_k^{t+1} - \bar\alpha_k - w_k(\alpha_k^t - \bar\alpha_k)\right)^2
$$

The penalty enforces **AR(1) persistence** in each coding series.

---

## ⚙️ Estimation (Algorithm 1)

Block-coordinate descent — convex in `D`, `A`, `w` separately:

| Step | What is updated | How |
|---|---|---|
| **1. Codings** | each row `A_k` (non-negative) | Convex QP in `T` variables (strongly convex because of `λR_k`) |
| **2. Atoms** | each column `d_k` | Euclidean projection of `y_k = P̃_k A_kᵀ / (A_k A_kᵀ)` onto `M^S ∩ M^E` |
| **3. AR coefficients** | each `w_k` | Lag-one autocorrelation of coding series (bounded to `[−1, 1]`) |

**Initialisation:** `K` random training matrices (seed = 42), `A = 0`, `w_k = 0.5`.

**Iterations:** fixed at **500** (convergence of the alternating scheme is
still an open question — Remark 3 of the paper).

**Solver:** every QP / projection is solved with a **custom Mehrotra
predictor–corrector interior-point method** written in IML. Newton systems use
Cholesky + Schur complement (a PROC OPTMODEL version crashed the SAS session).

---

## 🎯 Model Selection (Algorithm 2)

Grid search over:
- **`K ∈ {2, …, 10}`**
- **`λ ∈ {0.01, 0.1, 0.5, 1, 3, 5, 10}`**

Test matrices are projected by least squares:
`A^Test = (Dᵀ D)⁻¹ Dᵀ P^Test`

Selection criterion: average **AR(1) test log-likelihood**

$$
L = \frac{1}{K}\sum_{k=1}^{K} l_k
$$

> ⚠️ The paper's text says "smallest value" but its own Table 1 marks the
> **largest** value — consistent with maximising a log-likelihood. This
> implementation **maximises `L`**, matching the paper's table.

**Interpretation configuration:** `K = 3, λ = 0.1`
**Benchmark comparison configuration:** `K = 2, λ ∈ {0, 0.1, 0.5, 1}`

---

## 🔬 Gaussian Copula Benchmark

Standard one-factor model (Li, 2000):

$$
P_{i,\ge j}^t = \Phi\!\left(\frac{\rho Z^t + \Phi^{-1}(P_{i,\ge j}^{TTC})}{\sqrt{1-\rho^2}}\right)
$$

Estimated by regressing `Φ⁻¹(P^t_{i,≥j})` on `Φ⁻¹(P^{TTC}_{i,≥j})`, pooling
months and entries after centring. Probabilities are clipped to
`[1e-8, 1 − 1e-8]` before applying `Φ⁻¹`, and the column `j = 1` is excluded
(since `P_{i,≥1} = 1` always).

---

## 🏆 Results

### Reconstruction RMSE on training data (K = 2 for DL)

| Model | **This study** | Allouche et al. (2024) |
|---|---:|---:|
| Gaussian copula | 0.519 | 0.527 |
| Dictionary learning, λ = 0 | **0.304** | 0.304 |
| Dictionary learning, λ = 0.1 | **0.304** | 0.303 |
| Dictionary learning, λ = 0.5 | **0.306** | 0.306 |
| Dictionary learning, λ = 1 | **0.307** | 0.307 |

**→ Dictionary learning matches the paper to 3 decimal places.**
**→ ~41% lower RMSE than the Gaussian copula** (paper: 42%).**

With **K = 3, λ = 0.1**, RMSE drops further to **0.266** (−12.5% vs K = 2).

Gaussian copula estimate: `ρ̂ = 0.675` (paper: `0.66`).

### Learned atoms (K = 3, λ = 0.1)

| Atom | Economic interpretation |
|---|---|
| **Atom 1** | **Stable** regime — dominant diagonal |
| **Atom 2** | **Downgrade** regime — mass above diagonal + default column |
| **Atom 3** | **Upgrade** regime — mass below diagonal |

### Codings track the credit cycle

- **Before 2008:** stable coding 0.55–1.0; upgrade peaks at 0.3 (2005) and 0.48 (2007)
- **Mid-2008 → 2013:** downgrade coding rises to 0.4–0.55; stable drops to 0.3–0.6
- **After 2014:** stable coding recovers to 0.5–0.8
- **AR coefficients:** 0.94, 0.98, 0.92 → highly persistent series

### Gaussian copula assumption check

The estimated factor `Ẑ^t` is **not** standard normal — skewed with mode near
−0.3 and a second peak near 0.5 (matches Figure 6a of Allouche et al., 2024).
**This violates the copula model's key assumption** and supports the
dictionary-learning alternative.

### Constraint satisfaction (K = 3, λ = 0.1)

| Check | Worst-case value |
|---|---|
| Row-sum deviation | 2.2 × 10⁻¹⁶ |
| Smallest entry | ~10⁻¹⁰ |
| Economic-constraint violation | 3.4 × 10⁻¹⁰ |

All constraints hold to **machine precision**.

---

## 📁 Repository Structure
