# Bayesian Inference and Absorbing Markov Chains

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/MahdiTheGreat/stochastic-processes/blob/main/01-bayesian-inference-and-absorbing-markov-chain/bayesian_and_markov_analysis.ipynb)

This module covers two foundational stochastic modeling problems implemented in R:

1. **Bayesian Inference & Predictive Modeling** for Poisson-distributed daily server request counts under conjugate scale and informative truncated-normal priors.
2. **Absorbing Discrete-Time Markov Chain Analysis** for expected absorption times and state-visitation probabilities on a circular state space.

---

## 1. Bayesian Inference for Poisson Server Requests

Daily server request counts are modeled as $X_i \stackrel{\text{i.i.d.}}{\sim} \mathrm{Poisson}(\lambda)$ using 6 days of observed counts:

$$
\mathbf{x} = (12, 21, 12, 13, 11, 19), \quad n = 6, \quad \sum_{i=1}^6 x_i = 88.
$$

### 1.1 Conjugate Gamma Posterior ($\pi(\lambda) \propto 1/\lambda$)

Using the improper scale prior $\pi(\lambda) \propto 1/\lambda$ and the Poisson likelihood $L(\lambda) \propto \lambda^{88} e^{-6\lambda}$, Bayes' theorem yields the conjugate Gamma posterior:

$$
\pi(\lambda \mid \mathbf{x}) = \mathrm{Gamma}(\lambda; \alpha = 88, \beta = 6).
$$

<p align="center">
  <img src="assets/gamma_posterior.png" alt="Gamma Posterior Distribution for Lambda" width="460"/>
</p>

### 1.2 Negative Binomial Posterior Predictive Distribution (Day 7)

Integrating over posterior uncertainty in $\lambda$ gives the posterior predictive distribution for Day 7 requests $k_7$:

$$
P(k_7 \mid \mathbf{x}) = \int_0^\infty \mathrm{Poisson}(k_7; \lambda)\,\mathrm{Gamma}(\lambda; 88, 6)\,d\lambda = \mathrm{NegBin}\!\left(k_7; r = 88,\, p = \frac{6}{7}\right).
$$

- **Exact predictive probability $P(k_7 = 18 \mid \mathbf{x})$:** `0.06320352`

<p align="center">
  <img src="assets/predictive_distribution.png" alt="Negative Binomial Predictive Distribution for Day 7" width="460"/>
</p>

### 1.3 Grid Discretization & Informative Truncated-Normal Prior Comparison

Discretizing $\lambda \in [1, 30]$ produces matching results and enables inference under non-conjugate priors such as a truncated normal prior $\lambda \sim \mathcal{N}(15, 2^2)$ restricted to $\lambda > 0$:

| Prior Model | Inference Method | $P(k_7 = 18 \mid \mathbf{x})$ | Notes |
| --- | --- | --- | --- |
| $\pi(\lambda) \propto 1/\lambda$ | Analytical (Gamma-Negative Binomial) | `0.06320352` | Exact conjugate solution |
| $\pi(\lambda) \propto 1/\lambda$ | Grid discretization | `0.06320352` | Converges cleanly to exact value |
| $\mathcal{N}(15, 2^2)_{>0}$ | Grid discretization | `0.06532811` | Slightly sharper around $\lambda \approx 15$ |
| $\mathcal{N}(15, 2^2)_{>0}$ | Continuous numerical integration | `0.13201` | Sensitivity to quadrature normalization |

<p align="center">
  <img src="assets/discretized_posterior.png" alt="Discretized Posterior Density" width="420"/>
</p>

---

## 2. Absorbing Markov Chain: Circular Board Dynamics

A single-player circular board with spaces $\{1, 2, 3, 4, 5, 6\}$ uses a fair 4-sided die. Players start on space 6 (encoded as transient initial state `0`), advance $1$–$4$ steps clockwise per roll, jump immediately from space `5` to space `1`, and win upon landing exactly on `6` (an absorbing state).

<p align="center">
  <img src="assets/circular_board.png" alt="Circular Board Layout" width="280"/>
  &nbsp;&nbsp;&nbsp;&nbsp;
  <img src="assets/state_graph.png" alt="Markov Chain State Transition Graph" width="420"/>
</p>

### 2.1 Transition Matrix & Fundamental Matrix

Ordering states as $(0, 1, 2, 3, 4 \mid 6)$, the canonical transition matrix $P = \begin{bmatrix} Q & R \\ 0 & I \end{bmatrix}$ has transient block:

$$
Q = \frac{1}{4}
\begin{bmatrix}
0 & 1 & 1 & 1 & 1 \\
0 & 1 & 1 & 1 & 1 \\
0 & 1 & 0 & 1 & 1 \\
0 & 2 & 0 & 0 & 1 \\
0 & 2 & 1 & 0 & 0
\end{bmatrix},
\qquad
F = (I - Q)^{-1}.
$$

### 2.2 Key Computed Metrics

- **Expected number of throws until absorption (starting from state `0`):**
  $$t_1 = (F \mathbf{1})_1 \approx 7.575758$$
- **Probability of visiting state `3` at least once before absorption** (obtained by making state `3` a second absorbing state alongside `6`, yielding a $4 \times 4$ matrix $Q_b$ and $4 \times 2$ absorption matrix $R_b$):
  $$P(V \ge 1) = (F_b R_b)_{1,2} = \frac{2}{3} \approx 0.6667$$
- **Probability of visiting state `3` two or more times before absorption** (using one-step conditioning on exits from state `3` into states `4`, `1`, and `6` without re-visiting `3`):
  $$P(V \ge 2) = P(V \ge 1) - P(V = 1) \approx 0.2556$$

---

## Directory Structure

```text
01-bayesian-inference-and-absorbing-markov-chain/
├── bayesian_and_markov_analysis.ipynb   # Interactive R notebook with full computations & plots
├── scripts/
│   ├── poisson_gamma_posterior.r        # Conjugate Gamma posterior plot
│   ├── poisson_predictive.r             # Negative Binomial predictive distribution
│   └── poisson_discretized.r            # Discretized posterior predictive evaluation
├── data/
│   └── graph.txt                        # Graph adjacency weights for Markov transition structure
└── assets/                              # Generated plots and state transition diagrams
```

## Running Locally

Open [`bayesian_and_markov_analysis.ipynb`](bayesian_and_markov_analysis.ipynb) in Jupyter with an R kernel (IRkernel) or Google Colab, or run individual R scripts inside `scripts/` using R ($\ge 4.0$) with the `truncnorm` and `ggplot2` packages installed.
