# Continuous-Time Markov Chain Bayesian Inference and Simulation

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/MahdiTheGreat/stochastic-processes/blob/main/03-ctmc-bayesian-inference/ctmc_inference_and_simulation.ipynb)

This module performs conjugate Bayesian inference, stationary distribution analysis, Monte Carlo uncertainty propagation, forward path simulation, and sojourn-time probability analysis for a 4-state Continuous-Time Markov Chain (CTMC) observed over $T = 29$ time units.

<p align="center">
  <img src="assets/observed_process.png" alt="Observed 4-State CTMC Sample Path over 29 Time Units" width="600"/>
</p>

---

## 1. Posterior Inference for Embedded Transition Matrix $\tilde{P}$

From the observed trajectory in states $\{1, 2, 3, 4\}$, there are $20$ state transitions summarized by count matrix $C$:

$$
C = \begin{bmatrix}
0 & 2 & 0 & 5 \\
4 & 0 & 1 & 0 \\
0 & 0 & 0 & 1 \\
2 & 3 & 0 & 0
\end{bmatrix}.
$$

With zero-diagonal Dirichlet row priors $\tilde{P}_1 \sim \mathrm{Dir}(0,1,1,1)$, $\tilde{P}_2 \sim \mathrm{Dir}(1,0,1,1)$, $\tilde{P}_3 \sim \mathrm{Dir}(1,1,0,1)$, $\tilde{P}_4 \sim \mathrm{Dir}(1,1,1,0)$, the conjugate posteriors are:

$$
\begin{aligned}
\tilde{P}_1 \mid \mathbf{x} &\sim \mathrm{Dir}(0, 3, 1, 6), \\
\tilde{P}_2 \mid \mathbf{x} &\sim \mathrm{Dir}(5, 0, 2, 1), \\
\tilde{P}_3 \mid \mathbf{x} &\sim \mathrm{Dir}(1, 1, 0, 2), \\
\tilde{P}_4 \mid \mathbf{x} &\sim \mathrm{Dir}(3, 4, 1, 0),
\end{aligned}
\qquad
\mathbb{E}[\tilde{P}] = \begin{bmatrix}
0.000 & 0.300 & 0.100 & 0.600 \\
0.625 & 0.000 & 0.250 & 0.125 \\
0.250 & 0.250 & 0.000 & 0.500 \\
0.375 & 0.500 & 0.125 & 0.000
\end{bmatrix}.
$$

---

## 2. Posterior Inference for Exponential Holding-Time Rates $q$

Assuming independent $\mathrm{Exponential}(q_i)$ holding times per state and improper scale priors $\pi(q_i) \propto 1/q_i$, the conjugate Gamma posteriors are $q_i \mid \mathbf{t}_i \sim \mathrm{Gamma}\!\left(n_i,\, \sum_j t_{ij}\right)$:

| State $i$ | Visits ($n_i$) | Observed Holding Times | Total Time ($\sum t_{ij}$) | Posterior Distribution | $\mathbb{E}[q_i \mid \mathbf{t}_i]$ |
| :---: | :---: | --- | :---: | --- | :---: |
| **1** | `7` | `1, 1, 1, 3.4, 1.5, 1.2, 2.5` | `11.6` | $\mathrm{Gamma}(7, 11.6)$ | `0.6034483` |
| **2** | `5` | `1, 1.1, 1.8, 1, 1.8` | `6.7` | $\mathrm{Gamma}(5, 6.7)$ | `0.7462687` |
| **3** | `1` | `1.1` | `1.1` | $\mathrm{Gamma}(1, 1.1)$ | `0.9090909` |
| **4** | `6` | `1.4, 1, 1.6, 1.5, 1.3, 2.8` | `9.6` | $\mathrm{Gamma}(6, 9.6)$ | `0.6250000` |

---

## 3. Stationary Distribution & Parameter Uncertainty

Since all four states communicate, the chain is irreducible and its limiting distribution satisfies $\pi Q = 0$ (where generator rows are $Q_{ij} = q_i \tilde{P}_{ij}$ for $i \neq j$ and $Q_{ii} = -q_i$) with $\sum_{i=1}^4 \pi_i = 1$:

| Estimation Method | Long-Term State 3 Probability ($\pi_3$) |
| --- | :---: |
| **Plug-in Posterior Means** ($\mathbb{E}[\tilde{P}]$, $\mathbb{E}[q]$) | `0.09970986` |
| **Monte Carlo Posterior Uncertainty Propagation** ($n = 1000$ draws via `LearnBayes::rdirichlet` & `rgamma`) | `0.2959284` |

---

## 4. 30-Step Continuous-Time Path Simulation

Two 30-step CTMC realizations are simulated starting from state 4:
1. **Fixed Posterior Draw:** Sampling $\tilde{P}$ and $q$ once from their posteriors and holding them constant across all 30 steps.
2. **Online Sequential Posterior Updating:** Re-sampling $\tilde{P}$ and $q$ step-by-step while updating transition counts and cumulative holding times after every transition.

<p align="center">
  <img src="assets/ctmc_simulation_fixed.png" alt="30-Step CTMC Simulation with Fixed Posterior Parameters" width="430"/>
  &nbsp;&nbsp;
  <img src="assets/ctmc_simulation_online.png" alt="30-Step CTMC Simulation with Sequential Posterior Updates" width="430"/>
</p>

---

## 5. Joint Sojourn Exceedance Probability

For $k$ independent $\mathrm{Exponential}(\lambda)$ holding times where $\lambda \sim \mathrm{Gamma}(\alpha, \beta)$:

$$
\mathbb{E}\!\left[P(X_1 \ge 1, \dots, X_k \ge 1 \mid \lambda)\right] = \mathbb{E}\!\left[e^{-k\lambda}\right] = \left(\frac{\beta}{k + \beta}\right)^\alpha.
$$

Evaluating this for state 1 ($k = 7$ observed visits, $\alpha = 7$, $\beta = 11.6$):

- **Analytical value:** `0.03669571` (~3.7%)
- **Monte Carlo verification ($100{,}000$ samples):** `0.03666852`

Although the empirical average holding time in state 1 exceeds 1 time unit ($11.6 / 7 \approx 1.66$), observing **all seven** consecutive visits last $\ge 1$ has only ~3.7% probability under an exponential holding-time assumption—suggesting that state 1 durations may follow a non-exponential (e.g., deterministic floor or shifted) mechanism rather than a memoryless exponential law.

---

## Directory Structure

```text
03-ctmc-bayesian-inference/
├── ctmc_inference_and_simulation.ipynb   # Complete R notebook for CTMC Bayesian inference & simulation
└── assets/
    ├── observed_process.png              # Empirical 29-unit trajectory plot
    ├── ctmc_simulation_fixed.png         # 30-step fixed-draw simulation
    └── ctmc_simulation_online.png        # 30-step online sequential simulation
```

## Running Locally

Open [`ctmc_inference_and_simulation.ipynb`](ctmc_inference_and_simulation.ipynb) in Jupyter (IRkernel) or Google Colab. Simulation cells require the `LearnBayes` R package (`rdirichlet`).
