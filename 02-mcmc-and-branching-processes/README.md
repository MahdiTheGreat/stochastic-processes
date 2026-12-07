# Metropolis-Hastings MCMC and Poisson Branching Processes

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/MahdiTheGreat/stochastic-processes/blob/main/02-mcmc-and-branching-processes/mcmc_and_branching.ipynb)

This module applies Bayesian computational methods in R across two stochastic modeling tasks:

1. **Metropolis-Hastings Markov Chain Monte Carlo (MCMC)** for parameter estimation and posterior predictive risk inference in a nonlinear disease-incidence model.
2. **Galton-Watson Poisson Branching Processes** for exact fixed-point extinction probabilities and Bayesian extinction integration under unknown offspring rates.

---

## 1. Nonlinear Disease Risk Inference via Metropolis-Hastings MCMC

Given environmental exposure data (`disease_data.txt`) containing pollutant concentration $x_i$, temperature $y_i$, and binary disease status $z_i \in \{0, 1\}$, disease probability is modeled as:

$$
\pi(z = 1 \mid x, y, \theta_1, \theta_2, \theta_3) = f(x, y, \theta_1, \theta_2, \theta_3) = \frac{\exp\!\left(e^{\theta_1}x + e^{\theta_2}(y - \theta_3)^2\right) - 1}{\exp\!\left(e^{\theta_1}x + e^{\theta_2}(y - \theta_3)^2\right) + 1},
$$

with parameter vector $\theta = (\theta_1, \theta_2, \theta_3) \in \mathbb{R}^3$ and uniform improper priors $\pi(\theta_i) \propto 1$.

<p align="center">
  <img src="assets/scatter_data.png" alt="Scatter Plot of Pollutant Concentration vs Temperature by Disease Status" width="420"/>
</p>

### 1.1 Posterior Formulation & Sampler Configuration

- **Likelihood & Posterior:** Under i.i.d. Bernoulli observations,
  $$\pi(\theta \mid D) \propto \prod_{i=1}^N f(x_i, y_i, \theta)^{z_i}\left(1 - f(x_i, y_i, \theta)\right)^{1-z_i}.$$
- **Metropolis-Hastings Proposal:** Symmetric random walk adding $\epsilon_k \sim \mathcal{N}(0, 0.4^2)$ independently to each parameter across a chain of `10000` steps (`500` burn-in iterations removed before posterior averaging).
- **Acceptance Log-Ratio:** Evaluated via numerically stable log-likelihood differences $\log \pi(\theta^* \mid D) - \log \pi(\theta \mid D)$.

<p align="center">
  <img src="assets/trace_theta1_theta2.png" alt="MCMC Trace Plot for Theta1 and Theta2" width="410"/>
  &nbsp;&nbsp;
  <img src="assets/trace_theta3.png" alt="MCMC Trace Plot for Theta3" width="410"/>
</p>

### 1.2 Posterior Estimates & Predictive Results

- **Posterior Means (post burn-in):**
  - $\hat{\theta}_1 \approx -0.7834$
  - $\hat{\theta}_2 \approx -1.2439$
  - $\hat{\theta}_3 \approx 18.5161$
- **Predicted disease probability at $x = 0.7$, $y = 19$:** `0.2015` – `0.2068` (Monte Carlo posterior average over chain draws)
- **Predicted probability that 9 out of 10 identically exposed animals at $(x=0.7, y=19)$ develop the disease:**
  $$\frac{1}{n}\sum_{j=1}^n \binom{10}{9} p(\theta^{(j)})^9 \left(1 - p(\theta^{(j)})\right)^1 \approx 0.0002829$$

---

## 2. Poisson Branching Processes & Extinction Analysis

<p align="center">
  <img src="assets/branching_process.png" alt="Five-Generation Branching Process Realization" width="380"/>
  &nbsp;&nbsp;
  <img src="assets/extinction_fixed_point.png" alt="Probability Generating Function Fixed Point" width="380"/>
</p>

### 2.1 Fixed Offspring Rate ($\lambda = 1.4$)

For a $\mathrm{Poisson}(\lambda)$ offspring distribution, the probability generating function is $G(s) = \mathbb{E}[s^X] = e^{\lambda(s-1)}$. Solving $s = e^{1.4(s-1)}$ numerically with `uniroot` yields:

- **Single-ancestor extinction probability:** $P(E) \approx 0.4890$ (`0.488989`)
- **Continuation extinction from generation 5 ($Z_5 = 11$ independent lineages):**
  $$P(E \mid Z_5 = 11) = P(E)^{11} \approx 0.000382$$

### 2.2 Bayesian Offspring Rate Inference ($\pi(\lambda) \propto 1/\lambda$)

Observing the 5-generation tree in `assets/branching_process.png` yields offspring frequencies across $25$ parent branches totaling $35$ offspring:

| Offspring Count $k$ | Observed Branches $c_k$ | Total Offspring Contribution |
| :---: | :---: | :---: |
| `0` | `6` | `0` |
| `1` | `6` | `6` |
| `2` | `10` | `20` |
| `3` | `3` | `9` |
| **Total** | **25** | **35** |

Combining the likelihood $L(\lambda) = \frac{\lambda^{35}}{2^{10} \cdot 6^3} e^{-25\lambda}$ with the improper scale prior $\pi(\lambda) \propto 1/\lambda$ gives the conjugate posterior:

$$
\pi(\lambda \mid D) = \mathrm{Gamma}(\lambda; 35, 25).
$$

### 2.3 Marginal Extinction Probability Under Parameter Uncertainty

Integrating extinction probability against $\mathrm{Gamma}(\lambda; 35, 25)$ via `rootSolve::uniroot.all` and numerical integration gives:

- **Marginal extinction probability from $Z_0 = 1$:**
  $$P(E \mid D) = \int_0^\infty \pi(\lambda \mid D)\,P(E \mid \lambda)\,d\lambda \approx 0.5306$$
- **Continuation extinction probability from $Z_5 = 11$:**
  $$P(E \mid Z_5 = 11, D) = \int_0^\infty \pi(\lambda \mid D)\,P(E \mid \lambda)^{11}\,d\lambda \approx 0.0621$$

Incorporating posterior uncertainty noticeably increases tail extinction risk—most strongly in the $Z_5 = 11$ continuation probability (`0.0621` vs. `0.00038` under fixed $\lambda = 1.4$)—because posterior mass below $\lambda = 1$ carries non-negligible probability.

---

## Directory Structure

```text
02-mcmc-and-branching-processes/
├── mcmc_and_branching.ipynb   # Full MCMC sampler, diagnostics, and branching integration in R
├── disease_data.txt           # Observed (x, y, z) environmental disease incidence dataset
├── scripts/
│   └── branching.R            # Standalone R branching simulation utilities
└── assets/                    # Scatter plots, MCMC traces, tree realization, and G(s) curve
```

## Running Locally

Open [`mcmc_and_branching.ipynb`](mcmc_and_branching.ipynb) in Jupyter (IRkernel) or Google Colab. The integration cells require the `rootSolve` R package.
