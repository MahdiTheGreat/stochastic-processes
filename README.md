# Stochastic Processes & Bayesian Modeling in R

A collection of computational statistics and stochastic modeling projects implemented in R, covering conjugate Bayesian inference, absorbing discrete-time Markov chains, Metropolis-Hastings MCMC, Galton-Watson branching processes, and continuous-time Markov chain (CTMC) Bayesian simulation.

---

## Projects Overview

| Module | Topics & Methods | Key Highlights | Notebook / Colab |
| :--- | :--- | :--- | :--- |
| **[01. Bayesian Inference & Absorbing Markov Chains](01-bayesian-inference-and-absorbing-markov-chain/README.md)** | Poisson-Gamma conjugacy, Negative Binomial predictive distributions, grid discretization, truncated-normal priors, fundamental matrix $F = (I - Q)^{-1}$ | Exact $P(k_7 = 18) \approx 0.0632$; expected throws to win $\approx 7.576$; $P(V \ge 1) = 2/3$; $P(V \ge 2) \approx 0.2556$ | [bayesian_and_markov_analysis.ipynb](01-bayesian-inference-and-absorbing-markov-chain/bayesian_and_markov_analysis.ipynb)<br/>[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/MahdiTheGreat/stochastic-processes/blob/main/01-bayesian-inference-and-absorbing-markov-chain/bayesian_and_markov_analysis.ipynb) |
| **[02. Metropolis-Hastings MCMC & Branching Processes](02-mcmc-and-branching-processes/README.md)** | 3D Metropolis-Hastings sampler, trace diagnostics, nonlinear disease probability prediction, PGF fixed-point extinction, Bayesian Gamma posterior integration | 10,000-step MCMC chain; predictive risk $\approx 0.2015\text{–}0.2068$; fixed-$\lambda$ vs. uncertain-$\lambda$ continuation extinction (`0.00038` vs. `0.0621`) | [mcmc_and_branching.ipynb](02-mcmc-and-branching-processes/mcmc_and_branching.ipynb)<br/>[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/MahdiTheGreat/stochastic-processes/blob/main/02-mcmc-and-branching-processes/mcmc_and_branching.ipynb) |
| **[03. Continuous-Time Markov Chain Bayesian Inference](03-ctmc-bayesian-inference/README.md)** | Dirichlet-multinomial embedded transitions, Gamma exponential holding-time posteriors, $\pi Q = 0$ stationary solving, online vs. fixed CTMC path simulation | Plug-in vs. uncertainty-propagated state 3 probability (`0.0997` vs. `0.2959`); analytical sojourn exceedance probability $\approx 3.7\%$ | [ctmc_inference_and_simulation.ipynb](03-ctmc-bayesian-inference/ctmc_inference_and_simulation.ipynb)<br/>[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/MahdiTheGreat/stochastic-processes/blob/main/03-ctmc-bayesian-inference/ctmc_inference_and_simulation.ipynb) |

---

## Visual Highlights

<table>
  <tr>
    <td align="center" width="33%">
      <a href="01-bayesian-inference-and-absorbing-markov-chain/README.md">
        <img src="01-bayesian-inference-and-absorbing-markov-chain/assets/predictive_distribution.png" width="260" alt="Negative Binomial Predictive Distribution"/><br/>
        <b>1. Predictive & Markov Analysis</b>
      </a>
    </td>
    <td align="center" width="33%">
      <a href="02-mcmc-and-branching-processes/README.md">
        <img src="02-mcmc-and-branching-processes/assets/trace_theta3.png" width="260" alt="MCMC Trace Plot"/><br/>
        <b>2. MCMC & Branching Extinction</b>
      </a>
    </td>
    <td align="center" width="33%">
      <a href="03-ctmc-bayesian-inference/README.md">
        <img src="03-ctmc-bayesian-inference/assets/ctmc_simulation_fixed.png" width="260" alt="CTMC Path Simulation"/><br/>
        <b>3. CTMC Inference & Simulation</b>
      </a>
    </td>
  </tr>
</table>

---

## Repository Structure

```text
stochastic-processes/
├── 01-bayesian-inference-and-absorbing-markov-chain/
│   ├── bayesian_and_markov_analysis.ipynb
│   ├── scripts/                               # Standalone R scripts for Poisson-Gamma & discretization
│   ├── data/                                  # Transition graph adjacency specification
│   ├── assets/                                # Posterior plots, board layout, and state graph
│   └── README.md
├── 02-mcmc-and-branching-processes/
│   ├── mcmc_and_branching.ipynb
│   ├── disease_data.txt                       # Pollutant concentration, temperature & disease outcomes
│   ├── scripts/                               # Standalone branching process simulation utilities
│   ├── assets/                                # Scatter data, MCMC trace plots, PGF & tree figures
│   └── README.md
├── 03-ctmc-bayesian-inference/
│   ├── ctmc_inference_and_simulation.ipynb
│   ├── assets/                                # Empirical trajectory & 30-step CTMC simulations
│   └── README.md
├── .devcontainer/                             # Jupyter Data Science container environment
├── utilities.R                                # Reusable R helpers: matrix powers, DTMC & Brownian motion
└── README.md
```

---

## Environment & Dependencies

### Interactive Notebooks (Jupyter / Google Colab)
Each project includes an **Open In Colab** badge at the top of its notebook and README, alongside a `.devcontainer/` specification for local reproducible Jupyter Data Science containers.

### R Package Dependencies
- **Module 01:** `truncnorm`, `ggplot2`
- **Module 02:** `rootSolve`
- **Module 03:** `LearnBayes`

Install all required R packages at once:

```r
install.packages(c("truncnorm", "ggplot2", "rootSolve", "LearnBayes"))
```

### Utility Functions (`utilities.R`)
[`utilities.R`](utilities.R) provides lightweight standalone helpers for stochastic simulation in R:
- `matrixpower(mat, k)` — recursive $k$-th matrix power
- `markov(init, mat, n, labels)` — discrete-time Markov chain path simulator
- `stationary(mat)` — eigenvector-based stationary distribution solver
- `bm(t, n)` — standard Brownian motion sample path generator

---

## Contributors

Mahdi Afarideh, Jan Marten Winkler, and Fredrik Nyström.
