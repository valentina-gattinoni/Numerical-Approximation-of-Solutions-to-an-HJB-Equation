# Numerical Approximation of Solutions to an HJB Equation for Dam Management Problem with Energy Production

**Master's Thesis — Valentina Gattinoni**  
**Politecnico di Milano** | valentina.gattinoni@mail.polimi.it

---

## Overview

This repository contains the MATLAB implementation of the numerical scheme developed in **Chapter 5** of the thesis. The goal is to approximate the solution of a Hamilton-Jacobi-Bellman (HJB) equation arising from a **stochastic optimal control problem** for the management of a hydropower dam.

The model describes the optimal operation strategy of a dam manager who must decide:
- **When to activate/deactivate the turbine** (switching between state `i=0` and `i=1`), paying a switching cost `k`;
- **How much water to release through the spillway** (control variable `β ∈ {0, β̄}`);

subject to the stochastic dynamics of the water level and electricity price, with the objective of **maximizing the expected discounted revenue** from electricity production while penalizing dangerous water levels.

The numerical approach is based on a **finite difference scheme** leading to a **controlled Markov chain approximation**, following the method of Kushner & Dupuis (2013).

---

## Repository Structure

```
.
├── Numerical_solution_v1.m                             # Main script: base scenario, full pipeline + plots
├── Nsv1_param.m                                        # Parametric function for sensitivity analysis
├── plots_final.m                                       # Script to generate all sensitivity analysis plots
└── GattinoniValentina_Thesis_Numerical_Approximation_of_Solutions.pdf  # Thesis chapter (Chapter 5)
└── README.md
```

---

## File Descriptions

### `Numerical_solution_v1.m`
Main script implementing the iterative scheme for the **base scenario**. It:
1. Defines all model parameters (dam, turbine, water level dynamics, electricity price model).
2. Builds the spatial discretization grid over `h ∈ [0, h̄]`.
3. Runs the iterative scheme to compute the value functions `w0(h)` (turbine OFF) and `w1(h)` (turbine ON).
4. Produces plots of `w0` and `w1` as functions of the water level `h`.

### `Nsv1_param.m`
A **function version** of the numerical solver, accepting variable parameters `(E, h_minus, h_plus, coef)` as inputs and returning the converged value functions `w0`, `w1` and the grid `h_values_all`. Used by `plots_final.m` to run multiple scenarios efficiently.

### `plots_final.m`
Script for **sensitivity analysis**. Calls `Nsv1_param` with varying parameters and produces 6 comparative plots:
- Effect of energy revenue `E` on `w0`
- Effect of minimal turbine activation level `h₋` on `w0`
- Effect of the penalty coefficient on `w0` (full view and zoom)
- Effect of the critical water level `h₊` on `w0` (full view and zoom)

---

## Model Parameters

| Parameter | Description | Base Value |
|-----------|-------------|------------|
| `h_bar` | Maximum water level in the dam | 100 |
| `h_plus` | Critical water level (penalty threshold) | 80 |
| `h_minus` | Minimum level to activate the turbine | 50 |
| `beta_bar` | Maximum spillover flow rate | 0.01 |
| `E` | Energy revenue per unit of surface | 50 |
| `h0` | Turbine position relative to dam base | -1 |
| `chi` | Standard waste (Francis turbine) | 0.05 |
| `k` | Switching cost | 0.1 |
| `mu` | Expected river inflow level | 0.1 |
| `sigma` | Volatility of river inflow | 0.05 |
| `lambda` | Drift of electricity price model | 0.1 |
| `gamma` | Volatility of electricity price | 0.05 |
| `r` | Discount rate (must satisfy `r > lambda`) | 0.2 |
| `rho` | Correlation between Brownian motions | 0.04 |
| `g` | Gravitational acceleration | 9.806 |
| `S` | Renormalized basin surface | 1 |

The penalty function for exceeding `h_plus` is **quadratic**: `coef * max(h - h_plus, 0)²`, with `coef = 0.001` in the base scenario.

---

## Numerical Scheme

The HJB system is discretized over a grid `G = {δ, 2δ, ..., h̄}` with step `δ = h̄/1000` and solved via the following iterative update (N = 30 iterations):

**For h ∈ [δ, h₋]** (turbine OFF only):

$$w_0^{(n+1)}(h) = \max_{\beta \in \{0, \bar{\beta}\}} \frac{p_1 \, w_0^{(n)}(h+\delta) + p_2 \, w_0^{(n)}(h-\delta) + G_h^0 \cdot \Delta t^\delta}{1 + (r - \lambda)\Delta t^\delta}$$

**For h ∈ [h₋, h̄]** (both states):

$$w_i^{(n+1)}(h) = \max\!\left(\max_{\beta \in \{0,\bar{\beta}\}} V^{(n)}(i, h, \beta),\ w_{1-i}^{(n)}(h) - k\right)$$

where `p1`, `p2` are the Markov chain transition probabilities and `Δtδ` is the local time step derived from the diffusion coefficients.

---

## Key Results

- **`w0`** is identically zero for `h < h₋ = 50` (no revenue possible below minimum turbine level), then increases monotonically until the penalty region `h > h₊ = 80`.
- **`w1`** is defined only for `h ≥ h₋` and is always above `w0 - k`, consistent with the switching cost structure.
- Higher energy revenue `E` increases the value function and delays spillway activation.
- The critical level `h₊` has a stronger impact on the value function than the penalty coefficient, highlighting the importance of a well-calibrated penalty threshold.

---

## References

- Kushner, H.J. & Dupuis, P. (2013). *Numerical Methods for Stochastic Control Problems in Continuous Time*. Springer.
- Black, F. & Scholes, M. (1973). *The Pricing of Options and Corporate Liabilities*. Journal of Political Economy.
