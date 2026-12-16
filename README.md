# Optimal Control of an Electric Train

[![MATLAB](https://img.shields.io/badge/MATLAB-R2026b%2B-0076A8?logo=mathworks&logoColor=white)](https://www.mathworks.com/)
[![LaTeX](https://img.shields.io/badge/LaTeX-XeLaTeX%20%2F%20LuaLaTeX-008080?logo=latex&logoColor=white)](https://www.latex-project.org/)
[![Course](https://img.shields.io/badge/NTUA%20ECE-Advanced%20Control%20Systems-1B365D)]()

This repository features the assignment of the course **"Advanced Automatic Control Systems Techniques"**, taken during the 7th semester at the School of Electrical and Computer Engineering of the National Technical University of Athens (NTUA). It belongs to Flow S (Signals, Automatic Control and Robotics).

This project covers the theoretical design, numerical solution, simulation and comparative evaluation of **open - loop and closed - loop optimal control** techniques for a nonlinear model of an electric train with regenerative braking capability and input saturation constraints.

---

## Table of Contents

- [Project Overview](#project-overview)
- [Part I: Preparation (Questions 1–3)](#part-i-preparation-questions-13)
- [Part II: Optimal Control of an Electric Train (Questions 4–9)](#part-ii-optimal-control-of-an-electric-train-questions-49)
- [Key Results](#key-results)
- [Repository Structure](#repository-structure)
- [How to Run](#how-to-run)
- [References](#references)
- [Author](#author)

---

## Project Overview

This repository contains the complete theoretical analysis, **MATLAB** simulation scripts, and **LaTeX** technical report for both the mandatory and optional parts of the assignment:

1. **Part I (Questions 1–3 — Optional):** Introductory optimal control problems covering minimum-time control (*Bang–Bang*), finite-horizon quadratic control of an unstable system, and time-varying/time-invariant LQR design.
2. **Part II (Questions 4–8 — Mandatory):** Minimum-energy control of a nonlinear electric train via Pontryagin's Minimum Principle (TPBVP), open-loop sensitivity analysis, linearization along the optimal trajectory, and local LTV LQR feedback controller design (*Feedforward + Feedback*).
3. **Question 9 (Optional):** Vectorized discrete **Dynamic Programming (DP)** implementation and comparative evaluation against the `BVP + LTV LQR` architecture under small and larger initial disturbances.

---

## Part I: Preparation (Questions 1–3)

### 1. Minimum-Time Control Problem (Double Integrator)
* **System:** $\dot{x}_1 = x_2,\; \dot{x}_2 = b u$ with $b = 1$, $\vert{}u(t)\vert{} \le 1$, $x(0) = [-1,\, 0]^T$, and $x(T) = [0,\, 0]^T$.
* **Open-loop control:** *Bang–Bang* control with a single switching instant at $t_s = 1\,\text{s}$ and minimum time $T^* = 2\,\text{s}$ ($u^* = +1$ for $t \in [0, 1)$, $u^* = -1$ for $t \in (1, 2]$).
* **Closed-loop control:** State-feedback law $u = \gamma(x)$ defined by the switching curve $s(x) = x_1 + \frac{1}{2}x_2\vert{}x_2\vert{} = 0$ in the phase plane.
* **Robustness for $b = 1.02$:** The open-loop controller exhibits a permanent position error of $x_1(2) = +0.02$, whereas in the closed-loop system the switching curve turns into an attractive sliding surface (*sliding mode / chattering*), driving the final error to zero.

### 2. Finite-Horizon Quadratic Optimal Control
* **System:** Unstable LTI system $\dot{x} = \begin{bmatrix} 0 & 1 \\ 2 & 3 \end{bmatrix} x + \begin{bmatrix} 4 \\ 5 \end{bmatrix} u$, $x(0) = [0, -1]^T$, $T = 10$, minimizing $J = 5(x_1(10) - 10)^2 + 8x_2^2(10) + \int_0^{10} u^2\,dt$.
* **Numerical solution:** Due to the strongly unstable eigenvalue $\mu_1 \approx 3.5616$ ($e^{\mu_1 T} \approx 3 \times 10^{15}$), the TPBVP is solved in a numerically stable manner using the **Sweep Method** ($\lambda(t) = P(t)x(t) + s(t)$), integrating the equations for $P(t), s(t)$ backward in time and the stabilized state dynamics forward in time.

### 3. Time-Varying and Time-Invariant LQR
* **System:** $\dot{x} = \begin{bmatrix} 0 & \cos\omega t \\ \sin\omega t & 0 \end{bmatrix} x + \begin{bmatrix} 0 \\ 1 \end{bmatrix} u$ with $Q_f = 100 I_2$, $Q = I_2$, and $R = 1$.
* **Case $\omega = 2\pi,\; T = 100$ (LTV LQR):** Backward integration of the Differential Riccati Equation (DRE). Away from $t = 100$, the matrix $P(t)$ converges to a periodic solution with period $1\,\text{s}$.
* **Case $\omega = 0,\; T = \infty$ (LTI LQR):** Analytical solution of the Algebraic Riccati Equation (ARE), yielding $P = \begin{bmatrix} \sqrt{3} & 1 \\ 1 & \sqrt{3} \end{bmatrix}$ and the constant feedback law $u^*(t) = -x_1(t) - \sqrt{3}\,x_2(t)$ (damping ratio $\zeta \approx 0.866$).

---

## Part II: Optimal Control of an Electric Train (Questions 4–9)

### Mathematical Model & Minimum-Energy Cost Functional
The electric train is driven by a separately excited DC motor with constant field excitation and controllable armature current $u(t) = I_a(t) \in [-2,\, 2]$, subject to linear viscous friction and quadratic aerodynamic drag:

$$\dot{x}_1 = x_2, \qquad \dot{x}_2 = -k_1 x_2 - k_2 x_2^2 + k_3 u$$

where $x_1$ is position and $x_2$ is speed, with parameters $k_1 = 0.5$, $k_2 = 0.1$, $k_3 = 1$, $k_4 = 10$, $R = 0.3$, $c_1 = c_2 = 1000$, $x_{1f} = 10$, and $T = 10$. The cost functional minimizes total electrical energy consumption (accounting for energy recovery via **regenerative braking** when $x_2 > 0,\, u < 0$) along with terminal penalties for stopping at the target position:

$$J = c_1\bigl(x_1(T) - x_{1f}\bigr)^2 + c_2 x_2^2(T) + \int_0^T \bigl(k_4 x_2 u + R u^2\bigr)\,dt$$

### Implementation Methodology
* **Questions 4 & 5 (Open-Loop / TPBVP):** Application of Pontryagin's Minimum Principle yielding the saturated optimal control $u^* = \operatorname{sat}_{[-2, 2]}\!\left(-\frac{k_4 x_2 + k_3 \lambda_2}{2R}\right)$. The resulting 4th-order nonlinear TPBVP is solved in MATLAB using `bvp4c` with a **continuation method** (gradually increasing $c_1, c_2$ with a smooth `tanh` saturation approximation before solving the exact hard-saturation problem).
* **Question 6 (Open-Loop Sensitivity):** Forward simulation of the nonlinear train applying only the precomputed open-loop input $u^*(t)$ under perturbed initial conditions $x(0) = [0.2,\, 0.1]^T$.
* **Questions 7 & 8 (Trajectory Linearization & LTV LQR):** Linearization around the nominal optimal trajectory $(x^*(t), u^*(t))$ with Jacobians $A(t) = \begin{bmatrix} 0 & 1 \\ 0 & -k_1 - 2k_2 x_2^*(t) \end{bmatrix}$ and $B = \begin{bmatrix} 0 \\ k_3 \end{bmatrix}$. Design of the corrective feedback controller $v^*(y, t) = -K(t)y(t)$ minimizing $J_2 = 20y_1^2(T) + 20y_2^2(T) + \int_0^T (2y_1^2 + 2y_2^2 + v^2)\,dt$ via the DRE, and application of the combined control law $u_{\text{cl}}(t) = \operatorname{sat}_{[-2,2]}\bigl(u^*(t) - K(t)(x(t) - x^*(t))\bigr)$.
* **Question 9 (Dynamic Programming):** Discretization of time ($N_t = 100,\; \Delta t = 0.1\,\text{s}$), state space ($181 \times 81$ grid), and control input ($81$ levels in $[-2, 2]$) using RK2 dynamics and a fully vectorized backward Bellman recursion (runtime: **$0.35\,\text{s}$**), producing a global feedback policy $u_k^*(x_1, x_2)$ and value function $V_0(x_1, x_2)$.

---

## Key Results

### 1. Open-Loop vs. Closed-Loop Control (Initial Disturbance $x_1(0) = 0.200,\; x_2(0) = 0.100$)

| Control Case | $x_1(T)$ | $x_2(T)$ | Energy $E$ | Total Cost $J$ |
| :--- | :---: | :---: | :---: | :---: |
| **Nominal (Question 5)** | `9.9928` | `0.0023` | `64.8014` | `64.8580` |
| **Open-Loop (Question 6)** | `10.3403` | `0.0024` | `66.4465` | `182.2899` |
| **Closed-Loop LQR (Question 8)** | `9.9928` | `0.0023` | `61.7904` | `61.8470` |

* The nominal optimal trajectory exhibits three distinct phases: **maximum-current acceleration** ($u^* = +2$), **steady cruising** ($x_2^* \approx 1.06,\; u^* \approx 0.65$), and **regenerative braking** ($u^* = -2$).
* In the **open-loop** case, the initial disturbance causes a permanent final position overshoot of $+0.3403$, nearly **tripling** the total cost ($J = 182.29$).
* The **closed-loop LQR** controller eliminates both state deviations before $t = 6\,\text{s}$, accurately restores the nominal terminal state, and lowers the total cost to $J = 61.85$ by leveraging the favorable initial head start.

### 2. BVP + LTV LQR (Question 8) vs. Dynamic Programming (Question 9)

| Initial Condition | Method | $x_1(T)$ | $x_2(T)$ | Energy $E$ | Total Cost $J$ |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **Nominal $[0,\, 0]$** | Q8 (`BVP+LQR`) | `9.9928` | `0.0023` | `64.8021` | `64.8587` |
| | Q9 (`DP`) | `9.9919` | `0.0084` | `65.4893` | `65.6259` |
| **Small Disturbance $[0.2,\, 0.1]$** | Q8 (`BVP+LQR`) | `9.9928` | `0.0023` | `61.7904` | `61.8470` |
| | Q9 (`DP`) | `9.9893` | `0.0091` | `62.2596` | `62.4572` |
| **Larger Disturbance $[-0.5,\, 0.4]$** | Q8 (`BVP+LQR`) | `9.9928` | `0.0023` | `70.1054` | `70.1621` |
| | Q9 (`DP`) | `9.9944` | `0.0080` | `70.5114` | `70.6069` |

* **Dynamic Programming** matches the continuous optimal cost within $0.6\text{--}1.2\%$ (the slight gap stems from grid discretization and numerical diffusion across $100$ linear interpolation steps).
* Under the larger disturbance $[-0.5,\, 0.4]$, the `LQR` aggressively accelerates with a speed overshoot ($x_2 \approx 1.25$) to track back onto the original nominal trajectory, whereas `DP` globally re-optimizes the path with a smooth, flat cruising speed ($x_2 \approx 1.11$) and no overshoot, progressively narrowing the cost gap as the disturbance grows.

---

## Repository Structure

```text
.
├── README.md
├── matlab/
│   ├── part1_q1_min_time.m                  # Q1: Minimum-time Bang-Bang control (b = 1 & b = 1.02)
│   ├── part1_q2_sweep_method.m              # Q2: Unstable LTI TPBVP via Sweep Method
│   ├── part1_q3_lqr.m                       # Q3: Time-varying (DRE) & time-invariant (ARE) LQR
│   ├── train_optimal_control.m              # Q5–Q8: Train BVP (bvp4c), sensitivity & LTV LQR
│   └── train_dp_q9.m                        # Q9: Vectorized Dynamic Programming vs. LQR
└── report/
    ├── main.tex                             # LaTeX source of the technical report
    ├── report.pdf                           # Compiled technical report
    └── figures/
        ├── image.png                        # NTUA logo
        ├── part1_simulation_b_1.png         # Q1: Response for b = 1.00
        ├── part1_simulation_b_102.png       # Q1: Comparison for b = 1.02 (sliding mode)
        ├── part1_optimal_trajectory.png     # Q2: Optimal trajectory & control input
        ├── part1_riccati_matrix_elements.png # Q3: Riccati matrix & closed-loop response (ω = 2π)
        ├── closed_loop_simulation.png       # Q3: Closed-loop response (ω = 0, T = ∞)
        ├── optimal_trajectory.png           # Q5: Nominal optimal train trajectory
        ├── lqr_gain.png                     # Q7: DRE solution & LQR feedback gains K(t)
        ├── comparison.png                   # Q6 & Q8: Open-loop vs. closed-loop comparison
        ├── comp_small.png                   # Q8 vs. Q9: Small disturbance [0.2, 0.1]
        ├── comp_larg.png                    # Q8 vs. Q9: Larger disturbance [-0.5, 0.4]
        └── policy_value_func.png            # Q9: Optimal policy map u*(x,0) & value function V0
