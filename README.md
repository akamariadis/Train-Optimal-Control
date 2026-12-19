# Optimal Control of an Electric Train

[![MATLAB](https://img.shields.io/badge/MATLAB-R2026b%2B-0076A8?logo=mathworks&logoColor=white)](https://www.mathworks.com/)

This repository features the assignment of the course **"Advanced Automatic Control Systems Techniques"**, taken during the 7th semester at the School of Electrical and Computer Engineering of the National Technical University of Athens (NTUA). The course belongs to Flow S (Signals, Automatic Control and Robotics).

This project covers the theoretical design, numerical solution, simulation and comparative evaluation of open - loop and closed - loop optimal control techniques for a nonlinear model of an electric train with regenerative braking capability and input saturation constraints.

## Overview

### Part I: Introductory Optimal Control (Questions 1 to 3)
- **Minimum-Time Control:** Open loop Bang Bang control and closed loop switching curve for a double integrator, including robustness testing under parameter mismatch (`b = 1.02`).
- **Finite Horizon Quadratic Control:** Solving a TPBVP for an unstable linear system using the numerically stable Sweep Method.
- **LQR Design:** Solving both a time varying finite horizon problem (Differential Riccati Equation) and a time invariant infinite horizon problem (Algebraic Riccati Equation).

### Part II: Electric Train Minimum-Energy Control (Questions 4 to 9)
- **Open Loop Optimal Control (Questions 4 to 5):** Applying Pontryagin's Minimum Principle with armature current limits (`[-2, 2]`) and solving the resulting nonlinear TPBVP in MATLAB via `bvp4c` with continuation.
- **Disturbance Sensitivity (Question 6):** Evaluating open loop tracking degradation under perturbed initial conditions.
- **Trajectory Linearization & LTV LQR (Questions 7 to 8):** Linearizing around the nominal trajectory and adding a time varying LQR feedback controller, for both feedforward and feedback approaches.
- **Dynamic Programming (Question 9):** Vectorized discrete Bellman recursion (`0.35 s` runtime) producing a global feedback policy, compared directly against the BVP and LQR controller.

## Key Results

For an initial disturbance of `x(0) = [0.2, 0.1]`:

| Method | Final Position `x1(T)` | Final Speed `x2(T)` | Energy `E` | Total Cost `J` |
| :--- | :---: | :---: | :---: | :---: |
| Nominal (Q5) | 9.9928 | 0.0023 | 64.8014 | 64.8580 |
| Open-Loop (Q6) | 10.3403 | 0.0024 | 66.4465 | 182.2899 |
| Closed-Loop LQR (Q8) | 9.9928 | 0.0023 | 61.7904 | 61.8470 |
| Dynamic Programming (Q9) | 9.9893 | 0.0091 | 62.2596 | 62.4572 |

- **Nominal profile:** Maximum current acceleration, steady cruising and regenerative braking at the end of the trip.
- **Open-loop vs. LQR:** Open loop control accumulates a permanent position error (`+0.34`) and nearly triples the cost, while LQR eliminates the error and recovers the exact nominal terminal state.
- **LQR vs. DP:** Dynamic Programming stays within `0.6–1.2%` of the continuous solution while avoiding the speed overshoot caused by local LQR tracking under larger initial disturbances (`[-0.5, 0.4]`).
