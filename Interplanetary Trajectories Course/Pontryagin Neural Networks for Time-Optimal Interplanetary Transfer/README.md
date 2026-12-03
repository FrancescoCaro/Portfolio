# Time-Optimal Low-Thrust Earth–Mars Transfer with Pontryagin Neural Networks

Solution of the **time-optimal, planar, low-thrust transfer between the circular orbits of the Earth and Mars** with a **Pontryagin neural network (PoNN)** built on the extreme theory of functional connections (X-TFC). Implemented in MATLAB (constrained expressions, extreme learning machine, Levenberg–Marquardt training with an exact Jacobian), with the full write-up in LaTeX.

Developed as coursework for *Interplanetary Trajectories*.

![Time-optimal Earth–Mars transfer](figures/trajectory.png)

## The problem

Low-thrust propulsion makes it possible to reach Mars with a small propellant mass, but the transfer needs a continuous control history. Its optimization with the indirect method leads to a two-point boundary value problem (TPBVP) that is notoriously sensitive to the initial guess of the costates. Physics-informed neural networks offer an alternative: the unknown functions are approximated with neural networks and the residuals of the governing equations are minimized on a set of collocation points.

The task was to:

1. apply the PoNN framework to the time-optimal Earth–Mars transfer and find the optimal transfer time t_f;
2. compare the PoNN solution with the numerical propagation of the dynamics driven by the control reconstructed from the PoNN;
3. report the state differences at arrival;
4. compute the RMSEs between the PoNN and the propagated states on a finer grid with points withheld from training.

## Method

**Model.** The spacecraft moves in the ecliptic plane under the Sun's gravity, with polar state x = [r, θ, v_r, v_θ, m]ᵀ, throttle δ and thrust angle α:

$$
\dot r = v_r, \quad \dot\theta = \frac{v_\theta}{r}, \quad \dot v_r = \frac{v_\theta^2}{r} - \frac{\mu}{r^2} + \delta\frac{T_{max}}{m}\cos\alpha, \quad \dot v_\theta = -\frac{v_r v_\theta}{r} + \delta\frac{T_{max}}{m}\sin\alpha, \quad \dot m = -\delta\, q_{max}
$$

It departs from the Earth's circular orbit (r₀ = 1.5·10⁸ km, m₀ = 2000 kg) and must reach Mars' circular orbit (r_f = 2.28·10⁸ km) with free final anomaly and mass, minimizing J = k₀ t_f. The problem is solved in canonical units (DU = 1.5·10⁸ km, μ = 1).

**Indirect method.** Pontryagin's minimum principle gives the optimal thrust direction opposite to the primer vector p = [λ_vr, λ_vθ]ᵀ,

$$
\hat{\mathbf{T}}^* = -\frac{\mathbf{p}}{\|\mathbf{p}\|}
$$

From the costate equations and the transversality conditions, λ_θ ≡ 0 and λ_m ≥ 0, so the optimal throttle is δ = 1 for the whole transfer and the mass is known analytically, m(t) = m₀ − q_max t. The TPBVP reduces to r, v_θ, λ_r, λ_vr, λ_vθ and the unknown t_f.

**Constrained expressions (X-TFC).** Each unknown function is written as a constrained expression that satisfies the boundary conditions analytically, whatever the free function is:

$$
y(\tau) = \mathbf{h}(\tau)\boldsymbol{\beta} + \sum_k \varphi_k(\tau)\,\Gamma_k(y), \qquad \mathbf{h}(\tau) = \boldsymbol{\sigma}(\tau) - \sum_k \varphi_k(\tau)\,\Gamma_k(\boldsymbol{\sigma})
$$

The free function is a shallow neural network with L = 20 tanh neurons, trained as an extreme learning machine (input weights and biases fixed at random, only the output weights β trained). The radius uses four constraints (r and v_r = 0 at both ends) with cubic switching functions, so the radial dynamics is treated as a single second-order equation; v_θ uses two linear switching functions; the costates are unconstrained. Time is mapped to τ ∈ [−1, 1] with τ = b²t − 1, which makes b (and so t_f = 2/b² > 0) an unknown of the problem.

**Training.** The residuals of the five differential equations on N = 50 collocation points form the loss vector, and the TPBVP becomes an unconstrained nonlinear least-squares problem

$$
\mathbf{X} = [\boldsymbol\beta_r,\ \boldsymbol\beta_{v_\theta},\ \boldsymbol\beta_{\lambda_r},\ \boldsymbol\beta_{\lambda_{v_r}},\ \boldsymbol\beta_{\lambda_{v_\theta}},\ b] \in \mathbb{R}^{101}, \qquad \min_{\mathbf{X}} \|\mathbf{L}(\mathbf{X})\|^2, \quad \mathbf{L} \in \mathbb{R}^{250}
$$

solved with `lsqnonlin` (Levenberg–Marquardt) from a random initial guess and t_f = 5 months. No initial guess of the costates is needed.

**Exact Jacobian with ADiGator.** The 250×101 Jacobian of the loss is computed by automatic differentiation with **ADiGator**, which generates, before the optimization, a MATLAB file returning the residuals together with the nonzero Jacobian entries. A shell function assembles the full Jacobian and passes it to `lsqnonlin`. An exact Jacobian is needed here: the hidden-layer matrix is badly conditioned, and finite differences are not accurate enough to reach small residuals.

**Validation.** The thrust direction reconstructed from the costate networks is used to propagate the equations of motion with `ode113` (RelTol 3·10⁻¹⁴, AbsTol 10⁻¹⁴). The PoNN and the propagated states are compared on 1000 equally spaced points, keeping the 998 that were never used in training.

## Results

| Quantity | Value |
|---|---|
| Transfer time t_f | **3.8429 TU = 224.3 days** (7.37 months) |
| Final mass | 1424.57 kg |
| Propellant mass | 575.43 kg (29% of m₀) |
| Final loss ‖L‖² | 5.79·10⁻⁸ (333 LM iterations) |
| H(t_f) | −1.17·10⁻⁵ < 0 |

The transfer time agrees with the reference solution of the course material (3.84 TU, 224.1 days).

Differences between the PoNN prediction and the numerical propagation (RMSE on the 998 points withheld from training, and absolute error at t_f):

| State | RMSE | RMSE (dim.) | Final-time error | Final-time error (dim.) |
|---|---|---|---|---|
| r [DU] | 3.730·10⁻⁶ | 559.5 km | 6.329·10⁻⁶ | 949.4 km |
| v_r [VU] | 1.990·10⁻⁶ | 0.0592 m/s | 1.657·10⁻⁶ | 0.0493 m/s |
| v_θ [VU] | 1.863·10⁻⁶ | 0.0554 m/s | 2.965·10⁻⁶ | 0.0882 m/s |

**Observations.**
- The propagated spacecraft reaches Mars' orbit with an error below 1000 km in radius and below 0.1 m/s in velocity, over a transfer that raises the radius by 7.8·10⁷ km.
- The errors are measured on points not used in training, so the PoNN generalizes over the whole time domain and not only on the collocation points.
- Embedding the boundary conditions in the constrained expressions leaves only the differential equations in the loss, so the training is unconstrained. On the other hand, the result depends on the random input weights and initialization, which is why a fixed seed is used.

![State histories and thrust angle](figures/states.png)

![PoNN vs numerical propagation errors](figures/errors.png)

## Repository contents

```
.
├── README.md
├── Homework3_InterTraj.pdf    # full report (theory, implementation, results)
├── mainPoNN.m                 # main script: setup, training, validation, plots
├── lossFun.m                  # residual vector L(X) of the PoNN
├── shellFun.m                 # returns residuals and ADiGator Jacobian to lsqnonlin
└── figures/                   # plots used in the report
```

## Author

**Francesco Caroletta** · [LinkedIn](https://www.linkedin.com/in/francesco-caroletta-a569852a6/) · [GitHub](https://github.com/FrancescoCaro) · [Email](mailto:francecaroletta@gmail.com)
