# Invariant Manifolds and Itineraries in the Earth–Moon System (PCR3BP)

Computation of the **stable and unstable invariant manifolds** of one L₁ and one L₂ Lyapunov orbit of the Earth–Moon system in the planar circular restricted three-body problem, and their use to build **trajectories with prescribed itineraries**, plus **homoclinic and heteroclinic connections**. Implemented from scratch in MATLAB, with the full write-up in LaTeX.

Developed as coursework for *Interplanetary Trajectories* (second homework, continuing the Lyapunov orbit computation of the first homework).

![Manifolds of the L1 and L2 Lyapunov orbits](figures/fig_manifolds_LL1_LL2.png)

## The problem

Lyapunov orbits around L₁ and L₂ are unstable: their monodromy matrix has a real pair λᵤ > 1, λₛ = 1/λᵤ, so each orbit has a one-dimensional stable and unstable manifold, which form tubes in the energy surface. These tubes separate the motion that goes through the L₁/L₂ necks (transit) from the motion that does not, and describe the natural transport between the Earth realm **E**, the Moon realm **M** and the exterior realm **X**.

The task was to, for one L₁ and one L₂ orbit with the same Jacobi constant C ∈ [3.1370, 3.1493] (here **C = 3.1470**):

1. compute the manifolds and cut them with Poincaré sections;
2. find one trajectory for each itinerary **{X,[M],E}**, **{E,[M],X}**, **{X,[M],X}**, **{E,[M],E}**, with its initial point marked on the cuts;
3. (optional) find homoclinic and heteroclinic trajectories.

## Method

**Manifold initialization.** The monodromy matrix M = Φ(T,0) gives the eigenvectors Eᵘ, Eˢ at the starting point; they are propagated along the orbit with the state transition matrix, Eᵘ(τ) = Φ(τ,0)Eᵘ(0), and normalized on the position part. The manifold branches start from

$$
x^{u/s}_{\pm}(\tau) = x(\tau) \pm \varepsilon\,\hat{E}^{u/s}(\tau), \qquad \varepsilon = 40\ \text{km}
$$

and are integrated forward (unstable) or backward (stable) in time.

**Poincaré sections.** Σ is the plane x = 1−μ (cuts in the y–u and y–v planes); Σ₂ is the half line y = 0 next to the Moon (cuts in the x–u and x–v planes). A lunar impact event removes arcs that get inside the Moon, where `ode113` fails.

**Itineraries.**
- *Transit* {X,[M],E}, {E,[M],X}: initial point on Σ in the intersection of the cuts of Wᵘ(L₂) and Wˢ(L₁), taken as the point farthest from the boundary.
- *Non-transit* {E,[M],E}, {X,[M],X}: symmetric initial point on Σ₂ (u = 0), in the middle of the longest valid run of the cut of the same orbit.
- Every itinerary is verified by propagating the point backward and forward and checking the necks that are crossed.

**Connections.** By the symmetry (y, t) → (−y, −t), a homoclinic trajectory is found where the cut of Wᵘ crosses u = 0 on Σ₂. Heteroclinic trajectories are the intersections of the cuts of Wᵘ of one orbit and Wˢ of the other in the y–u plane on Σ, with the same v, refined with a Newton method on the two orbit phases.

**Numerics.** `ode113` with RelTol 3·10⁻¹⁴ and AbsTol 10⁻¹⁴, 199 nodes per orbit, maximum propagation time of 10 non-dimensional units (43.4 days).

## Results

**Orbits and stability** (C = 3.1470):

| | L₁ | L₂ |
|---|---|---|
| x₀ | 0.8152591153 | 1.1154242732 |
| Period | 12.41 days | 14.89 days |
| λᵤ | 1.8235·10³ | 1.1555·10³ |
| e-folding time T/ln λᵤ | 1.65 days | 2.11 days |
| max \|C − C₀\| over one period | 8.9·10⁻¹⁶ | 1.3·10⁻¹⁵ |

**Itineraries** (all verified by integration):

| Itinerary | Initial point | Distance from the Moon | Total time |
|---|---|---|---|
| {X,[M],E} | on Σ, y = +0.0646, u = −0.4252 | 24820 km | 7.85 days |
| {E,[M],X} | on Σ, y = −0.0646, u = +0.4252 | 24820 km | 7.85 days |
| {E,[M],E} | on Σ₂, x = 1.02273, v = +0.7104 | 13409 km | 8.03 days |
| {X,[M],X} | on Σ₂, x = 0.95398, v = −0.7250 | 13019 km | 9.63 days |

**Connections:**

| | Found | Total time | Mismatch |
|---|---|---|---|
| Homoclinic L₁ / L₂ | 1 / 1 | 26.3 / 32.8 days | – |
| Heteroclinic L₂→L₁ and L₁→L₂ | 2 + 2 | ≈ 26 days | < 0.3 mm, < 1.5 mm/s |

<table>
  <tr>
    <td><img src="figures/fig_traj_E_M_E.png" alt="Trajectory {E,[M],E}"></td>
    <td><img src="figures/fig_traj_X_M_X.png" alt="Trajectory {X,[M],X}"></td>
  </tr>
</table>

![Heteroclinic trajectories](figures/fig_het_trajectories.png)

## Usage

Run `Homework2_interpl.m` in MATLAB (R2020a or later). The script computes everything, shows the figures, prints the numbers used in the report (also saved in `report_numbers.txt`) and exports the figures as vector PDF in `figs_report/`. The initial conditions of the two Lyapunov orbits are hard-coded at the top of the file.

To compile the report, keep `Homework2_report.tex` and the folder `figs_report/` in the same directory and run `pdflatex` twice.

## Repository contents

```
.
├── README.md
├── Homework2_report.pdf       # full report (theory, implementation, results)
├── Homework2_report.tex       # LaTeX source
├── Homework2_interpl.m        # MATLAB code
├── report_numbers.txt         # numerical output used in the report
├── figs_report/               # vector PDF figures used in the report
└── figures/                   # PNG figures used in this README
```

## Author

**Francesco Caroletta** · [LinkedIn](https://www.linkedin.com/in/francesco-caroletta-a569852a6/) · [GitHub](https://github.com/FrancescoCaro) · [Email](mailto:francecaroletta@gmail.com)
