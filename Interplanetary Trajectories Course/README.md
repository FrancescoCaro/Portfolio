# Interplanetary Trajectories Course

This repository collects the homework assignments developed for the **Interplanetary Trajectories** course. Each homework lives in its own folder, which contains the written report (PDF), the MATLAB code and the figures, together with a dedicated `README.md` describing the work in detail.

## Contents

| # | Homework | Topic |
|---|----------|-------|
| 1 | [Lyapunov Orbits](Lyapunov%20Orbits/) | Periodic orbits around L1 and L2 in the Earth–Moon system |
| 2 | [Invariant Manifolds and Itineraries in the Earth–Moon System (PCR3BP)](Invariant%20Manifolds%20and%20Itineraries%20in%20the%20Earth%E2%80%93Moon%20System%20%28PCR3BP%29/) | Invariant manifolds, transit trajectories and orbit-to-orbit connections |
| 3 | [Pontryagin Neural Networks for Time-Optimal Interplanetary Transfer](Pontryagin%20Neural%20Networks%20for%20Time-Optimal%20Interplanetary%20Transfer/) | Time-optimal low-thrust Earth–Mars transfer solved with physics-informed neural networks |

## Homework overview

### 1. Lyapunov Orbits

Computation of the families of planar Lyapunov orbits around the collinear libration points L1 and L2 of the Earth–Moon system, in the planar circular restricted three-body problem (PCR3BP). Small orbits are first obtained from the linearized dynamics and corrected with a shooting method; the families are then extended by continuation. Finally, pairs of L1 and L2 orbits sharing the same Jacobi constant (i.e. the same energy) are identified.

### 2. Invariant Manifolds and Itineraries in the Earth–Moon System (PCR3BP)

Starting from one L1 and one L2 Lyapunov orbit with the same energy, their stable and unstable invariant manifolds are computed and analysed with Poincaré sections. These are used to find trajectories that move between the Earth, Moon and exterior regions (transit and non-transit itineraries), as well as homoclinic connections (from an orbit back to itself) and heteroclinic connections (between the two orbits).

### 3. Pontryagin Neural Networks for Time-Optimal Interplanetary Transfer

A time-optimal, planar, low-thrust transfer from Earth's orbit to Mars' orbit is solved with a Pontryagin neural network. The optimal control problem is converted with the indirect method into a boundary value problem, whose solution is represented with the theory of functional connections and shallow neural networks, and trained by minimizing the residuals of the equations. The result is validated by propagating the trajectory with the control obtained from the network.

## Author

**Francesco Caroletta** · [LinkedIn](https://www.linkedin.com/in/francesco-caroletta-a569852a6/) · [GitHub](https://github.com/FrancescoCaro) · [Email](mailto:francecaroletta@gmail.com)
