# 🌀 Lid-Driven Cavity Flow Solvers (MATLAB)

This repository contains two independent MATLAB implementations of the **2D Lid-Driven Cavity Flow** problem for incompressible, laminar flows.  
The solvers are written for educational and validation purposes at low-to-moderate Reynolds numbers.

---

## 📘 Problem Description
The lid-driven cavity is a classic benchmark problem in CFD, consisting of a square cavity with:

- **Top wall (lid)** moving with constant velocity \( u_0 \)  
- **Other walls** stationary with no-slip boundary conditions  
- Flow is incompressible and Newtonian  

It is widely used to test CFD codes and validate against **Ghia et al. (1982)** benchmark results.

---

## 🚀 Implementations

### 1. Streamfunction–Vorticity Formulation (`cavity_stream_vorticity.m`)
- Governing equations:
  - Vorticity transport equation  
    \[
    \frac{\partial \omega}{\partial t} + u \frac{\partial \omega}{\partial x} + v \frac{\partial \omega}{\partial y}
    = \nu \nabla^2 \omega
    \]
  - Streamfunction–vorticity relation  
    \[
    \nabla^2 \psi = -\omega
    \]
- Velocities from streamfunction:
  \[
  u = \frac{\partial \psi}{\partial y}, \quad v = -\frac{\partial \psi}{\partial x}
  \]
- Features:
  - Adaptive time step (CFL + diffusion limits)  
  - Successive Over-Relaxation (SOR) for Poisson solve  
  - Second-order vorticity boundary conditions (with corner fixes)  
- Plots:
  - Streamfunction contours  
  - Vorticity contours  
  - Velocity vectors  
  - Velocity magnitude  
  - Centerline velocity profiles  
  - Streamlines  

✅ **Validation**: compares centerline velocities with Ghia et al. (1982).

---

### 2. SIMPLE Algorithm (`Lid_Driven_Cavity_SIMPLE.m`)
- Governing equations: primitive variables \((u, v, p)\).  
- Algorithm steps:
  1. Solve momentum equations with old pressure → tentative velocities \((u^*, v^*)\)  
  2. Formulate pressure correction equation from continuity  
  3. Solve Poisson equation for pressure correction  
  4. Correct pressure and velocity  
  5. Apply boundary conditions  
- Post-processing:
  - Vorticity:  
    \[
    \omega = \frac{\partial v}{\partial x} - \frac{\partial u}{\partial y}
    \]  
  - Streamfunction (solved from Poisson equation)  
- Plots (same as Streamfunction–Vorticity solver):
  - Streamfunction contours  
  - Vorticity contours  
  - Velocity vectors  
  - Velocity magnitude  
  - Centerline velocity profiles  
  - Streamlines  

✅ **Validation**: can be compared to Ghia et al. (1982).

---

## ⚙️ How to Run
1. Open MATLAB (tested on R2019a and above).  
2. Run either script:
   ```matlab
   cavity_stream_vorticity   % Streamfunction–Vorticity solver
   Lid_Driven_Cavity_SIMPLE  % SIMPLE solver
