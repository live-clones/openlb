# Example cavity2d

## Abstract
This app is the simplified version of $\texttt{laminar/cavity2d}$. It contains the bare minimum code to execute the cavity benchmark case with OpenLB. This example is suited to grasp the basic structure of OpenLB example cases.

## PDE

The incompressible Navier-Stokes equations are a fundamental set of partial differential equations that describe how viscous, incompressible fluids—such as water at standard conditions—move and flow. Because the fluid is assumed to be incompressible, its density remains constant everywhere and at all times.
$$\frac{\partial \mathbf{u}}{\partial t} + (\mathbf{u} \cdot \nabla)\mathbf{u} = -\nabla \left(\frac{p}{\rho}\right) + \nu \nabla^2 \mathbf{u} + \mathbf{g}$$

## Numerics
<p align="center">
  <img src="Gemini_Generated_Image_cavity_2d.jpg" width="500" alt="Cavity Physics">
</p>

* **Grid Discretization:** The domain is divided into a uniform Cartesian 2D grid using finite-difference or finite-volume schemes.
* **Pressure-Velocity Coupling:** Since the continuity equation lacks a time derivative for pressure, an iterative **Pressure-Poisson equation** is solved at every time step to enforce the divergence-free velocity constraint ($\nabla \cdot \mathbf{u} = 0$).
* **Time Integration:** Explicit or implicit schemes are applied to advance the convective and diffusive terms over time.
* **Boundary Conditions:** No-slip conditions ($u=0, v=0$) are enforced on the solid walls ($\Gamma_1, \Gamma_2, \Gamma_4$), and a constant sliding velocity ($u=1, v=0$) is set on the moving top lid ($\Gamma_3$).

## Results
<p align="center">
  <img src="cavity2d.png" width="500" alt="Cavity Simulation">
</p>

## References (Papers)

* Burggraf, O. R. (1966). Analytical and numerical studies of the structure of steady separated flows. *Journal of Fluid Mechanics*, 24(1), 113–151.

* Ghia, U., Ghia, K. N., & Shin, C. T. (1982). High-Re solutions for incompressible flow using the Navier-Stokes equations and a multigrid method. *Journal of Computational Physics*, 48(3), 387–411.