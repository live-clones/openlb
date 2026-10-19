# Example cylinder2d

## Abstract 
This app is the simplified version of $\texttt{laminar/cylinder2d}$. It contains the bare minimum code to execute the cylinder benchmark case with OpenLB. This example is suited to grasp the basic structure of OpenLB example cases.

## PDE

The flow past a 2D circular cylinder is governed by the 2D incompressible Navier-Stokes equations. Depending on the preferred coordinate system, they can be written as follows:

### 1. Cartesian Coordinates $(x, y)$

* **Continuity Equation (Conservation of Mass):**
  $$ \frac{\partial u}{\partial x} + \frac{\partial v}{\partial y} = 0 $$

* **$x$-Momentum Equation:**
  $$ \frac{\partial u}{\partial t} + u \frac{\partial u}{\partial x} + v \frac{\partial u}{\partial y} = -\frac{\partial p}{\partial x} + \nu \left( \frac{\partial^2 u}{\partial x^2} + \frac{\partial^2 u}{\partial y^2} \right) $$

* **$y$-Momentum Equation:**
  $$ \frac{\partial v}{\partial t} + u \frac{\partial v}{\partial x} + v \frac{\partial v}{\partial y} = -\frac{\partial p}{\partial y} + \nu \left( \frac{\partial^2 v}{\partial x^2} + \frac{\partial^2 v}{\partial y^2} \right) $$

### 2. Cylindrical / Polar Coordinates $(r, \theta)$

* **Continuity Equation:**
  $$ \frac{1}{r} \frac{\partial}{\partial r}(r u_r) + \frac{1}{r} \frac{\partial u_\theta}{\partial \theta} = 0 $$

* **Radial Momentum ($r$-direction):**
  $$ \frac{\partial u_r}{\partial t} + u_r \frac{\partial u_r}{\partial r} + \frac{u_\theta}{r} \frac{\partial u_r}{\partial \theta} - \frac{u_\theta^2}{r} = -\frac{\partial p}{\partial r} + \nu \left[ \frac{1}{r} \frac{\partial}{\partial r}\left( r \frac{\partial u_r}{\partial r} \right) + \frac{1}{r^2} \frac{\partial^2 u_r}{\partial \theta^2} - \frac{u_r}{r^2} - \frac{2}{r^2} \frac{\partial u_\theta}{\partial \theta} \right] $$

* **Azimuthal Momentum ($\theta$-direction):**
  $$ \frac{\partial u_\theta}{\partial t} + u_r \frac{\partial u_\theta}{\partial r} + \frac{u_\theta}{r} \frac{\partial u_\theta}{\partial \theta} + \frac{u_r u_\theta}{r} = -\frac{1}{r} \frac{\partial p}{\partial \theta} + \nu \left[ \frac{1}{r} \frac{\partial}{\partial r}\left( r \frac{\partial u_\theta}{\partial r} \right) + \frac{1}{r^2} \frac{\partial^2 u_\theta}{\partial \theta^2} - \frac{u_\theta}{r^2} + \frac{2}{r^2} \frac{\partial u_r}{\partial \theta} \right] $$

### Boundary Conditions
* **Cylinder Surface ($r = R$):** No-slip and no-penetration conditions ($u_r = 0, u_\theta = 0$).
* **Far-Field ($r \to \infty$):** Free-stream uniform velocity ($u_r \to U_\infty \cos(\theta), u_\theta \to -U_\infty \sin(\theta)$).

## Numerics

## Results

<p align="center">
  <img src="cylinder2d.png" width="500" alt="Cylinder Simulation">
</p>

## References 

* Kovasznay, L. S. G. (1949). Hot-wire investigation of the wake behind cylinders at low Reynolds numbers. *Proceedings of the Royal Society of London. Series A*, 198(1053), 174–190.
* Tritton, D. J. (1959). Experiments on the flow past a circular cylinder at low Reynolds numbers. *Journal of Fluid Mechanics*, 6(4), 547–567.
* Braza, M., Chassaing, P., & Ha Minh, H. (1986). Numerical study and physical analysis of the pressure and velocity fields in the near wake of a circular cylinder. *Journal of Fluid Mechanics*, 165, 79–130.
* Williamson, C. H. K. (1996). Vortex dynamics in the cylinder wake. *Annual Review of Fluid Mechanics*, 28(1), 477–539.
* Norberg, C. (1994). An experimental study on the flow around a circular cylinder: influence of aspect ratio and blockage.