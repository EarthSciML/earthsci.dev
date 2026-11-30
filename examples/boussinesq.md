---
esm: "2.4.0"
authors:
  - "EarthSciML contributors"
license: "MIT"
name: "boussinesq_convection"
references:
  - citation: "Chandrasekhar, S. (1961). Hydrodynamic and Hydromagnetic Stability. Oxford University Press. Chapter II."
  - citation: "Schubert, G., Turcotte, D. L., & Olson, P. (2001). Mantle Convection in the Earth and Planets. Cambridge University Press."
    doi: "10.1017/CBO9780511612879"
  - citation: "Arakawa, A. (1966). Computational design for long-term numerical integration of the equations of fluid motion: Two-dimensional incompressible flow. Part I. Journal of Computational Physics 1(1), 119-143."
    doi: "10.1016/0021-9991(66)90015-5"
tags:
  - "demo:homepage"
  - "geodynamics"
  - "mantle_convection"
  - "rayleigh_benard"
  - "boussinesq"
  - "pde"
---

# Rayleigh-Bénard convection

```esm:description
Hot plumes and cold sheets in a layer heated from below: Rayleigh-Bénard convection in the Boussinesq approximation, the basic model of mantle convection.
```

## Physics

Earth's mantle is solid rock, yet over millions of years it flows. It is heated from below by the core and from within by radioactive decay, and cooled from above, so it convects: hot, buoyant material rises in plumes, and cold, dense material sinks in sheets at subduction zones. The simplest model of this is a fluid layer heated from below and cooled from above, Rayleigh-Bénard convection.

In the Boussinesq approximation, density differences matter only through buoyancy. The flow is incompressible, ∇·u = 0, momentum obeys Du/Dt = −∇p + ν∇²u + αgT ẑ, and temperature is carried and diffused, DT/Dt = κ∇²T. Lengths are measured in layer depths, time in thermal-diffusion times (depth²/κ) and temperature in units of the bottom-to-top difference. Two numbers are then left: the Rayleigh number Ra, the strength of buoyancy against viscous and thermal diffusion, and the Prandtl number Pr = ν/κ.

In two dimensions, an incompressible velocity can be written with a streamfunction ψ, (u, w) = (−∂ψ/∂z, ∂ψ/∂x). Taking the curl of the momentum equation removes the pressure and leaves an equation for the vorticity ζ = ∇²ψ. Writing the temperature as the linear conductive profile 1 − z plus a departure θ gives the pair ∂ζ/∂t = −J(ψ, ζ) + Pr ∇²ζ + Ra Pr ∂θ/∂x and ∂θ/∂t = −J(ψ, θ) + ∇²θ + ∂ψ/∂x. Here J(a, b) = ∂a/∂x ∂b/∂z − ∂a/∂z ∂b/∂x is advection, and the last term of the θ equation is the vertical advection of the conductive profile.

Above Ra ≈ 660 (for free-slip walls), the conductive state is unstable. At Ra = 3 × 10⁵, small random temperature noise grows into rising hot plumes and sinking cold sheets, which merge and reorganise into convection cells. Pr = 1 keeps the computation cheap. Mantle rock has Pr ≈ 10²³, which makes inertia negligible but leaves a similar pattern of plumes.

## Grid

The layer is always one depth deep and periodic in x. Its width is NX/NY layer depths. The cells are squares of side 1/NY, so the depth, which sets the Rayleigh number, does not change with the shape of the grid. The index sets kx and ky number the Fourier modes in x and the sine modes in z used for the streamfunction.

```esm:index_sets
kx:
  kind: "interval"
  size: "NX"
ky:
  kind: "interval"
  size: "NY"
x:
  kind: "interval"
  size: "NX"
"y":
  kind: "interval"
  size: "NY"
```

```esm:metaparameters
NX:
  default: 64
  description: "Number of grid cells along x."
  type: "integer"
NY:
  default: 32
  description: "Number of grid cells along y."
  type: "integer"
```

The run covers 0.06 thermal-diffusion times with an explicit solver, from the onset of the instability to organised convection.

```esm:solver
abstol: 1.0e-7
reltol: 0.0001
time_span:
  end: 0.06
  start: 0
```

## Model

::model[BoussinesqConvection]

The unknowns are the vorticity and the temperature departure. The fluid starts at rest, with the conductive temperature profile plus a little pseudo-random noise. The noise is shaped by sin(πz) so that it vanishes on both walls.

:var[$\zeta$]{description="Vorticity." shape='["x", "y"]' units="1"}

:var[$\theta$]{description="Temperature departure from the conductive profile." shape='["x", "y"]' units="1"}

:param[$\mathit{Ra}$]{default=300000 description="Rayleigh number." units="1"}

:param[$\mathit{Pr}$]{default=1 description="Prandtl number." units="1"}

:param[$\mathit{noise}$]{default=0.05 description="Amplitude of the initial temperature noise." units="1"}

$$
\theta(t_{0}) = \left[\sum\left(\mathit{noise} \left(\sin(\left(12.9898 i + 78.233 j\right) + 1) \cdot 43758.5453 - \lfloor\sin(\left(12.9898 i + 78.233 j\right) + 1) \cdot 43758.5453\rfloor - 0.5\right)\right) \sin(3.141592653589793 \left(\left(j - 0.5\right) \frac{1}{\mathit{NY}}\right))\right]_{i \in x, j \in y}
$$

$$
\zeta(t_{0}) = \left[\sum0 i\right]_{i \in x, j \in y}
$$

## Boundary conditions

The bottom wall (z = 0) and the top wall (z = 1) are isothermal, so θ = 0 there. They are also impermeable and free-slip, which means ψ = 0 and ζ = 0. All three fields therefore vanish on both walls, and a single kind of boundary treatment serves them all.

## Inverting for the streamfunction

The streamfunction is found from ζ = ∇²ψ in spectral space. The basis is Fourier modes along the periodic x direction and sine modes along z. The sine modes vanish on both walls, as ψ must, and they are exactly the eigenvectors of the centred second difference with zero-wall mirror ghosts.

:var[$\mathit{cos\_x}$]{description="Fourier cosine basis along x." shape='["x", "kx"]' units="1"}

:var[$\mathit{sin\_x}$]{description="Fourier sine basis along x." shape='["x", "kx"]' units="1"}

:var[$\mathit{sin\_y}$]{description="Sine basis along z, vanishing on both walls." shape='["y", "ky"]' units="1"}

:var[$\mathit{sin\_y\_inv}$]{description="Normalised sine basis for the inverse transform." shape='["y", "ky"]' units="1"}

$$
\mathit{cos\_x}_{i, m} = \cos(\frac{\left(6.283185307179586 \left(i - 1\right)\right) \left(m - 1\right)}{\mathit{NX}}), i \in x, m \in \mathit{kx}
$$

$$
\mathit{sin\_x}_{i, m} = \sin(\frac{\left(6.283185307179586 \left(i - 1\right)\right) \left(m - 1\right)}{\mathit{NX}}), i \in x, m \in \mathit{kx}
$$

$$
\mathit{sin\_y}_{j, n} = \sin(\frac{\left(3.141592653589793 n\right) \left(j - 0.5\right)}{\mathit{NY}}), j \in y, n \in \mathit{ky}
$$

$$
\mathit{sin\_y\_inv}_{j, n} = \frac{\begin{cases}1 & \text{if } n = \mathit{NY} \\ 2 & \text{otherwise}\end{cases}}{\mathit{NY}} \mathit{sin\_y}_{j, n}, j \in y, n \in \mathit{ky}
$$

The eigenvalue −K2 of the five-point Laplacian for each mode is known in closed form, so dividing by it inverts the discrete Laplacian exactly.

:var[$\mathrm{K_{2}}$]{description="Minus the Laplacian eigenvalue of mode (m, n)." shape='["kx", "ky"]' units="1"}

$$
\mathrm{K_{2}} = \left[\sum\left(\frac{2 \sin(\frac{3.141592653589793 \left(m - 1\right)}{\mathit{NX}})}{\mathit{dx}}^{2} + \frac{2 \sin(\frac{3.141592653589793 n}{2 \mathit{NY}})}{\mathit{dy}}^{2}\right)\right]_{m \in \mathit{kx}, n \in \mathit{ky}}
$$

The vorticity is transformed along x, then by the sine transform along z, divided by −K2, and transformed back.

:var[$\zeta_{\mathrm{c}}$]{description="Cosine part of the x-transform of ζ." shape='["y", "kx"]' units="1"}

:var[$\zeta_{\mathrm{s}}$]{description="Sine part of the x-transform of ζ." shape='["y", "kx"]' units="1"}

:var[$\zeta_{\mathrm{hat\_re}}$]{description="Real part of the transformed vorticity." shape='["kx", "ky"]' units="1"}

:var[$\zeta_{\mathrm{hat\_im}}$]{description="Imaginary part of the transformed vorticity." shape='["kx", "ky"]' units="1"}

:var[$\psi_{\mathrm{hat\_re}}$]{description="Real part of the transformed streamfunction." shape='["kx", "ky"]' units="1"}

:var[$\psi_{\mathrm{hat\_im}}$]{description="Imaginary part of the transformed streamfunction." shape='["kx", "ky"]' units="1"}

:var[$\psi_{\mathrm{c}}$]{description="Cosine part of ψ after the inverse sine transform." shape='["y", "kx"]' units="1"}

:var[$\psi_{\mathrm{s}}$]{description="Sine part of ψ after the inverse sine transform." shape='["y", "kx"]' units="1"}

:var[$\psi$]{description="Streamfunction." shape='["x", "y"]' units="1"}

$$
\zeta_{\mathrm{c}} = \left[\sum_{i \in x} \mathit{cos\_x}_{i, m} \zeta_{i, j}\right]_{j \in y, m \in \mathit{kx}}
$$

$$
\zeta_{\mathrm{s}} = \left[\sum_{i \in x} \mathit{sin\_x}_{i, m} \zeta_{i, j}\right]_{j \in y, m \in \mathit{kx}}
$$

$$
\zeta_{\mathrm{hat\_re}} = \left[\sum_{j \in y} \zeta_{\mathrm{c}}[j, m] \mathit{sin\_y}_{j, n}\right]_{m \in \mathit{kx}, n \in \mathit{ky}}
$$

$$
\zeta_{\mathrm{hat\_im}} = \left[\sum_{j \in y} \left(-\zeta_{\mathrm{s}}[j, m]\right) \mathit{sin\_y}_{j, n}\right]_{m \in \mathit{kx}, n \in \mathit{ky}}
$$

$$
\psi_{\mathrm{hat\_re}} = \frac{-\zeta_{\mathrm{hat\_re}}}{\mathrm{K_{2}}}
$$

$$
\psi_{\mathrm{hat\_im}} = \frac{-\zeta_{\mathrm{hat\_im}}}{\mathrm{K_{2}}}
$$

$$
\psi_{\mathrm{c}} = \left[\sum_{n \in \mathit{ky}} \psi_{\mathrm{hat\_re}}[m, n] \mathit{sin\_y\_inv}_{j, n}\right]_{j \in y, m \in \mathit{kx}}
$$

$$
\psi_{\mathrm{s}} = \left[\sum_{n \in \mathit{ky}} \psi_{\mathrm{hat\_im}}[m, n] \mathit{sin\_y\_inv}_{j, n}\right]_{j \in y, m \in \mathit{kx}}
$$

$$
\psi_{i, j} = \sum_{m \in \mathit{kx}} \frac{\psi_{\mathrm{c}}[j, m] \mathit{cos\_x}_{i, m} - \psi_{\mathrm{s}}[j, m] \mathit{sin\_x}_{i, m}}{\mathit{NX}}, i \in x, j \in y
$$

## Evolution equations

Vorticity is advected, diffused, and generated by horizontal temperature gradients, the buoyancy torque that turns hot rising fluid and cold sinking fluid into overturning cells. The temperature departure is advected and diffused, and fed by the flow carrying the conductive profile up and down.

$$
\frac{\mathrm{d} \zeta}{\mathrm{d} t} = \left(-\esm{jacobian}{{}}{\psi, \zeta} + \mathit{Pr} \left(\frac{\partial\frac{\partial\zeta}{\partial x}}{\partial x} + \frac{\partial\frac{\partial\zeta}{\partial y}}{\partial y}\right)\right) + \left(\mathit{Ra} \mathit{Pr}\right) \frac{\partial\theta}{\partial x}
$$

$$
\frac{\mathrm{d} \theta}{\mathrm{d} t} = \left(-\esm{jacobian}{{}}{\psi, \theta} + \left(\frac{\partial\frac{\partial\theta}{\partial x}}{\partial x} + \frac{\partial\frac{\partial\theta}{\partial y}}{\partial y}\right)\right) + \frac{\partial\psi}{\partial x}
$$

For display, the full temperature is reconstructed, and the inversion residual is kept as a check.

:var[$T$]{description="Temperature." shape='["x", "y"]' units="1"}

:var[$\mathit{inversion\_residual}$]{description="∇²ψ − ζ." shape='["x", "y"]' units="1"}

$$
T_{i, j} = \left(1 - \left(j - 0.5\right) \frac{1}{\mathit{NY}}\right) + \theta_{i, j}, i \in x, j \in y
$$

$$
\mathit{inversion\_residual} = \frac{\partial\frac{\partial\psi}{\partial x}}{\partial x} + \frac{\partial\frac{\partial\psi}{\partial y}}{\partial y} - \zeta
$$

## Discretization

The cells are squares of side 1/NY layer depths.

:var[$\mathit{dx}$]{description="Cell width." units="1"}

:var[$\mathit{dy}$]{description="Cell height." units="1"}

$$
\mathit{dx} = \frac{1}{\mathit{NY}}
$$

$$
\mathit{dy} = \frac{1}{\mathit{NY}}
$$

Derivatives use second-order centred differences: periodic in x, and in z with the neighbour beyond a wall taken as the mirror ghost −f. That ghost puts the zero wall value half a cell outside the edge cells, which is the boundary condition all three fields share.

:::rule{description="Centred first difference in x, periodic." params='["f"]' where='{f: {shape: ["x", "y"]}}'}
$$
\text{rule } \operatorname{central\_D1x\_periodic}: \; \frac{\partial f}{\partial x} \Rightarrow \left[\sum\frac{f_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, j} - f_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, j}}{2 \mathit{dx}}\right]_{i \in x, j \in y}
$$
:::

:::rule{description="Centred second difference in x, periodic." params='["f"]' priority=10 where='{f: {shape: ["x", "y"]}}'}
$$
\text{rule } \operatorname{central\_D2x\_periodic}: \; \frac{\partial\frac{\partial f}{\partial x}}{\partial x} \Rightarrow \left[\sum\frac{\left(f_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, j} - 2 f_{i, j}\right) + f_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, j}}{\mathit{dx} \mathit{dx}}\right]_{i \in x, j \in y}
$$
:::

:::rule{description="Centred second difference in z; zero wall values via mirror ghosts." params='["f"]' priority=10 where='{f: {shape: ["x", "y"]}}'}
$$
\text{rule } \operatorname{central\_D2y\_zero\_wall}: \; \frac{\partial\frac{\partial f}{\partial y}}{\partial y} \Rightarrow \left[\sum\frac{\left(\begin{cases}f_{i, \min(j + 1, \mathit{NY})} & \text{if } j < \mathit{NY} \\ -f_{i, j} & \text{otherwise}\end{cases} - 2 f_{i, j}\right) + \begin{cases}f_{i, \max(j - 1, 1)} & \text{if } j > 1 \\ -f_{i, j} & \text{otherwise}\end{cases}}{\mathit{dy} \mathit{dy}}\right]_{i \in x, j \in y}
$$
:::

Advection uses the Arakawa (1966) Jacobian with the same mirror ghosts at the walls. It conserves energy and enstrophy in space, which keeps the thin plumes free of grid-scale noise.

:::template{description="Arakawa (1966) Jacobian, periodic in x, zero mirror ghosts at the walls."}
$$
\operatorname{jacobian}(a, b)_{i, j} \coloneqq \frac{\left(\left(\left(a_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, j} - a_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, j}\right) \left(\begin{cases}b_{i, \min(j + 1, \mathit{NY})} & \text{if } j + 1 \le \mathit{NY} \\ -b_{i, j} & \text{otherwise}\end{cases} - \begin{cases}b_{i, \max(j + -1, 1)} & \text{if } j + -1 \ge 1 \\ -b_{i, j} & \text{otherwise}\end{cases}\right) - \left(\begin{cases}a_{i, \min(j + 1, \mathit{NY})} & \text{if } j + 1 \le \mathit{NY} \\ -a_{i, j} & \text{otherwise}\end{cases} - \begin{cases}a_{i, \max(j + -1, 1)} & \text{if } j + -1 \ge 1 \\ -a_{i, j} & \text{otherwise}\end{cases}\right) \left(b_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, j} - b_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, j}\right)\right) + \left(\left(a_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, j} \left(\begin{cases}b_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, \min(j + 1, \mathit{NY})} & \text{if } j + 1 \le \mathit{NY} \\ -b_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, j} & \text{otherwise}\end{cases} - \begin{cases}b_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, \max(j + -1, 1)} & \text{if } j + -1 \ge 1 \\ -b_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, j} & \text{otherwise}\end{cases}\right) - a_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, j} \left(\begin{cases}b_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, \min(j + 1, \mathit{NY})} & \text{if } j + 1 \le \mathit{NY} \\ -b_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, j} & \text{otherwise}\end{cases} - \begin{cases}b_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, \max(j + -1, 1)} & \text{if } j + -1 \ge 1 \\ -b_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, j} & \text{otherwise}\end{cases}\right) - \begin{cases}a_{i, \min(j + 1, \mathit{NY})} & \text{if } j + 1 \le \mathit{NY} \\ -a_{i, j} & \text{otherwise}\end{cases} \left(\begin{cases}b_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, \min(j + 1, \mathit{NY})} & \text{if } j + 1 \le \mathit{NY} \\ -b_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, j} & \text{otherwise}\end{cases} - \begin{cases}b_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, \min(j + 1, \mathit{NY})} & \text{if } j + 1 \le \mathit{NY} \\ -b_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, j} & \text{otherwise}\end{cases}\right)\right) + \begin{cases}a_{i, \max(j + -1, 1)} & \text{if } j + -1 \ge 1 \\ -a_{i, j} & \text{otherwise}\end{cases} \left(\begin{cases}b_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, \max(j + -1, 1)} & \text{if } j + -1 \ge 1 \\ -b_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, j} & \text{otherwise}\end{cases} - \begin{cases}b_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, \max(j + -1, 1)} & \text{if } j + -1 \ge 1 \\ -b_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, j} & \text{otherwise}\end{cases}\right)\right)\right) + \left(\left(\begin{cases}b_{i, \min(j + 1, \mathit{NY})} & \text{if } j + 1 \le \mathit{NY} \\ -b_{i, j} & \text{otherwise}\end{cases} \left(\begin{cases}a_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, \min(j + 1, \mathit{NY})} & \text{if } j + 1 \le \mathit{NY} \\ -a_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, j} & \text{otherwise}\end{cases} - \begin{cases}a_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, \min(j + 1, \mathit{NY})} & \text{if } j + 1 \le \mathit{NY} \\ -a_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, j} & \text{otherwise}\end{cases}\right) - \begin{cases}b_{i, \max(j + -1, 1)} & \text{if } j + -1 \ge 1 \\ -b_{i, j} & \text{otherwise}\end{cases} \left(\begin{cases}a_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, \max(j + -1, 1)} & \text{if } j + -1 \ge 1 \\ -a_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, j} & \text{otherwise}\end{cases} - \begin{cases}a_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, \max(j + -1, 1)} & \text{if } j + -1 \ge 1 \\ -a_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, j} & \text{otherwise}\end{cases}\right) - b_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, j} \left(\begin{cases}a_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, \min(j + 1, \mathit{NY})} & \text{if } j + 1 \le \mathit{NY} \\ -a_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, j} & \text{otherwise}\end{cases} - \begin{cases}a_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, \max(j + -1, 1)} & \text{if } j + -1 \ge 1 \\ -a_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, j} & \text{otherwise}\end{cases}\right)\right) + b_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, j} \left(\begin{cases}a_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, \min(j + 1, \mathit{NY})} & \text{if } j + 1 \le \mathit{NY} \\ -a_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, j} & \text{otherwise}\end{cases} - \begin{cases}a_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, \max(j + -1, 1)} & \text{if } j + -1 \ge 1 \\ -a_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, j} & \text{otherwise}\end{cases}\right)\right)}{\left(12 \mathit{dx}\right) \mathit{dy}}, i \in x, j \in y
$$
:::

## Tests

The first test removes the noise. The fluid must then stay in the conductive state: θ, ζ and ψ remain exactly zero, so the mean temperature stays at 1/2. The second test lets the plumes start to grow and checks that the residual ∇²ψ − ζ is still zero to round-off, showing that the spectral inversion matches the finite-difference Laplacian exactly.

```esm:tests
- assertions:
    - expected: 0.5
      reduce: "mean"
      time: 0.01
      tolerance:
        abs: 1.0e-12
      variable: "T"
    - expected: 0
      reduce: "max"
      time: 0.01
      tolerance:
        abs: 1.0e-12
      variable: "psi"
    - expected: 0
      reduce: "max"
      time: 0.01
      tolerance:
        abs: 1.0e-9
      variable: "inversion_residual"
  description: "Without a perturbation the conductive state stays exactly steady."
  id: "conduction_state_is_steady"
  parameter_overrides:
    noise: 0
  time_span:
    end: 0.01
    start: 0
- assertions:
    - expected: 0
      reduce: "max"
      time: 0.01
      tolerance:
        abs: 1.0e-8
      variable: "inversion_residual"
    - expected: 0
      reduce: "min"
      time: 0.01
      tolerance:
        abs: 1.0e-8
      variable: "inversion_residual"
  description: "The streamfunction inversion stays exact while the plumes grow."
  id: "spectral_inversion_exact"
  time_span:
    end: 0.01
    start: 0
```
