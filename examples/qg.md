---
esm: "2.4.0"
authors:
  - "EarthSciML contributors"
license: "MIT"
name: "barotropic_qg_beta_plane"
references:
  - citation: "Arakawa, A. (1966). Computational design for long-term numerical integration of the equations of fluid motion: Two-dimensional incompressible flow. Part I. Journal of Computational Physics 1(1), 119-143."
    doi: "10.1016/0021-9991(66)90015-5"
  - citation: "Rhines, P. B. (1975). Waves and turbulence on a beta-plane. Journal of Fluid Mechanics 69(3), 417-443."
    doi: "10.1017/S0022112075001504"
  - citation: "Vallis, G. K. (2017). Atmospheric and Oceanic Fluid Dynamics, 2nd ed. Cambridge University Press. Chapters 5 and 12."
    doi: "10.1017/9781107588417"
tags:
  - "demo:homepage"
  - "atmospheric_dynamics"
  - "quasi_geostrophic"
  - "beta_plane"
  - "turbulence"
  - "geophysical_fluid_dynamics"
  - "pde"
---

# Quasi-geostrophic turbulence on a beta-plane

```esm:description
Weather-scale eddies stirring and merging on a beta-plane: single-layer quasi-geostrophic turbulence, with the streamfunction found by an exact Fourier inversion.
```

## Physics

Away from the equator, large-scale flow in the atmosphere and ocean is close to geostrophic balance: the Coriolis force nearly cancels the pressure gradient. In that limit the flow is described by a single scalar, the quasi-geostrophic potential vorticity q, which is carried along by the flow it induces: ∂q/∂t + J(ψ, q) = 0, with q = ∇²ψ + (f₀²/N²) ∂²ψ/∂z² + βy. Here ψ is the streamfunction, J(a, b) = ∂a/∂x ∂b/∂y − ∂a/∂y ∂b/∂x is advection, and β = df/dy is the northward increase of the Coriolis parameter.

This example uses the simplest, single-layer (barotropic, depth-independent) form. The stretching term drops out and q = ζ + βy, where ζ = ∇²ψ is the relative vorticity. Since J(ψ, βy) = β ∂ψ/∂x, the equation that is integrated is ∂ζ/∂t = −J(ψ, ζ) − β ∂ψ/∂x + ν∇²ζ. The small viscosity ν removes the enstrophy that cascades to the grid scale.

The flow starts as random eddies about 1000 km across. In two-dimensional turbulence, like-signed vortices merge and energy moves to ever larger scales (the inverse cascade). At large enough scales β takes over: the eddies radiate Rossby waves, and the flow tends to organise into alternating east-west jets, as in Earth's mid-latitude storm tracks and on Jupiter and Saturn. Over the two months simulated, the eddies stir, merge and grow, and the vorticity is drawn out into long east-west filaments.

## Grid

The domain is doubly periodic, made of square cells 93.75 km on a side. There are NX by NY of them, so the domain's shape and extent follow the grid size. Two more index sets, kx and ky, number the Fourier wavenumbers used to invert for the streamfunction.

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
  default: 64
  description: "Number of grid cells along y."
  type: "integer"
```

The run covers 60 days with an explicit solver.

```esm:solver
abstol: 1.0e-10
reltol: 0.0001
time_span:
  end: 5184000
  start: 0
```

## Model

::model[BarotropicQG]

The only unknown is the vorticity. Its initial field is the sum of every Fourier mode of the domain whose wavelength lies between 850 and 1500 km, each with the same amplitude and a pseudo-random phase. The wavelength is measured in kilometres rather than in cells, so the eddies have the same size whatever the shape of the domain. That gives an initial rms vorticity of about 10⁻⁵ s⁻¹, a tenth of the Coriolis parameter.

:var[$\zeta$]{description="Relative vorticity." shape='["x", "y"]' units="1/s"}

:param[$\zeta_{\mathrm{amp}}$]{default=1.5e-6 description="Amplitude of each initial Fourier mode." units="1/s"}

$$
\zeta(t_{0}) = \zeta_{\mathrm{amp}} \left[\sum_{\substack{1 \le a \le 23 \\ 1 \le b \le 23}} \begin{cases}1 & \text{if } \frac{\left(a - 12\right) \cdot 1000000}{\mathit{NX} \cdot 93750}^{2} + \frac{\left(b - 12\right) \cdot 1000000}{\mathit{NY} \cdot 93750}^{2} \ge 0.4444444444444444 \land \frac{\left(a - 12\right) \cdot 1000000}{\mathit{NX} \cdot 93750}^{2} + \frac{\left(b - 12\right) \cdot 1000000}{\mathit{NY} \cdot 93750}^{2} \le 1.3840830449826989 \\ 0 & \text{otherwise}\end{cases} \cos(6.283185307179586 \left(\frac{\left(a - 12\right) \left(i - 1\right)}{\mathit{NX}} + \frac{\left(b - 12\right) \left(j - 1\right)}{\mathit{NY}}\right) + 6.283185307179586 \left(\sin(\left(12.9898 a + 78.233 b\right) + 3) \cdot 43758.5453 - \lfloor\sin(\left(12.9898 a + 78.233 b\right) + 3) \cdot 43758.5453\rfloor\right))\right]_{i \in x, j \in y}
$$

## Inverting for the streamfunction

Finding ψ from ζ = ∇²ψ is a global, elliptic problem: the streamfunction at one point depends on the vorticity everywhere. On a doubly periodic domain it can be solved exactly in Fourier space, written here as ordinary sums. The Fourier basis functions along x and y are tabulated once.

:var[$\mathit{cos\_x}$]{description="Fourier cosine basis along x." shape='["x", "kx"]' units="1"}

:var[$\mathit{sin\_x}$]{description="Fourier sine basis along x." shape='["x", "kx"]' units="1"}

:var[$\mathit{cos\_y}$]{description="Fourier cosine basis along y." shape='["y", "ky"]' units="1"}

:var[$\mathit{sin\_y}$]{description="Fourier sine basis along y." shape='["y", "ky"]' units="1"}

$$
\mathit{cos\_x}_{i, m} = \cos(\frac{\left(6.283185307179586 \left(i - 1\right)\right) \left(m - 1\right)}{\mathit{NX}}), i \in x, m \in \mathit{kx}
$$

$$
\mathit{sin\_x}_{i, m} = \sin(\frac{\left(6.283185307179586 \left(i - 1\right)\right) \left(m - 1\right)}{\mathit{NX}}), i \in x, m \in \mathit{kx}
$$

$$
\mathit{cos\_y}_{j, n} = \cos(\frac{\left(6.283185307179586 \left(j - 1\right)\right) \left(n - 1\right)}{\mathit{NY}}), j \in y, n \in \mathit{ky}
$$

$$
\mathit{sin\_y}_{j, n} = \sin(\frac{\left(6.283185307179586 \left(j - 1\right)\right) \left(n - 1\right)}{\mathit{NY}}), j \in y, n \in \mathit{ky}
$$

Each Fourier mode (m, n) is an eigenvector of the five-point discrete Laplacian, with eigenvalue −K2. Using the eigenvalue of the discrete operator, rather than the continuous wavenumber squared, makes the inversion exact for the same finite differences the rest of the model uses.

:var[$\mathrm{K_{2}}$]{description="Minus the Laplacian eigenvalue of mode (m, n)." shape='["kx", "ky"]' units="1/m^2"}

$$
\mathrm{K_{2}} = \left[\sum\left(\frac{2 \sin(\frac{3.141592653589793 \left(m - 1\right)}{\mathit{NX}})}{\mathit{dx}}^{2} + \frac{2 \sin(\frac{3.141592653589793 \left(n - 1\right)}{\mathit{NY}})}{\mathit{dy}}^{2}\right)\right]_{m \in \mathit{kx}, n \in \mathit{ky}}
$$

The vorticity is transformed along x and then along y.

:var[$\zeta_{\mathrm{c}}$]{description="Cosine part of the x-transform of ζ." shape='["y", "kx"]' units="1/s"}

:var[$\zeta_{\mathrm{s}}$]{description="Sine part of the x-transform of ζ." shape='["y", "kx"]' units="1/s"}

:var[$\zeta_{\mathrm{hat\_re}}$]{description="Real part of the Fourier transform of ζ." shape='["kx", "ky"]' units="1/s"}

:var[$\zeta_{\mathrm{hat\_im}}$]{description="Imaginary part of the Fourier transform of ζ." shape='["kx", "ky"]' units="1/s"}

$$
\zeta_{\mathrm{c}} = \left[\sum_{i \in x} \mathit{cos\_x}_{i, m} \zeta_{i, j}\right]_{j \in y, m \in \mathit{kx}}
$$

$$
\zeta_{\mathrm{s}} = \left[\sum_{i \in x} \mathit{sin\_x}_{i, m} \zeta_{i, j}\right]_{j \in y, m \in \mathit{kx}}
$$

$$
\zeta_{\mathrm{hat\_re}} = \left[\sum_{j \in y} \left(\zeta_{\mathrm{c}}[j, m] \mathit{cos\_y}_{j, n} - \zeta_{\mathrm{s}}[j, m] \mathit{sin\_y}_{j, n}\right)\right]_{m \in \mathit{kx}, n \in \mathit{ky}}
$$

$$
\zeta_{\mathrm{hat\_im}} = \left[\sum_{j \in y} - \left(\zeta_{\mathrm{s}}[j, m] \mathit{cos\_y}_{j, n} + \zeta_{\mathrm{c}}[j, m] \mathit{sin\_y}_{j, n}\right)\right]_{m \in \mathit{kx}, n \in \mathit{ky}}
$$

Each coefficient is divided by −K2. The domain-mean mode, which has no streamfunction, is set to zero.

:var[$\psi_{\mathrm{hat\_re}}$]{description="Real part of the Fourier transform of ψ." shape='["kx", "ky"]' units="m^2/s"}

:var[$\psi_{\mathrm{hat\_im}}$]{description="Imaginary part of the Fourier transform of ψ." shape='["kx", "ky"]' units="m^2/s"}

$$
\psi_{\mathrm{hat\_re}} = \left[\sum\begin{cases}0 & \text{if } m = 1 \land n = 1 \\ \frac{-\zeta_{\mathrm{hat\_re}}[m, n]}{\mathrm{K_{2}}[m, n]} & \text{otherwise}\end{cases}\right]_{m \in \mathit{kx}, n \in \mathit{ky}}
$$

$$
\psi_{\mathrm{hat\_im}} = \left[\sum\begin{cases}0 & \text{if } m = 1 \land n = 1 \\ \frac{-\zeta_{\mathrm{hat\_im}}[m, n]}{\mathrm{K_{2}}[m, n]} & \text{otherwise}\end{cases}\right]_{m \in \mathit{kx}, n \in \mathit{ky}}
$$

Transforming back, first along y and then along x, gives the streamfunction.

:var[$\psi_{\mathrm{c}}$]{description="Cosine part of ψ after the inverse y-transform." shape='["y", "kx"]' units="m^2/s"}

:var[$\psi_{\mathrm{s}}$]{description="Sine part of ψ after the inverse y-transform." shape='["y", "kx"]' units="m^2/s"}

:var[$\psi$]{description="Geostrophic streamfunction." shape='["x", "y"]' units="m^2/s"}

$$
\psi_{\mathrm{c}} = \left[\sum_{n \in \mathit{ky}} \left(\psi_{\mathrm{hat\_re}}[m, n] \mathit{cos\_y}_{j, n} - \psi_{\mathrm{hat\_im}}[m, n] \mathit{sin\_y}_{j, n}\right)\right]_{j \in y, m \in \mathit{kx}}
$$

$$
\psi_{\mathrm{s}} = \left[\sum_{n \in \mathit{ky}} \left(\psi_{\mathrm{hat\_re}}[m, n] \mathit{sin\_y}_{j, n} + \psi_{\mathrm{hat\_im}}[m, n] \mathit{cos\_y}_{j, n}\right)\right]_{j \in y, m \in \mathit{kx}}
$$

$$
\psi_{i, j} = \sum_{m \in \mathit{kx}} \frac{\psi_{\mathrm{c}}[j, m] \mathit{cos\_x}_{i, m} - \psi_{\mathrm{s}}[j, m] \mathit{sin\_x}_{i, m}}{\mathit{NX} \mathit{NY}}, i \in x, j \in y
$$

## Vorticity equation

With ψ known, the vorticity is advected by the Jacobian, forced by the β term and damped by viscosity.

:param[$\beta$]{default=1.6e-11 description="Northward gradient of the Coriolis parameter." units="1/(m*s)"}

:param[$\nu$]{default=5000 description="Viscosity." units="m^2/s"}

$$
\frac{\mathrm{d} \zeta}{\mathrm{d} t} = \left(-\esm{jacobian}{{}}{\psi, \zeta} - \beta \frac{\partial\psi}{\partial x}\right) + \nu \left(\frac{\partial\frac{\partial\zeta}{\partial x}}{\partial x} + \frac{\partial\frac{\partial\zeta}{\partial y}}{\partial y}\right)
$$

As a check on the inversion, the model also computes the residual ∇²ψ − ζ, which should be zero to round-off.

:var[$\mathit{inversion\_residual}$]{description="∇²ψ − ζ." shape='["x", "y"]' units="1/s"}

$$
\mathit{inversion\_residual} = \frac{\partial\frac{\partial\psi}{\partial x}}{\partial x} + \frac{\partial\frac{\partial\psi}{\partial y}}{\partial y} - \zeta
$$

## Discretization

:var[$\mathit{dx}$]{description="Cell width." units="m"}

:var[$\mathit{dy}$]{description="Cell height." units="m"}

$$
\mathit{dx} = 93750\,\mathrm{m}
$$

$$
\mathit{dy} = 93750\,\mathrm{m}
$$

The β term and the viscous term use second-order centred differences that wrap around in both directions.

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

:::rule{description="Centred second difference in y, periodic." params='["f"]' priority=10 where='{f: {shape: ["x", "y"]}}'}
$$
\text{rule } \operatorname{central\_D2y\_periodic}: \; \frac{\partial\frac{\partial f}{\partial y}}{\partial y} \Rightarrow \left[\sum\frac{\left(f_{i, \begin{cases}1 & \text{if } j = \mathit{NY} \\ j + 1 & \text{otherwise}\end{cases}} - 2 f_{i, j}\right) + f_{i, \begin{cases}\mathit{NY} & \text{if } j = 1 \\ j - 1 & \text{otherwise}\end{cases}}}{\mathit{dy} \mathit{dy}}\right]_{i \in x, j \in y}
$$
:::

Advection is where a careless scheme fails. Plain centred differences of ψ and ζ let enstrophy pile up at the grid scale until the vorticity field turns to noise. The Arakawa (1966) Jacobian averages the three second-order forms of J that can be built on the 3 × 3 stencil. That average conserves the domain integrals of vorticity, energy and enstrophy exactly in space, just as the continuous equations do, so the turbulence stays clean.

:::template{description="Arakawa (1966) Jacobian J(a, b) on the doubly periodic grid."}
$$
\operatorname{jacobian}(a, b)_{i, j} \coloneqq \frac{\left(\left(\left(a_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, j} - a_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, j}\right) \left(b_{i, \begin{cases}1 & \text{if } j = \mathit{NY} \\ j + 1 & \text{otherwise}\end{cases}} - b_{i, \begin{cases}\mathit{NY} & \text{if } j = 1 \\ j - 1 & \text{otherwise}\end{cases}}\right) - \left(a_{i, \begin{cases}1 & \text{if } j = \mathit{NY} \\ j + 1 & \text{otherwise}\end{cases}} - a_{i, \begin{cases}\mathit{NY} & \text{if } j = 1 \\ j - 1 & \text{otherwise}\end{cases}}\right) \left(b_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, j} - b_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, j}\right)\right) + \left(\left(a_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, j} \left(b_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, \begin{cases}1 & \text{if } j = \mathit{NY} \\ j + 1 & \text{otherwise}\end{cases}} - b_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, \begin{cases}\mathit{NY} & \text{if } j = 1 \\ j - 1 & \text{otherwise}\end{cases}}\right) - a_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, j} \left(b_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, \begin{cases}1 & \text{if } j = \mathit{NY} \\ j + 1 & \text{otherwise}\end{cases}} - b_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, \begin{cases}\mathit{NY} & \text{if } j = 1 \\ j - 1 & \text{otherwise}\end{cases}}\right) - a_{i, \begin{cases}1 & \text{if } j = \mathit{NY} \\ j + 1 & \text{otherwise}\end{cases}} \left(b_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, \begin{cases}1 & \text{if } j = \mathit{NY} \\ j + 1 & \text{otherwise}\end{cases}} - b_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, \begin{cases}1 & \text{if } j = \mathit{NY} \\ j + 1 & \text{otherwise}\end{cases}}\right)\right) + a_{i, \begin{cases}\mathit{NY} & \text{if } j = 1 \\ j - 1 & \text{otherwise}\end{cases}} \left(b_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, \begin{cases}\mathit{NY} & \text{if } j = 1 \\ j - 1 & \text{otherwise}\end{cases}} - b_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, \begin{cases}\mathit{NY} & \text{if } j = 1 \\ j - 1 & \text{otherwise}\end{cases}}\right)\right)\right) + \left(\left(b_{i, \begin{cases}1 & \text{if } j = \mathit{NY} \\ j + 1 & \text{otherwise}\end{cases}} \left(a_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, \begin{cases}1 & \text{if } j = \mathit{NY} \\ j + 1 & \text{otherwise}\end{cases}} - a_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, \begin{cases}1 & \text{if } j = \mathit{NY} \\ j + 1 & \text{otherwise}\end{cases}}\right) - b_{i, \begin{cases}\mathit{NY} & \text{if } j = 1 \\ j - 1 & \text{otherwise}\end{cases}} \left(a_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, \begin{cases}\mathit{NY} & \text{if } j = 1 \\ j - 1 & \text{otherwise}\end{cases}} - a_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, \begin{cases}\mathit{NY} & \text{if } j = 1 \\ j - 1 & \text{otherwise}\end{cases}}\right) - b_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, j} \left(a_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, \begin{cases}1 & \text{if } j = \mathit{NY} \\ j + 1 & \text{otherwise}\end{cases}} - a_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, \begin{cases}\mathit{NY} & \text{if } j = 1 \\ j - 1 & \text{otherwise}\end{cases}}\right)\right) + b_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, j} \left(a_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, \begin{cases}1 & \text{if } j = \mathit{NY} \\ j + 1 & \text{otherwise}\end{cases}} - a_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, \begin{cases}\mathit{NY} & \text{if } j = 1 \\ j - 1 & \text{otherwise}\end{cases}}\right)\right)}{\left(12 \mathit{dx}\right) \mathit{dy}}, i \in x, j \in y
$$
:::

## Test

At t = 0 the inversion residual ∇²ψ − ζ must be zero to 10⁻¹⁵ s⁻¹ everywhere. That holds because the initial vorticity has zero mean and the inversion uses the discrete Laplacian's own eigenvalues. After one day of turbulent evolution the domain-mean vorticity must still be zero, since the Arakawa Jacobian and the periodic centred differences conserve it exactly.

```esm:tests
- assertions:
    - expected: 0
      reduce: "max"
      time: 0
      tolerance:
        abs: 1.0e-15
      variable: "inversion_residual"
    - expected: 0
      reduce: "min"
      time: 0
      tolerance:
        abs: 1.0e-15
      variable: "inversion_residual"
    - expected: 0
      reduce: "mean"
      time: 86400
      tolerance:
        abs: 1.0e-15
      variable: "zeta"
  description: "The Fourier inversion is exact and the mean vorticity is conserved."
  id: "inversion_and_mean_vorticity"
  time_span:
    end: 86400
    start: 0
```
