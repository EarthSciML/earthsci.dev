---
esm: "2.4.0"
authors:
  - "EarthSciML contributors"
license: "MIT"
name: "shallow_ice_sheet"
references:
  - citation: "Hutter, K. (1983). Theoretical Glaciology. Reidel, Dordrecht."
    doi: "10.1007/978-94-015-1167-4"
  - citation: "Mahaffy, M. W. (1976). A three-dimensional numerical model of ice sheets: tests on the Barnes Ice Cap, Northwest Territories. Journal of Geophysical Research 81(6), 1059-1066."
    doi: "10.1029/JC081i006p01059"
  - citation: "Cuffey, K. M., & Paterson, W. S. B. (2010). The Physics of Glaciers, 4th ed. Academic Press. Chapter 8."
tags:
  - "demo:homepage"
  - "cryosphere"
  - "ice_sheet"
  - "glacier"
  - "shallow_ice_approximation"
  - "pde"
---

# Ice-sheet growth in the shallow ice approximation

```esm:description
An ice sheet growing from mountain glaciers: the shallow ice approximation with an elevation-dependent mass balance.
```

## Physics

Glaciers and ice sheets are rivers of solid ice that creep slowly downhill under their own weight. An ice sheet is thousands of times wider than it is thick, so the stress at any point is set almost entirely by the local surface slope and the ice thickness above it. Ice deforms according to Glen's flow law, with strain rate proportional to stress to the power n ≈ 3. Integrated over the depth, these two facts give an ice flux of −Γ Hⁿ⁺² |∇s|ⁿ⁻¹ ∇s, where H is the thickness, s = b + H is the surface elevation over the bedrock b, and Γ = 2A(ρg)ⁿ/(n + 2) collects the flow-law rate factor A, the density and gravity.

Conservation of ice volume then gives a strongly nonlinear diffusion equation for the thickness, ∂H/∂t = ∇·(Γ Hⁿ⁺² |∇s|ⁿ⁻¹ ∇s) + Ṁ. Ṁ is the surface mass balance, snowfall minus melt in metres of ice per year. It increases with elevation above the equilibrium-line altitude (ELA), up to a maximum set by precipitation, so snow accumulates on high ground and melts in the lowlands.

The run starts from bare rock. Ice caps form on the highest summits of a north-south mountain range, thicken and spread. Wherever the ice surface rises above the ELA, the accumulation area grows (the height-mass-balance feedback), and the caps merge into an ice sheet that flows out over the surrounding upland until melting at its margins balances the supply of ice.

## Grid

The domain is a grid of square cells, each 31.25 km on a side. There are NX by NY of them, so the domain's shape and extent follow the grid size.

```esm:index_sets
x:
  kind: "interval"
  size: "NX"
"y":
  kind: "interval"
  size: "NY"
```

```esm:metaparameters
NX:
  default: 48
  description: "Number of grid cells along x."
  type: "integer"
NY:
  default: 48
  description: "Number of grid cells along y."
  type: "integer"
```

The run covers 25 000 years. Ice flow is a nonlinear diffusion whose time-step limit is set by the steep ice margins, so the tolerances are kept loose for an explicit solver.

```esm:solver
abstol: 0.001
reltol: 0.001
time_span:
  end: 25000
  start: 0
```

## Model

::model[ShallowIce]

The unknown is the ice thickness, which starts at zero.

:var[$H$]{description="Ice thickness." shape='["x", "y"]' units="m"}

:param[$H_{\mathrm{init}}$]{default=0 description="Initial ice thickness." units="m"}

$$
H(t_{0}) = \left[\sum\left(H_{\mathrm{init}} + 0 i\right)\right]_{i \in x, j \in y}
$$

The bedrock is a north-south mountain range up to about 2 km high, along the middle of a broad upland with rolling hills. The upland is a dome spanning the whole domain, so whatever the domain's shape it falls to 400 m below sea level at the edges, where the ice melts before it can reach them.

:var[$b$]{description="Bedrock elevation." shape='["x", "y"]' units="m"}

$$
b_{i, j} = \left(\left(1800 \exp(-\frac{\left(i - 0.5\right) \cdot 31250 - 0.5 \left(\mathit{NX} \cdot 31250\right)}{130000}^{2})\right) \left(0.7 + 0.3 \sin(\frac{6.283185307179586 \left(\left(j - 0.5\right) \cdot 31250\right)}{375000})\right) + \left(250 \sin(\frac{6.283185307179586 \left(\left(i - 0.5\right) \cdot 31250\right)}{500000})\right) \cos(\frac{6.283185307179586 \left(\left(j - 0.5\right) \cdot 31250\right)}{300000})\right) + \left(600 \sin(\frac{3.141592653589793 \left(\left(i - 0.5\right) \cdot 31250\right)}{\mathit{NX} \cdot 31250})\right) \sin(\frac{3.141592653589793 \left(\left(j - 0.5\right) \cdot 31250\right)}{\mathit{NY} \cdot 31250}) - 400, i \in x, j \in y
$$

:var[$s$]{description="Ice-surface elevation." shape='["x", "y"]' units="m"}

$$
s = b + H
$$

## Ice flow

The flux is a diffusion of the surface elevation, with a diffusivity D that depends on the thickness and the surface slope. With n = 3, D grows with the fifth power of the thickness, which is what makes the equation so nonlinear. The positive part of H is used, so a thickness the solver briefly pushes below zero cannot produce a negative diffusivity.

:param[$A_{\mathrm{glen}}$]{default=1.0e-16 description="Glen's flow-law rate factor." units="1/(Pa^3*yr)"}

:param[$n$]{default=3 description="Glen's flow-law exponent." units="1"}

:param[$\rho$]{default=910 description="Ice density." units="kg/m^3"}

:param[$g$]{default=9.81 description="Gravitational acceleration." units="m/s^2"}

:var[$\Gamma$]{description="Rate factor of the shallow-ice flux." units="kg^3*m^3/(Pa^3*m^9*s^6*yr)"}

:var[$\mathit{slope2}$]{description="Squared surface slope." shape='["x", "y"]' units="1"}

:var[$D$]{description="Ice diffusivity." shape='["x", "y"]' units="m^2/yr"}

$$
\Gamma = \frac{\left(2 A_{\mathrm{glen}}\right) \left(\rho g\right)^{n}}{n + 2}
$$

$$
\mathit{slope2} = \frac{\partial s}{\partial x}^{2} + \frac{\partial s}{\partial y}^{2}
$$

$$
D = \left(\Gamma \max(H, 0)^{n + 2}\right) \mathit{slope2}^{\frac{n - 1}{2}}
$$

## Mass balance

The mass balance rises linearly with the height of the ice surface above the ELA and is capped at the maximum accumulation rate. Melting is tapered to zero as the ice thins below about `H_taper`, which keeps the thickness non-negative at the ice margins.

:param[$\beta$]{default=0.005 description="Mass-balance gradient." units="1/yr"}

:param[$\mathit{ELA}$]{default=1100 description="Equilibrium-line altitude." units="m"}

:param[$M_{\mathrm{max}}$]{default=0.5 description="Maximum accumulation rate." units="m/yr"}

:param[$H_{\mathrm{taper}}$]{default=10 description="Thickness over which melting tapers off." units="m"}

:var[$M$]{description="Surface mass balance." shape='["x", "y"]' units="m/yr"}

:var[$M_{\mathrm{eff}}$]{description="Mass balance applied to the ice." shape='["x", "y"]' units="m/yr"}

$$
M = \min(\beta \left(s - \mathit{ELA}\right), M_{\mathrm{max}})
$$

$$
M_{\mathrm{eff}} = \max(M, 0) + \frac{\min(M, 0) \max(H, 0)}{\max(H, 0) + H_{\mathrm{taper}}}
$$

The thickness then changes by the divergence of the flux plus the mass balance.

$$
\frac{\mathrm{d} H}{\mathrm{d} t} = \left(\frac{\partial}{\partial x} \left(D \frac{\partial s}{\partial x}\right) + \frac{\partial}{\partial y} \left(D \frac{\partial s}{\partial y}\right)\right) + M_{\mathrm{eff}}
$$

## Discretization

:var[$\mathit{dx}$]{description="Cell width." units="m"}

:var[$\mathit{dy}$]{description="Cell height." units="m"}

$$
\mathit{dx} = 31250\,\mathrm{m}
$$

$$
\mathit{dy} = 31250\,\mathrm{m}
$$

The surface slope uses centred differences, which fall back to one-sided differences in the edge cells.

:::rule{description="Centred first difference in x, one-sided at the walls." params='["f"]' where='{f: {shape: ["x", "y"]}}'}
$$
\text{rule } \operatorname{centred\_D1x\_one\_sided\_walls}: \; \frac{\partial f}{\partial x} \Rightarrow \left[\sum\frac{f_{\min(i + 1, \mathit{NX}), j} - f_{\max(i - 1, 1), j}}{\left(\min(i + 1, \mathit{NX}) - \max(i - 1, 1)\right) \mathit{dx}}\right]_{i \in x, j \in y}
$$
:::

:::rule{description="Centred first difference in y, one-sided at the walls." params='["f"]' where='{f: {shape: ["x", "y"]}}'}
$$
\text{rule } \operatorname{centred\_D1y\_one\_sided\_walls}: \; \frac{\partial f}{\partial y} \Rightarrow \left[\sum\frac{f_{i, \min(j + 1, \mathit{NY})} - f_{i, \max(j - 1, 1)}}{\left(\min(j + 1, \mathit{NY}) - \max(j - 1, 1)\right) \mathit{dy}}\right]_{i \in x, j \in y}
$$
:::

The flux divergence is written in conservative form. The flux through each cell face uses the mean diffusivity of the two cells that share it (the Mahaffy scheme), and no ice crosses the domain edges. Every unit of ice leaving one cell therefore enters its neighbour, and the total volume changes only through the mass balance.

:::rule{description="Conservative ∂/∂x(k ∂u/∂x) with zero flux through the x-walls." params='["u", "k"]' priority=10 where='{k: {shape: ["x", "y"]}, u: {shape: ["x", "y"]}}'}
$$
\text{rule } \operatorname{varcoeff\_laplacian\_x\_zero\_flux}: \; \frac{\partial}{\partial x} \left(k \frac{\partial u}{\partial x}\right) \Rightarrow \left[\sum\frac{\frac{k_{\min(i + 1, \mathit{NX}), j} + k_{i, j}}{2} \left(u_{\min(i + 1, \mathit{NX}), j} - u_{i, j}\right) - \frac{k_{i, j} + k_{\max(i - 1, 1), j}}{2} \left(u_{i, j} - u_{\max(i - 1, 1), j}\right)}{\mathit{dx} \mathit{dx}}\right]_{i \in x, j \in y}
$$
:::

:::rule{description="Conservative ∂/∂y(k ∂u/∂y) with zero flux through the y-walls." params='["u", "k"]' priority=10 where='{k: {shape: ["x", "y"]}, u: {shape: ["x", "y"]}}'}
$$
\text{rule } \operatorname{varcoeff\_laplacian\_y\_zero\_flux}: \; \frac{\partial}{\partial y} \left(k \frac{\partial u}{\partial y}\right) \Rightarrow \left[\sum\frac{\frac{k_{i, \min(j + 1, \mathit{NY})} + k_{i, j}}{2} \left(u_{i, \min(j + 1, \mathit{NY})} - u_{i, j}\right) - \frac{k_{i, j} + k_{i, \max(j - 1, 1)}}{2} \left(u_{i, j} - u_{i, \max(j - 1, 1)}\right)}{\mathit{dy} \mathit{dy}}\right]_{i \in x, j \in y}
$$
:::

## Test

With the mass balance switched off, a uniform 500 m layer of ice is placed over the whole domain. The ice flows off the mountains into the valleys for 3000 years, but the flux form conserves volume and no ice crosses the edges, so the mean thickness must stay at 500 m to round-off.

```esm:tests
- assertions:
    - expected: 500
      reduce: "mean"
      time: 3000
      tolerance:
        rel: 1.0e-9
      variable: "H"
  description: "With no mass balance, ice flows but its total volume is conserved."
  id: "ice_volume_conservation"
  parameter_overrides:
    H_init: 500
    M_max: 0
    beta: 0
  time_span:
    end: 3000
    start: 0
```
