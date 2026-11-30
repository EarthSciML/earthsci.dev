---
esm: "2.4.0"
authors:
  - "EarthSciML contributors"
license: "MIT"
name: "shallow_water_tsunami"
references:
  - citation: "Vallis, G. K. (2017). Atmospheric and Oceanic Fluid Dynamics, 2nd ed. Cambridge University Press. Chapter 3 (shallow-water systems)."
    doi: "10.1017/9781107588417"
  - citation: "LeVeque, R. J., George, D. L., & Berger, M. J. (2011). Tsunami modelling with adaptively refined finite volume methods. Acta Numerica 20, 211-289."
    doi: "10.1017/S0962492911000043"
tags:
  - "demo:homepage"
  - "ocean"
  - "shallow_water"
  - "tsunami"
  - "geophysical_fluid_dynamics"
  - "pde"
---

# A tsunami in the shallow-water equations

```esm:description
A tsunami crossing an ocean basin: the nonlinear rotating shallow-water equations, with a seamount and a ridge that bend and steepen the wave.
```

## Physics

A tsunami is an ocean wave hundreds of kilometres long, far longer than the ocean is deep. At such scales the whole water column moves together, and the ocean behaves as a thin sheet of fluid. Its state is the thickness h of the water column and the depth-averaged velocity u. The thickness changes only where the horizontal transport h u converges, ∂h/∂t + ∇·(h u) = 0. The velocity is accelerated by the slope of the sea surface η = h + b (b is the elevation of the sea floor) and turned by the Coriolis force: ∂u/∂t + (u·∇)u + f ẑ × u = −g ∇η. The same equations describe storm surges and tides.

Long gravity waves travel at √(g h): about 200 m/s, or 720 km/h, over a 4 km deep ocean, and much slower over shallow water. In this example an earthquake suddenly lifts the sea floor by up to 2 m over an elongated fault zone, and the water above it is lifted with it. The bump collapses into a ring of waves. Where the waves cross a seamount and a shallow north-south ridge they slow down, refract and steepen, which is why tsunami heights depend so strongly on the shape of the sea floor.

## Grid

The basin is a grid of square cells, each 12.5 km on a side. There are NX by NY of them, so the basin's shape and size follow the grid size, and the features of the sea floor and the earthquake are placed at fixed fractions of its width and height.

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
  default: 96
  description: "Number of grid cells along x."
  type: "integer"
NY:
  default: 96
  description: "Number of grid cells along y."
  type: "integer"
```

The run covers an hour and a half, long enough for the wave to cross the basin. Gravity waves are not stiff, so an explicit solver is fastest.

```esm:solver
abstol: 1.0e-6
reltol: 0.0001
time_span:
  end: 5400
  start: 0
```

## Model

::model[ShallowWater]

The unknowns are the water-column thickness and the two velocity components. The ocean starts at rest.

:var[$h$]{description="Water-column thickness." shape='["x", "y"]' units="m"}

:var[$u$]{default=0 description="Depth-averaged eastward velocity." shape='["x", "y"]' units="m/s"}

:var[$v$]{default=0 description="Depth-averaged northward velocity." shape='["x", "y"]' units="m/s"}

:param[$g$]{default=9.81 description="Gravitational acceleration." units="m/s^2"}

:param[$f$]{default=7.3e-5 description="Coriolis parameter." units="1/s"}

:param[$H_{\mathrm{deep}}$]{default=4000 description="Depth of the abyssal sea floor." units="m"}

:param[$\mathit{uplift}$]{default=2 description="Peak sea-floor uplift." units="m"}

The sea floor is a 4 km deep basin with a seamount that rises to 800 m below the surface and a north-south ridge that reaches 400 m below it. Both are smooth closed-form functions of the cell-centre coordinates. The seamount sits at 60% of the basin's width and 28% of its height, and the ridge at 80% of its width.

:var[$b$]{description="Sea-floor elevation." shape='["x", "y"]' units="m"}

$$
b_{i, j} = \left(-H_{\mathrm{deep}} + 3200 \exp(-\frac{\left(\left(i - 0.5\right) \cdot 12500 - 0.6 \left(\mathit{NX} \cdot 12500\right)\right)^{2} + \left(\left(j - 0.5\right) \cdot 12500 - 0.28 \left(\mathit{NY} \cdot 12500\right)\right)^{2}}{12100000000})\right) + 3600 \exp(-\frac{\left(i - 0.5\right) \cdot 12500 - 0.8 \left(\mathit{NX} \cdot 12500\right)}{110000}^{2}), i \in x, j \in y
$$

At the start the sea surface is lifted by the earthquake's uplift, a Gaussian ellipse 140 km wide and 440 km long, centred at 30% of the basin's width and 55% of its height, so the water-column thickness is the uplift minus the sea-floor elevation.

$$
h(t_{0}) = \left[\sum\left(\mathit{uplift} \exp(-\left(\frac{\left(i - 0.5\right) \cdot 12500 - 0.3 \left(\mathit{NX} \cdot 12500\right)}{70000}^{2} + \frac{\left(j - 0.5\right) \cdot 12500 - 0.55 \left(\mathit{NY} \cdot 12500\right)}{220000}^{2}\right)) - \left(\left(-H_{\mathrm{deep}} + 3200 \exp(-\frac{\left(\left(i - 0.5\right) \cdot 12500 - 0.6 \left(\mathit{NX} \cdot 12500\right)\right)^{2} + \left(\left(j - 0.5\right) \cdot 12500 - 0.28 \left(\mathit{NY} \cdot 12500\right)\right)^{2}}{12100000000})\right) + 3600 \exp(-\frac{\left(i - 0.5\right) \cdot 12500 - 0.8 \left(\mathit{NX} \cdot 12500\right)}{110000}^{2})\right)\right)\right]_{i \in x, j \in y}
$$

The momentum equations are driven by the sea-surface slope, and the mass equation is written in flux form with the transports h u and h v. The flux form makes the total water volume an exact discrete invariant.

:var[$\eta$]{description="Sea-surface elevation." shape='["x", "y"]' units="m"}

:var[$\mathit{hu}$]{description="Eastward volume transport." shape='["x", "y"]' units="m^2/s"}

:var[$\mathit{hv}$]{description="Northward volume transport." shape='["x", "y"]' units="m^2/s"}

:var[$h_{\mathrm{tendency}}$]{description="Rate of change of the water-column thickness." shape='["x", "y"]' units="m/s"}

$$
\eta = h + b
$$

$$
\mathit{hu} = h u
$$

$$
\mathit{hv} = h v
$$

The small viscosity ν is the one ingredient added to the equations above. Centred differences on a collocated grid let the shortest, two-cell waves travel at the wrong speed and leave ripples behind steep features. A little viscosity on the velocity, plus the same smoothing of the sea surface η in the mass equation, damps them. Smoothing η rather than h keeps the volume conserved and leaves an ocean at rest exactly at rest.

:param[$\nu$]{default=30000 description="Horizontal viscosity." units="m^2/s"}

$$
h_{\mathrm{tendency}} = -\left(\frac{\partial\mathit{hu}}{\partial x} + \frac{\partial\mathit{hv}}{\partial y}\right) + \nu \left(\frac{\partial\frac{\partial\eta}{\partial x}}{\partial x} + \frac{\partial\frac{\partial\eta}{\partial y}}{\partial y}\right)
$$

$$
\frac{\mathrm{d} h}{\mathrm{d} t} = h_{\mathrm{tendency}}
$$

$$
\frac{\mathrm{d} u}{\mathrm{d} t} = \left(-\left(u \frac{\partial u}{\partial x} + v \frac{\partial u}{\partial y}\right) + f v - g \frac{\partial\eta}{\partial x}\right) + \nu \left(\frac{\partial\frac{\partial u}{\partial x}}{\partial x} + \frac{\partial\frac{\partial u}{\partial y}}{\partial y}\right)
$$

$$
\frac{\mathrm{d} v}{\mathrm{d} t} = \left(-\left(u \frac{\partial v}{\partial x} + v \frac{\partial v}{\partial y}\right) - f u - g \frac{\partial\eta}{\partial y}\right) + \nu \left(\frac{\partial\frac{\partial v}{\partial x}}{\partial x} + \frac{\partial\frac{\partial v}{\partial y}}{\partial y}\right)
$$

For the test below, the model also sums the thickness tendency over the domain, giving the rate of change of the total water volume.

:var[$\mathit{volume\_rate}$]{description="Rate of change of the total water volume." units="m^3/s"}

$$
\mathit{volume\_rate} = \sum_{\substack{i \in x \\ j \in y}} \left(h_{\mathrm{tendency}}[i, j] \mathit{dx}\right) \mathit{dy}
$$

## Discretization

:var[$\mathit{dx}$]{description="Cell width." units="m"}

:var[$\mathit{dy}$]{description="Cell height." units="m"}

$$
\mathit{dx} = 12500\,\mathrm{m}
$$

$$
\mathit{dy} = 12500\,\mathrm{m}
$$

All the derivatives use second-order centred differences that wrap around in both directions, so the basin is doubly periodic: a wave leaving one side re-enters on the other, as on a planet with no coasts. Periodic centred differences telescope when summed over the domain, which is what makes the volume conservation exact.

:::rule{description="Centred first difference in x, periodic." params='["f"]' where='{f: {shape: ["x", "y"]}}'}
$$
\text{rule } \operatorname{central\_D1x\_periodic}: \; \frac{\partial f}{\partial x} \Rightarrow \left[\sum\frac{f_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, j} - f_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, j}}{2 \mathit{dx}}\right]_{i \in x, j \in y}
$$
:::

:::rule{description="Centred first difference in y, periodic." params='["f"]' where='{f: {shape: ["x", "y"]}}'}
$$
\text{rule } \operatorname{central\_D1y\_periodic}: \; \frac{\partial f}{\partial y} \Rightarrow \left[\sum\frac{f_{i, \begin{cases}1 & \text{if } j = \mathit{NY} \\ j + 1 & \text{otherwise}\end{cases}} - f_{i, \begin{cases}\mathit{NY} & \text{if } j = 1 \\ j - 1 & \text{otherwise}\end{cases}}}{2 \mathit{dy}}\right]_{i \in x, j \in y}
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

## Tests

The first test checks volume conservation. The rate of change of the total water volume, the sum of the thickness tendency over all cells, must be zero to round-off (10⁻³ m³/s against cell fluxes of order 10⁷ m³/s), both at the start and an hour later, while the tsunami crosses the basin. The second test checks that the scheme is well balanced. With no uplift the ocean is at rest over 3.6 km of bathymetric relief: h = −b exactly, so η = 0, the pressure-gradient term vanishes identically, and the water must stay still to round-off.

```esm:tests
- assertions:
    - expected: 0
      time: 0
      tolerance:
        abs: 0.001
      variable: "volume_rate"
    - expected: 0
      time: 3600
      tolerance:
        abs: 0.001
      variable: "volume_rate"
  description: "The total water volume does not change."
  id: "volume_conservation"
  time_span:
    end: 3600
    start: 0
- assertions:
    - expected: 0
      reduce: "max"
      time: 1800
      tolerance:
        abs: 1.0e-9
      variable: "u"
    - expected: 0
      reduce: "min"
      time: 1800
      tolerance:
        abs: 1.0e-9
      variable: "v"
    - expected: 0
      reduce: "max"
      time: 1800
      tolerance:
        abs: 1.0e-9
      variable: "eta"
  description: "With no uplift, an ocean at rest over uneven bathymetry stays at rest."
  id: "lake_at_rest"
  parameter_overrides:
    uplift: 0
  time_span:
    end: 1800
    start: 0
```
