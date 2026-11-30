---
esm: "2.4.0"
authors:
  - "EarthSciML contributors"
license: "MIT"
name: "elastic_waves_psv"
references:
  - citation: "Virieux, J. (1986). P-SV wave propagation in heterogeneous media: Velocity-stress finite-difference method. Geophysics 51(4), 889-901."
    doi: "10.1190/1.1442147"
  - citation: "Aki, K., & Richards, P. G. (2002). Quantitative Seismology, 2nd ed. University Science Books. Chapter 4."
tags:
  - "demo:homepage"
  - "seismology"
  - "elastic_waves"
  - "earthquake"
  - "pde"
---

# Seismic waves from an earthquake

```esm:description
Seismic P and S waves radiating from an earthquake: the elastic wave equation as a velocity-stress system in two dimensions.
```

## Physics

When a fault slips, the sudden change of stress sends waves through the surrounding rock. A solid carries two kinds of waves. In compressional (P) waves the rock is squeezed and stretched along the direction of travel. In the slower shear (S) waves it is sheared sideways. Both follow from Newton's second law for the displacement u of a linear elastic solid, ρ ∂²u/∂t² = (λ + 2μ) ∇(∇·u) − μ ∇×∇×u, where ρ is the density and λ and μ are the Lamé parameters.

In two dimensions, with motion in the x-z plane (the P-SV system), it is convenient to write this as a first-order system for the particle velocity v and the stress σ. Newton's law reads ρ ∂v/∂t = ∇·σ. Hooke's law, differentiated in time, reads ∂σ/∂t = λ (∇·v) I + μ (∇v + ∇vᵀ). The P wave travels at √((λ + 2μ)/ρ) and the S wave at √(μ/ρ), here 6 and 3.5 km/s, typical of the crust.

The earthquake is represented by a sudden release of shear stress over a patch a few kilometres across, the stress-glut equivalent of slip on a fault. It radiates a fast, faint P wavefront and, behind it, a stronger S wavefront. Each has a four-lobed radiation pattern, and the two patterns are rotated 45° from each other. Seismologists use this pattern of first motions to infer the orientation of the fault.

## Grid

The domain is a grid of square cells, each 625 m on a side. There are NX by NY of them, so the domain's shape and extent follow the grid size. The second coordinate is depth.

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

The run covers 7 seconds, long enough for the S wave to reach the edges, with an explicit solver.

```esm:solver
abstol: 1.0e-6
reltol: 0.0001
time_span:
  end: 7
  start: 0
```

## Model

::model[ElasticWaves]

The five unknowns are the two velocity components and the three independent stress components, all measured as departures from the background state. The rock is a Poisson solid (λ = μ).

:var[$\mathit{vx}$]{default=0 description="Horizontal particle velocity." shape='["x", "y"]' units="m/s"}

:var[$\mathit{vz}$]{default=0 description="Vertical particle velocity." shape='["x", "y"]' units="m/s"}

:var[$\mathit{sxx}$]{default=0 description="Normal stress σxx." shape='["x", "y"]' units="Pa"}

:var[$\mathit{szz}$]{default=0 description="Normal stress σzz." shape='["x", "y"]' units="Pa"}

:var[$\mathit{sxz}$]{description="Shear stress σxz." shape='["x", "y"]' units="Pa"}

:param[$\rho$]{default=2700 description="Rock density." units="kg/m^3"}

:param[$\lambda$]{default=32400000000 description="First Lamé parameter." units="Pa"}

:param[$\mu$]{default=32400000000 description="Shear modulus." units="Pa"}

At the start, the only non-zero field is a Gaussian patch of shear stress, 3 km in radius, at the centre of the domain.

:param[$\mathit{stress\_drop}$]{default=3000000 description="Peak shear-stress change of the source." units="Pa"}

:param[$\mathit{source\_radius}$]{default=3000 description="Radius of the source patch." units="m"}

$$
\mathit{sxz}(t_{0}) = \left[\sum\mathit{stress\_drop} \exp(-\frac{\left(\left(i - 0.5\right) \cdot 625 - 0.5 \left(\mathit{NX} \cdot 625\right)\right)^{2} + \left(\left(j - 0.5\right) \cdot 625 - 0.5 \left(\mathit{NY} \cdot 625\right)\right)^{2}}{\mathit{source\_radius}^{2}})\right]_{i \in x, j \in y}
$$

## Absorbing sponge

The derivatives below wrap around periodically, which would send waves leaving one side back in through the other. To make the domain behave like a window into an unbounded solid, every field is damped at a rate γ. γ is zero in the interior and rises quadratically over the outer 12 km, so the waves are absorbed before they reach the edges, without strong reflections.

:param[$\gamma_{\mathrm{max}}$]{default=3 description="Sponge damping rate at the edges." units="1/s"}

:var[$\gamma$]{description="Sponge damping rate." shape='["x", "y"]' units="1/s"}

$$
\gamma_{i, j} = \gamma_{\mathrm{max}} \max(\frac{\max(0, \max(12000 - \left(i - 0.5\right) \cdot 625, \left(i - 0.5\right) \cdot 625 - \left(\mathit{NX} \cdot 625 - 12000\right)))}{12000}, \frac{\max(0, \max(12000 - \left(j - 0.5\right) \cdot 625, \left(j - 0.5\right) \cdot 625 - \left(\mathit{NY} \cdot 625 - 12000\right)))}{12000})^{2}, i \in x, j \in y
$$

## Equations of motion

Newton's law gives the two velocity components, and Hooke's law gives the three stress components.

$$
\frac{\mathrm{d} \mathit{vx}}{\mathrm{d} t} = \frac{\frac{\partial\mathit{sxx}}{\partial x} + \frac{\partial\mathit{sxz}}{\partial y}}{\rho} - \gamma \mathit{vx}
$$

$$
\frac{\mathrm{d} \mathit{vz}}{\mathrm{d} t} = \frac{\frac{\partial\mathit{sxz}}{\partial x} + \frac{\partial\mathit{szz}}{\partial y}}{\rho} - \gamma \mathit{vz}
$$

$$
\frac{\mathrm{d} \mathit{sxx}}{\mathrm{d} t} = \left(\lambda + 2 \mu\right) \frac{\partial\mathit{vx}}{\partial x} + \lambda \frac{\partial\mathit{vz}}{\partial y} - \gamma \mathit{sxx}
$$

$$
\frac{\mathrm{d} \mathit{szz}}{\mathrm{d} t} = \lambda \frac{\partial\mathit{vx}}{\partial x} + \left(\lambda + 2 \mu\right) \frac{\partial\mathit{vz}}{\partial y} - \gamma \mathit{szz}
$$

$$
\frac{\mathrm{d} \mathit{sxz}}{\mathrm{d} t} = \mu \left(\frac{\partial\mathit{vx}}{\partial y} + \frac{\partial\mathit{vz}}{\partial x}\right) - \gamma \mathit{sxz}
$$

Three derived quantities are kept for display and testing: the ground-motion speed, the wave energy density, and its sum over the domain. The energy density is the kinetic energy plus the strain energy, the latter written in terms of the stress.

:var[$\mathit{speed}$]{description="Ground-motion speed." shape='["x", "y"]' units="m/s"}

:var[$\mathit{energy}$]{description="Wave energy density." shape='["x", "y"]' units="J/m^3"}

:var[$\mathit{total\_energy}$]{description="Total wave energy per unit length." units="J/m"}

$$
\mathit{speed} = \sqrt{\mathit{vx} \mathit{vx} + \mathit{vz} \mathit{vz}}
$$

$$
\mathit{energy} = \left(\frac{\rho \left(\mathit{vx} \mathit{vx} + \mathit{vz} \mathit{vz}\right)}{2} + \frac{\left(\lambda + 2 \mu\right) \left(\mathit{sxx} \mathit{sxx} + \mathit{szz} \mathit{szz}\right) - \left(\left(2 \lambda\right) \mathit{sxx}\right) \mathit{szz}}{\left(8 \mu\right) \left(\lambda + \mu\right)}\right) + \frac{\mathit{sxz} \mathit{sxz}}{2 \mu}
$$

$$
\mathit{total\_energy} = \sum_{\substack{i \in x \\ j \in y}} \left(\mathit{energy}_{i, j} \mathit{dx}\right) \mathit{dy}
$$

## Discretization

:var[$\mathit{dx}$]{description="Cell width." units="m"}

:var[$\mathit{dy}$]{description="Cell height (depth direction)." units="m"}

$$
\mathit{dx} = 625\,\mathrm{m}
$$

$$
\mathit{dy} = 625\,\mathrm{m}
$$

All derivatives are second-order centred differences, periodic in both directions. Centred differences are skew-symmetric, so without the sponge the semi-discrete system neither gains nor loses energy, just like the continuous one. The source patch is several cells wide, which keeps the dispersion of the shortest waves small.

:::rule{description="Centred first difference in x, periodic." params='["f"]' where='{f: {shape: ["x", "y"]}}'}
$$
\text{rule } \operatorname{central\_D1x\_periodic}: \; \frac{\partial f}{\partial x} \Rightarrow \left[\sum\frac{f_{\begin{cases}1 & \text{if } i = \mathit{NX} \\ i + 1 & \text{otherwise}\end{cases}, j} - f_{\begin{cases}\mathit{NX} & \text{if } i = 1 \\ i - 1 & \text{otherwise}\end{cases}, j}}{2 \mathit{dx}}\right]_{i \in x, j \in y}
$$
:::

:::rule{description="Centred first difference in z, periodic." params='["f"]' where='{f: {shape: ["x", "y"]}}'}
$$
\text{rule } \operatorname{central\_D1y\_periodic}: \; \frac{\partial f}{\partial y} \Rightarrow \left[\sum\frac{f_{i, \begin{cases}1 & \text{if } j = \mathit{NY} \\ j + 1 & \text{otherwise}\end{cases}} - f_{i, \begin{cases}\mathit{NY} & \text{if } j = 1 \\ j - 1 & \text{otherwise}\end{cases}}}{2 \mathit{dy}}\right]_{i \in x, j \in y}
$$
:::

## Test

With the sponge switched off, the total wave energy must stay at its initial value, the strain energy of the source, π σ₀² R²/(4μ) ≈ 1.9635 × 10⁹ J per metre out of the plane. The test checks it at the start to 10⁻⁹ and after 3 seconds of propagation to 10⁻³. Only the time integrator's error can change it.

```esm:tests
- assertions:
    - expected: 1.9634954084936206e9
      time: 0
      tolerance:
        rel: 1.0e-9
      variable: "total_energy"
    - expected: 1.9634954084936206e9
      time: 3
      tolerance:
        rel: 0.001
      variable: "total_energy"
  description: "With the sponge off, the total wave energy is conserved."
  id: "energy_conservation"
  parameter_overrides:
    gamma_max: 0
  time_span:
    end: 3
    start: 0
```
