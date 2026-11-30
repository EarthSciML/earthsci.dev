---
esm: "2.4.0"
authors:
  - "EarthSciML contributors"
license: "MIT"
name: "richards_infiltration"
references:
  - citation: "Richards, L. A. (1931). Capillary conduction of liquids through porous mediums. Physics 1(5), 318-333."
    doi: "10.1063/1.1745010"
  - citation: "van Genuchten, M. Th. (1980). A closed-form equation for predicting the hydraulic conductivity of unsaturated soils. Soil Science Society of America Journal 44(5), 892-898."
    doi: "10.2136/sssaj1980.03615995004400050002x"
  - citation: "Celia, M. A., Bouloutas, E. T., & Zarba, R. L. (1990). A general mass-conservative numerical solution for the unsaturated flow equation. Water Resources Research 26(7), 1483-1496."
    doi: "10.1029/WR026i007p01483"
tags:
  - "demo:homepage"
  - "hydrology"
  - "soil_moisture"
  - "richards_equation"
  - "vadose_zone"
  - "pde"
---

# Infiltration into dry soil

```esm:description
Rain soaking into dry soil: the Richards equation for water flow in the unsaturated zone, solved on a 1 m soil column.
```

## Physics

Between the land surface and the water table lies the unsaturated (vadose) zone, where the pores hold both air and water. How fast rain soaks into it decides how much of a storm runs off, how much recharges groundwater, and how much soil moisture is left for plants and for evaporation back to the atmosphere.

In an unsaturated soil, water is held in the pores by capillary suction, measured by the pressure head h, which is negative. Water moves down the gradient of total head h + z (suction plus gravity), and the hydraulic conductivity K that sets how easily it moves drops by orders of magnitude as the soil dries. Conservation of water then gives the Richards equation for the volumetric water content θ, ∂θ/∂t = ∇·[K(θ)(∇h + ẑ)]. In one vertical dimension, with z pointing up and the specific moisture capacity C(h) = dθ/dh, it becomes an equation for the pressure head alone: C(h) ∂h/∂t = ∂/∂z[K(h)(∂h/∂z + 1)].

The set-up is the classic test case of Celia, Bouloutas and Zarba (1990). A sandy soil is very dry at the start (h = −10 m), and its surface is suddenly wetted (h = −0.75 m). Because K rises so steeply with wetness, the water does not spread out smoothly. It advances as a sharp wetting front, with well-conducting wet soil behind it and almost impermeable dry soil ahead of it.

## The column

The soil column is 1 m deep and divided into NZ equal layers along the index set z. Cell 1 is at the bottom and cell NZ at the surface. One hundred layers of 1 cm resolve the wetting front well.

```esm:index_sets
z:
  kind: "interval"
  size: "NZ"
```

```esm:metaparameters
NZ:
  default: 100
  description: "Number of cells in the soil column."
  type: "integer"
```

The diffusivity K/C of the Richards equation varies over many orders of magnitude between wet and dry soil, which makes the system stiff. The document therefore asks for an implicit integrator, with tolerances tight enough to keep the front sharp, and runs for one day.

```esm:solver
abstol: 1.0e-7
reltol: 1.0e-5
stiffness: "high"
time_span:
  end: 86400
  start: 0
```

## Model

::model[Richards]

The unknown is the pressure head in each layer. It starts uniformly dry, and the surface is held at a wetter head for the whole run.

:var[$h$]{description="Pressure head (negative = suction)." shape='["z"]' units="m"}

:param[$h_{\mathrm{init}}$]{default=-10 description="Initial pressure head (very dry)." units="m"}

:param[$h_{\mathrm{top}}$]{default=-0.75 description="Pressure head held at the surface." units="m"}

$$
h(t_{0}) = \left[\sum\left(h_{\mathrm{init}} + 0 k\right)\right]_{k \in z}
$$

The soil hydraulic properties follow van Genuchten (1980) and Mualem (1976), with the sand parameters of Celia et al. The effective saturation Se = (1 + |αh|ⁿ)^(−m) rises from 0 in dry soil to 1 at saturation, where m = 1 − 1/n. The water content interpolates between its residual and saturated values.

:param[$\theta_{\mathrm{r}}$]{default=0.102 description="Residual water content." units="1"}

:param[$\theta_{\mathrm{s}}$]{default=0.368 description="Saturated water content (porosity)." units="1"}

:param[$\alpha$]{default=3.35 description="van Genuchten α (inverse air-entry suction)." units="1/m"}

:param[$n_{\mathrm{vg}}$]{default=2 description="van Genuchten pore-size exponent n." units="1"}

:var[$m_{\mathrm{vg}}$]{description="van Genuchten exponent m = 1 − 1/n." units="1"}

:var[$\mathit{Se}$]{description="Effective saturation." shape='["z"]' units="1"}

:var[$\theta$]{description="Volumetric water content." shape='["z"]' units="1"}

$$
m_{\mathrm{vg}} = 1 - \frac{1}{n_{\mathrm{vg}}}
$$

$$
\mathit{Se} = \left(1 + \left|\alpha h\right|^{n_{\mathrm{vg}}}\right)^{-m_{\mathrm{vg}}}
$$

$$
\theta = \theta_{\mathrm{r}} + \left(\theta_{\mathrm{s}} - \theta_{\mathrm{r}}\right) \mathit{Se}
$$

Mualem's model gives the conductivity as a fraction of its saturated value. At the initial head it is about a million times smaller than its saturated value `K_s`, and that contrast is what makes the front so sharp. The moisture capacity C is the derivative of θ with respect to h, written out in closed form.

:param[$K_{\mathrm{s}}$]{default=9.22e-5 description="Saturated hydraulic conductivity." units="m/s"}

:var[$K$]{description="Unsaturated hydraulic conductivity." shape='["z"]' units="m/s"}

:var[$C$]{description="Specific moisture capacity dθ/dh." shape='["z"]' units="1/m"}

$$
K = \left(K_{\mathrm{s}} \mathit{Se}^{0.5}\right) \left(1 - \left(1 - \mathit{Se}^{\frac{1}{m_{\mathrm{vg}}}}\right)^{m_{\mathrm{vg}}}\right)^{2}
$$

$$
C = \left(\left(\left(\left(\left(\theta_{\mathrm{s}} - \theta_{\mathrm{r}}\right) \alpha\right) n_{\mathrm{vg}}\right) m_{\mathrm{vg}}\right) \left|\alpha h\right|^{n_{\mathrm{vg}} - 1}\right) \left(1 + \left|\alpha h\right|^{n_{\mathrm{vg}}}\right)^{-m_{\mathrm{vg}} - 1}
$$

Dividing the conservation law by C gives the evolution equation that is integrated.

$$
\frac{\mathrm{d} h}{\mathrm{d} t} = \frac{\frac{\partial}{\partial z} \left(K \left(\frac{\partial h}{\partial z} + 1\right)\right)}{C}
$$

## Discretization

Every layer has the same thickness.

:var[$\mathit{dz}$]{description="Cell thickness." units="m"}

$$
\mathit{dz} = \frac{1\,\mathrm{m}}{\mathit{NZ}}
$$

The right-hand side is discretized as a finite volume, so water is conserved exactly. The upward flux K(∂h/∂z + 1) through each face between two layers uses the mean conductivity of the two layers and their head difference. The boundary conditions are part of the same rule. At the surface face the head is held at `h_top`, half a layer above the top cell centre: a wetted surface. At the bottom face the head gradient is set to zero (free drainage), so water leaves the column at the conductivity of the bottom layer, as it would into a deep, uniform soil.

:::rule{description="Conservative flux divergence of K (∂u/∂z + 1), with fixed head at the surface and free drainage at the bottom." params='["u", "K"]' priority=10 where='{K: {shape: ["z"]}, u: {shape: ["z"]}}'}
$$
\text{rule } \operatorname{richards\_flux\_divergence}: \; \frac{\partial}{\partial z} \left(K \left(\frac{\partial u}{\partial z} + 1\right)\right) \Rightarrow \left[\sum\frac{\begin{cases}\frac{K_{\min(k + 1, \mathit{NZ})} + K_{k}}{2} \left(\frac{u_{\min(k + 1, \mathit{NZ})} - u_{k}}{\mathit{dz}} + 1\right) & \text{if } k < \mathit{NZ} \\ K_{k} \left(\frac{h_{\mathrm{top}} - u_{k}}{\frac{\mathit{dz}}{2}} + 1\right) & \text{otherwise}\end{cases} - \begin{cases}\frac{K_{k} + K_{\max(k - 1, 1)}}{2} \left(\frac{u_{k} - u_{\max(k - 1, 1)}}{\mathit{dz}} + 1\right) & \text{if } k > 1 \\ K_{k} & \text{otherwise}\end{cases}}{\mathit{dz}}\right]_{k \in z}
$$
:::

## Test

Gravity drainage at unit gradient is an exact steady state. Suppose the surface head equals a uniform initial head (both −1 m). Then the head has no gradient anywhere, the downward flux equals K(h) through the surface, through every interior face and out of the free-draining bottom, and nothing changes. The test runs that case for a day and checks that the profile stays uniform to 10⁻⁹ m. A sign error in the gravity term or in either boundary flux would make it drift.

```esm:tests
- assertions:
    - expected: -1
      reduce: "max"
      time: 86400
      tolerance:
        abs: 1.0e-9
      variable: "h"
    - expected: -1
      reduce: "min"
      time: 86400
      tolerance:
        abs: 1.0e-9
      variable: "h"
  description: "Uniform head with h_top = h_init = −1 m is an exact steady state of gravity drainage."
  id: "unit_gradient_steady_state"
  parameter_overrides:
    h_init: -1
    h_top: -1
  time_span:
    end: 86400
    start: 0
```
