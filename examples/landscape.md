---
esm: "2.4.0"
authors:
  - "EarthSciML contributors"
license: "MIT"
name: "landscape_evolution"
references:
  - citation: "Howard, A. D. (1994). A detachment-limited model of drainage basin evolution. Water Resources Research 30(7), 2261-2285."
    doi: "10.1029/94WR00757"
  - citation: "Freeman, T. G. (1991). Calculating catchment area with divergent flow based on a regular grid. Computers & Geosciences 17(3), 413-422."
    doi: "10.1016/0098-3004(91)90048-I"
  - citation: "Tucker, G. E., & Hancock, G. R. (2010). Modelling landscape evolution. Earth Surface Processes and Landforms 35(1), 28-50."
    doi: "10.1002/esp.1952"
tags:
  - "demo:homepage"
  - "geomorphology"
  - "landscape_evolution"
  - "stream_power"
  - "pde"
---

# Landscape evolution

```esm:description
Rivers carving a branching valley network into an uplifting plateau: the stream-power law of landscape evolution, with drainage area computed by the equations themselves.
```

## Physics

Mountain ranges and plateaus are shaped by a contest between tectonics, which lifts rock up, and erosion, which wears it down. Rivers do most of the downcutting. Where more water flows and where channels are steep, they cut faster, so valleys deepen and lengthen upstream, branch, and capture each other's catchments until a drainage network fills the landscape. Between the channels, soil creeps slowly downslope and rounds off the ridges.

The classic model of this is the stream-power law with hillslope diffusion, ∂z/∂t = U − K Aᵐ |∇z|ⁿ + Kd ∇²z, for the surface elevation z. U is the rock uplift rate. The middle term is fluvial incision, which grows with the upstream drainage area A (a proxy for river discharge) and with the slope. The last term is soil creep.

Here a 500 m plateau with a slightly rough surface is uplifted at half a millimetre per year, while its four edges are held at base level, like a plateau bounded by a lowland or by the sea. Erosion starts at the edges. Knickpoints migrate inland, valleys grow headward and branch, and over a million and a half years the plateau is dissected into a network of valleys and ridges, close to a balance between uplift and erosion.

## Grid

The landscape is a grid of square cells, each 200 m on a side, indexed by x and y. There are NX by NY of them, so the plateau's shape and extent follow the grid size while the resolution stays the same. An extra index set, nbr, runs over the eight neighbours of a cell (E, NE, N, NW, SE, S, SW, W), ordered so that direction 9 − k is the opposite of direction k.

```esm:index_sets
nbr:
  kind: "interval"
  size: 8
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

The run covers 1.5 million years. The fast relaxation of the drainage area, described below, limits the time step. The model is not stiff enough to need an implicit solver, but its tolerances are kept loose.

```esm:solver
abstol: 0.01
reltol: 0.001
time_span:
  end: 1500000
  start: 0
```

## Model

::model[LandscapeEvolution]

The two unknowns are the elevation and the drainage area, together with the parameters of the erosion law.

:var[$z$]{description="Land-surface elevation above base level." shape='["x", "y"]' units="m"}

:var[$A$]{description="Upstream drainage area." shape='["x", "y"]' units="m^2"}

:param[$U$]{default=0.0005 description="Rock uplift rate." units="m/yr"}

:param[$K$]{default=5.0e-6 description="Fluvial erodibility." units="1/yr"}

:param[$m$]{default=0.5 description="Drainage-area exponent." units="1"}

:param[$n$]{default=1 description="Slope exponent." units="1"}

:param[$\mathit{Kd}$]{default=0.01 description="Hillslope (soil-creep) diffusivity." units="m^2/yr"}

The four edges are held at base level by a mask that is zero on the edge cells and one inside.

:var[$\mathit{interior}$]{description="1 inside the domain, 0 on the base-level edge cells." shape='["x", "y"]' units="1"}

$$
\mathit{interior}_{i, j} = \begin{cases}1 & \text{if } \left(i > 1 \land i < \mathit{NX}\right) \land \left(j > 1 \land j < \mathit{NY}\right) \\ 0 & \text{otherwise}\end{cases}, i \in x, j \in y
$$

The initial surface is a plateau of height H0 with up to `roughness` metres of pseudo-random relief per cell. The random numbers are a deterministic hash of the cell indices, so every run is identical. The roughness seeds the drainage network: without it, all the valleys would be straight and parallel.

:param[$\mathrm{H_{0}}$]{default=500 description="Initial plateau height." units="m"}

:param[$\mathit{roughness}$]{default=2 description="Amplitude of the initial random relief." units="m"}

$$
z(t_{0}) = \left[\sum\begin{cases}1 & \text{if } \left(i > 1 \land i < \mathit{NX}\right) \land \left(j > 1 \land j < \mathit{NY}\right) \\ 0 & \text{otherwise}\end{cases} \left(\mathrm{H_{0}} + \mathit{roughness} \left(\sin(12.9898 i + 78.233 j) \cdot 43758.5453 - \lfloor\sin(12.9898 i + 78.233 j) \cdot 43758.5453\rfloor\right)\right)\right]_{i \in x, j \in y}
$$

## Drainage area as an equation

The drainage area A of a cell is its own area plus all the area that drains into it from upslope. Landscape models usually compute it by sorting the grid by elevation and sweeping down from the ridges. That is an algorithm, not an equation. Here it is written as equations that only couple neighbouring cells.

First, each cell looks at its eight neighbours and computes the downhill slope toward each one (zero uphill). The largest of these is the steepest-descent slope S, which drives incision.

:var[$z_{\mathrm{nbr}}$]{description="Elevation of each of the eight neighbours." shape='["x", "y", "nbr"]' units="m"}

:var[$\mathit{slope\_nbr}$]{description="Downhill slope toward each neighbour." shape='["x", "y", "nbr"]' units="1"}

:var[$S$]{description="Steepest-descent slope." shape='["x", "y"]' units="1"}

$$
z_{\mathrm{nbr}} = \left[\sum z_{\max(1, \min(i + \begin{bmatrix}1 \\ 1 \\ 0 \\ -1 \\ 1 \\ 0 \\ -1 \\ -1\end{bmatrix}[k], \mathit{NX})), \max(1, \min(j + \begin{bmatrix}0 \\ 1 \\ 1 \\ 1 \\ -1 \\ -1 \\ -1 \\ 0\end{bmatrix}[k], \mathit{NY}))}\right]_{i \in x, j \in y, k \in \mathit{nbr}}
$$

$$
\mathit{slope\_nbr}_{i, j, k} = \frac{\max(z_{i, j} - z_{\mathrm{nbr}}[i, j, k], 0)}{\mathit{dx} \begin{bmatrix}1 \\ 1.4142135623730951 \\ 1 \\ 1.4142135623730951 \\ 1.4142135623730951 \\ 1 \\ 1.4142135623730951 \\ 1\end{bmatrix}[k]}, i \in x, j \in y, k \in \mathit{nbr}
$$

$$
S_{i, j} = \max_{k \in \mathit{nbr}} \mathit{slope\_nbr}_{i, j, k}, i \in x, j \in y
$$

Next, each cell splits its flow among its downhill neighbours in proportion to slope to the power p. This is multiple-flow-direction routing: p = 1 spreads the water over every downhill neighbour, and large p approaches the single-direction D8 scheme. With p = 4 the channels stay sharp but still respond smoothly as the topography changes, which suits an ODE solver. In a pit, with no downhill neighbour, all the weights are zero.

:param[$p$]{default=4 description="Flow-partition exponent." units="1"}

:var[$\mathit{slope\_p}$]{description="Unnormalised routing weight, slope^p." shape='["x", "y", "nbr"]' units="1"}

:var[$\mathit{slope\_p\_sum}$]{description="Sum of slope^p over the neighbours." shape='["x", "y"]' units="1"}

:var[$\mathit{weight}$]{description="Fraction of the flow sent to each neighbour." shape='["x", "y", "nbr"]' units="1"}

$$
\mathit{slope\_p} = \mathit{slope\_nbr}^{p}
$$

$$
\mathit{slope\_p\_sum}_{i, j} = \sum_{k \in \mathit{nbr}} \mathit{slope\_p}_{i, j, k}, i \in x, j \in y
$$

$$
\mathit{weight}_{i, j, k} = \frac{\mathit{slope\_p}_{i, j, k}}{\mathit{slope\_p\_sum}_{i, j} + 1.0 \times 10^{-30}}, i \in x, j \in y, k \in \mathit{nbr}
$$

A cell passes the share weight × A of its drainage area to each neighbour. It receives, from each neighbour, the share that neighbour sends back toward it (direction 9 − k).

:var[$\mathit{outflow}$]{description="Drainage area passed to each neighbour." shape='["x", "y", "nbr"]' units="m^2"}

:var[$\mathit{inflow}$]{description="Drainage area received from upslope neighbours." shape='["x", "y"]' units="m^2"}

$$
\mathit{outflow}_{i, j, k} = \mathit{weight}_{i, j, k} A_{i, j}, i \in x, j \in y, k \in \mathit{nbr}
$$

$$
\mathit{inflow}_{i, j} = \sum_{k \in \mathit{nbr}} \begin{cases}1 & \text{if } \left(i + \begin{bmatrix}1 \\ 1 \\ 0 \\ -1 \\ 1 \\ 0 \\ -1 \\ -1\end{bmatrix}[k] \ge 1 \land i + \begin{bmatrix}1 \\ 1 \\ 0 \\ -1 \\ 1 \\ 0 \\ -1 \\ -1\end{bmatrix}[k] \le \mathit{NX}\right) \land \left(j + \begin{bmatrix}0 \\ 1 \\ 1 \\ 1 \\ -1 \\ -1 \\ -1 \\ 0\end{bmatrix}[k] \ge 1 \land j + \begin{bmatrix}0 \\ 1 \\ 1 \\ 1 \\ -1 \\ -1 \\ -1 \\ 0\end{bmatrix}[k] \le \mathit{NY}\right) \\ 0 & \text{otherwise}\end{cases} \mathit{outflow}_{\max(1, \min(i + \begin{bmatrix}1 \\ 1 \\ 0 \\ -1 \\ 1 \\ 0 \\ -1 \\ -1\end{bmatrix}[k], \mathit{NX})), \max(1, \min(j + \begin{bmatrix}0 \\ 1 \\ 1 \\ 1 \\ -1 \\ -1 \\ -1 \\ 0\end{bmatrix}[k], \mathit{NY})), 9 - k}, i \in x, j \in y
$$

Finally, A relaxes toward its own cell area plus the routed inflow, on a timescale τ. Each cell's routing weights sum to one, so the fixed point of this relaxation is exactly the flow-accumulation field. τ = 2000 yr is much shorter than the time over which the valleys evolve (several hundred thousand years), so A tracks the drainage network of the current topography. The whole model stays an ordinary system of ODEs with nearest-neighbour coupling, which any solver can integrate.

:param[$\tau$]{default=2000 description="Relaxation time of the drainage area." units="yr"}

$$
A(t_{0}) = \left[\sum\frac{163840000\,\mathrm{m^{2}}}{\mathit{NX} \mathit{NY}}\right]_{i \in x, j \in y}
$$

$$
\frac{\mathrm{d} A}{\mathrm{d} t} = \left[\sum\frac{\mathit{dx} \mathit{dy} + \mathit{inflow}_{i, j} - A_{i, j}}{\tau}\right]_{i \in x, j \in y}
$$

## Erosion

Incision follows the stream-power law, using the steepest-descent slope, the usual upwind choice for this law. Drainage area is clipped at zero inside the power, so a trial value the solver overshoots cannot produce a NaN.

:var[$\mathit{incision}$]{description="Fluvial incision rate." shape='["x", "y"]' units="m/yr"}

$$
\mathit{incision}_{i, j} = \left(K \max(A_{i, j}, 0)^{m}\right) S_{i, j}^{n}, i \in x, j \in y
$$

The elevation of every interior cell rises with uplift and falls with incision, while soil creep diffuses it. The edge cells stay at base level.

$$
\frac{\mathrm{d} z}{\mathrm{d} t} = \mathit{interior} \left(\left(U - \mathit{incision}\right) + \mathit{Kd} \left(\frac{\partial\frac{\partial z}{\partial x}}{\partial x} + \frac{\partial\frac{\partial z}{\partial y}}{\partial y}\right)\right)
$$

## Discretization

The cells are 200 m squares, whatever the shape of the grid.

:var[$\mathit{dx}$]{description="Cell width." units="m"}

:var[$\mathit{dy}$]{description="Cell height." units="m"}

$$
\mathit{dx} = 200\,\mathrm{m}
$$

$$
\mathit{dy} = 200\,\mathrm{m}
$$

The hillslope Laplacian uses second-order centred differences. Beyond the edge cells sits a base-level wall at zero elevation, half a cell outside, so the missing neighbour is the mirror ghost −z. Since the edge cells are frozen at base level anyway, this boundary condition only affects how creep acts on the cells next to the edge.

:::rule{description="Centred second difference in x; zero (base-level) wall beyond the edge cells." params='["f"]' priority=10 where='{f: {shape: ["x", "y"]}}'}
$$
\text{rule } \operatorname{central\_D2x\_zero\_wall}: \; \frac{\partial\frac{\partial f}{\partial x}}{\partial x} \Rightarrow \left[\sum\frac{\left(\begin{cases}f_{\min(i + 1, \mathit{NX}), j} & \text{if } i < \mathit{NX} \\ -f_{i, j} & \text{otherwise}\end{cases} - 2 f_{i, j}\right) + \begin{cases}f_{\max(i - 1, 1), j} & \text{if } i > 1 \\ -f_{i, j} & \text{otherwise}\end{cases}}{\mathit{dx} \mathit{dx}}\right]_{i \in x, j \in y}
$$
:::

:::rule{description="Centred second difference in y; zero (base-level) wall beyond the edge cells." params='["f"]' priority=10 where='{f: {shape: ["x", "y"]}}'}
$$
\text{rule } \operatorname{central\_D2y\_zero\_wall}: \; \frac{\partial\frac{\partial f}{\partial y}}{\partial y} \Rightarrow \left[\sum\frac{\left(\begin{cases}f_{i, \min(j + 1, \mathit{NY})} & \text{if } j < \mathit{NY} \\ -f_{i, j} & \text{otherwise}\end{cases} - 2 f_{i, j}\right) + \begin{cases}f_{i, \max(j - 1, 1)} & \text{if } j > 1 \\ -f_{i, j} & \text{otherwise}\end{cases}}{\mathit{dy} \mathit{dy}}\right]_{i \in x, j \in y}
$$
:::

## Tests

The first test switches off incision, creep and the initial roughness. Then the plateau must rise at exactly the uplift rate: after 100 000 years its top is at 500 + 0.0005 × 100 000 = 550 m, and the edges are still at zero.

The second test checks the drainage-area equations against a case that can be solved by hand. On a perfectly flat plateau with no erosion or uplift, only the ring of cells next to the edges has downhill neighbours. A ring cell away from the corners has three: the edge cell straight across, with slope H0/dx, and two diagonal edge cells, with slope H0/(√2 dx). With p = 4 the weights are 2/3, 1/6 and 1/6, so each edge cell away from the corners receives exactly one cell's worth of area and ends with A = 2 dx dy = 80 000 m², the largest value anywhere. The flat interior keeps its own cell area of 40 000 m². After twenty relaxation times A must sit at that fixed point, to within the integration tolerance.

```esm:tests
- assertions:
    - expected: 550
      reduce: "max"
      time: 100000
      tolerance:
        rel: 1.0e-6
      variable: "z"
    - expected: 0
      reduce: "min"
      time: 100000
      tolerance:
        abs: 1.0e-9
      variable: "z"
  description: "With incision and creep off, the plateau rises at exactly the uplift rate."
  id: "uplift_only_plateau"
  parameter_overrides:
    K: 0
    Kd: 0
    roughness: 0
  time_span:
    end: 100000
    start: 0
- assertions:
    - expected: 80000
      reduce: "max"
      time: 40000
      tolerance:
        rel: 0.003
      variable: "A"
    - expected: 40000
      reduce: "min"
      time: 40000
      tolerance:
        rel: 0.003
      variable: "A"
  description: "On a flat plateau the drainage area relaxes to the exact routed flow accumulation."
  id: "flow_accumulation_on_flat_plateau"
  parameter_overrides:
    K: 0
    Kd: 0
    U: 0
    roughness: 0
  time_span:
    end: 40000
    start: 0
```
