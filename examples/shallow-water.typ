#import "@preview/esm:0.1.0": *
#show: esm-document.with(esm: "2.4.0", authors: (
  "EarthSciML contributors",
), license: "MIT", name: "shallow_water_tsunami", references: (
  (
    citation: "Vallis, G. K. (2017). Atmospheric and Oceanic Fluid Dynamics, 2nd ed. Cambridge University Press. Chapter 3 (shallow-water systems).",
    doi: "10.1017/9781107588417",
  ),
  (
    citation: "LeVeque, R. J., George, D. L., & Berger, M. J. (2011). Tsunami modelling with adaptively refined finite volume methods. Acta Numerica 20, 211-289.",
    doi: "10.1017/S0962492911000043",
  ),
), tags: (
  "demo:homepage",
  "ocean",
  "shallow_water",
  "tsunami",
  "geophysical_fluid_dynamics",
  "pde",
))

= A tsunami in the shallow-water equations

#description[A tsunami crossing an ocean basin: the nonlinear rotating shallow-water equations, with a seamount and a ridge that bend and steepen the wave.]

== Physics

A tsunami is an ocean wave hundreds of kilometres long, far longer than the ocean is deep. At such scales the whole water column moves together, and the ocean behaves as a thin sheet of fluid. Its state is the thickness h of the water column and the depth-averaged velocity u. The thickness changes only where the horizontal transport h u converges, ∂h/∂t + ∇·(h u) = 0. The velocity is accelerated by the slope of the sea surface η = h + b (b is the elevation of the sea floor) and turned by the Coriolis force: ∂u/∂t + (u·∇)u + f ẑ × u = −g ∇η. The same equations describe storm surges and tides.

Long gravity waves travel at √(g h): about 200 m/s, or 720 km/h, over a 4 km deep ocean, and much slower over shallow water. In this example an earthquake suddenly lifts the sea floor by up to 2 m over an elongated fault zone, and the water above it is lifted with it. The bump collapses into a ring of waves. Where the waves cross a seamount and a shallow north-south ridge they slow down, refract and steepen, which is why tsunami heights depend so strongly on the shape of the sea floor.

== Grid

The basin is a grid of square cells, each 12.5 km on a side. There are NX by NY of them, so the basin's shape and size follow the grid size, and the features of the sea floor and the earthquake are placed at fixed fractions of its width and height.

#esm-block("index_sets", (
  x: (
    kind: "interval",
    size: "NX",
  ),
  y: (
    kind: "interval",
    size: "NY",
  ),
))

#esm-block("metaparameters", (
  NX: (
    default: 96,
    description: "Number of grid cells along x.",
    type: "integer",
  ),
  NY: (
    default: 96,
    description: "Number of grid cells along y.",
    type: "integer",
  ),
))

The run covers an hour and a half, long enough for the wave to cross the basin. Gravity waves are not stiff, so an explicit solver is fastest.

#esm-block("solver", (
  abstol: 1.0e-6,
  reltol: 0.0001,
  time_span: (
    end: 5400,
    start: 0,
  ),
))

== Model

#model("ShallowWater")

The unknowns are the water-column thickness and the two velocity components. The ocean starts at rest.

#var($h$, description: "Water-column thickness.", shape: (
  "x",
  "y",
), units: "m")

#var($u$, default: 0, description: "Depth-averaged eastward velocity.", shape: (
  "x",
  "y",
), units: "m/s")

#var($v$, default: 0, description: "Depth-averaged northward velocity.", shape: (
  "x",
  "y",
), units: "m/s")

#param($g$, default: 9.81, description: "Gravitational acceleration.", units: "m/s^2")

#param($f$, default: 7.3e-5, description: "Coriolis parameter.", units: "1/s")

#param($H_(upright("deep"))$, default: 4000, description: "Depth of the abyssal sea floor.", units: "m")

#param($italic("uplift")$, default: 2, description: "Peak sea-floor uplift.", units: "m")

The sea floor is a 4 km deep basin with a seamount that rises to 800 m below the surface and a north-south ridge that reaches 400 m below it. Both are smooth closed-form functions of the cell-centre coordinates. The seamount sits at 60% of the basin's width and 28% of its height, and the ridge at 80% of its width.

#var($b$, description: "Sea-floor elevation.", shape: (
  "x",
  "y",
), units: "m")

$ b_(i, j) = (-H_(upright("deep")) + 3200 exp(-(((i - 0.5) dot 12500 - 0.6 (italic("NX") dot 12500))^2 + ((j - 0.5) dot 12500 - 0.28 (italic("NY") dot 12500))^2)/12100000000)) + 3600 exp(-(((i - 0.5) dot 12500 - 0.8 (italic("NX") dot 12500))/110000)^2), i in x, j in y $

At the start the sea surface is lifted by the earthquake's uplift, a Gaussian ellipse 140 km wide and 440 km long, centred at 30% of the basin's width and 55% of its height, so the water-column thickness is the uplift minus the sea-floor elevation.

$ h(t_0) = lr([sum (italic("uplift") exp(-((((i - 0.5) dot 12500 - 0.3 (italic("NX") dot 12500))/70000)^2 + (((j - 0.5) dot 12500 - 0.55 (italic("NY") dot 12500))/220000)^2)) - ((-H_(upright("deep")) + 3200 exp(-(((i - 0.5) dot 12500 - 0.6 (italic("NX") dot 12500))^2 + ((j - 0.5) dot 12500 - 0.28 (italic("NY") dot 12500))^2)/12100000000)) + 3600 exp(-(((i - 0.5) dot 12500 - 0.8 (italic("NX") dot 12500))/110000)^2)))])_(i in x, j in y) $

The momentum equations are driven by the sea-surface slope, and the mass equation is written in flux form with the transports h u and h v. The flux form makes the total water volume an exact discrete invariant.

#var($eta$, description: "Sea-surface elevation.", shape: (
  "x",
  "y",
), units: "m")

#var($italic("hu")$, description: "Eastward volume transport.", shape: (
  "x",
  "y",
), units: "m^2/s")

#var($italic("hv")$, description: "Northward volume transport.", shape: (
  "x",
  "y",
), units: "m^2/s")

#var($h_(upright("tendency"))$, description: "Rate of change of the water-column thickness.", shape: (
  "x",
  "y",
), units: "m/s")

$ eta = h + b $

$ italic("hu") = h u $

$ italic("hv") = h v $

The small viscosity ν is the one ingredient added to the equations above. Centred differences on a collocated grid let the shortest, two-cell waves travel at the wrong speed and leave ripples behind steep features. A little viscosity on the velocity, plus the same smoothing of the sea surface η in the mass equation, damps them. Smoothing η rather than h keeps the volume conserved and leaves an ocean at rest exactly at rest.

#param($nu$, default: 30000, description: "Horizontal viscosity.", units: "m^2/s")

$ h_(upright("tendency")) = -((partial italic("hu"))/(partial x) + (partial italic("hv"))/(partial y)) + nu ((partial)/(partial x) ((partial eta)/(partial x)) + (partial)/(partial y) ((partial eta)/(partial y))) $

$ (dif h)/(dif t) = h_(upright("tendency")) $

$ (dif u)/(dif t) = (-(u (partial u)/(partial x) + v (partial u)/(partial y)) + f v - g (partial eta)/(partial x)) + nu ((partial)/(partial x) ((partial u)/(partial x)) + (partial)/(partial y) ((partial u)/(partial y))) $

$ (dif v)/(dif t) = (-(u (partial v)/(partial x) + v (partial v)/(partial y)) - f u - g (partial eta)/(partial y)) + nu ((partial)/(partial x) ((partial v)/(partial x)) + (partial)/(partial y) ((partial v)/(partial y))) $

For the test below, the model also sums the thickness tendency over the domain, giving the rate of change of the total water volume.

#var($italic("volume_rate")$, description: "Rate of change of the total water volume.", units: "m^3/s")

$ italic("volume_rate") = sum_(i in x \ j in y) (h_(upright("tendency"))[i, j] italic("dx")) italic("dy") $

== Discretization

#var($italic("dx")$, description: "Cell width.", units: "m")

#var($italic("dy")$, description: "Cell height.", units: "m")

$ italic("dx") = 12500 thin upright("m") $

$ italic("dy") = 12500 thin upright("m") $

All the derivatives use second-order centred differences that wrap around in both directions, so the basin is doubly periodic: a wave leaving one side re-enters on the other, as on a planet with no coasts. Periodic centred differences telescope when summed over the domain, which is what makes the volume conservation exact.

#rule("central_D1x_periodic", $(partial f)/(partial x)$, $lr([sum (f_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), j) - f_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), j))/(2 italic("dx"))])_(i in x, j in y)$, description: "Centred first difference in x, periodic.", params: (
  "f",
), where: (
  f: (
    shape: (
      "x",
      "y",
    ),
  ),
))

#rule("central_D1y_periodic", $(partial f)/(partial y)$, $lr([sum (f_(i, cases(1 & "if " j = italic("NY"), j + 1 & "otherwise")) - f_(i, cases(italic("NY") & "if " j = 1, j - 1 & "otherwise")))/(2 italic("dy"))])_(i in x, j in y)$, description: "Centred first difference in y, periodic.", params: (
  "f",
), where: (
  f: (
    shape: (
      "x",
      "y",
    ),
  ),
))

#rule("central_D2x_periodic", $(partial)/(partial x) ((partial f)/(partial x))$, $lr([sum ((f_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), j) - 2 f_(i, j)) + f_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), j))/(italic("dx") italic("dx"))])_(i in x, j in y)$, description: "Centred second difference in x, periodic.", params: (
  "f",
), priority: 10, where: (
  f: (
    shape: (
      "x",
      "y",
    ),
  ),
))

#rule("central_D2y_periodic", $(partial)/(partial y) ((partial f)/(partial y))$, $lr([sum ((f_(i, cases(1 & "if " j = italic("NY"), j + 1 & "otherwise")) - 2 f_(i, j)) + f_(i, cases(italic("NY") & "if " j = 1, j - 1 & "otherwise")))/(italic("dy") italic("dy"))])_(i in x, j in y)$, description: "Centred second difference in y, periodic.", params: (
  "f",
), priority: 10, where: (
  f: (
    shape: (
      "x",
      "y",
    ),
  ),
))

== Tests

The first test checks volume conservation. The rate of change of the total water volume, the sum of the thickness tendency over all cells, must be zero to round-off (10⁻³ m³/s against cell fluxes of order 10⁷ m³/s), both at the start and an hour later, while the tsunami crosses the basin. The second test checks that the scheme is well balanced. With no uplift the ocean is at rest over 3.6 km of bathymetric relief: h = −b exactly, so η = 0, the pressure-gradient term vanishes identically, and the water must stay still to round-off.

#esm-block("tests", (
  (
    assertions: (
      (
        expected: 0,
        time: 0,
        tolerance: (
          abs: 0.001,
        ),
        variable: "volume_rate",
      ),
      (
        expected: 0,
        time: 3600,
        tolerance: (
          abs: 0.001,
        ),
        variable: "volume_rate",
      ),
    ),
    description: "The total water volume does not change.",
    id: "volume_conservation",
    time_span: (
      end: 3600,
      start: 0,
    ),
  ),
  (
    assertions: (
      (
        expected: 0,
        reduce: "max",
        time: 1800,
        tolerance: (
          abs: 1.0e-9,
        ),
        variable: "u",
      ),
      (
        expected: 0,
        reduce: "min",
        time: 1800,
        tolerance: (
          abs: 1.0e-9,
        ),
        variable: "v",
      ),
      (
        expected: 0,
        reduce: "max",
        time: 1800,
        tolerance: (
          abs: 1.0e-9,
        ),
        variable: "eta",
      ),
    ),
    description: "With no uplift, an ocean at rest over uneven bathymetry stays at rest.",
    id: "lake_at_rest",
    parameter_overrides: (
      uplift: 0,
    ),
    time_span: (
      end: 1800,
      start: 0,
    ),
  ),
))
