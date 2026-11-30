#import "@preview/esm:0.1.0": *
#show: esm-document.with(esm: "2.4.0", authors: (
  "EarthSciML contributors",
), license: "MIT", name: "elastic_waves_psv", references: (
  (
    citation: "Virieux, J. (1986). P-SV wave propagation in heterogeneous media: Velocity-stress finite-difference method. Geophysics 51(4), 889-901.",
    doi: "10.1190/1.1442147",
  ),
  (
    citation: "Aki, K., & Richards, P. G. (2002). Quantitative Seismology, 2nd ed. University Science Books. Chapter 4.",
  ),
), tags: (
  "demo:homepage",
  "seismology",
  "elastic_waves",
  "earthquake",
  "pde",
))

= Seismic waves from an earthquake

#description[Seismic P and S waves radiating from an earthquake: the elastic wave equation as a velocity-stress system in two dimensions.]

== Physics

When a fault slips, the sudden change of stress sends waves through the surrounding rock. A solid carries two kinds of waves. In compressional (P) waves the rock is squeezed and stretched along the direction of travel. In the slower shear (S) waves it is sheared sideways. Both follow from Newton's second law for the displacement u of a linear elastic solid, ρ ∂²u/∂t² = (λ + 2μ) ∇(∇·u) − μ ∇×∇×u, where ρ is the density and λ and μ are the Lamé parameters.

In two dimensions, with motion in the x-z plane (the P-SV system), it is convenient to write this as a first-order system for the particle velocity v and the stress σ. Newton's law reads ρ ∂v/∂t = ∇·σ. Hooke's law, differentiated in time, reads ∂σ/∂t = λ (∇·v) I + μ (∇v + ∇vᵀ). The P wave travels at √((λ + 2μ)/ρ) and the S wave at √(μ/ρ), here 6 and 3.5 km/s, typical of the crust.

The earthquake is represented by a sudden release of shear stress over a patch a few kilometres across, the stress-glut equivalent of slip on a fault. It radiates a fast, faint P wavefront and, behind it, a stronger S wavefront. Each has a four-lobed radiation pattern, and the two patterns are rotated 45° from each other. Seismologists use this pattern of first motions to infer the orientation of the fault.

== Grid

The domain is a grid of square cells, each 625 m on a side. There are NX by NY of them, so the domain's shape and extent follow the grid size. The second coordinate is depth.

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

The run covers 7 seconds, long enough for the S wave to reach the edges, with an explicit solver.

#esm-block("solver", (
  abstol: 1.0e-6,
  reltol: 0.0001,
  time_span: (
    end: 7,
    start: 0,
  ),
))

== Model

#model("ElasticWaves")

The five unknowns are the two velocity components and the three independent stress components, all measured as departures from the background state. The rock is a Poisson solid (λ = μ).

#var($italic("vx")$, default: 0, description: "Horizontal particle velocity.", shape: (
  "x",
  "y",
), units: "m/s")

#var($italic("vz")$, default: 0, description: "Vertical particle velocity.", shape: (
  "x",
  "y",
), units: "m/s")

#var($italic("sxx")$, default: 0, description: "Normal stress σxx.", shape: (
  "x",
  "y",
), units: "Pa")

#var($italic("szz")$, default: 0, description: "Normal stress σzz.", shape: (
  "x",
  "y",
), units: "Pa")

#var($italic("sxz")$, description: "Shear stress σxz.", shape: (
  "x",
  "y",
), units: "Pa")

#param($rho$, default: 2700, description: "Rock density.", units: "kg/m^3")

#param($lambda$, default: 32400000000, description: "First Lamé parameter.", units: "Pa")

#param($mu$, default: 32400000000, description: "Shear modulus.", units: "Pa")

At the start, the only non-zero field is a Gaussian patch of shear stress, 3 km in radius, at the centre of the domain.

#param($italic("stress_drop")$, default: 3000000, description: "Peak shear-stress change of the source.", units: "Pa")

#param($italic("source_radius")$, default: 3000, description: "Radius of the source patch.", units: "m")

$ italic("sxz")(t_0) = lr([sum italic("stress_drop") exp(-(((i - 0.5) dot 625 - 0.5 (italic("NX") dot 625))^2 + ((j - 0.5) dot 625 - 0.5 (italic("NY") dot 625))^2)/italic("source_radius")^2)])_(i in x, j in y) $

== Absorbing sponge

The derivatives below wrap around periodically, which would send waves leaving one side back in through the other. To make the domain behave like a window into an unbounded solid, every field is damped at a rate γ. γ is zero in the interior and rises quadratically over the outer 12 km, so the waves are absorbed before they reach the edges, without strong reflections.

#param($gamma_(upright("max"))$, default: 3, description: "Sponge damping rate at the edges.", units: "1/s")

#var($gamma$, description: "Sponge damping rate.", shape: (
  "x",
  "y",
), units: "1/s")

$ gamma_(i, j) = gamma_(upright("max")) max(max(0, max(12000 - (i - 0.5) dot 625, (i - 0.5) dot 625 - (italic("NX") dot 625 - 12000)))/12000, max(0, max(12000 - (j - 0.5) dot 625, (j - 0.5) dot 625 - (italic("NY") dot 625 - 12000)))/12000)^2, i in x, j in y $

== Equations of motion

Newton's law gives the two velocity components, and Hooke's law gives the three stress components.

$ (dif italic("vx"))/(dif t) = ((partial italic("sxx"))/(partial x) + (partial italic("sxz"))/(partial y))/rho - gamma italic("vx") $

$ (dif italic("vz"))/(dif t) = ((partial italic("sxz"))/(partial x) + (partial italic("szz"))/(partial y))/rho - gamma italic("vz") $

$ (dif italic("sxx"))/(dif t) = (lambda + 2 mu) (partial italic("vx"))/(partial x) + lambda (partial italic("vz"))/(partial y) - gamma italic("sxx") $

$ (dif italic("szz"))/(dif t) = lambda (partial italic("vx"))/(partial x) + (lambda + 2 mu) (partial italic("vz"))/(partial y) - gamma italic("szz") $

$ (dif italic("sxz"))/(dif t) = mu ((partial italic("vx"))/(partial y) + (partial italic("vz"))/(partial x)) - gamma italic("sxz") $

Three derived quantities are kept for display and testing: the ground-motion speed, the wave energy density, and its sum over the domain. The energy density is the kinetic energy plus the strain energy, the latter written in terms of the stress.

#var($italic("speed")$, description: "Ground-motion speed.", shape: (
  "x",
  "y",
), units: "m/s")

#var($italic("energy")$, description: "Wave energy density.", shape: (
  "x",
  "y",
), units: "J/m^3")

#var($italic("total_energy")$, description: "Total wave energy per unit length.", units: "J/m")

$ italic("speed") = sqrt(italic("vx") italic("vx") + italic("vz") italic("vz")) $

$ italic("energy") = ((rho (italic("vx") italic("vx") + italic("vz") italic("vz")))/2 + ((lambda + 2 mu) (italic("sxx") italic("sxx") + italic("szz") italic("szz")) - ((2 lambda) italic("sxx")) italic("szz"))/((8 mu) (lambda + mu))) + (italic("sxz") italic("sxz"))/(2 mu) $

$ italic("total_energy") = sum_(i in x \ j in y) (italic("energy")_(i, j) italic("dx")) italic("dy") $

== Discretization

#var($italic("dx")$, description: "Cell width.", units: "m")

#var($italic("dy")$, description: "Cell height (depth direction).", units: "m")

$ italic("dx") = 625 thin upright("m") $

$ italic("dy") = 625 thin upright("m") $

All derivatives are second-order centred differences, periodic in both directions. Centred differences are skew-symmetric, so without the sponge the semi-discrete system neither gains nor loses energy, just like the continuous one. The source patch is several cells wide, which keeps the dispersion of the shortest waves small.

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

#rule("central_D1y_periodic", $(partial f)/(partial y)$, $lr([sum (f_(i, cases(1 & "if " j = italic("NY"), j + 1 & "otherwise")) - f_(i, cases(italic("NY") & "if " j = 1, j - 1 & "otherwise")))/(2 italic("dy"))])_(i in x, j in y)$, description: "Centred first difference in z, periodic.", params: (
  "f",
), where: (
  f: (
    shape: (
      "x",
      "y",
    ),
  ),
))

== Test

With the sponge switched off, the total wave energy must stay at its initial value, the strain energy of the source, π σ₀² R²/(4μ) ≈ 1.9635 × 10⁹ J per metre out of the plane. The test checks it at the start to 10⁻⁹ and after 3 seconds of propagation to 10⁻³. Only the time integrator's error can change it.

#esm-block("tests", (
  (
    assertions: (
      (
        expected: 1.9634954084936206e9,
        time: 0,
        tolerance: (
          rel: 1.0e-9,
        ),
        variable: "total_energy",
      ),
      (
        expected: 1.9634954084936206e9,
        time: 3,
        tolerance: (
          rel: 0.001,
        ),
        variable: "total_energy",
      ),
    ),
    description: "With the sponge off, the total wave energy is conserved.",
    id: "energy_conservation",
    parameter_overrides: (
      gamma_max: 0,
    ),
    time_span: (
      end: 3,
      start: 0,
    ),
  ),
))
