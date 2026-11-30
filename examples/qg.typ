#import "@preview/esm:0.1.0": *
#show: esm-document.with(esm: "2.4.0", authors: (
  "EarthSciML contributors",
), license: "MIT", name: "barotropic_qg_beta_plane", references: (
  (
    citation: "Arakawa, A. (1966). Computational design for long-term numerical integration of the equations of fluid motion: Two-dimensional incompressible flow. Part I. Journal of Computational Physics 1(1), 119-143.",
    doi: "10.1016/0021-9991(66)90015-5",
  ),
  (
    citation: "Rhines, P. B. (1975). Waves and turbulence on a beta-plane. Journal of Fluid Mechanics 69(3), 417-443.",
    doi: "10.1017/S0022112075001504",
  ),
  (
    citation: "Vallis, G. K. (2017). Atmospheric and Oceanic Fluid Dynamics, 2nd ed. Cambridge University Press. Chapters 5 and 12.",
    doi: "10.1017/9781107588417",
  ),
), tags: (
  "demo:homepage",
  "atmospheric_dynamics",
  "quasi_geostrophic",
  "beta_plane",
  "turbulence",
  "geophysical_fluid_dynamics",
  "pde",
))

= Quasi-geostrophic turbulence on a beta-plane

#description[Weather-scale eddies stirring and merging on a beta-plane: single-layer quasi-geostrophic turbulence, with the streamfunction found by an exact Fourier inversion.]

== Physics

Away from the equator, large-scale flow in the atmosphere and ocean is close to geostrophic balance: the Coriolis force nearly cancels the pressure gradient. In that limit the flow is described by a single scalar, the quasi-geostrophic potential vorticity q, which is carried along by the flow it induces: ∂q/∂t + J(ψ, q) = 0, with q = ∇²ψ + (f₀²/N²) ∂²ψ/∂z² + βy. Here ψ is the streamfunction, J(a, b) = ∂a/∂x ∂b/∂y − ∂a/∂y ∂b/∂x is advection, and β = df/dy is the northward increase of the Coriolis parameter.

This example uses the simplest, single-layer (barotropic, depth-independent) form. The stretching term drops out and q = ζ + βy, where ζ = ∇²ψ is the relative vorticity. Since J(ψ, βy) = β ∂ψ/∂x, the equation that is integrated is ∂ζ/∂t = −J(ψ, ζ) − β ∂ψ/∂x + ν∇²ζ. The small viscosity ν removes the enstrophy that cascades to the grid scale.

The flow starts as random eddies about 1000 km across. In two-dimensional turbulence, like-signed vortices merge and energy moves to ever larger scales (the inverse cascade). At large enough scales β takes over: the eddies radiate Rossby waves, and the flow tends to organise into alternating east-west jets, as in Earth's mid-latitude storm tracks and on Jupiter and Saturn. Over the two months simulated, the eddies stir, merge and grow, and the vorticity is drawn out into long east-west filaments.

== Grid

The domain is doubly periodic, made of square cells 93.75 km on a side. There are NX by NY of them, so the domain's shape and extent follow the grid size. Two more index sets, kx and ky, number the Fourier wavenumbers used to invert for the streamfunction.

#esm-block("index_sets", (
  kx: (
    kind: "interval",
    size: "NX",
  ),
  ky: (
    kind: "interval",
    size: "NY",
  ),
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
    default: 64,
    description: "Number of grid cells along x.",
    type: "integer",
  ),
  NY: (
    default: 64,
    description: "Number of grid cells along y.",
    type: "integer",
  ),
))

The run covers 60 days with an explicit solver.

#esm-block("solver", (
  abstol: 1.0e-10,
  reltol: 0.0001,
  time_span: (
    end: 5184000,
    start: 0,
  ),
))

== Model

#model("BarotropicQG")

The only unknown is the vorticity. Its initial field is the sum of every Fourier mode of the domain whose wavelength lies between 850 and 1500 km, each with the same amplitude and a pseudo-random phase. The wavelength is measured in kilometres rather than in cells, so the eddies have the same size whatever the shape of the domain. That gives an initial rms vorticity of about 10⁻⁵ s⁻¹, a tenth of the Coriolis parameter.

#var($zeta$, description: "Relative vorticity.", shape: (
  "x",
  "y",
), units: "1/s")

#param($zeta_(upright("amp"))$, default: 1.5e-6, description: "Amplitude of each initial Fourier mode.", units: "1/s")

$ zeta(t_0) = zeta_(upright("amp")) lr([sum_(1 <= a <= 23 \ 1 <= b <= 23) cases(1 & "if " (((a - 12) dot 1000000)/(italic("NX") dot 93750))^2 + (((b - 12) dot 1000000)/(italic("NY") dot 93750))^2 >= 0.4444444444444444 and (((a - 12) dot 1000000)/(italic("NX") dot 93750))^2 + (((b - 12) dot 1000000)/(italic("NY") dot 93750))^2 <= 1.3840830449826989, 0 & "otherwise") cos(6.283185307179586 (((a - 12) (i - 1))/italic("NX") + ((b - 12) (j - 1))/italic("NY")) + 6.283185307179586 (sin((12.9898 a + 78.233 b) + 3) dot 43758.5453 - floor(sin((12.9898 a + 78.233 b) + 3) dot 43758.5453)))])_(i in x, j in y) $

== Inverting for the streamfunction

Finding ψ from ζ = ∇²ψ is a global, elliptic problem: the streamfunction at one point depends on the vorticity everywhere. On a doubly periodic domain it can be solved exactly in Fourier space, written here as ordinary sums. The Fourier basis functions along x and y are tabulated once.

#var($italic("cos_x")$, description: "Fourier cosine basis along x.", shape: (
  "x",
  "kx",
), units: "1")

#var($italic("sin_x")$, description: "Fourier sine basis along x.", shape: (
  "x",
  "kx",
), units: "1")

#var($italic("cos_y")$, description: "Fourier cosine basis along y.", shape: (
  "y",
  "ky",
), units: "1")

#var($italic("sin_y")$, description: "Fourier sine basis along y.", shape: (
  "y",
  "ky",
), units: "1")

$ italic("cos_x")_(i, m) = cos(((6.283185307179586 (i - 1)) (m - 1))/italic("NX")), i in x, m in upright("kx") $

$ italic("sin_x")_(i, m) = sin(((6.283185307179586 (i - 1)) (m - 1))/italic("NX")), i in x, m in upright("kx") $

$ italic("cos_y")_(j, n) = cos(((6.283185307179586 (j - 1)) (n - 1))/italic("NY")), j in y, n in upright("ky") $

$ italic("sin_y")_(j, n) = sin(((6.283185307179586 (j - 1)) (n - 1))/italic("NY")), j in y, n in upright("ky") $

Each Fourier mode (m, n) is an eigenvector of the five-point discrete Laplacian, with eigenvalue −K2. Using the eigenvalue of the discrete operator, rather than the continuous wavenumber squared, makes the inversion exact for the same finite differences the rest of the model uses.

#var($upright("K")_2$, description: "Minus the Laplacian eigenvalue of mode (m, n).", shape: (
  "kx",
  "ky",
), units: "1/m^2")

$ upright("K")_2 = lr([sum (((2 sin((3.141592653589793 (m - 1))/italic("NX")))/italic("dx"))^2 + ((2 sin((3.141592653589793 (n - 1))/italic("NY")))/italic("dy"))^2)])_(m in upright("kx"), n in upright("ky")) $

The vorticity is transformed along x and then along y.

#var($zeta_(upright("c"))$, description: "Cosine part of the x-transform of ζ.", shape: (
  "y",
  "kx",
), units: "1/s")

#var($zeta_(upright("s"))$, description: "Sine part of the x-transform of ζ.", shape: (
  "y",
  "kx",
), units: "1/s")

#var($zeta_(upright("hat_re"))$, description: "Real part of the Fourier transform of ζ.", shape: (
  "kx",
  "ky",
), units: "1/s")

#var($zeta_(upright("hat_im"))$, description: "Imaginary part of the Fourier transform of ζ.", shape: (
  "kx",
  "ky",
), units: "1/s")

$ zeta_(upright("c")) = lr([sum_(i in x) italic("cos_x")_(i, m) zeta_(i, j)])_(j in y, m in upright("kx")) $

$ zeta_(upright("s")) = lr([sum_(i in x) italic("sin_x")_(i, m) zeta_(i, j)])_(j in y, m in upright("kx")) $

$ zeta_(upright("hat_re")) = lr([sum_(j in y) (zeta_(upright("c"))[j, m] italic("cos_y")_(j, n) - zeta_(upright("s"))[j, m] italic("sin_y")_(j, n))])_(m in upright("kx"), n in upright("ky")) $

$ zeta_(upright("hat_im")) = lr([sum_(j in y) - (zeta_(upright("s"))[j, m] italic("cos_y")_(j, n) + zeta_(upright("c"))[j, m] italic("sin_y")_(j, n))])_(m in upright("kx"), n in upright("ky")) $

Each coefficient is divided by −K2. The domain-mean mode, which has no streamfunction, is set to zero.

#var($psi_(upright("hat_re"))$, description: "Real part of the Fourier transform of ψ.", shape: (
  "kx",
  "ky",
), units: "m^2/s")

#var($psi_(upright("hat_im"))$, description: "Imaginary part of the Fourier transform of ψ.", shape: (
  "kx",
  "ky",
), units: "m^2/s")

$ psi_(upright("hat_re")) = lr([sum cases(0 & "if " m = 1 and n = 1, (-zeta_(upright("hat_re"))[m, n])/upright("K")_2[m, n] & "otherwise")])_(m in upright("kx"), n in upright("ky")) $

$ psi_(upright("hat_im")) = lr([sum cases(0 & "if " m = 1 and n = 1, (-zeta_(upright("hat_im"))[m, n])/upright("K")_2[m, n] & "otherwise")])_(m in upright("kx"), n in upright("ky")) $

Transforming back, first along y and then along x, gives the streamfunction.

#var($psi_(upright("c"))$, description: "Cosine part of ψ after the inverse y-transform.", shape: (
  "y",
  "kx",
), units: "m^2/s")

#var($psi_(upright("s"))$, description: "Sine part of ψ after the inverse y-transform.", shape: (
  "y",
  "kx",
), units: "m^2/s")

#var($psi$, description: "Geostrophic streamfunction.", shape: (
  "x",
  "y",
), units: "m^2/s")

$ psi_(upright("c")) = lr([sum_(n in upright("ky")) (psi_(upright("hat_re"))[m, n] italic("cos_y")_(j, n) - psi_(upright("hat_im"))[m, n] italic("sin_y")_(j, n))])_(j in y, m in upright("kx")) $

$ psi_(upright("s")) = lr([sum_(n in upright("ky")) (psi_(upright("hat_re"))[m, n] italic("sin_y")_(j, n) + psi_(upright("hat_im"))[m, n] italic("cos_y")_(j, n))])_(j in y, m in upright("kx")) $

$ psi_(i, j) = sum_(m in upright("kx")) (psi_(upright("c"))[j, m] italic("cos_x")_(i, m) - psi_(upright("s"))[j, m] italic("sin_x")_(i, m))/(italic("NX") italic("NY")), i in x, j in y $

== Vorticity equation

With ψ known, the vorticity is advected by the Jacobian, forced by the β term and damped by viscosity.

#param($beta$, default: 1.6e-11, description: "Northward gradient of the Coriolis parameter.", units: "1/(m*s)")

#param($nu$, default: 5000, description: "Viscosity.", units: "m^2/s")

$ (dif zeta)/(dif t) = (-esm.node("jacobian", #(:), psi, zeta) - beta (partial psi)/(partial x)) + nu ((partial)/(partial x) ((partial zeta)/(partial x)) + (partial)/(partial y) ((partial zeta)/(partial y))) $

As a check on the inversion, the model also computes the residual ∇²ψ − ζ, which should be zero to round-off.

#var($italic("inversion_residual")$, description: "∇²ψ − ζ.", shape: (
  "x",
  "y",
), units: "1/s")

$ italic("inversion_residual") = (partial)/(partial x) ((partial psi)/(partial x)) + (partial)/(partial y) ((partial psi)/(partial y)) - zeta $

== Discretization

#var($italic("dx")$, description: "Cell width.", units: "m")

#var($italic("dy")$, description: "Cell height.", units: "m")

$ italic("dx") = 93750 thin upright("m") $

$ italic("dy") = 93750 thin upright("m") $

The β term and the viscous term use second-order centred differences that wrap around in both directions.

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

Advection is where a careless scheme fails. Plain centred differences of ψ and ζ let enstrophy pile up at the grid scale until the vorticity field turns to noise. The Arakawa (1966) Jacobian averages the three second-order forms of J that can be built on the 3 × 3 stencil. That average conserves the domain integrals of vorticity, energy and enstrophy exactly in space, just as the continuous equations do, so the turbulence stays clean.

#template(description: "Arakawa (1966) Jacobian J(a, b) on the doubly periodic grid.")[$ op("jacobian")(a, b)_(i, j) := ((((a_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), j) - a_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), j)) (b_(i, cases(1 & "if " j = italic("NY"), j + 1 & "otherwise")) - b_(i, cases(italic("NY") & "if " j = 1, j - 1 & "otherwise"))) - (a_(i, cases(1 & "if " j = italic("NY"), j + 1 & "otherwise")) - a_(i, cases(italic("NY") & "if " j = 1, j - 1 & "otherwise"))) (b_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), j) - b_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), j))) + ((a_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), j) (b_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), cases(1 & "if " j = italic("NY"), j + 1 & "otherwise")) - b_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), cases(italic("NY") & "if " j = 1, j - 1 & "otherwise"))) - a_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), j) (b_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), cases(1 & "if " j = italic("NY"), j + 1 & "otherwise")) - b_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), cases(italic("NY") & "if " j = 1, j - 1 & "otherwise"))) - a_(i, cases(1 & "if " j = italic("NY"), j + 1 & "otherwise")) (b_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), cases(1 & "if " j = italic("NY"), j + 1 & "otherwise")) - b_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), cases(1 & "if " j = italic("NY"), j + 1 & "otherwise")))) + a_(i, cases(italic("NY") & "if " j = 1, j - 1 & "otherwise")) (b_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), cases(italic("NY") & "if " j = 1, j - 1 & "otherwise")) - b_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), cases(italic("NY") & "if " j = 1, j - 1 & "otherwise"))))) + ((b_(i, cases(1 & "if " j = italic("NY"), j + 1 & "otherwise")) (a_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), cases(1 & "if " j = italic("NY"), j + 1 & "otherwise")) - a_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), cases(1 & "if " j = italic("NY"), j + 1 & "otherwise"))) - b_(i, cases(italic("NY") & "if " j = 1, j - 1 & "otherwise")) (a_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), cases(italic("NY") & "if " j = 1, j - 1 & "otherwise")) - a_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), cases(italic("NY") & "if " j = 1, j - 1 & "otherwise"))) - b_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), j) (a_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), cases(1 & "if " j = italic("NY"), j + 1 & "otherwise")) - a_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), cases(italic("NY") & "if " j = 1, j - 1 & "otherwise")))) + b_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), j) (a_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), cases(1 & "if " j = italic("NY"), j + 1 & "otherwise")) - a_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), cases(italic("NY") & "if " j = 1, j - 1 & "otherwise")))))/((12 italic("dx")) italic("dy")), i in x, j in y $]

== Test

At t = 0 the inversion residual ∇²ψ − ζ must be zero to 10⁻¹⁵ s⁻¹ everywhere. That holds because the initial vorticity has zero mean and the inversion uses the discrete Laplacian's own eigenvalues. After one day of turbulent evolution the domain-mean vorticity must still be zero, since the Arakawa Jacobian and the periodic centred differences conserve it exactly.

#esm-block("tests", (
  (
    assertions: (
      (
        expected: 0,
        reduce: "max",
        time: 0,
        tolerance: (
          abs: 1.0e-15,
        ),
        variable: "inversion_residual",
      ),
      (
        expected: 0,
        reduce: "min",
        time: 0,
        tolerance: (
          abs: 1.0e-15,
        ),
        variable: "inversion_residual",
      ),
      (
        expected: 0,
        reduce: "mean",
        time: 86400,
        tolerance: (
          abs: 1.0e-15,
        ),
        variable: "zeta",
      ),
    ),
    description: "The Fourier inversion is exact and the mean vorticity is conserved.",
    id: "inversion_and_mean_vorticity",
    time_span: (
      end: 86400,
      start: 0,
    ),
  ),
))
