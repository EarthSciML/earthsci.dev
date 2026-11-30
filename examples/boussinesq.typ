#import "@preview/esm:0.1.0": *
#show: esm-document.with(esm: "2.4.0", authors: (
  "EarthSciML contributors",
), license: "MIT", name: "boussinesq_convection", references: (
  (
    citation: "Chandrasekhar, S. (1961). Hydrodynamic and Hydromagnetic Stability. Oxford University Press. Chapter II.",
  ),
  (
    citation: "Schubert, G., Turcotte, D. L., & Olson, P. (2001). Mantle Convection in the Earth and Planets. Cambridge University Press.",
    doi: "10.1017/CBO9780511612879",
  ),
  (
    citation: "Arakawa, A. (1966). Computational design for long-term numerical integration of the equations of fluid motion: Two-dimensional incompressible flow. Part I. Journal of Computational Physics 1(1), 119-143.",
    doi: "10.1016/0021-9991(66)90015-5",
  ),
), tags: (
  "demo:homepage",
  "geodynamics",
  "mantle_convection",
  "rayleigh_benard",
  "boussinesq",
  "pde",
))

= Rayleigh-Bénard convection

#description[Hot plumes and cold sheets in a layer heated from below: Rayleigh-Bénard convection in the Boussinesq approximation, the basic model of mantle convection.]

== Physics

Earth's mantle is solid rock, yet over millions of years it flows. It is heated from below by the core and from within by radioactive decay, and cooled from above, so it convects: hot, buoyant material rises in plumes, and cold, dense material sinks in sheets at subduction zones. The simplest model of this is a fluid layer heated from below and cooled from above, Rayleigh-Bénard convection.

In the Boussinesq approximation, density differences matter only through buoyancy. The flow is incompressible, ∇·u = 0, momentum obeys Du/Dt = −∇p + ν∇²u + αgT ẑ, and temperature is carried and diffused, DT/Dt = κ∇²T. Lengths are measured in layer depths, time in thermal-diffusion times (depth²/κ) and temperature in units of the bottom-to-top difference. Two numbers are then left: the Rayleigh number Ra, the strength of buoyancy against viscous and thermal diffusion, and the Prandtl number Pr = ν/κ.

In two dimensions, an incompressible velocity can be written with a streamfunction ψ, (u, w) = (−∂ψ/∂z, ∂ψ/∂x). Taking the curl of the momentum equation removes the pressure and leaves an equation for the vorticity ζ = ∇²ψ. Writing the temperature as the linear conductive profile 1 − z plus a departure θ gives the pair ∂ζ/∂t = −J(ψ, ζ) + Pr ∇²ζ + Ra Pr ∂θ/∂x and ∂θ/∂t = −J(ψ, θ) + ∇²θ + ∂ψ/∂x. Here J(a, b) = ∂a/∂x ∂b/∂z − ∂a/∂z ∂b/∂x is advection, and the last term of the θ equation is the vertical advection of the conductive profile.

Above Ra ≈ 660 (for free-slip walls), the conductive state is unstable. At Ra = 3 × 10⁵, small random temperature noise grows into rising hot plumes and sinking cold sheets, which merge and reorganise into convection cells. Pr = 1 keeps the computation cheap. Mantle rock has Pr ≈ 10²³, which makes inertia negligible but leaves a similar pattern of plumes.

== Grid

The layer is always one depth deep and periodic in x. Its width is NX/NY layer depths. The cells are squares of side 1/NY, so the depth, which sets the Rayleigh number, does not change with the shape of the grid. The index sets kx and ky number the Fourier modes in x and the sine modes in z used for the streamfunction.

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
    default: 32,
    description: "Number of grid cells along y.",
    type: "integer",
  ),
))

The run covers 0.06 thermal-diffusion times with an explicit solver, from the onset of the instability to organised convection.

#esm-block("solver", (
  abstol: 1.0e-7,
  reltol: 0.0001,
  time_span: (
    end: 0.06,
    start: 0,
  ),
))

== Model

#model("BoussinesqConvection")

The unknowns are the vorticity and the temperature departure. The fluid starts at rest, with the conductive temperature profile plus a little pseudo-random noise. The noise is shaped by sin(πz) so that it vanishes on both walls.

#var($zeta$, description: "Vorticity.", shape: (
  "x",
  "y",
), units: "1")

#var($theta$, description: "Temperature departure from the conductive profile.", shape: (
  "x",
  "y",
), units: "1")

#param($italic("Ra")$, default: 300000, description: "Rayleigh number.", units: "1")

#param($italic("Pr")$, default: 1, description: "Prandtl number.", units: "1")

#param($italic("noise")$, default: 0.05, description: "Amplitude of the initial temperature noise.", units: "1")

$ theta(t_0) = lr([sum (italic("noise") (sin((12.9898 i + 78.233 j) + 1) dot 43758.5453 - floor(sin((12.9898 i + 78.233 j) + 1) dot 43758.5453) - 0.5)) sin(3.141592653589793 ((j - 0.5) dot 1/italic("NY")))])_(i in x, j in y) $

$ zeta(t_0) = lr([sum 0 i])_(i in x, j in y) $

== Boundary conditions

The bottom wall (z = 0) and the top wall (z = 1) are isothermal, so θ = 0 there. They are also impermeable and free-slip, which means ψ = 0 and ζ = 0. All three fields therefore vanish on both walls, and a single kind of boundary treatment serves them all.

== Inverting for the streamfunction

The streamfunction is found from ζ = ∇²ψ in spectral space. The basis is Fourier modes along the periodic x direction and sine modes along z. The sine modes vanish on both walls, as ψ must, and they are exactly the eigenvectors of the centred second difference with zero-wall mirror ghosts.

#var($italic("cos_x")$, description: "Fourier cosine basis along x.", shape: (
  "x",
  "kx",
), units: "1")

#var($italic("sin_x")$, description: "Fourier sine basis along x.", shape: (
  "x",
  "kx",
), units: "1")

#var($italic("sin_y")$, description: "Sine basis along z, vanishing on both walls.", shape: (
  "y",
  "ky",
), units: "1")

#var($italic("sin_y_inv")$, description: "Normalised sine basis for the inverse transform.", shape: (
  "y",
  "ky",
), units: "1")

$ italic("cos_x")_(i, m) = cos(((6.283185307179586 (i - 1)) (m - 1))/italic("NX")), i in x, m in upright("kx") $

$ italic("sin_x")_(i, m) = sin(((6.283185307179586 (i - 1)) (m - 1))/italic("NX")), i in x, m in upright("kx") $

$ italic("sin_y")_(j, n) = sin(((3.141592653589793 n) (j - 0.5))/italic("NY")), j in y, n in upright("ky") $

$ italic("sin_y_inv")_(j, n) = cases(1 & "if " n = italic("NY"), 2 & "otherwise")/italic("NY") italic("sin_y")_(j, n), j in y, n in upright("ky") $

The eigenvalue −K2 of the five-point Laplacian for each mode is known in closed form, so dividing by it inverts the discrete Laplacian exactly.

#var($upright("K")_2$, description: "Minus the Laplacian eigenvalue of mode (m, n).", shape: (
  "kx",
  "ky",
), units: "1")

$ upright("K")_2 = lr([sum (((2 sin((3.141592653589793 (m - 1))/italic("NX")))/italic("dx"))^2 + ((2 sin((3.141592653589793 n)/(2 italic("NY"))))/italic("dy"))^2)])_(m in upright("kx"), n in upright("ky")) $

The vorticity is transformed along x, then by the sine transform along z, divided by −K2, and transformed back.

#var($zeta_(upright("c"))$, description: "Cosine part of the x-transform of ζ.", shape: (
  "y",
  "kx",
), units: "1")

#var($zeta_(upright("s"))$, description: "Sine part of the x-transform of ζ.", shape: (
  "y",
  "kx",
), units: "1")

#var($zeta_(upright("hat_re"))$, description: "Real part of the transformed vorticity.", shape: (
  "kx",
  "ky",
), units: "1")

#var($zeta_(upright("hat_im"))$, description: "Imaginary part of the transformed vorticity.", shape: (
  "kx",
  "ky",
), units: "1")

#var($psi_(upright("hat_re"))$, description: "Real part of the transformed streamfunction.", shape: (
  "kx",
  "ky",
), units: "1")

#var($psi_(upright("hat_im"))$, description: "Imaginary part of the transformed streamfunction.", shape: (
  "kx",
  "ky",
), units: "1")

#var($psi_(upright("c"))$, description: "Cosine part of ψ after the inverse sine transform.", shape: (
  "y",
  "kx",
), units: "1")

#var($psi_(upright("s"))$, description: "Sine part of ψ after the inverse sine transform.", shape: (
  "y",
  "kx",
), units: "1")

#var($psi$, description: "Streamfunction.", shape: (
  "x",
  "y",
), units: "1")

$ zeta_(upright("c")) = lr([sum_(i in x) italic("cos_x")_(i, m) zeta_(i, j)])_(j in y, m in upright("kx")) $

$ zeta_(upright("s")) = lr([sum_(i in x) italic("sin_x")_(i, m) zeta_(i, j)])_(j in y, m in upright("kx")) $

$ zeta_(upright("hat_re")) = lr([sum_(j in y) zeta_(upright("c"))[j, m] italic("sin_y")_(j, n)])_(m in upright("kx"), n in upright("ky")) $

$ zeta_(upright("hat_im")) = lr([sum_(j in y) (-zeta_(upright("s"))[j, m]) italic("sin_y")_(j, n)])_(m in upright("kx"), n in upright("ky")) $

$ psi_(upright("hat_re")) = (-zeta_(upright("hat_re")))/upright("K")_2 $

$ psi_(upright("hat_im")) = (-zeta_(upright("hat_im")))/upright("K")_2 $

$ psi_(upright("c")) = lr([sum_(n in upright("ky")) psi_(upright("hat_re"))[m, n] italic("sin_y_inv")_(j, n)])_(j in y, m in upright("kx")) $

$ psi_(upright("s")) = lr([sum_(n in upright("ky")) psi_(upright("hat_im"))[m, n] italic("sin_y_inv")_(j, n)])_(j in y, m in upright("kx")) $

$ psi_(i, j) = sum_(m in upright("kx")) (psi_(upright("c"))[j, m] italic("cos_x")_(i, m) - psi_(upright("s"))[j, m] italic("sin_x")_(i, m))/italic("NX"), i in x, j in y $

== Evolution equations

Vorticity is advected, diffused, and generated by horizontal temperature gradients, the buoyancy torque that turns hot rising fluid and cold sinking fluid into overturning cells. The temperature departure is advected and diffused, and fed by the flow carrying the conductive profile up and down.

$ (dif zeta)/(dif t) = (-esm.node("jacobian", #(:), psi, zeta) + italic("Pr") ((partial)/(partial x) ((partial zeta)/(partial x)) + (partial)/(partial y) ((partial zeta)/(partial y)))) + (italic("Ra") italic("Pr")) (partial theta)/(partial x) $

$ (dif theta)/(dif t) = (-esm.node("jacobian", #(:), psi, theta) + ((partial)/(partial x) ((partial theta)/(partial x)) + (partial)/(partial y) ((partial theta)/(partial y)))) + (partial psi)/(partial x) $

For display, the full temperature is reconstructed, and the inversion residual is kept as a check.

#var($T$, description: "Temperature.", shape: (
  "x",
  "y",
), units: "1")

#var($italic("inversion_residual")$, description: "∇²ψ − ζ.", shape: (
  "x",
  "y",
), units: "1")

$ T_(i, j) = (1 - (j - 0.5) dot 1/italic("NY")) + theta_(i, j), i in x, j in y $

$ italic("inversion_residual") = (partial)/(partial x) ((partial psi)/(partial x)) + (partial)/(partial y) ((partial psi)/(partial y)) - zeta $

== Discretization

The cells are squares of side 1/NY layer depths.

#var($italic("dx")$, description: "Cell width.", units: "1")

#var($italic("dy")$, description: "Cell height.", units: "1")

$ italic("dx") = 1/italic("NY") $

$ italic("dy") = 1/italic("NY") $

Derivatives use second-order centred differences: periodic in x, and in z with the neighbour beyond a wall taken as the mirror ghost −f. That ghost puts the zero wall value half a cell outside the edge cells, which is the boundary condition all three fields share.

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

#rule("central_D2y_zero_wall", $(partial)/(partial y) ((partial f)/(partial y))$, $lr([sum ((cases(f_(i, min(j + 1, italic("NY"))) & "if " j < italic("NY"), -f_(i, j) & "otherwise") - 2 f_(i, j)) + cases(f_(i, max(j - 1, 1)) & "if " j > 1, -f_(i, j) & "otherwise"))/(italic("dy") italic("dy"))])_(i in x, j in y)$, description: "Centred second difference in z; zero wall values via mirror ghosts.", params: (
  "f",
), priority: 10, where: (
  f: (
    shape: (
      "x",
      "y",
    ),
  ),
))

Advection uses the Arakawa (1966) Jacobian with the same mirror ghosts at the walls. It conserves energy and enstrophy in space, which keeps the thin plumes free of grid-scale noise.

#template(description: "Arakawa (1966) Jacobian, periodic in x, zero mirror ghosts at the walls.")[$ op("jacobian")(a, b)_(i, j) := ((((a_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), j) - a_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), j)) (cases(b_(i, min(j + 1, italic("NY"))) & "if " j + 1 <= italic("NY"), -b_(i, j) & "otherwise") - cases(b_(i, max(j + -1, 1)) & "if " j + -1 >= 1, -b_(i, j) & "otherwise")) - (cases(a_(i, min(j + 1, italic("NY"))) & "if " j + 1 <= italic("NY"), -a_(i, j) & "otherwise") - cases(a_(i, max(j + -1, 1)) & "if " j + -1 >= 1, -a_(i, j) & "otherwise")) (b_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), j) - b_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), j))) + ((a_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), j) (cases(b_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), min(j + 1, italic("NY"))) & "if " j + 1 <= italic("NY"), -b_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), j) & "otherwise") - cases(b_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), max(j + -1, 1)) & "if " j + -1 >= 1, -b_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), j) & "otherwise")) - a_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), j) (cases(b_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), min(j + 1, italic("NY"))) & "if " j + 1 <= italic("NY"), -b_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), j) & "otherwise") - cases(b_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), max(j + -1, 1)) & "if " j + -1 >= 1, -b_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), j) & "otherwise")) - cases(a_(i, min(j + 1, italic("NY"))) & "if " j + 1 <= italic("NY"), -a_(i, j) & "otherwise") (cases(b_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), min(j + 1, italic("NY"))) & "if " j + 1 <= italic("NY"), -b_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), j) & "otherwise") - cases(b_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), min(j + 1, italic("NY"))) & "if " j + 1 <= italic("NY"), -b_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), j) & "otherwise"))) + cases(a_(i, max(j + -1, 1)) & "if " j + -1 >= 1, -a_(i, j) & "otherwise") (cases(b_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), max(j + -1, 1)) & "if " j + -1 >= 1, -b_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), j) & "otherwise") - cases(b_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), max(j + -1, 1)) & "if " j + -1 >= 1, -b_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), j) & "otherwise")))) + ((cases(b_(i, min(j + 1, italic("NY"))) & "if " j + 1 <= italic("NY"), -b_(i, j) & "otherwise") (cases(a_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), min(j + 1, italic("NY"))) & "if " j + 1 <= italic("NY"), -a_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), j) & "otherwise") - cases(a_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), min(j + 1, italic("NY"))) & "if " j + 1 <= italic("NY"), -a_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), j) & "otherwise")) - cases(b_(i, max(j + -1, 1)) & "if " j + -1 >= 1, -b_(i, j) & "otherwise") (cases(a_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), max(j + -1, 1)) & "if " j + -1 >= 1, -a_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), j) & "otherwise") - cases(a_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), max(j + -1, 1)) & "if " j + -1 >= 1, -a_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), j) & "otherwise")) - b_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), j) (cases(a_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), min(j + 1, italic("NY"))) & "if " j + 1 <= italic("NY"), -a_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), j) & "otherwise") - cases(a_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), max(j + -1, 1)) & "if " j + -1 >= 1, -a_(cases(1 & "if " i = italic("NX"), i + 1 & "otherwise"), j) & "otherwise"))) + b_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), j) (cases(a_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), min(j + 1, italic("NY"))) & "if " j + 1 <= italic("NY"), -a_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), j) & "otherwise") - cases(a_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), max(j + -1, 1)) & "if " j + -1 >= 1, -a_(cases(italic("NX") & "if " i = 1, i - 1 & "otherwise"), j) & "otherwise"))))/((12 italic("dx")) italic("dy")), i in x, j in y $]

== Tests

The first test removes the noise. The fluid must then stay in the conductive state: θ, ζ and ψ remain exactly zero, so the mean temperature stays at 1/2. The second test lets the plumes start to grow and checks that the residual ∇²ψ − ζ is still zero to round-off, showing that the spectral inversion matches the finite-difference Laplacian exactly.

#esm-block("tests", (
  (
    assertions: (
      (
        expected: 0.5,
        reduce: "mean",
        time: 0.01,
        tolerance: (
          abs: 1.0e-12,
        ),
        variable: "T",
      ),
      (
        expected: 0,
        reduce: "max",
        time: 0.01,
        tolerance: (
          abs: 1.0e-12,
        ),
        variable: "psi",
      ),
      (
        expected: 0,
        reduce: "max",
        time: 0.01,
        tolerance: (
          abs: 1.0e-9,
        ),
        variable: "inversion_residual",
      ),
    ),
    description: "Without a perturbation the conductive state stays exactly steady.",
    id: "conduction_state_is_steady",
    parameter_overrides: (
      noise: 0,
    ),
    time_span: (
      end: 0.01,
      start: 0,
    ),
  ),
  (
    assertions: (
      (
        expected: 0,
        reduce: "max",
        time: 0.01,
        tolerance: (
          abs: 1.0e-8,
        ),
        variable: "inversion_residual",
      ),
      (
        expected: 0,
        reduce: "min",
        time: 0.01,
        tolerance: (
          abs: 1.0e-8,
        ),
        variable: "inversion_residual",
      ),
    ),
    description: "The streamfunction inversion stays exact while the plumes grow.",
    id: "spectral_inversion_exact",
    time_span: (
      end: 0.01,
      start: 0,
    ),
  ),
))
