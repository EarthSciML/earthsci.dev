# Homepage example models

Seven self-contained ESM documents for the earthsci.dev homepage demo. Each
example is written twice, as literate Typst (`<id>.typ`) and as literate Markdown
(`<id>.md`), and the two carry the same narrative: the same headings and paragraphs
in the same order, with only the markup differing. Each document has, in reading
order:

- a one-sentence description;
- the physics;
- the grid (index sets, metaparameters) and solver settings;
- the model's variables and equations, each introduced by the prose that motivates it;
- the discretization (the rewrite-rule templates, boundary conditions included),
  with a note on why each was chosen;
- one inline test, with what it checks.

There are no external refs.

The prose paragraphs and headings are not part of the ESM format, and the parsers
drop them. Both files of each example parse to the identical canonical `.esm`
JSON (`parse_typst(<id>.typ) == parse_markdown(<id>.md)`, checked exactly). That
JSON validates, simulates, and passes its inline test with the Rust binding
(EarthSciAST v0.17.0), and the two forms give bit-identical solutions. If one form
is edited and the other is regenerated from the JSON, the regenerated form has no
narrative prose.

## Domain shape

Every 2-D example works at any NX and NY (any multiple of 8 was checked), and
nothing in it assumes a square domain. The cell size is fixed, so the domain's
extent follows NX and NY, except in boussinesq, where the layer depth is the unit
of length and the cells are 1/NY on a side. Features and initial conditions are
placed relative to the domain's width and height: the fault, seamount and ridge
in shallow-water, the mountain range and dome in shallow-ice, the source in
elastic, and the plateau in landscape. The sponge in elastic is a fixed 12 km wide
at every edge. The Fourier/sine inversions in qg and boussinesq are direct sums,
which work for any NX and NY. The qg initial eddies are chosen by physical
wavelength, 850 to 1500 km.

The metaparameters block declares `NX` and `NY` with literal integer defaults,
one `default:` line per key in both formats, so a per-shape copy can be made by
substituting those two numbers. The prose gives no grid sizes or domain extents,
only cell sizes. Every inline test passes at the default and at the four site
shapes, NX:NY ≈ 2:1, 3:2, 1:1 and 2:3, with NX·NY ≈ the default.

Each document's `solver` block sets its own tolerances and the interval it is
meant to run over (`solver.time_span`). A solve that leaves `abstol`/`reltol`
unset uses the block's values.

| id | file | unknown to animate | default grid (cell size) | t_end (document time units) | frames | solver |
|---|---|---|---|---|---|---|
| landscape | `landscape.typ` / `.md` | `z` (elevation, m); `A` (drainage area) also works | 64 × 64 (200 m; + 8-neighbour axis) | 1.5e6 yr | 61 | `erk` |
| shallow-water | `shallow-water.typ` / `.md` | `eta` (sea-surface height, m; an observed) | 96 × 96 (12.5 km) | 5400 s | 61 | `erk` |
| qg | `qg.typ` / `.md` | `zeta` (relative vorticity, 1/s) | 64 × 64 (93.75 km) | 5.184e6 s (60 days) | 61 | `erk` |
| boussinesq | `boussinesq.typ` / `.md` | `T` (temperature; an observed), or the state `theta` | 64 × 32 (1/NY layer depths) | 0.06 (thermal-diffusion times) | 61 | `erk` |
| shallow-ice | `shallow-ice.typ` / `.md` | `H` (ice thickness, m) | 48 × 48 (31.25 km) | 25000 yr | 61 | `erk` |
| elastic | `elastic.typ` / `.md` | `vz` (vertical particle velocity, m/s); `speed` also works | 96 × 96 (625 m) | 7 s | 61 | `erk` |
| richards | `richards.typ` / `.md` | `theta` (water content; an observed), or the state `h` | 100 cells (1-D column) | 86400 s (1 day) | 61 | `bdf` |

**Solver choice matters.** The six 2-D models must be solved with the explicit
`erk` (Tsitouras 5(4)) algorithm. The Rust binding's BDF builds a dense Jacobian
by finite differences and factors it with dense LU, so its cost grows with the
cube of the number of states. Even the smallest 2-D case (shallow-ice, 2304
states) did not finish in 300 s with `bdf`. Richards is 1-D, small and stiff,
and wants `bdf`: it takes 0.1 s.

## What each animation shows

- **landscape**: A flat, slightly rough plateau 500 m high, with its edges held
  at base level, is cut into by rivers. Valleys start at the four edges and grow
  headward, branching into a dendritic network until the last remnant of the
  plateau in the centre is gone. The animation ends close to a steady state
  between uplift and erosion, with about 1 km of relief. Drainage area is an
  ODE state that relaxes quickly toward the multiple-flow-direction flow
  accumulation (τ = 2000 yr), so `A` shows the river network lighting up.
- **shallow-water**: A 2 m sea-floor uplift over an elongated fault zone turns
  into a ring-shaped tsunami. The wave slows down, refracts and steepens over a
  seamount and over a shallow north-south ridge, then wraps around the doubly
  periodic basin. Use a symmetric diverging colour map for `eta`.
- **qg**: Random eddies about 1000 km across in barotropic beta-plane turbulence.
  Vortices stir, merge and grow, and the vorticity is drawn out into long
  east-west filaments. Use a symmetric diverging colour map.
- **boussinesq**: Rayleigh-Bénard convection at Ra = 3e5, in a layer two depths
  wide. A conductive temperature profile with small random noise goes unstable.
  Hot plumes rise from the bottom and cold sheets sink from the top, then
  reorganise into a pair of convection cells. Hot is at the bottom, so draw the
  y axis upward.
- **shallow-ice**: Ice caps grow on a north-south mountain range from bare rock,
  then merge and spread over the surrounding upland into an ice sheet about
  1.7 km thick, bounded by melting in the lowlands.
- **elastic**: An earthquake (a shear-stress release) in the middle of a 60 km
  box radiates seismic waves: a faster P wavefront and a stronger S wavefront,
  each with a four-lobed radiation pattern. An absorbing sponge removes the
  waves at the edges. Use a symmetric diverging colour map for `vz`.
- **richards**: A sharp wetting front moves down a 1 m column of dry sandy soil
  after the surface is wetted. It is the Celia et al. (1990) test case, and the
  front reaches about 55 cm in one day. This model is 1-D: draw it as a profile
  (cell 1 is the bottom, cell NZ the surface).

## Notes

- The spectral helper variables in qg and boussinesq (`cos_x`, `zeta_hat_re`, …)
  are observeds. They are used for the exact Fourier/sine Poisson inversion and
  are not states.
- Native solve times (single thread, `RAYON_NUM_THREADS=1`, 61 frames) at the
  shapes 2:1 / 3:2 / 1:1 / 2:3, measured with the machine moderately loaded:
  - landscape: 7.7 / 5.0 / 3.2 / 3.9 s
  - shallow-water: 0.16 / 0.18 / 0.17 / 0.33 s
  - qg: 3.7 / 4.3 / 1.9 / 4.5 s
  - boussinesq: 3.1 / 8.9 / 9.5 / 9.1 s
  - shallow-ice: 1.9 / 3.8 / 6.0 / 2.4 s
  - elastic: 0.28 / 0.33 / 0.31 / 0.31 s
  - richards (1-D, not varied): 0.05 s

  Boussinesq costs more at the taller shapes. Its cells are 1/NY of the layer
  depth, so a larger NY means finer cells and smaller time steps.
