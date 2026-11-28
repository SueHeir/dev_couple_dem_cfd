# Validation — dev_couple_dem_cfd

Every example here is a **coupling** validation: it exercises the DEM↔CFD interphase
drag seam (`cfd_ibm::coupling`) against a literature reference, with an independent
closure and a negative control so a passing gate cannot be a tautology. Reproduce with
`./validation/run.sh` (smoke) or `./validation/run.sh full`.

All numbers below except `cfd_ibm_fiber`'s were re-measured on 2026-11-28 with a release
build against upstream `main` — soil `3c274b68`, grass `becbc61e`, field, dev_field_efvm
`f567d547` — resolved purely from the committed git dependencies (there are no sibling
path deps; an earlier revision of this file claimed otherwise). Every figure reproduced
to the precision printed here.

**`cfd_ibm_fiber` is currently un-runnable and its numbers below are NOT re-measured.**
They are carried over from an earlier build and should be treated as unverified. The
example cannot be compiled against upstream `main` at all, for a dependency-resolution
reason outside this repo: `dirt` main pins `soil_* = { rev = "aa89792d", version = "0.1.4" }`
and `grass_* = { rev = "83198be9" }`, but soil main is `0.1.3` (`3c274b68`) and grass main
is `becbc61e`. Commit `aa89792d` is not an ancestor of soil `main` — it lives only on the
soil branch `claude/project-thread-dntf7q`. Because dirt's requirement is `version = "0.1.4"`,
a `[patch]` onto soil main (0.1.3) does not apply to dirt and cargo keeps dirt's own copy,
leaving two `soil_core` and two `grass_scheduler` in the graph; `dirt_atom::DemAtom` then
implements the *other* crate's `AtomData` and the example fails to compile. Cargo also
rejects a same-URL `[patch]` outright ("patches must point to different sources"), and CI
forbids sibling `path = "../"` deps, so no change confined to this repo can fix it. Patching
the whole graph up onto dirt's pins *does* unify it and the example compiles — that is how
the source was verified — but it abandons tracking soil/grass `main`. The fix belongs in
dirt: track soil main, or get `aa89792d` merged into soil main.

`./validation/run.sh full` therefore fails at the final gate by design rather than
silently skipping it; the five gates before it pass.

These DEM-CFD validations are in-process `grass_multi` sub-App runs. Remote-transport
parity for the substrate-neutral `grass_multi` coupling path is exercised upstream in
`grass/crates/grass_multi/tests/multi_phase3.rs`, including the
`in_process_and_remote_transport_coupling_are_equivalent` case.

## settling_sphere — Stokes terminal velocity (point-particle seam)

A 30 µm glass sphere settling in air at Re ≈ 0.13 (Stokes regime). The unresolved
Wen–Yu/Gidaspow drag closure balances buoyant weight; the measured terminal velocity
is checked against the Stokes (1851) closed form with the Schiller–Naumann correction.

![terminal velocity approach](examples/settling_sphere/plots/terminal_velocity.png)

| observable | measured | reference | rel. err | tol |
|---|---|---|---|---|
| terminal velocity `v_t` | 0.06620 m/s | Stokes 0.06809 m/s | **2.78 %** | 6 % |
| force balance `\|F_f−mg\|/mg` | 0.34 % | — | — | 3 % |
| terminal Re | 0.133 | regime gate | — | < 1 |
| two-way momentum error | 0.0 | conservation | — | 1e-6 |

## fixed_bed_ergun — Ergun (1952) packed-bed pressure drop

Superficial gas driven through a packed SOIL bed; the seam pressure drop is compared
to the Ergun correlation across a Reynolds sweep, with an **independent MacDonald (1979)**
closure (so the check is not self-referential) and a corrupted-seam negative control.

![fixed-bed Ergun relative error](examples/fixed_bed_ergun/plots/ergun_relative_error.png)

| observable | measured | reference | tol |
|---|---|---|---|
| Ergun rel. err over `Re_p ∈ [1.1, 444]` | **5.63 % – 19.78 %** | Ergun (1952) | ≤ 25 % |
| negative control (corrupted ε-power seam) | 199.5 % | must fail | > 25 % |
| momentum conservation | 5.7e-13 | sanity | 1e-6 |

## fluidized_bed_umf — Wen & Yu (1966) minimum fluidization

Minimum fluidization velocity measured by **bisection on the live net seam force** on a
DEM bed, cross-checked against Wen & Yu, with Ergun/MacDonald exact-balance brackets and
two negative controls (omit-∇P, ε-power bug).

![fluidized-bed U_mf vs Wen & Yu](examples/fluidized_bed_umf/plots/umf_wen_yu.png)

| observable | measured | reference | rel. err | tol |
|---|---|---|---|---|
| `U_mf` (seam, live bisection) | 0.5138 m/s | Wen & Yu 0.5380 m/s | **4.51 %** | 15 % |
| `U_mf` (dynamic onset, a_z zero-crossing) | 0.5135 m/s | matches seam | < 5 % | — |
| negative controls (omit-∇P / ε-bug) | +80.4 % / −53.2 % | must fail | > 15 % |

## adaptive_umf_strategy — coupling cadence near Wen & Yu U_mf

A reduced FCC bed uses the same live unresolved DEM-CFD force balance as
`fluidized_bed_umf`, then compares three macro-coupling strategies: one-shot
explicit, fixed four-way subcycling, and residual-gated subcycling. The science
reference is still Wen & Yu; the strategy diagnostic is the macro-interval residual
`\|a_z(measured)-a_z(force/M_bed)\|/g`.

![adaptive UMF strategy](examples/adaptive_umf_strategy/plots/adaptive_umf_strategy.png)

| observable | measured | reference | tol |
|---|---|---|---|
| `U_mf` (live seam bisection) | 0.5138 m/s | Wen & Yu 0.5380 m/s | 4.51 % ≤ 15 % |
| dynamic `U_mf` (all strategies) | 0.5135 m/s | seam zero crossing | within 5 % |
| worst residual, fixed explicit | 0.0699 g | strategy diagnostic | reported |
| worst residual, residual-gated | 0.0133 g | gate 0.015 g | PASS |
| residual reduction | 5.25x | min 1.5x | PASS |
| negative controls (omit-∇P / ε-bug) | +80.4 % / −53.2 % | must fail | > 15 % |

## implicit_added_mass — explicit divergence vs shared-state Aitken convergence

A minimal dense-regime added-mass interface map, `v_tilde = -3v + 1`, is run across
the existing DEM-CFD seam. Plain `couple_two_way` is the explicit partitioned path
and has spectral radius 3, so it must diverge. The implicit run uses the same
`Export → TickCfd → Import → TickSoil` seam systems, then
`grass_multi::converge_outer_iter` reads the raw interface velocity, applies Aitken
relaxation, and writes the relaxed value back in place. This is positioned as
shared-state access and zero-copy inject-anywhere coupling, not as an
implicit-coupling novelty claim.

![explicit divergence and Aitken convergence](examples/implicit_added_mass/plots/implicit_added_mass.png)

| observable | measured | reference | tol |
|---|---|---|---|
| explicit residual growth | **1.541e3x** | divergent `a=-3` Picard map | ≥ 1e3 |
| Aitken fixed point | 0.250000000000 | analytic `1/(1-(-3))` | abs err ≤ 1e-9 |
| Aitken residual | 8.3e-17 | zero fixed-point residual | ≤ 1e-10 |
| Aitken iterations | 3 | convergence cap | ≤ 8 |

## cfd_ibm_fiber — resolved bonded-clump immersed body (DIRT ↔ CFD)

> **Unverified.** This gate does not currently build — see the dirt/soil pin skew noted
> at the top of this file. The table below is carried over from an earlier build and was
> not re-measured.

A slender fiber built as a **DIRT BPM bonded-sphere chain** immersed in the gas via the
ghost-cell IBM. Two stages: (1) exact hydrostatic coupling (Archimedes buoyancy), (2)
drag anisotropy of a slender body vs Tirado–García de la Torre, with a single-bead and
`r=1` (isotropic) control that must be rejected.

![fiber validation](examples/cfd_ibm_fiber/plots/fiber_validation.png)

| observable | measured | reference | rel. err | tol |
|---|---|---|---|---|
| Stage 1 buoyancy | 1.21 % | Archimedes exact | — | PASS |
| uniform-field null | 4.3e-11 | 0 | — | — |
| Stage 2 drag ratio `r_low` | 1.3098 | Tirado 1.2772 | **2.55 %** | 8 % |
| steady plateau peak-to-peak | 1.74 % | — | — | 2 % |

---

_Figures are committed under `examples/<name>/plots/`. Regenerate them with
`$BENCH_PYTHON examples/settling_sphere/plot.py`,
`$BENCH_PYTHON examples/fixed_bed_ergun/plot.py`,
`$BENCH_PYTHON examples/fluidized_bed_umf/plot.py`,
`$BENCH_PYTHON examples/cfd_ibm_fiber/plot.py`, and
`$BENCH_PYTHON examples/implicit_added_mass/plot.py`._
