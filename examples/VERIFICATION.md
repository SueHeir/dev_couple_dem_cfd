# dev_couple_dem_cfd Numerical and Software Verification

This document records evidence that the DEM↔CFD coupling is numerically consistent,
conservative at the discrete level, reproducible, parallel-correct, and wired through its
public APIs as intended. These are important release gates. **None of them is evidence
that the coupled physics reproduces an experiment, a theory, or another solver** — that
is tracked separately in [`VALIDATION.md`](VALIDATION.md).

The split matters here more than usual. Several numbers that look like physics results in
this repo are really assembly checks against an algebraic target; where that is the case,
[`VALIDATION.md`](VALIDATION.md#tier-2--packed-bed-and-fluidization-against-published-correlations)
says so and points back here.

## How the numbers below were obtained

All results were re-measured on **2026-11-28** from this worktree at commit `6213dc7`
through the fleet queue (jobs `5988`, `5990`, `5991`, `5996`, `5997`). Exit codes were
captured per command, never read off the end of a pipeline:

| command | exit |
|---|---|
| `cargo build --release --examples` | **0** |
| `cargo test -p dem_cfd --features mpi-routing -- --nocapture` | **0** (7 tests passed, 0 failed) |
| `cargo run --release --example routed_dem_cfd --features mpi-routing` | **0** |
| `cargo build --example routed_dem_cfd --features mpi-routing` | **0** |
| `mpirun --oversubscribe -np 5 target/debug/examples/routed_dem_cfd` | **0** |
| `cargo run --release --example implicit_added_mass -- examples/implicit_added_mass/config.toml` | **0** |
| `cargo run --release --example adaptive_umf_strategy -- examples/adaptive_umf_strategy/config.toml` | **0** |
| `cargo run --release --features resolved-ibm --example cfd_ibm_fiber -- …` | **101** |
| `./examples/run.sh` (smoke) | **0** |
| `./examples/run.sh full` | **101** |
| `$BENCH_PYTHON examples/{settling_sphere,fixed_bed_ergun,fluidized_bed_umf,implicit_added_mass,adaptive_umf_strategy}/plot.py` | **0** each |
| `$BENCH_PYTHON examples/cfd_ibm_fiber/plot.py` | **101** |

The feature-gated commands were run in a separate `CARGO_TARGET_DIR` so the `mpi-routing`
feature unification could not perturb the default-feature binaries used for the
validation gates.

**Re-run on 2026-12-26 on the pins of that date** (soil `f3809d9`, dirt `53a8a807`,
dev_field_efvm `cb98ab45`, field `67b87017`, grass `3e00781a`): the workspace tests, the
`mpi-routing` tests, and `routed_dem_cfd` on 1 and 5 ranks pass, and the numbers below
are those of these pins. `routed_dem_cfd` on 2 or 4 ranks stops with `expected 1 (local) or 5 (split)`,
because its topology declares 3 + 2 ranks. Re-running the five default-feature `plot.py` scripts
changed one committed file, `settling_sphere/plots/terminal_velocity.png`, which was regenerated.

**Run again on the new pins on 2026-12-31, same results** (soil `b07b3dd`, dirt `aeb6f59`, the others
unchanged): `implicit_added_mass` and `adaptive_umf_strategy` print the same output on the old and
the new pins, apart from timings. The workspace tests, the `mpi-routing` tests, and
`routed_dem_cfd` on 1 and 5 ranks pass on the new pins.

**Run again on the new pins on 2027-01-02, same results** (soil `7ce42c5`, dirt `6f0c2b2`,
dev_field_efvm `9afe5fc`, field `0a4681a`, grass `ecd8dac`): 18 workspace tests, 55 with
`mpi-routing`, and `routed_dem_cfd` on 1 and 5 ranks.

---

## Numerical verification

### Outer coupling-iteration convergence (Aitken)

[`implicit_added_mass`](implicit_added_mass/README.md) — **run**, exit 0. Manifest id
`implicit_added_mass`, mode `smoke`.

A one-particle SOIL bed and one FIELD sub-App exchange through
`crates/dem_cfd/src/seam.rs`. The FIELD side is given the linearized interface map
`v_tilde = a·v + b` with `a = −3`, `b = 1`, so plain explicit partitioning has spectral
radius 3 and *must* diverge, while the fixed point `v* = b/(1 − a) = 0.25` is exactly
known. The implicit run reuses the same `Export → TickCfd → Import → TickSoil` systems and
adds `grass_multi::converge_outer_iter` with `Relaxation::Aitken`, reading the raw
interface velocity, relaxing it, and writing it back in place.

| observable | pass band | current result | verdict |
|---|---|---|---|
| explicit residual growth over 22 steps | ≥ 1e3 | **1.541e3×** (1.000e0 → 1.541e3) | PASS |
| Aitken fixed point vs analytic `0.25` | abs err ≤ 1e-9 | **0.250000000000**, abs err **0.000e0** | PASS |
| Aitken final residual | ≤ 1e-10 | **8.327e-17** | PASS |
| Aitken iteration count | ≤ 8 | **3** | PASS |

![explicit divergence and Aitken convergence](implicit_added_mass/plots/implicit_added_mass.png)

*Explicit `couple_two_way` diverging on the strong map while the same seam phases converge
under Aitken relaxation. Latest run: PASS; the committed `trace.csv` reproduces
byte-identically.*

**Honest read.** The reference is exact, but it is the exact answer to a *manufactured*
one-dimensional linear problem chosen for its spectral radius. It verifies that the
relaxation machinery, the snapshot/rollback path, and the shared-state injection work —
and nothing about any physical added-mass coefficient. Convergence of Aitken on a scalar
affine map is also the easiest possible case: there is no evidence here about a nonlinear
or vector-valued interface, and `aitken_omega0 = 0.8` is never swept. This example is
deliberately excluded from `VALIDATION.md` for that reason.

### Macro-coupling-interval residual convergence

[`adaptive_umf_strategy`](adaptive_umf_strategy/README.md) — **run**, exit 0.

Within one macro interval (`macro_dt = 4e-4 s`, 4 macro steps), the same export → gas →
import → bed sequence is run 1, 4, or adaptively {1, 2, 4, 8} times, and the residual
`|a_z(measured) − a_z(force/M_bed)| / g` is recorded. Refining the cadence monotonically
reduces it:

| strategy | substeps | worst residual over the 7-velocity sweep |
|---|---|---|
| `fixed_explicit` | 1 | **0.0699 g** |
| `fixed_subcycle_4` | 4 | **0.0213 g** |
| `residual_gated` | up to 8 | **0.0133 g** (gate 0.015 g) |

Gates: residual-gated worst residual ≤ 0.015 g (**0.0133 g**, PASS) and ≥ 1.5× better than
fixed explicit (**5.25×**, PASS). All three strategies recover the same dynamic `U_mf` to
five digits (0.51350 m/s).

**Honest read.** This is a *self*-convergence check in the coupling cadence only. The
ratio 0.0699 / 0.0213 ≈ 3.3 over a 4× cadence refinement is consistent with first order,
but no order is fitted or gated, and the ladder has only three points. Nothing else in the
repository is converged: **there is no timestep, mesh-resolution, particle-count, or
domain-size convergence study of any kind**, and because the bed gates impose the gas
field rather than solving it, their gated numbers are insensitive to mesh refinement by
construction (see [`VALIDATION.md`](VALIDATION.md#fixed_bed_ergun--ergun-1952-packed-bed-pressure-drop)).

### Seam-assembly consistency with the closed-form closure

Not a separate example, but the sharpest numerical statement the repo makes, so it is
recorded here rather than left implicit in `VALIDATION.md`:

| check | agreement | source |
|---|---|---|
| `fixed_bed_ergun` dP/L at all 7 × 2 sweep points vs the closed-form Macdonald expression | **all printed digits** | independently recomputed in Python, no simulation in the loop |
| `fluidized_bed_umf` live-seam `U_mf` vs `reference::u_mf_balance(180, 1.8, …)` | **0.51375 vs 0.51375 m/s** (5 digits) | printed side by side by the example |
| `fluidized_bed_umf` dynamic onset vs seam bisection | **0.51350 vs 0.51375 m/s** (0.05 %) | example output |
| two-way handoff `\|a_z,meas − a_z,force\|/g` | **0.0164** (band 0.030) | example output |

That is a strong verification result: the live four-phase seam, the deposition binning,
and the velocity-Verlet integrator together reproduce the analytic force balance of the
closure they are given. It is *not* a physics result, and
[`VALIDATION.md`](VALIDATION.md) labels it accordingly.

---

## Discrete conservation

### Two-way momentum sink conservation

[`crates/dem_cfd/tests/closed_momentum.rs`](../crates/dem_cfd/tests/closed_momentum.rs) —
**run**, part of the exit-0 test suite.

`closed_gas_absorbs_the_realized_opposite_particle_impulse` builds a 4 × 3 × 2 closed
uniform mesh, applies `cfd_ibm::coupling::apply_momentum_sink` for two particles with
forces `[2, −3, 0.5]` and `[−0.25, 1, 4]` over `dt = 0.0125`, and asserts per axis that
`Δp_gas + Σ F·dt` is below **1e-14**. Isolating the gas from boundary fluxes is what makes
this exact; it catches sink sign, magnitude, and cell-volume errors independently of the
MPI tests.

### Momentum residual inside every bed gate

`bed::momentum_sink_and_check` returns the normalized residual
`‖Δp_gas − (−Σ F_drag·dt)‖ / ‖Σ F_drag·dt‖` and every bed example gates it at **1e-6**:

| gate | residual | band |
|---|---|---|
| `settling_sphere` | **3.82e-16** | 1e-6 |
| `fixed_bed_ergun` (ε = 0.40) | **5.55e-13** | 1e-6 |
| `fixed_bed_ergun` (ε = 0.50) | **7.18e-13** | 1e-6 |
| `fluidized_bed_umf` | **9.31e-14** | 1e-6 |
| `adaptive_umf_strategy` | **1.21e-14** | 1e-6 |

**Honest read.** The 1e-6 band is seven orders of magnitude looser than the observed
round-off-scale residuals, so it would not detect a small systematic leak. `settling_sphere`'s
smaller residual is a one-particle special case. These are sanity checks, and each example's own
output labels them as such.

### Exchange between grains and gas

[`exchange.rs`](../crates/dem_cfd/tests/exchange.rs),
[`force_follows_grain.rs`](../crates/dem_cfd/tests/force_follows_grain.rs),
[`rank_boundary.rs`](../crates/dem_cfd/tests/rank_boundary.rs) and
[`restart.rs`](../crates/dem_cfd/tests/restart.rs) — **run** on 2026-12-26, PASS.

| check | result |
|---|---|
| each force reaches its grain while SOIL sorts, migrates, inserts and removes rows | 24 grains follow the same grains integrated alone on 1, 2 and 4 ranks |
| a grain outside the gas domain | no force on the grain and no reaction on the gas |
| a grain past a periodic side | meets the gas of the other side |
| a grain on the plane between two ranks, or on a split periodic edge | runs on 1, 2 and 4 ranks; momentum closes |
| a grain over the gas of another rank | stops the run and names the likely causes |
| coupling, DEM and gas time steps differ | stops the run |
| a restart file written without the coupling, or with it | loads in either kind of run |

Restart files hold only the grains: a resumed coupled run starts with new gas.

The gas also changes by the work `-F·v dt` done on the grains. For one grain in a closed box:

| time step | kinetic energy the grain lost | energy the gas gained | left over | after the pending half kick |
|---|---|---|---|---|
| 1.0e-4 s | 1.12541e-9 J | 1.13073e-9 J | -0.47 % | -3.5e-5 |
| 5.0e-5 s | 1.12652e-9 J | 1.12916e-9 J | -0.24 % | -1.7e-5 |
| 2.5e-5 s | 1.12706e-9 J | 1.12838e-9 J | -0.12 % | -8.7e-6 |

**Honest read.** Over 99 % of what is left over in this still gas is the last half kick of
velocity Verlet: the gas has already lost that work, and the grain receives it at the start of
the next step. It does not grow with run time. The rest does: each step adds `F² dt² / 2m`,
because the work uses the velocity before the kick. Both are first order in the time step. The
buoyancy force on a grain has no reaction on the gas, which feels no gravity here.

Runs on different numbers of ranks agree to round-off, not bit for bit, because the sum over a
cell follows the order of its grains. With 3000 grains and a live gas solver the relative
difference between 1, 2 and 4 ranks reached 1.1e-9. A grain exactly on the plane between two
ranks can use the neighbouring cell on another number of ranks, and then differs by more.

### Cross-role temporal impulse under MPI

[`crates/dem_cfd/tests/routed_trajectory_3x2.rs`](../crates/dem_cfd/tests/routed_trajectory_3x2.rs)
asserts the role-global coupling source is equal and opposite across the DEM and CFD roles
to a **relative 1e-9**, using the trapezoidal (velocity-Verlet-consistent) impulse rather
than raw domain momentum — the Euler domain momentum also carries boundary fluxes, so the
exact cross-role invariant is the coupling source. It also requires that the exchanged
force L1 norm be strictly positive, so the test cannot pass by exchanging nothing.

---

## MPI and parallel correctness

### 3-DEM / 2-CFD routing, manufactured

[`crates/dem_cfd/tests/routed_3x2.rs`](../crates/dem_cfd/tests/routed_3x2.rs) —
`routed_3x2_particle_force_map_is_conservative_and_owner_correct`, **run**, PASS.

Five ranks under GRASS's declared split topology (3 `dem`, 2 `cfd`), a FIELD
`PartitionDirectory` split `[2,1,1]` so the CFD boundary sits at `x = 0.5`, and a DEM
partition that deliberately straddles it (rank 1 holds particles at `x = 0.40` and
`x = 0.60`, which must route opposite ways). Checks position-to-owner routing and
stable-ID force return.

### Live SOIL/FIELD trajectory across both kinds of boundary

[`crates/dem_cfd/tests/routed_trajectory_3x2.rs`](../crates/dem_cfd/tests/routed_trajectory_3x2.rs)
— `routed_3x2_real_soil_field_trajectory_conserves_momentum`, **run**, PASS. 320 steps,
`dt = 2e-5`, four grains with stable IDs {100, 110, 111, 120}.

The DEM ownership thresholds (`x < 0.35`, `0.35 ≤ x < 0.55`, `x ≥ 0.55`) are deliberately
*not* aligned with the CFD partition at `x = 0.5`, so a particle crosses the two seams at
different times. Observed in the run, printed by the test itself:

```
[routed-trajectory] CFD-partition crossings observed: 1; DEM ownership migrations: 2
```

Exact gates, all PASS:

| gate | requirement |
|---|---|
| CFD-partition crossings | ≥ 1 (observed 1) |
| DEM ownership migrations | ≥ 1 (observed 2) |
| global particle count after migration | exactly 4 |
| global stable-ID set after migration | exactly {100, 110, 111, 120} |
| registered extension row follows its stable ID | `marker[i] == tag[i] + 0.25` exactly, per row |
| CFD solver state must evolve | at least one gas momentum component changes |
| exchanged force | L1 norm > 0 |
| particle evolution | at least one velocity changes |
| cross-role impulse residual | ≤ 1e-9 relative |
| communicator isolation | `dem` comm size 3, `cfd` comm size 2, ranks match |
| finiteness | every migrated centre and velocity is finite |

Migration moves through SOIL's `ParticlePartitionDirectory` and a transactional
`ParticleStore`, carrying the previous fluid force (`RoutedParticle::prev_force`) so the
receiving CFD owner can form the trapezoid on the first step it sees a migrant instead of
silently degrading to a rectangle rule.

### Same-binary local and split execution

[`routed_dem_cfd`](routed_dem_cfd/main.rs) — **run** both ways, exit 0 each.

One TOML with `mode = "auto"`: world size 1 composes both roles locally, five ranks become
3 DEM + 2 CFD, from the same binary.

```
$ cargo run --release --example routed_dem_cfd --features mpi-routing      # exit 0
LOCAL dem_records=1 cfd_records=1
PASS same-binary local routed coupling

$ mpirun --oversubscribe -np 5 target/debug/examples/routed_dem_cfd        # exit 0
MPI role=dem local_records=1
MPI role=cfd local_records=2
MPI role=dem local_records=1
MPI role=dem local_records=1
MPI role=cfd local_records=1
```

**Honest read.** Under MPI the example prints no `PASS` line; its correctness assertions
(`owner_rank(center) == rank`, exact force equality after `reduce_forces`) run inside
`run_role` and signal failure only by panicking, so the evidence is the exit code. The
OpenMPI TCP BTL emits `Unable to find reachable pairing between local and remote
interfaces` warnings on this single-node box; they are benign and the run completes.

### Remote-transport parity

Not exercised here. Substrate-neutral parity for the `grass_multi` coupling path —
including `in_process_and_remote_transport_coupling_are_equivalent` — lives upstream in
`grass/crates/grass_multi/tests/multi_phase3.rs`. No test in this repo runs the DEM-CFD
seam itself over a remote transport; the routed 3×2 tests use real point-to-point MPI
within a single node.

### What MPI verification is missing

There is **no decomposition-invariance gate for any physics result.** DIRT's
`bench_mpi_decomposition` compares identical runs at `1x1x1`, `2x1x1`, `2x2x1` and checks
particle identity, momentum, energy, positions, and velocities against the single-rank
trajectory. Nothing here does the equivalent: no gate shows that `U_mf`, `v_t`, or the bed
pressure drop is the same at 1 rank and at 3 + 2. The routed tests prove the *plumbing*
conserves and migrates correctly; they do not prove a validated number survives
decomposition.

---

## Reproducibility

### Committed figures and CSVs regenerate byte-identically

**Run** (job `5996`). Every example's `plot.py` re-runs the example and parses its stdout
— none reads a committed data file. Five of six exited **0** and
`git status --porcelain` then reported **no modified tracked files**, so every committed
PNG, plus `adaptive_umf_strategy/plots/adaptive_umf_strategy.csv` and
`implicit_added_mass/plots/trace.csv`, reproduces bit-for-bit from a live run on this
machine. That is simultaneously a determinism result for the five examples and a
provenance result for the figures.

Two caveats:

- `examples/cfd_ibm_fiber/plot.py` exited **101** then and exits **0** on the pins of 2026-12-26. It takes
  about an hour. Its figure was drawn by the same script from the saved output of the run.
- `examples/adaptive_umf_strategy/plot.py` writes an untracked
  `plots/adaptive_umf_strategy.log` as a side effect. It is not in `.gitignore`, so a
  reviewer who regenerates figures will see a spurious untracked file.

### What reproducibility verification is missing

- **No determinism gate.** Nothing asserts that two identical runs match, or that a
  changed input produces a different result. The byte-identity above was observed by this
  audit, not enforced by any check. Compare
  `dirt/examples/bench_clump_insertion_determinism` and
  `dev_field_efvm/examples/restart_determinism`.
- **No checkpoint/restart gate.** No example writes or resumes from a checkpoint, so
  restart continuity of the coupled state (particle rows, seam resources, CFD conserved
  state) is unverified.
- **No `Cargo.lock`.** Every substrate is pinned by commit, but crates.io dependencies are
  resolved afresh on each checkout.

---

## API and integration contracts

### Typed cross-namespace force import

`crates/dem_cfd/src/seam.rs::tests::parent_imports_force_after_typed_cfd_tick` — **run**,
PASS. A CFD sub-App publishes `InterphaseForces` in `MeshScheduleSet::Output`; the parent
ticks it with `tick_n_times::<CfdNs>(1)` and runs `import_force_typed`; the test then
reaches into the `dem` sub-App's resource cell and asserts `FluidForces.f` equals the
published vector exactly. This is the contract that the parent — not either child — owns
cross-App reads and writes.

### Routing wire codecs

`crates/dem_cfd/src/routing.rs` — three tests, all **run**, PASS:

| test | contract |
|---|---|
| `routes_particle_centers_to_field_owners` | a particle at `x = 0.1` routes to destination 0, one at `x = 0.5` to destination 1, via the FIELD `PartitionDirectory` |
| `particle_and_force_codecs_round_trip_and_reduce` | `decode_particle(encode_particle(p)) == p` exactly (including `prev_force`), and two force records for the same stable ID from different ranks reduce to their exact sum `[5, 7, 9]` |
| `outside_particle_fails_closed` | a particle at `x = 1.1`, outside the FIELD domain, returns `ParticleRoutingError::OutsideFieldDomain { id: 4, .. }` rather than being clamped or dropped |

**Honest read.** The codec tests do not check payload size constants, truncated or
oversized payloads, or an entity-ID/frame mismatch. A corrupted or short wire record is
untested.

### Substrate particle-insertion contract

`seam::push_equal_spheres` is the one place this repo appends particle rows. It goes
through SOIL's transactional `ParticleStore` (`push_default_local`), which moves the core
row and every registered extension row in one all-or-nothing transaction, then writes the
real sphere properties into the public SoA columns — including `inv_mass`, which the
substrate caches rather than deriving. This replaced an earlier `push_test_atom` plus
direct `nlocal`/`natoms` assignment, so row/partition agreement is now checked by the
substrate instead of assumed. Covered indirectly by every example that builds a bed and
directly by the registered-extension gate in the routed trajectory test.

### What API verification is missing

- **Gas properties are duplicated, not read from the CFD sub-App.**
  `DemCfdCouplingPlugin::for_air` hard-codes `rho = 1.2`, `mu = 1.8e-5`, and
  `R_GAS = 287.058` is documented as "matches `IdealGas::air()`". Nothing ties them to the
  CFD sub-App's actual `EosResource` or `Viscosity`, and no test would catch a divergence.
- **`SeamCtx.eps` is a single scalar bed porosity** used for the superficial↔interstitial
  conversion, while the drag is driven by the *deposited* per-cell field. The two agreeing
  is gated (deposition fidelity) only for a perfect FCC lattice, where it is exactly 0 %.
- **Precision is pinned, not checked.** `soil_core`/`soil_verlet` are taken with
  `default-features = false, features = ["precision-double"]`, and the seam's `Real → f64`
  casts are no-ops only under that build. Nothing fails loudly if a consumer resolves soil
  at single precision.

---

## Build and dependency hygiene

### CI

[`.github/workflows/ci.yml`](../.github/workflows/ci.yml), job `routed-coupling`, on push
to `main`, every PR, and manual dispatch:

1. Install OpenMPI.
2. **Reject private and sibling-only dependencies** —
   `! grep -R -E '192\.168\.|ssh://git@|path = "\.\./' --include='Cargo.toml' .`
   This is what makes a green build impossible to rest on an uncommitted local checkout.
   Reproduced here: exit 0 (no matches).
3. `timeout 180 cargo test -p dem_cfd --features mpi-routing -- --nocapture`.
4. `cargo run --example routed_dem_cfd --features mpi-routing`, then build it and run it
   under `mpirun --oversubscribe -np 5`.

### Single-source substrate constraint

Every crate must resolve grass/soil/field to **one** shared source so the DEM and CFD
sub-Apps share exactly one `grass_app::App` and one `soil_core::Atom` across the seam. The
graph satisfies this with every feature: every substrate is pinned by commit, the grass and
field commits are the ones dev_field_efvm uses, the soil commit is the one dirt uses, and there is no `[patch]` and no sibling
`path = "../"` dep. The pins have to move together: with dev_field_efvm followed at
`branch = "main"` and field pinned here, a fresh resolve gave two copies of `field_core`
once upstream moved, and `dem_cfd` stopped compiling (7 trait errors).

### Validation harness

[`examples/run.sh`](run.sh) and
[`examples/manifest.toml`](manifest.toml):

| mode | gates | exit |
|---|---|---|
| `smoke` (every push/PR by intent) | `settling_sphere`, `implicit_added_mass` | **0** |
| `full` (scheduled / on demand) | + `fixed_bed_ergun`, `fluidized_bed_umf`, `adaptive_umf_strategy`, `cfd_ibm_fiber` | **0** — about an hour, nearly all of it `cfd_ibm_fiber` |

`set -euo pipefail` stops the script at the first gate that fails.

### What build verification is missing

- **CI runs no physics validation gate.** The `smoke` set exists in `run.sh` and the
  manifest, but `.github/workflows/ci.yml` never invokes either, so an upstream change can
  break `settling_sphere` or `fluidized_bed_umf` without turning CI red. (It can and did
  break `cfd_ibm_fiber` silently for exactly this reason.)
- **`config_eps50.toml` is in neither the manifest nor `run.sh`**, so the ε = 0.50
  porosity-scaling companion is never executed by any automated path.
- **No scheduled resolve-and-build canary** against newer upstream commits, and no
  `Cargo.lock`.
- **The CI `timeout 180` covers a from-scratch `mpi-routing` build plus tests.** On this
  box that took roughly 40 s, but the margin is not large and a cold CI runner with
  `bindgen`/`mpi-sys` to build has less headroom than it looks.

---

## What is not verified

- **Nothing is converged** except the coupling cadence. No timestep, mesh, particle-count,
  or domain-size ladder exists; and because the bed gates impose rather than solve the gas
  field, their gated numbers cannot respond to mesh refinement.
- **No decomposition invariance** of any physics result between 1 rank and 3 + 2.
- **No determinism or restart gate.** Byte-identical figure regeneration was observed, not
  enforced.
- **Gas properties in `for_air` are untied to the CFD EOS** and nothing would catch the
  divergence.
- **Wire-format robustness is untested** — no truncated, oversized, or mismatched payload
  cases.
- **Resolved IBM is tested on one mesh and one domain size**, and `cfd_ibm_fiber` does not reach the
  zero-Reynolds limit of its reference.
- **`hello_dem_cfd` has no gate at all.** It runs (exit 0, prints
  `particle height after coupling: 0.013051 m`) and is a teaching example; nothing checks
  the number.

---

## Missing verification

Ranked, each emitted as a `FOLLOWUP` for the planner. Sibling benchmarks were located with
`~/projects/repo-atlas/bin/atlas similar dev_couple_dem_cfd <path> --other-repos`.

```
FOLLOWUP: bench_dem_cfd_mpi_decomposition — add examples/bench_dem_cfd_mpi_decomposition/ running the same coupled settling-sphere and fluidized-bed cases at world size 1 and at the declared 3 DEM + 2 CFD split, and comparing particle identity and count, total momentum, per-particle positions and velocities, and the gated U_mf / v_t against the single-rank trajectory, following dirt/examples/bench_mpi_decomposition. Route the real seam systems rather than routed_dem_cfd's hand-written drag(), and make the two-way momentum residual an MPI-reduced global sum so it means something under a split domain. Highest priority: the repo has extensive MPI plumbing tests and zero evidence that a validated number survives decomposition.
```

```
FOLLOWUP: bench_dem_cfd_convergence — add examples/bench_dem_cfd_convergence/ with independent resolution ladders for the coupling timestep, the gas mesh, the bead count, and the deposition cell size, checking self-convergence of v_t, U_mf, the deposited-voidage error and the momentum residual toward the finest level with a fitted order and a committed plot, following dirt/examples/bench_convergence. Note in the README which observables are insensitive by construction because the bed gates impose the gas field, and gate only the ones that can actually move.
```

```
FOLLOWUP: bench_dem_cfd_determinism — add examples/bench_dem_cfd_determinism/ byte-comparing repeated runs of settling_sphere and fluidized_bed_umf at fixed configuration (identical runs must match exactly; a changed dt or packing must differ), and enforce as a gate the byte-identical figure regeneration this audit observed by hand. Follow dirt/examples/bench_clump_insertion_determinism and dev_field_efvm/examples/restart_determinism; extend to checkpoint/resume of the coupled state (particle rows, seam resources, CfdState) if grass_io exposes one.
```

```
FOLLOWUP: ci_dem_cfd_run_validation_gates — extend .github/workflows/ci.yml to run ./examples/run.sh (smoke) on every PR and ./examples/run.sh full on a schedule, add examples/fixed_bed_ergun/config_eps50.toml to examples/manifest.toml and examples/run.sh so the two-porosity epsilon-cubed argument is actually enforced, gitignore examples/adaptive_umf_strategy/plots/adaptive_umf_strategy.log, and decide explicitly whether to commit a Cargo.lock or add a scheduled resolve-and-build canary against the moving main branches. CI currently runs no physics gate, which is why cfd_ibm_fiber broke unnoticed.
```

```
FOLLOWUP: test_dem_cfd_routing_wire_robustness — extend crates/dem_cfd/src/routing.rs tests to cover wire-format robustness: exact payload-size constants, rejection of truncated and oversized payloads, rejection of an entity-ID/frame mismatch, and reduce_forces behaviour for an unknown stable ID. The codecs currently have round-trip and fail-closed-on-geometry coverage only, and a corrupted record would be decoded as garbage.
```

```
FOLLOWUP: test_dem_cfd_gas_properties_single_source — add a test that DemCfdCouplingPlugin::for_air's hard-coded rho = 1.2, mu = 1.8e-5 and R_GAS = 287.058 agree with the CFD sub-App's actual EosResource and Viscosity resources, or change the plugin to read them from the sub-App. Nothing currently ties the seam's gas properties to the solver's, so a changed EOS would silently leave the drag closure on stale air.
```

```
FOLLOWUP: bench_dem_cfd_remote_transport_parity — add a gate that runs this repo's own DEM-CFD seam over grass_multi's remote transport and compares it with the in-process path, rather than relying on the substrate-neutral upstream parity test in grass/crates/grass_multi/tests/multi_phase3.rs. The claim that the seam is transport-independent is currently inherited, not demonstrated here.
```
