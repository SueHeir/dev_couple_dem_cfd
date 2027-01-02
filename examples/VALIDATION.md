# dev_couple_dem_cfd Scientific Validation

This document is restricted to **physical/scientific validation**: each entry compares a
coupled DEM↔CFD run with an analytical result, a published empirical correlation, a
published theory, or another solver.

Numerical convergence, discrete conservation, reproducibility, MPI correctness, API
contracts, and build compatibility are tracked separately in
[`VERIFICATION.md`](VERIFICATION.md). Reproduce the gates with `./examples/run.sh`
(smoke) or `./examples/run.sh full`; the machine inventory is
[`manifest.toml`](manifest.toml).

The intent is to be useful *and* honest. Each entry states its evidence tier, its
reference, its pass band, the current result (and whether that result was *run* here or
*carried over* from a commit), and then says plainly where the check is weak — an
idealization, a correlation-against-correlation comparison, a regime that is never
reached, or a number that is algebraically fixed before the solver runs.

> **Repository disclaimer applies.** Per [`../DISCLAIMER.md`](../DISCLAIMER.md), this
> repo was written by AI agents and has not been line-reviewed by a domain expert. Treat
> every claim below as an audit trail, not as a certification.

## Evidence tiers used here

In decreasing strength:

| tier | meaning |
|---|---|
| **Analytical** | a closed-form reference derived outside the implemented closure (e.g. Stokes 1851, Archimedes). |
| **Published theory** | a theoretical result from the literature for the same geometry (e.g. Tirado & García de la Torre slender-body friction ratios). |
| **Published correlation** | an empirical fit from the literature (Ergun 1952, Wen & Yu 1966). Agreement is bounded below by the correlation's own experimental scatter — Wen & Yu report ≈34% — so a few-percent "error" against one is not few-percent physical accuracy. |
| **Correlation-vs-correlation** | the *measured* path uses one published closure (Macdonald et al. 1979) and the *reference* is a different published closure (Ergun / Wen & Yu). The two share no fitted constant, so the comparison is not self-referential — but neither side is data, and the expected difference is fixed by arithmetic on the two constant sets (see the audit below). This is the tier of the entire packed-bed and fluidization family. |
| **Self-consistent** | the measured value reproduces the analytic form of its own closure. Verifies assembly, not physics. |
| **Cross-code** | agreement with an independently written solver. **This repository has no cross-code comparison at all.** Nothing here has been run against OpenFOAM, CFDEM/LIGGGHTS, MFiX, or any other DEM-CFD code. That is the single largest gap in the ledger. |

## Independent-reference-first reading list

If you read only three entries, read these, in this order:

1. [`settling_sphere`](#settling_sphere--stokes-1851-terminal-velocity) — the only gate
   whose reference is a closed form that the implemented closure did not produce.
2. [`cfd_ibm_fiber`](#cfd_ibm_fiber--tirado--garcía-de-la-torre-slender-body-drag-anisotropy)
   — the only gate against a published *theory* for the same geometry.
3. [`fixed_bed_ergun`](#fixed_bed_ergun--ergun-1952-packed-bed-pressure-drop) — read the
   "Honest read" there before trusting any number in the packed-bed/fluidization family.

## How the numbers below were obtained

Everything marked **run** was re-measured on **2026-11-28** from this worktree at commit
`6213dc7`, release profile, through the fleet queue (jobs `5988` build, `5990` examples,
`5991` feature-gated paths, `5996` figures, `5997` harness). Exit codes were captured
directly per command, not inferred from a pipeline:

| command | exit |
|---|---|
| `cargo build --release --examples` | **0** |
| `cargo run --release --example settling_sphere -- examples/settling_sphere/config.toml` | **0** |
| `cargo run --release --example implicit_added_mass -- examples/implicit_added_mass/config.toml` | **0** |
| `cargo run --release --example hello_dem_cfd` | **0** |
| `cargo run --release --example fixed_bed_ergun -- examples/fixed_bed_ergun/config.toml` | **0** |
| `cargo run --release --example fixed_bed_ergun -- examples/fixed_bed_ergun/config_eps50.toml` | **0** |
| `cargo run --release --example fluidized_bed_umf -- examples/fluidized_bed_umf/config.toml` | **0** |
| `cargo run --release --example adaptive_umf_strategy -- examples/adaptive_umf_strategy/config.toml` | **0** |
| `cargo run --release --features resolved-ibm --example cfd_ibm_fiber -- examples/cfd_ibm_fiber/config.toml` | **101** (compile failure) |
| `./examples/run.sh` (smoke) | **0** |
| `./examples/run.sh full` | **101** (stops at `cfd_ibm_fiber`) |

**Re-run on 2026-12-26** on soil `f3809d9`, dirt `53a8a807`, dev_field_efvm `ddccf51b`, field `67b87017` and grass `3e00781a`, and on the pins of the
last green CI run (soil `7316cc8b`, dirt `bc1d68c4`, dev_field_efvm `5a0d0155`, field
`5c26fda8`, grass `3e00781a`). `settling_sphere`, `implicit_added_mass`, both
`fixed_bed_ergun` configs, `fluidized_bed_umf`, `adaptive_umf_strategy` and
`hello_dem_cfd` print the same output on both, apart from timings. dev_field_efvm then moved to
`cb98ab45`, which charges a grain to the cell that contains it. The results below are those of
2026-12-26 with that version.

**Run again on the new pins on 2026-12-31, same results:** soil `b07b3dd` and dirt `aeb6f59`, with
dev_field_efvm `cb98ab45`, field `67b87017` and grass `3e00781a` unchanged. `settling_sphere`,
`implicit_added_mass`, both `fixed_bed_ergun` configs, `fluidized_bed_umf`,
`adaptive_umf_strategy` and `hello_dem_cfd` print the same output on the old and the new pins,
apart from timings. The output of `cfd_ibm_fiber` is identical byte for byte. The `plot.py`
scripts were not run again.

**Run again on the new pins on 2027-01-02, same results:** soil `7ce42c5`, dirt `6f0c2b2`,
dev_field_efvm `9afe5fc`, field `0a4681a` and grass `ecd8dac`. All examples, `cfd_ibm_fiber` with
its 51200 stages included, print the same numbers on the old and the new pins, apart from timings.

`./examples/run.sh full` now exits **0** and prints that all gates passed. Almost all of its run
time is `cfd_ibm_fiber`, which takes about an hour.

The coupling fixes of 2026-12-26 (forces matched by grain, no exchange without gas, gas
energy, time-step check) changed none of these outputs. None of these cases uses SOIL's
neighbour plugin, so no rows were sorted and no force reached the wrong grain in them. The
cell lookup changes `settling_sphere`: `v_t` from 0.066199 to 0.066190 m/s (2.78 % to 2.79 %) and
the force balance from 0.34 % to 0.13 %. The Ergun and `U_mf` results are unchanged; only their
momentum residuals move, at round-off. Of the figures only
`settling_sphere/plots/terminal_velocity.png` changed, and it was regenerated.

Figures under `examples/<name>/plots/` are regenerated by the adjacent `plot.py`, which
re-runs the example and parses its stdout. All five runnable `plot.py` scripts exited
**0** and left `git status --porcelain` empty for tracked files, so every committed PNG
and CSV in this ledger reproduces byte-for-byte from a live run on this machine.
`examples/cfd_ibm_fiber/plot.py` exited **101** then and exits **0** on the pins of 2026-12-26. Its
figure is drawn from the 51200-stage run.

---

# Tier 1 — Single particle against a closed form

## `settling_sphere` — Stokes (1851) terminal velocity

**Tier:** Analytical (closed form), with a self-consistent companion number.
**Reference:** Stokes (1851) terminal velocity
`v_t = (2/9)(ρ_p − ρ_f) g R² / μ`, with the Schiller–Naumann `C_d(1 + 0.15 Re^0.687)`
correction reported alongside.
**Harness:** `examples/manifest.toml` id `settling_sphere_stokes`, mode `smoke`.
**Result source:** **run** (exit 0).

A single 30 µm, 2500 kg/m³ glass sphere is released in quiescent air in a
0.01 × 0.01 × 0.02 m FIELD box (5 × 5 × 10 cells) and integrated for 800 steps of
`dt = 1e-4 s` ≈ 11.5 relaxation times (`τ = 6.944e-3 s`). The sub-cell particle never
owns a cell; its load comes from the point-particle Wen–Yu/Gidaspow exchange
(`seam::point_particle_exchange` → `beta_gidaspow` with `cd_schiller_naumann`), and the
equal-and-opposite drag reaction is pushed back into the gas.

| observable | pass band | current result | verdict |
|---|---|---|---|
| `\|v_t − v_Stokes\|/v_Stokes` | ≤ 6 % | **2.79 %** (0.066190 vs 0.068092 m/s) | PASS |
| terminal Re | < 1 (regime gate) | **0.1321** | PASS |
| force balance `\|F_f − mg\|/mg` | ≤ 3 % | **0.13 %** | PASS |
| two-way momentum residual | ≤ 1e-6 | **3.82e-16** | PASS |

![terminal velocity approach](settling_sphere/plots/terminal_velocity.png)

*Vertical velocity relaxing onto the terminal plateau through the live seam. Latest run:
PASS.*

**Honest read.** This is the strongest entry in the repo and still has three weaknesses.

1. *The band is wider than the discriminating signal.* The example prints its own
   Schiller–Naumann force balance, `v_balance(SN) = 0.065651 m/s`, and the measured
   0.066190 m/s sits **0.82 %** above it — a far sharper statement than the 2.79 % against
   pure Stokes. But only the loose Stokes comparison is gated, at 6 %, and the SN-vs-Stokes
   offset alone is ≈3.6 %. A build that implemented pure Stokes drag with no SN correction
   would also pass this gate. The sharp number exists in the output and is not a band.
2. *One point on the drag curve.* At Re = 0.13, `cd_schiller_naumann` is indistinguishable
   from `24/Re`; the `1 + 0.15 Re^0.687` term contributes under 4 %. The implemented
   correlation is nominally valid to Re ≈ 800 and nothing in this repo tests it above
   Re ≈ 1. The sibling `dev_field_efvm/examples/sphere_drag_validation` does check
   `C_d` at Re = 20 (2.66 % vs Schiller–Naumann) but through the *resolved* IBM path in
   another repo, not this unresolved closure.
3. *The gas is not quiescent and that is reported rather than bounded.* `|u_gas|` at the
   particle is 4.675e-4 m/s at the last step, **0.71 % of `v_t`** — the momentum sink dragging the
   carrier along. It changes as the particle moves from cell to cell. It biases `v_t` upward
   (less slip ⇒ less drag) and so explains part of the 0.82 % departure from the SN balance. It is printed, not gated.

Additionally, the momentum residual is this small because there is one
particle; it is a discrete-identity check and belongs to
[`VERIFICATION.md`](VERIFICATION.md#two-way-momentum-sink-conservation), not here.

---

# Tier 2 — Packed bed and fluidization against published correlations

Read this preamble before any number in this tier.

**The measured path and the reference are both published correlations, and their
difference is fixed before the solver runs.** The seam assembles its force from the
Macdonald et al. (1979) "Ergun revisited" closure (180 / 1.8, `drag::macdonald_beta`); the
reference is Ergun (1952) (150 / 1.75) or Wen & Yu (1966), which is Ergun-derived. They
share no fitted constant, so the comparison is genuinely not self-referential — that was
the design intent, and it is correctly implemented. But both sides are correlations, and
the expected difference is a ratio of constants, not a property of the flow field.

I checked this independently rather than taking it on trust. Evaluating the two
closed-form pressure drops in Python, with no simulation in the loop, at the configured
`ε, d, ρ, μ, U`:

```
eps = 0.40   U=0.005  Re_p=  1.11  closed-form rel.err = 19.781%     (example printed 19.781%)
             U=0.010  Re_p=  2.22                        19.567%                       19.567%
             U=0.050  Re_p= 11.11                        18.033%                       18.033%
             U=0.100  Re_p= 22.22                        16.471%                       16.471%
             U=0.500  Re_p=111.11                        10.323%                       10.323%
             U=1.000  Re_p=222.22                         7.629%                        7.629%
             U=2.000  Re_p=444.44                         5.629%                        5.629%
eps = 0.50   U=0.005 … U=2.000                 19.737% … 5.231%          19.737% … 5.231%
```

Every point of both sweeps is reproduced to the last printed digit by arithmetic alone.
The curve interpolates between the viscous limit 180/150 = **1.200** (20.0 % error) and
the inertial limit 1.8/1.75 = **1.0286** (2.86 % error), weighted by the viscous:inertial
split the example itself prints. Likewise for fluidization: the measured
`U_mf = 0.51375 m/s` equals the closed-form Macdonald incipient-fluidization balance to
all five printed digits (`reference::u_mf_balance(180, 1.8, …) = 0.51375`), and the gated
4.51 % is exactly `|0.51375 − 0.53804| / 0.53804`.

**What that does and does not mean.**

- It does **not** mean the gates are broken or dishonest. The example source says so in
  its own header comments, and the band's job is to catch a mis-assembled seam. The
  injected negative controls demonstrate that the band *can* fail: the ε-power fault
  reaches 199.5 % (ε = 0.40) and 139.5 % (ε = 0.50), and the omit-∇P fault shifts `U_mf`
  by +80.4 %. Those are real, falsifiable checks.
- It does mean the *pass* is **verification of force assembly against an algebraic
  target**, not validation of coupled DEM-CFD physics against data. Refining the mesh,
  changing the timestep, or integrating the bed differently cannot move the gated number;
  only a bug in the assembly can. Treat these as sharp assembly gates whose reference
  happens to carry a literature citation.
- The honest scientific statement available from this tier is narrow: *the seam assembles
  a packed-bed drag whose superficial-velocity and porosity scaling agrees with the
  published Ergun/Wen-&-Yu family to within the documented inter-correlation spread.*
  Nothing stronger.

## `fixed_bed_ergun` — Ergun (1952) packed-bed pressure drop

**Tier:** Correlation-vs-correlation (Macdonald 1979 measured, Ergun 1952 reference).
**References:** S. Ergun, *Chem. Eng. Prog.* 48(2):89–94 (1952); I. F. Macdonald, M. S.
El-Sayed, K. Mow, F. A. L. Dullien, *Ind. Eng. Chem. Fundam.* 18(3):199–208 (1979).
**Harness:** `examples/manifest.toml` id `fixed_bed_ergun`, mode `full`.
**Result source:** **run** (both configs, exit 0 each).

A static FCC packing of 13 824 × 2 mm spheres fills a 3.64 × 3.64 × 7.28 cm column; air is
driven through it at seven superficial velocities. The gas mesh is deliberately coarse
(3 × 3 × 6 cells, `d/dx = 0.165`, ≈256 spheres per cell) so that containment deposition
converges to the bed porosity and the *deposited* ε field — not an analytic constant —
drives the drag.

**`config.toml` (ε = 0.40, the canonical bed; the one wired into the harness):**

| observable | pass band | current result | verdict |
|---|---|---|---|
| Ergun rel. err over `Re_p ∈ [1.11, 444.44]` | ≤ 25 % | **5.629 % – 19.781 %** | PASS |
| non-tautology: sweep must span both ends | `Re_p ≤ 5` and `≥ 100` | **[1.11, 444.44]** | PASS |
| regime gate | ε ≤ 0.8 | **0.400** | PASS |
| deposition fidelity `\|ε_cell − ε_bed\|/ε_bed` | ≤ 5 % | **0.00 %** | PASS |
| negative control (corrupted ε-power seam) | must exceed 25 % | **199.5 %** | PASS (fails as required) |
| two-way momentum residual | ≤ 1e-6 | **5.55e-13** | PASS |

**`config_eps50.toml` (ε = 0.50, the porosity-scaling companion):**

| observable | pass band | current result | verdict |
|---|---|---|---|
| Ergun rel. err over `Re_p ∈ [1.33, 533.33]` | ≤ 25 % | **5.231 % – 19.737 %** | PASS |
| negative control | must exceed 25 % | **139.5 %** | PASS (fails as required) |
| two-way momentum residual | ≤ 1e-6 | **7.18e-13** | PASS |

![fixed-bed Ergun relative error](fixed_bed_ergun/plots/ergun_relative_error.png)

*Macdonald-seam pressure drop vs the Ergun reference across the Reynolds sweep, the 25 %
pass line, and the corrupted-ε-power negative control. Latest run: PASS (ε = 0.40). The
committed figure regenerates byte-identically.*

**Honest read.**

- The whole error curve is algebra — see the tier preamble. No mesh, timestep, or
  integrator choice can move it.
- `deposition fidelity = 0.00 %` is exact because the packing is a perfect FCC lattice
  commensurate with the mesh, so every cell receives the same integer number of beads.
  Any real (poured, polydisperse, or wall-bounded) packing would make this number
  nonzero, and this gate therefore says nothing about deposition under realistic
  packings. It is the easiest possible case for the binning it is meant to test.
- **The ε = 0.50 config is not in `examples/manifest.toml` or `examples/run.sh`.**
  It passes when run by hand (verified above), but no harness or CI path executes it, so
  the porosity-scaling argument its own header comment makes — that matching at two
  porosities is what pins the ε³ reduction — is not actually enforced anywhere. Its
  header also refers to a companion file `fixed_bed_ergun_eps40.toml` that does not
  exist (the ε = 0.40 case is `config.toml`).
- The bed is static: particles are never integrated, so no DEM dynamics, no contacts, and
  no bed rearrangement are exercised.
- No experimental pressure-drop data is used anywhere. Ergun's own fit scatter against
  its source data is not represented in the band.

## `fluidized_bed_umf` — Wen & Yu (1966) minimum fluidization velocity

**Tier:** Correlation-vs-correlation (Macdonald 1979 measured, Wen & Yu 1966 reference).
**References:** C. Y. Wen and Y. H. Yu, *AIChE J.* 12(3):610–612 (1966); Macdonald et al.
(1979); Ergun (1952) as a reported bracket only. Full citations in
[`fluidized_bed_umf/data/references.md`](fluidized_bed_umf/data/references.md).
**Harness:** `examples/manifest.toml` id `fluidized_bed_umf`, mode `full`.
**Result source:** **run** (exit 0).

4096 × 1 mm, 2500 kg/m³ beads (glass/sand, Geldart B) at ε = 0.40 are integrated by
`soil_verlet` under gravity plus the seam load, in an imposed upward air stream, on a
2 × 2 × 4 gas mesh. The bed's centre-of-mass acceleration `a_z(U)` is measured from the
integration over 20 coupled steps of `dt = 5e-5 s` (t = 1 ms); `U_mf` is found by
bisection on the live net seam force, and cross-checked against the zero crossing of the
integrated `a_z` sweep. `Ar = 90 789.7`.

| observable | pass band | current result | verdict |
|---|---|---|---|
| `\|U_mf,seam − U_mf,Wen&Yu\|/U_mf,Wen&Yu` | ≤ 15 % | **4.51 %** (0.51375 vs 0.53804 m/s) | PASS |
| non-tautology floor on that error | > 1 % | **4.51 %** | PASS |
| dynamic onset (integrated `a_z` zero crossing) | within 5 % of the seam value, sign-monotone | **0.51350 m/s** (0.05 %) | PASS |
| two-way handoff `\|a_z,meas − a_z,force\|/g` | ≤ 0.030 | **0.0164** | PASS |
| regime gate | ε ≤ 0.5 | **0.400** | PASS |
| deposition fidelity | ≤ 2 % | **0.00 %** | PASS |
| negative control A (omit ∇P) | must exceed 15 % | **+80.4 %** (0.9707 m/s) | PASS (fails as required) |
| negative control B (ε-power bug) | must exceed 15 % | **−53.2 %** (0.2520 m/s) | PASS (fails as required) |
| two-way momentum residual | ≤ 1e-6 | **9.31e-14** | PASS |

Reported brackets (not gates): Ergun exact balance 0.56078 m/s (+4.23 % vs Wen & Yu),
Macdonald exact balance 0.51375 m/s (−4.51 %).

![fluidized-bed U_mf vs Wen & Yu](fluidized_bed_umf/plots/umf_wen_yu.png)

*Measured bed acceleration vs superficial velocity, the live-seam `U_mf`, the Wen & Yu
reference, the 15 % band, and the two negative-control shifts. Latest run: PASS.*

![U_mf validation summary](fluidized_bed_umf/plots/umf_validation.png)

**Honest read.**

- **The gated number is the Macdonald closed form.** Measured 0.51375 m/s *is* the
  printed Macdonald exact balance 0.51375 m/s — the example says as much
  (`<- the seam should measure this`). The 4.51 % is the Macdonald-vs-Wen-&-Yu constant
  offset. What the coupled run adds is that the live seam plus the Verlet integrator
  reproduce that algebraic balance; that is assembly verification.
- **Wen & Yu's own scatter is ≈34 %**, far wider than the 15 % band. Passing at 4.51 % is
  therefore not evidence of 4.51 % physical accuracy; it is evidence that two
  Ergun-family correlations agree with each other.
- **There are no contact forces.** `seam::bed_force` sets
  `force = m·g + F_fluid` — nothing else. The DEM side has no contact model, no friction,
  and no bonds, so grains can freely interpenetrate and the "bed" has no granular
  mechanics. This is why the measurement window is 20 steps (1 ms, motion negligible) and
  why ε is held at the prescribed packing value: the configuration cannot be run long
  enough for the bed to rearrange. A genuine fluidized bed is exactly the regime this
  omission invalidates.
- **Only onset is measured.** No bed expansion, no bubbling, no `ΔP(U)` hysteresis, no
  Richardson–Zaki expansion index, no comparison with any measured bed.
- The handoff and deposition numbers are verification, not validation.

## `adaptive_umf_strategy` — coupling cadence near `U_mf`

**Tier:** Correlation-vs-correlation for the science anchor; the strategy comparison is
**verification** (see [`VERIFICATION.md`](VERIFICATION.md#macro-coupling-interval-residual-convergence)).
**Reference:** Wen & Yu (1966), as above;
[`adaptive_umf_strategy/data/references.md`](adaptive_umf_strategy/data/references.md).
**Harness:** `examples/manifest.toml` id `adaptive_umf_strategy`, mode `full`.
**Result source:** **run** (exit 0).

A reduced 512-bead FCC bed (2 × 2 × 4 mesh, `d/dx = 0.330`, ≈32 beads/cell) runs the same
live force balance as `fluidized_bed_umf`, then repeats it under three macro-coupling
strategies: one-shot explicit, fixed 4-way subcycling, and residual-gated subcycling over
candidates {1, 2, 4, 8}.

| observable | pass band | current result | verdict |
|---|---|---|---|
| `U_mf` seam vs Wen & Yu | ≤ 15 % | **4.51 %** (0.51375 vs 0.53804 m/s) | PASS |
| dynamic `U_mf`, all three strategies | within 5 % of the seam value | **0.51350 m/s** each (4.56 % vs Wen & Yu) | PASS |
| residual-gated worst residual | ≤ 0.015 g | **0.0133 g** | PASS |
| residual improvement vs fixed explicit | ≥ 1.5× | **5.25×** | PASS |
| deposition fidelity | ≤ 2 % | **0.00 %** | PASS |
| negative controls (omit ∇P / ε-bug) | must exceed 15 % | **+80.4 % / −53.2 %** | PASS |
| two-way momentum residual | ≤ 1e-6 | **1.21e-14** | PASS |

Reported per-strategy worst residuals: `fixed_explicit` 0.0699 g, `fixed_subcycle_4`
0.0213 g, `residual_gated` 0.0133 g (max substeps 8).

![adaptive UMF strategy](adaptive_umf_strategy/plots/adaptive_umf_strategy.png)

*Fluidization onset anchored to Wen & Yu with the macro-interval residual for the three
cadences. Latest run: PASS. The committed `adaptive_umf_strategy.csv` reproduces
byte-identically.*

**Honest read.**

- The scientific content is identical to `fluidized_bed_umf` and inherits every weakness
  there: no contacts, onset only, correlation-vs-correlation, and a gated number equal to
  the Macdonald closed form. All three strategies return the *same* dynamic `U_mf` to five
  digits, which is the point — but it also means the science gate cannot discriminate
  between them.
- The discriminating result (5.25× residual reduction) is a statement about the coupling
  schedule, not about fluidization, and is not compared to any published partitioned-
  coupling study. No independent reference exists for it in this repo.
- The bed is 8× smaller than `fluidized_bed_umf`'s and the mesh is twice as coarse
  relative to the bead (`d/dx = 0.330` vs 0.165), so the unresolved-regime assumption is
  weaker here than in the case it borrows its reference from.
- `residual_gated` reaches 8 substeps at two of seven velocities, i.e. the 0.015 g gate
  is near the edge of the configured candidate ladder; a stricter tolerance would exhaust
  the ladder rather than converge.

---

# Tier 3 — Resolved immersed body against published theory

## `cfd_ibm_fiber` — Tirado & García de la Torre slender-body drag anisotropy

**Tier:** Published theory (drag anisotropy of a rod, aspect ratio p = 5) + Analytical
(Archimedes buoyancy).
**Reference:** M. M. Tirado and J. García de la Torre, slender-body translational
friction ratio for a rigid rod, `r_theory = 1.2772` at `p = L/d = 5`; Archimedes
`F = ρ_f g V_union` for the hydrostatic stage.
**Harness:** `examples/manifest.toml` id `cfd_ibm_fiber`, mode `full`.
**Result source:** **run** on 2026-12-26 on the pins of that date, and on the last green CI pins with
the unused `muscl` key removed from `config.toml`. With that key those pins stop with
`unknown field muscl`, exit 101, so the config as it was then did not run on them.
The run length was then raised from 1600 to 51200 stages, with every band unchanged; that run took
3847 s on one core of a busy x86_64 Linux machine. A second run printed the same output, inside a
`./examples/run.sh full` that took 2846 s in all. **Status: PASS** on the settled result.

A 5-bead DIRT BPM bonded-sphere chain (`dirt_bond::auto_bond_touching`) is immersed in
the gas through the 3-D ghost-cell IBM with 240 Fibonacci surface markers per bead. Stage
1 checks the multi-sphere surface-load handoff against an exact analytic hydrostatic
field; stage 2 measures `r = F_⊥/F_∥` at `Re_d ∈ {0.25, 0.5}` against the Tirado ratio,
with a single-bead control and an `r = 1` isotropic control that the gate must reject.
This example does **not** use the `dem_cfd` crate; resolved IBM is a different pattern.

| observable | pass band | previous record | 1600 stages, both pin sets | 51200 stages |
|---|---|---|---|---|
| Stage 1 recovered union volume | ≤ 3 % | not recorded | 0.03 % | **0.03 %** |
| Stage 1 buoyancy vs Archimedes | ≤ 3 % | 1.21 % | 1.21 % | **1.21 %** |
| Stage 1 uniform-pressure null `\|F_uniform\|/\|F_hydro\|` | ≤ 1e-6 | 4.3e-11 | 4.3e-11 | **4.3e-11** |
| Stage 1 single-bead control | must exceed 3 % | fails as required | 80 % off, fails as required | **80 %** off, fails as required |
| Stage 2 `\|r_low − r_theory\|/r_theory` | ≤ 8 % | 2.55 % (1.3098 vs 1.2772) | 6.95 % (1.1884 vs 1.2772) | **2.63 %** (1.2436 vs 1.2772) |
| Stage 2 steady plateau peak-to-peak | ≤ 2 % | 1.74 % | 1.42 % | **0.06 %** |
| Stage 2 isotropic null `r = 1` | must be rejected by ≥ 15 % margin | rejected | rejected | **rejected** |

![fiber validation](cfd_ibm_fiber/plots/fiber_validation.png)

*The settled ratio at both Reynolds numbers and the exact load check, from the 51200-stage run.
Latest run: PASS.*

**Why the 1600-stage ratio moved.** dev_field_efvm `995ab9be` raised the diffusivity in the time-step limit
from `nu` to `max(4/3 nu, gamma nu / Pr)`, which is 1.944 `nu` for air. The run is a fixed number
of Runge-Kutta stages, so the smaller step covers less physical time. With other limits in a local
copy:

| diffusivity in the limit | ratio at `Re_d = 0.25` | error | worst peak-to-peak |
|---|---|---|---|
| `max(4/3 nu, gamma nu / Pr)`, as pinned | 1.1884 | 6.95 % | 1.42 % |
| `4/3 nu`, conduction term removed | 1.2490 | 2.20 % | 1.24 % |
| `nu`, the whole old limit restored | 1.3091 | 2.50 % | 1.76 % |

**Why 51200 stages.** With only the number of stages changed:

| stages | ratio at `Re_d = 0.25` | error (band 8 %) |
|---|---|---|
| 1600 (previous length) | 1.188 | 6.95 % |
| 6400 | 1.578 | 23.5 % |
| 25600 | 1.252 | 2.0 % |
| 38400 | 1.245 | 2.5 % |
| 51200 (committed) | 1.244 | 2.6 % |

The broadside drag passes through a minimum near stage 1600, which the peak-to-peak gate reads as
a plateau, so the earlier PASS was transient. In the committed run:

| run | drag, mean over the last 10 % | peak-to-peak (band 2 %) | within 1 % of the final drag after | within 0.1 % after |
|---|---|---|---|---|
| `Re_d = 0.25` broadside | 3684.06 N | 0.02 % | stage 24000 | stage 36000 |
| `Re_d = 0.25` end-on | 2962.33 N | 0.06 % | stage 18400 | stage 33600 |
| `Re_d = 0.5` broadside | 2028.30 N | 0.00 % | stage 9200 | stage 20000 |
| `Re_d = 0.5` end-on | 1463.40 N | 0.04 % | stage 7600 | stage 38800 |

**Honest read.**

- The ratio still depends on the Reynolds number: 1.2436 at `Re_d = 0.25` and 1.3860 at 0.5, while
  the theory is for `Re_d = 0`. Two points do not fix that limit, but a straight line through them
  gives 1.10, which is 14 % below the theory. The PASS holds at `Re_d = 0.25` only.
- The length is a number of stages, not a physical time. A change of time step or mesh changes
  the time covered, and the drag must then be checked for settling again.
- The check is a *ratio* at the lowest configured Reynolds number, chosen
  precisely so first-order IBM staircase anisotropy, finite-domain confinement, and the
  low-Mach offset cancel between the two orientations. The absolute drag on the fiber is
  never validated against anything, and the 8 % band is wide enough to accommodate
  `d/dx = 4`, a resolution well below what a slender-body study would use.
- The second configured Reynolds number (`Re_d = 0.5`) is reported as an inertial trend
  check and is not gated: it is 8.5 % from the theory, just outside the 8 % band.
- The reference is a theory for a rigid rod; the simulated body is a BPM bonded chain of
  five touching spheres whose surface is a bumpy union, not a cylinder.

---

# Summary table

| Example | Reference | Tier | Pass band | Current result | Status / main gap |
|---|---|---|---|---|---|
| `settling_sphere` | Stokes (1851) closed form | Analytical | 6 % | 2.79 % (**run**, exit 0) | PASS; band 6 % is wider than the 3.6 % SN-vs-Stokes offset it should resolve, and the sharper 0.82 % SN balance is printed but not gated; single point at Re = 0.13 |
| `fixed_bed_ergun` (ε = 0.40) | Ergun (1952) | Correlation-vs-correlation | 25 % | 5.63–19.78 % (**run**, exit 0) | PASS; error curve reproduced exactly by closed-form arithmetic — assembly gate, not physics; static bed, perfect FCC lattice |
| `fixed_bed_ergun` (ε = 0.50) | Ergun (1952) | Correlation-vs-correlation | 25 % | 5.23–19.74 % (**run**, exit 0) | PASS but **not in the manifest or `run.sh`**, so the two-porosity ε³ argument is unenforced |
| `fluidized_bed_umf` | Wen & Yu (1966) | Correlation-vs-correlation | 15 % | 4.51 % (**run**, exit 0) | PASS; gated value equals the Macdonald closed form; **no contact forces at all**; onset only over 1 ms; Wen & Yu's own scatter is ≈34 % |
| `adaptive_umf_strategy` | Wen & Yu (1966) | Correlation-vs-correlation | 15 % | 4.51 % (**run**, exit 0) | PASS; inherits every `fluidized_bed_umf` weakness; the 5.25× residual result has no external reference |
| `cfd_ibm_fiber` | Tirado & García de la Torre; Archimedes | Published theory + Analytical | 8 % ratio, 3 % buoyancy | 2.63 % / 1.21 % (**run** 2026-12-26, 51200 stages) | PASS on a settled result; the ratio depends on the Reynolds number (1.244 at 0.25, 1.386 at 0.5) and only the lower one is gated; ratio-only check at `d/dx = 4` |
| `hello_dem_cfd` | none | teaching example | none | runs, exit 0 (prints `0.013051 m`) | Not a validation; no gate, no reference |
| `routed_dem_cfd` | none | MPI demonstration | internal asserts | exit 0 local and under `-np 5` | Verification only — see [`VERIFICATION.md`](VERIFICATION.md) |
| `implicit_added_mass` | analytic fixed point of a manufactured map | numerical | 1e-9 / 1e-10 | PASS (**run**, exit 0) | Deliberately **not** in this document: the interface map `v_tilde = −3v + 1` is manufactured, not physical. See [`VERIFICATION.md`](VERIFICATION.md#outer-coupling-iteration-convergence-aitken) |

---

# Missing validation

Ranked by how much physics the repo *implements and relies on* with no independent
reference behind it. Each line is emitted as a `FOLLOWUP` so the planner can turn it into
a benchmark goal. Sibling benchmarks for the same physics were located with
`~/projects/repo-atlas/bin/atlas similar dev_couple_dem_cfd <path> --other-repos`.

**1. No cross-code comparison anywhere.** This is the largest single gap. DIRT's ledger
leans on LAMMPS for exactly this reason; nothing in this repo has ever been compared with
an independently written DEM-CFD solver. CFDEM/LIGGGHTS and MFiX both ship the
`fluidized_bed_umf` and `fixed_bed_ergun` problems as tutorials.

```
FOLLOWUP: bench_dem_cfd_crosscode_umf — stand up a CFDEM (or MFiX) run of the same 1 mm / 2500 kg/m3 / eps=0.40 bed and gas as examples/fluidized_bed_umf/config.toml, compare U_mf, the a_z(U) curve and the bed pressure drop point-by-point against the dev_couple_dem_cfd seam, commit the external solver's input deck and raw output under data/ with provenance, and pre-register the agreement band before looking at the result. Highest priority: the repo currently has no cross-code evidence of any kind, and every existing band compares one published correlation against another.
```

**2. The dilute drag closure is never tested above Re ≈ 1.** `beta_gidaspow` +
`cd_schiller_naumann` is behind every point-particle force the repo computes (it is what
`DemCfdCouplingPlugin::for_air` installs), and the only gate on it is a single Stokes-limit
point at Re = 0.13 where the SN correction is sub-4 %. The sibling
`dev_field_efvm/examples/sphere_drag_validation` tests `C_d` at Re = 20 (2.66 % vs
Schiller–Naumann) through the resolved path and is the obvious model to transcribe.

```
FOLLOWUP: bench_dem_cfd_drag_curve — add examples/bench_dem_cfd_drag_curve/ sweeping a single unresolved sphere over Re_p in [0.1, 500] through seam::point_particle_exchange and gating the extracted C_d against the Schiller-Naumann and Clift-Gauvin standard drag curves with a band set from the correlations' published scatter, not from the measured values; include a deliberately-wrong exponent as a negative control, a sweep.py that regenerates the committed plot, and PASS/FAIL per sweep point. Transcribe the protocol from dev_field_efvm/examples/sphere_drag_validation (Cd 2.5402 vs SN 2.6095 at Re=20).
```

**3. The void-fraction (ε) dependence of the drag has no reference outside the
Ergun family.** ε enters as ε³ and is the single most leveraged input in the force
assembly, yet it is only ever checked by comparing Macdonald (180/1.8) with Ergun
(150/1.75) — two fits of the same 1950s data set. The modern independent references are
Di Felice (1994) and the lattice-Boltzmann/DNS correlations of Hill–Koch–Ladd (2001) and
Beetstra et al. (2007).

```
FOLLOWUP: bench_dem_cfd_voidage_drag — add examples/bench_dem_cfd_voidage_drag/ sweeping eps in [0.4, 0.95] at fixed Re_p and comparing the assembled interphase force with the Di Felice (1994) and Beetstra et al. (2007) DNS-derived drag correlations, which share no constant with the Ergun family; commit the digitized reference tables under data/ with provenance and uncertainty, pre-register the band, and record FAIL honestly if Macdonald departs from the DNS correlations in the intermediate-voidage range, since that departure is itself the finding.
```

**4. The fluidized bed has no granular mechanics.** `seam::bed_force` is
`force = m·g + F_fluid`; there is no contact model, no friction, and no bond on the DEM
side of any validated gate. The repo depends on `soil_verlet` only. Consequently nothing
validates bed expansion, bubbling, `ΔP(U)` hysteresis, or any dynamic fluidization
observable, and the existing gates must be kept to a 1 ms window to stay valid.

```
FOLLOWUP: bench_dem_cfd_bed_expansion — add examples/bench_dem_cfd_bed_expansion/ coupling a real contact-bearing DEM bed (dirt_contact through the dem_cfd seam, or soil with a Hooke/Hertz pair style) to the gas and validating bed expansion against the Richardson-Zaki (1954) expansion index n(Ar, Re_t) and the measured dP(U) hysteresis loop across minimum fluidization; pre-register the band from the published RZ correlation scatter and run long enough for the bed to rearrange. Blocked on deciding whether the DEM side of dem_cfd may depend on a contact model; report as a finding if the seam cannot host one from outside.
```

**5. The gas field is imposed, not solved, in every bed gate.** `impose_interstitial_velocity`
overwrites the momentum of every interior cell each pass, so the CFD solver's own
pressure–velocity solution plays no part in the gated numbers: the "measured" pressure
drop is assembled from the closure rather than read out of a solved field. The one gate
that does let the solver evolve its state is the routed MPI trajectory test, which checks
conservation rather than a field.

```
FOLLOWUP: bench_dem_cfd_solved_pressure_drop — add examples/bench_dem_cfd_solved_pressure_drop/ driving the packed bed with real inlet/outlet boundary conditions instead of impose_interstitial_velocity, measuring dP across the bed from the SOLVED pressure field, and gating that against Ergun (1952) and against the closure-assembled value from fixed_bed_ergun; the gap between the two is the quantity of interest. This is the only way any bed gate in this repo can become sensitive to mesh resolution or timestep.
```

**6. Added mass and unsteady forces are validated only through a manufactured map.**
`implicit_added_mass` uses `v_tilde = −3v + 1`, chosen for its spectral radius, not for
any physical added-mass coefficient. No gate checks the sphere added-mass coefficient
`C_m = 1/2`, the pressure-gradient force, or the Basset history term against the
Maxey–Riley equation or the impulsively-started-sphere closed form.

```
FOLLOWUP: bench_dem_cfd_added_mass_coefficient — add examples/bench_dem_cfd_added_mass_coefficient/ validating the seam's unsteady force terms against the Maxey-Riley equation for an impulsively-accelerated sphere: gate the extracted added-mass coefficient against the analytic C_m = 0.5 for a sphere in an unbounded fluid, and the early-time velocity history against the closed-form solution including the pressure-gradient term, with a no-added-mass negative control. Replaces the manufactured a = -3 map as the only added-mass evidence.
```

**7. Particle–particle hydrodynamic interaction is untested.** The resolved IBM path can
immerse multiple bodies, and the sibling `dev_field_efvm/examples/dkt_sedimentation`
already gates drafting–kissing–tumbling, but no gate in this repo exercises two
hydrodynamically interacting grains — the regime where the unresolved point-particle
approximation breaks.

```
FOLLOWUP: bench_dem_cfd_dkt_two_sphere — add examples/bench_dem_cfd_dkt_two_sphere/ validating two settling spheres against the published drafting-kissing-tumbling sequence (Feng/Hu/Joseph, and the Fortes-Joseph-Lundgren experiments), transcribing the phase gates from dev_field_efvm/examples/dkt_sedimentation; run it through BOTH the resolved IBM path and the unresolved point-particle seam and report the regime where the unresolved closure stops reproducing the sequence. That boundary is currently undocumented anywhere in the repo.
```

**8. Lift, torque and rotational coupling are absent, and that is not written down.**
`point_particle_exchange` computes drag plus a pressure-gradient/buoyancy term and nothing
else — no Saffman lift, no Magnus lift, no rotational drag torque — while the DEM side
integrates rotation. No document states the omission as a modelling limit.

```
FOLLOWUP: doc_dem_cfd_force_model_scope — document, in crates/dem_cfd/src/drag.rs and examples/VALIDATION.md, exactly which interphase force terms the seam implements (drag, pressure-gradient/buoyancy) and which it omits (Saffman lift, Magnus lift, rotational drag torque, Basset history, added mass in the unresolved path), with the regime in which each omission matters; then decide whether any should be added, and if so open a benchmark goal against its analytic reference (Saffman 1965, Rubinow-Keller 1961). No code change in this goal.
```

**9. `cfd_ibm_fiber` does not establish the zero-Reynolds limit.** It is the only entry in the
ledger with a published theory behind it, and that theory is for `Re_d = 0`.

```
FOLLOWUP: stokes_limit_for_cfd_ibm_fiber — run examples/cfd_ibm_fiber at two or more Reynolds numbers below 0.25 until the drag has settled, extrapolate the ratio to zero, and compare that with the theory. Repeat one point on a finer mesh and in a larger box, and set the run length as a physical end time so that a change of time step cannot move the result.
```

**10. No experimental data appears anywhere in the repository.** Every reference is a
correlation or a closed form. There is no `data/` directory holding digitized
measurements, no provenance file for an experimental series, and therefore no entry whose
failure would indicate a disagreement with a physical measurement.

```
FOLLOWUP: bench_dem_cfd_muller2008_mri_bed — add examples/bench_dem_cfd_muller2008_mri_bed/ against a measured fluidized bed: digitize the Muller et al. (2008) MRI time-averaged voidage and particle-velocity profiles (or the Goniva et al. 2012 CFDEM benchmark bed), commit the digitized series under data/ with provenance and stated uncertainty, freeze the error metric before inspecting results, and report the comparison with no band widening. Blocked on items 1 and 4; this is the first entry that would make any gate here sensitive to real data.
```
