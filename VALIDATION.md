# Validation — dev_couple_dem_cfd

The validation ledger now lives next to the examples it describes, following DIRT's
layout, and is split into two documents:

- **[`examples/VALIDATION.md`](examples/VALIDATION.md)** — scientific validation only:
  analytical, published-theory, published-correlation and cross-code references. Each
  entry gives its evidence tier, reference, pass band, current result (stating whether it
  was run or carried over), and an honest statement of where the check is weak. It ends
  with a ranked **Missing validation** section.
- **[`examples/VERIFICATION.md`](examples/VERIFICATION.md)** — numerical convergence,
  discrete conservation, reproducibility, MPI correctness, API contracts, and build
  hygiene. These are release gates, not evidence about physics.

Reproduce with `./validation/run.sh` (smoke) or `./validation/run.sh full`; the machine
inventory is [`validation/manifest.toml`](validation/manifest.toml).

Headline, re-measured 2026-11-28 against upstream `main` (grass `becbc61e`, soil
`3c274b68`, field `6c564f2e`, dev_field_efvm `f567d547`):

| gate | reference | pass band | result |
|---|---|---|---|
| `settling_sphere` | Stokes (1851) | 6 % | 2.78 % — PASS |
| `fixed_bed_ergun` | Ergun (1952) | 25 % | 5.63 – 19.78 % — PASS |
| `fluidized_bed_umf` | Wen & Yu (1966) | 15 % | 4.51 % — PASS |
| `adaptive_umf_strategy` | Wen & Yu (1966) | 15 % | 4.51 % — PASS |
| `implicit_added_mass` | analytic fixed point (verification) | 1e-9 / 1e-10 | PASS |
| `cfd_ibm_fiber` | Tirado & García de la Torre | 8 % | **WITHHELD** — exit 101, does not build |

`./validation/run.sh` (smoke) exits **0**; `./validation/run.sh full` exits **101** at
`cfd_ibm_fiber`, by design rather than skipping it. The cause is a dirt/soil dependency pin
skew that no change confined to this repo can fix — see
[`examples/VALIDATION.md`](examples/VALIDATION.md#cfd_ibm_fiber--tirado--garcía-de-la-torre-slender-body-drag-anisotropy).

**Read the honest reads, not just the table.** Several of these pass bands compare one
published correlation with another, and the gated numbers are reproduced exactly by
closed-form arithmetic with no simulation in the loop. `examples/VALIDATION.md` documents
which, and why that makes them sharp assembly gates rather than physical validation.
