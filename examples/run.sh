#!/usr/bin/env bash
# dev_couple_dem_cfd validation harness — DEM<->CFD interphase-drag couplings.
#
#   ./examples/run.sh          # smoke: fast coupling gates (every CI push/PR)
#   ./examples/run.sh full     # smoke + heavier bed/fiber gates (scheduled / on-demand)
#
# Each gate checks the live drag seam against a literature reference with an
# independent closure + a negative control (see examples/VALIDATION.md). Every runnable
# example lives under examples/<name>/ (no crate-embedded examples).
set -euo pipefail
cd "$(dirname "$0")/.."
MODE="${1:-smoke}"

echo "=== dev_couple_dem_cfd validation set (mode=$MODE) ==="

# --- Smoke gate: fast point-particle seam vs a closed-form reference. ---

# Stokes terminal velocity, low-Reynolds settling sphere through the drag seam.
cargo run --release --example settling_sphere -- examples/settling_sphere/config.toml

# Dense added-mass interface map: explicit seam diverges, Aitken outer iteration converges.
cargo run --release --example implicit_added_mass -- examples/implicit_added_mass/config.toml

if [ "$MODE" = "full" ]; then
  # --- Full gates: heavier bed/fiber couplings. Scheduled / on-demand only. ---

  # Ergun (1952) packed-bed pressure drop across a Reynolds sweep (MacDonald control).
  cargo run --release --example fixed_bed_ergun -- examples/fixed_bed_ergun/config.toml

  # Wen & Yu (1966) minimum fluidization via live net-force bisection (neg controls).
  cargo run --release --example fluidized_bed_umf -- examples/fluidized_bed_umf/config.toml

  # Coupling cadence near U_mf: explicit vs subcycled/residual-gated macro steps.
  cargo run --release --example adaptive_umf_strategy -- examples/adaptive_umf_strategy/config.toml

  # Resolved DIRT bonded-clump fiber in the gas: Archimedes + Tirado slender-body drag.
  # This is the one resolved-IBM gate, so it needs the feature that pulls in the
  # DIRT bonded-particle deps; without it cargo refuses to run the example at all
  # (`required-features = ["resolved-ibm"]` in Cargo.toml).
  cargo run --release --features resolved-ibm --example cfd_ibm_fiber -- examples/cfd_ibm_fiber/config.toml
fi

echo "=== all dev_couple_dem_cfd validation gates passed (mode=$MODE) ==="
