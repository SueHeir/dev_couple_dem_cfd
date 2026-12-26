//! The `grass_multi` seam scaffold: the resources that cross the SOIL↔FIELD
//! namespace boundary, the CFD sub-App base builder, the dynamic two-way coupling
//! systems + parent schedule, and small accessors for poking sub-App resources
//! from the driver. A case supplies only its own force model (the seam *system*)
//! and, if its topology differs (e.g. a static packed bed), its own schedule.

use std::any::{Any, TypeId};
use std::collections::HashMap;

use cfd_boundary::BoundaryRegistry;
use cfd_eos::{Eos, EosResource, IdealGas, Viscosity};
use cfd_ibm::coupling::{
    self, beta_gidaspow, cd_schiller_naumann, deposit_void_fraction, particle_reynolds,
    InterphaseForces, ParticleKinematics, ParticleSet,
};
use cfd_ibm::wrapped_axes;
use cfd_solver::{CfdStatePlugin, IdealGasPlugin, LocalTimeStepActive, RkStage, SolverState};
use cfd_state::{CfdState, ConsVar, PrimVar};
use field_core::{
    FieldDefaultPlugins, FieldRegistry, FvMesh, MeshScheduleSet, StructuredMesh, UniformMesh,
    UniformMeshConfig, Vec3,
};
use grass_app::prelude::*;
use grass_multi::{
    namespace, tick_n_times, tick_subapp, Multi, MultiAppExt, MultiRes, OuterIterStopPlugin,
    SubApps,
};
use grass_scheduler::prelude::*;
use grass_scheduler::{Res, ResMut};
use soil_core::{
    apply_permutation_in_place, register_atom_data_in_app, Accum, Atom, AtomData, AtomDataRegistry, ParticleSimScheduleSet, ParticleStore,
    Real,
};
use soil_verlet::VelocityVerletPlugin;

use crate::config::GasCfg;
use crate::drag::SeamMode;

/// Matches `IdealGas::air()`.
pub const R_GAS: f64 = 287.058;

// ─── Seam resources shared across the namespace boundary ─────────────────────

/// Total fluid force on each grain (drag + optional ∇P buoyancy + hydrostatic), FIELD→SOIL.
///
/// A SOIL column, so a force stays with its grain through sorting, migration and removal. A
/// grain inserted after the exchange has none until the next one. Restart files leave it out,
/// because the first exchange after a restart computes it again.
#[derive(Clone, Debug, Default)]
pub struct FluidForces {
    pub f: Vec<Vec3>,
}

impl AtomData for FluidForces {
    fn as_any(&self) -> &dyn Any {
        self
    }

    fn as_any_mut(&mut self) -> &mut dyn Any {
        self
    }

    fn snapshot(&self) -> Box<dyn AtomData> {
        Box::new(self.clone())
    }

    fn len(&self) -> usize {
        self.f.len()
    }

    // SAFETY: the caller keeps the rows of all columns aligned, as `AtomData` requires.
    unsafe fn push_default(&mut self) {
        self.f.push([0.0; 3]);
    }

    // SAFETY: as for `push_default`.
    unsafe fn truncate(&mut self, n: usize) {
        self.f.truncate(n);
    }

    // SAFETY: as for `push_default`.
    unsafe fn swap_remove(&mut self, i: usize) {
        self.f.swap_remove(i);
    }

    fn pack(&self, i: usize, buf: &mut Vec<f64>) {
        buf.extend_from_slice(&self.f[i]);
    }

    // SAFETY: as for `push_default`.
    unsafe fn unpack(&mut self, buf: &[f64]) -> usize {
        self.f.push([buf[0], buf[1], buf[2]]);
        3
    }

    // SAFETY: as for `push_default`.
    unsafe fn apply_permutation(&mut self, perm: &[usize], n: usize) {
        apply_permutation_in_place(&mut self.f, perm, n, &mut Vec::new());
    }

    fn in_restart_buffers(&self) -> bool {
        false
    }
}

/// Tags of the grains last exported to the gas, in the order of the [`ParticleSet`].
#[derive(Clone, Debug, Default)]
pub struct ExportedGrains {
    pub tag: Vec<u32>,
}

/// Give a DEM sub-App the [`FluidForces`] column and [`ExportedGrains`], unless it has them.
pub fn install_fluid_forces(dem: &mut App) {
    let installed = dem
        .get_resource_ref::<AtomDataRegistry>()
        .is_some_and(|registry| registry.get::<FluidForces>().is_some());
    if !installed {
        register_atom_data_in_app(dem, FluidForces::default());
        dem.add_resource(ExportedGrains::default());
    }
}

/// Body acceleration (gravity) applied to the bed atoms on the SOIL side.
#[derive(Clone, Copy)]
pub struct BodyAccel {
    pub g: Vec3,
}

/// Imposed superficial velocity for the current pass (world axes), set by the
/// driver; the FIELD side turns it into the interstitial gas velocity `U/ε`.
#[derive(Clone, Copy, Default)]
pub struct Superficial {
    pub u: Vec3,
}

/// Radius handed to the exported particle kinematics.
#[derive(Clone, Copy)]
pub struct ParticleSpec {
    pub radius: f64,
}

/// Static seam context on the FIELD sub-App: gas transport, bed porosity ε (for
/// the superficial↔interstitial conversion `u_g = U/ε`), gravity (hydrostatic
/// buoyancy), the coupling timestep, and the current [`SeamMode`]. Bundled so a
/// seam system stays within the scheduler's parameter-count limit.
#[derive(Clone, Copy)]
pub struct SeamCtx {
    pub mu: f64,
    pub rho: f64,
    /// Bed porosity ε = 1 − Σ V_p / V_bed.
    pub eps: f64,
    /// Gravity (for the hydrostatic buoyancy term); `[0,0,0]` for a static bed.
    pub g: Vec3,
    pub dt: f64,
    pub mode: SeamMode,
}

namespace!(pub DemNs = "dem");
namespace!(pub CfdNs = "cfd");

// ─── FIELD sub-App base ──────────────────────────────────────────────────────

/// Build the CFD sub-App with the standard plugins (uniform mesh, ideal-gas state,
/// constant viscosity) and the seam resources every case reads/writes
/// (`SeamCtx`, `Superficial`, `ParticleSet`, `InterphaseForces`). The caller adds
/// its own seam *system* (the force model) and result resource, e.g.
/// `app.add_resource(MyResult::default()); app.add_update_system(my_seam, MeshScheduleSet::Output);`.
pub fn build_cfd_base(gas: &GasCfg, mesh_cfg: UniformMeshConfig, ctx: SeamCtx) -> App {
    let (rho, p) = (gas.rho, gas.p);
    let t = p / (rho * R_GAS);
    let init = move |_x: Vec3| {
        let eos = IdealGas::air();
        eos.prim_to_cons(&PrimVar::new(rho, 0.0, 0.0, 0.0, p, t))
    };
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh_cfg })
        .add_plugins(CfdStatePlugin::new(init))
        .add_plugins(IdealGasPlugin);
    app.add_resource(Viscosity::Constant(gas.mu));
    app.add_resource(ctx);
    app.add_resource(Superficial::default());
    app.add_resource(ParticleSet::default());
    app.add_resource(InterphaseForces::default());
    app
}

// ─── SOIL sub-App: a freely-moving (integrated) bed ──────────────────────────

/// `Force` phase: force = m·gravity + the per-particle fluid load from the seam.
// Casts bridge soil's precision-generic `Real` to the CFD side's fixed `f64`;
// they are no-ops only under the `precision-double` build this coupling pins.
#[allow(clippy::unnecessary_cast)]
pub fn bed_force(
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    body: Res<BodyAccel>,
) {
    let fluid = registry.expect::<FluidForces>("bed_force: call install_fluid_forces first");
    let n = atoms.nlocal() as usize;
    for i in 0..n {
        let m = atoms.mass[i] as f64;
        let f = fluid.f[i];
        atoms.force[i] = [
            (m * body.g[0] + f[0]) as _,
            (m * body.g[1] + f[1]) as _,
            (m * body.g[2] + f[2]) as _,
        ];
    }
}

/// Add the imported fluid force to whatever forces the standalone DEM solver
/// already computes (gravity, contacts, bonds, constraints, ...).
pub fn add_fluid_force(mut atoms: ResMut<Atom>, registry: Res<AtomDataRegistry>) {
    let fluid = registry.expect::<FluidForces>("add_fluid_force: call install_fluid_forces first");
    for i in 0..atoms.nlocal() as usize {
        let f = fluid.f[i];
        atoms.force[i][0] += f[0] as Accum;
        atoms.force[i][1] += f[1] as Accum;
        atoms.force[i][2] += f[2] as Accum;
    }
}

/// Where `centre` lies in the gas of this rank, wrapped along the periodic axes `wraps`.
///
/// `None` if there is no gas there, because the point is outside the gas domain. Panics if the
/// gas there belongs to another rank.
fn place_in_gas(mesh: &UniformMesh, wraps: [bool; 3], centre: Vec3) -> Option<Vec3> {
    assert!(centre.iter().all(|x| x.is_finite()), "grain position {centre:?} is not finite");
    let (ranks, position) = mesh.process_grid();
    let ng = mesh.n_ghost();
    let mut place = centre;
    let mut own_gas = [[0.0; 3]; 2];
    let mut on_other_rank = false;
    for a in 0..3 {
        let n = mesh.dims()[a];
        let [lo, hi] = [0, n].map(|cell| {
            let mut ijk = [ng; 3];
            ijk[a] += cell;
            let centre = mesh.cell_centroid(mesh.idx_raw(ijk[0], ijk[1], ijk[2]))[a];
            centre - 0.5 * mesh.spacing(a, cell)
        });
        own_gas[0][a] = lo;
        own_gas[1][a] = hi;
        let x = place[a];
        if (lo..hi).contains(&x) {
            continue;
        }
        let at_domain_edge = if x < lo { position[a] == 0 } else { position[a] + 1 >= ranks[a] };
        // SOIL and FIELD compute the planes between ranks differently.
        let round_off = 1.0e-9 * (hi - lo) / n as f64;
        if wraps[a] && ranks[a] <= 1 {
            let wrapped = lo + (x - lo).rem_euclid(hi - lo);
            place[a] = if wrapped < hi { wrapped } else { lo };
        } else if x >= lo - round_off && x <= hi + round_off {
            place[a] = x.clamp(lo, hi.next_down());
        } else if wraps[a] || !at_domain_edge {
            on_other_rank = true;
        } else {
            return None;
        }
    }
    assert!(
        !on_other_rank,
        "the grain at {centre:?} is over the gas of another rank: this one has the gas from \
         {:?} to {:?}. Likely causes: the grain was created on rank 0 in the DEM setup instead of \
         on the rank that owns its position; the gas cells do not divide evenly over the ranks; \
         the DEM split differs from FIELD's, which FIELD chooses itself; or SOIL does not rebuild \
         every step ([neighbor] every = 1, check = false). dem_cfd::routing allows any split",
        own_gas[0], own_gas[1]
    );
    Some(place)
}

/// Apply to the gas the reaction to `drag` over `dt`: momentum `-F dt` and energy `-F·v dt`.
///
/// `v` is the grain velocity, so the gas loses the work done on the grain and keeps the heat
/// `F·(u - v) dt` that the drag dissipates.
pub fn apply_drag_reaction(
    mesh: &UniformMesh,
    state: &mut CfdState,
    grains: &[ParticleKinematics],
    drag: &[Vec3],
    dt: f64,
) {
    coupling::apply_momentum_sink(mesh, state, grains, drag, dt);
    let power: Vec<Vec3> = grains
        .iter()
        .zip(drag)
        .map(|(grain, f)| [(0..3).map(|a| f[a] * grain.velocity[a]).sum(), 0.0, 0.0])
        .collect();
    // The same deposit, with the power in place of the x force, gives the energy per volume.
    let mut energy = CfdState {
        u: vec![ConsVar::ZERO; state.u.len()],
        ..Default::default()
    };
    coupling::apply_momentum_sink(mesh, &mut energy, grains, &power, dt);
    for (gas, change) in state.u.iter_mut().zip(&energy.u) {
        gas.rho_e += change.rho_u;
    }
}

/// Point-particle Wen–Yu/Gidaspow exchange installed into the CFD sub-App by
/// [`DemCfdCouplingPlugin`]. It deposits void fraction, samples local gas state,
/// computes drag and buoyancy, and applies the drag reaction to the gas momentum and
/// energy. A grain outside the gas domain gets no force, and the gas no reaction.
#[allow(clippy::too_many_arguments)]
pub fn point_particle_exchange(
    mesh: Res<UniformMesh>,
    reg: Res<FieldRegistry>,
    eos: Res<EosResource>,
    ctx: Res<SeamCtx>,
    particles: Res<ParticleSet>,
    sides: Option<Res<BoundaryRegistry>>,
    mut forces: ResMut<InterphaseForces>,
) {
    let eos: &dyn Eos = &*eos.0;
    let mut state = reg.expect_mut::<CfdState>("CfdState not registered");
    forces.reset(particles.particles.len());
    let wraps = wrapped_axes(&*mesh, sides.as_deref());
    let (rows, in_gas): (Vec<usize>, Vec<ParticleKinematics>) = particles
        .particles
        .iter()
        .enumerate()
        .filter_map(|(row, particle)| {
            let center = place_in_gas(&mesh, wraps, particle.center)?;
            Some((row, ParticleKinematics { center, ..*particle }))
        })
        .unzip();
    let void_fraction = deposit_void_fraction(&*mesh, &in_gas, 1e-3);
    let mut drag_reaction = vec![[0.0; 3]; in_gas.len()];

    for (i, particle) in in_gas.iter().enumerate() {
        let at = particle.center;
        let (Some(gas_velocity), Some(rho), Some(eps)) = (
            coupling::sample_gas_velocity(&*mesh, &state, eos, at),
            coupling::sample_gas_density(&*mesh, &state, at),
            coupling::sample_void_fraction(&*mesh, &void_fraction, at),
        ) else {
            panic!("the gas around the grain at {at:?} has no usable density");
        };
        let slip = [
            gas_velocity[0] - particle.velocity[0],
            gas_velocity[1] - particle.velocity[1],
            gas_velocity[2] - particle.velocity[2],
        ];
        let speed = slip.iter().map(|x| x * x).sum::<f64>().sqrt();
        let reynolds = particle_reynolds(rho, speed, particle.diameter(), ctx.mu) * eps;
        let beta = beta_gidaspow(
            eps,
            rho,
            ctx.mu,
            particle.diameter(),
            speed,
            cd_schiller_naumann(reynolds.max(1e-12)),
        );
        let drag = coupling::drag_force_from_beta(beta, particle.volume(), eps, slip);
        let buoyancy = [
            -rho * particle.volume() * ctx.g[0],
            -rho * particle.volume() * ctx.g[1],
            -rho * particle.volume() * ctx.g[2],
        ];
        forces.force[rows[i]] = [
            drag[0] + buoyancy[0],
            drag[1] + buoyancy[1],
            drag[2] + buoyancy[2],
        ];
        drag_reaction[i] = drag;
    }

    apply_drag_reaction(&mesh, &mut state, &in_gas, &drag_reaction, ctx.dt);
}

/// Append `positions.len()` locally-owned equal spheres to `atoms`, tagged
/// `0..n` in insertion order.
///
/// SOIL's `nlocal`/`natoms` are private: the ownership partition may only move
/// through [`ParticleStore`], which appends the core row and every registered
/// extension row inside one all-or-nothing transaction. Rows therefore arrive
/// with substrate defaults (`mass = 1`, `cutoff_radius = 0`) and this helper
/// then writes the real sphere properties into the public SoA columns —
/// including `inv_mass`, which the substrate caches rather than deriving, so
/// forgetting it would silently integrate every grain at unit mass.
///
/// The caller supplies the registry so the transaction sees the same extension
/// set the App will run with. Equivalent to the previous
/// `push_test_atom` + `nlocal`/`natoms` assignment, with the row/partition
/// agreement now checked by the substrate instead of assumed.
pub fn push_equal_spheres(
    atoms: &mut Atom,
    registry: &AtomDataRegistry,
    positions: &[[f64; 3]],
    radius: f64,
    mass: f64,
) {
    let n = positions.len();
    let base = atoms.nlocal() as usize;
    let global = (base + n) as u64;
    {
        let mut store = ParticleStore::new(atoms, registry);
        store.reserve(n);
        for _ in 0..n {
            store
                .push_default_local(global)
                .expect("ParticleStore rejected an equal-sphere bed row");
        }
    }
    for (i, pos) in positions.iter().enumerate() {
        let row = base + i;
        atoms.tag[row] = row as u32;
        atoms.pos[row] = [pos[0] as Real, pos[1] as Real, pos[2] as Real];
        atoms.mass[row] = mass as Real;
        atoms.inv_mass[row] = (1.0 / mass) as Real;
        atoms.cutoff_radius[row] = radius as Real;
    }
}

/// Build an integrated (velocity-Verlet) SOIL bed of equal spheres at `positions`.
pub fn build_soil_bed(positions: &[[f64; 3]], radius: f64, density: f64, gz: f64, dt: f64) -> App {
    let mut atoms = Atom::new();
    atoms.dt = dt;
    let mass = density * 4.0 / 3.0 * std::f64::consts::PI * radius.powi(3);
    let registry = AtomDataRegistry::default();
    push_equal_spheres(&mut atoms, &registry, positions, radius, mass);

    let mut app = App::new();
    app.add_resource(atoms);
    app.add_resource(registry);
    install_fluid_forces(&mut app);
    app.add_resource(BodyAccel { g: [0.0, 0.0, gz] });
    app.add_update_system(bed_force, ParticleSimScheduleSet::Force);
    app.add_plugins(VelocityVerletPlugin::new());
    app
}

// ─── Dynamic two-way coupling schedule (moving bed) ──────────────────────────

/// The parent phases for a two-way coupled moving bed.
#[derive(Debug, Clone, Copy)]
pub enum CouplePhase {
    Export,
    TickCfd,
    CheckTimeSteps,
    Import,
    TickSoil,
    Check,
}
impl ScheduleSet for CouplePhase {
    fn to_index(&self) -> u32 {
        match self {
            Self::Export => 0,
            Self::TickCfd => 1,
            Self::CheckTimeSteps => 2,
            Self::Import => 3,
            Self::TickSoil => 4,
            Self::Check => 5,
        }
    }
    fn name(&self) -> &'static str {
        match self {
            Self::Export => "Export",
            Self::TickCfd => "TickCfd",
            Self::CheckTimeSteps => "CheckTimeSteps",
            Self::Import => "Import",
            Self::TickSoil => "TickSoil",
            Self::Check => "Check",
        }
    }
}

/// Run the DEM setup before the first export, so that grains made there are exported too.
pub fn prepare_dem(mut subs: ResMut<SubApps>) {
    subs.prepare("dem");
}

/// SOIL→FIELD: hand the (moving) bed kinematics across each step.
// Casts bridge soil's precision-generic `Real` to the CFD side's fixed `f64`;
// they are no-ops only under the `precision-double` build this coupling pins.
#[allow(clippy::unnecessary_cast)]
pub fn export_kinematics(world: Multi, spec: Res<ParticleSpec>) {
    let atoms = world.expect_read::<Atom>("dem");
    let n = atoms.nlocal() as usize;
    let mut exported = world.expect_write::<ExportedGrains>("dem");
    exported.tag.clear();
    exported.tag.extend_from_slice(&atoms.tag[..n]);
    let mut set = world.expect_write::<ParticleSet>("cfd");
    set.particles.clear();
    for i in 0..n {
        set.particles.push(ParticleKinematics {
            center: [
                atoms.pos[i][0] as f64,
                atoms.pos[i][1] as f64,
                atoms.pos[i][2] as f64,
            ],
            velocity: [
                atoms.vel[i][0] as f64,
                atoms.vel[i][1] as f64,
                atoms.vel[i][2] as f64,
            ],
            radius: spec.radius,
        });
    }
}

/// Stop the run unless one exchange, one DEM step and one gas step cover the same time.
///
/// A gas sub-App without a flow solver has no time step to compare.
#[allow(clippy::unnecessary_cast)]
pub fn check_time_steps(world: Multi) {
    let dem = world.expect_read::<Atom>("dem").dt as f64;
    let exchange = world.read::<SeamCtx>("cfd").map_or(dem, |ctx| ctx.dt);
    let differs = |dt: f64| (dt - exchange).abs() > 1.0e-9 * exchange;
    assert!(
        !differs(dem),
        "the DEM advances {dem} s per exchange, but the coupling time step is {exchange} s"
    );
    let Some(gas) = world.read::<SolverState>("cfd") else {
        return;
    };
    assert!(
        gas.rk_stage == RkStage::First,
        "the gas solver took part of a time step in one exchange: use a one-stage integrator"
    );
    assert!(
        !world.read::<LocalTimeStepActive>("cfd").is_some_and(|local| local.0),
        "the gas cells advance by their own time steps, which cannot match the DEM"
    );
    assert!(
        !differs(gas.dt),
        "the gas advances {} s per exchange, but the coupling time step is {exchange} s: set \
         `fixed_dt` of the gas solver to {exchange}",
        gas.dt
    );
}

/// Give each grain the force computed for its tag, and none to a grain that was not exported.
fn hand_over_forces(
    forces: &InterphaseForces,
    exported: &ExportedGrains,
    atoms: &Atom,
    registry: &AtomDataRegistry,
) {
    let forces = &forces.force;
    assert_eq!(forces.len(), exported.tag.len(), "the gas must return one force per grain");
    let mut fluid = registry.expect_mut::<FluidForces>("call install_fluid_forces first");
    let tags = &atoms.tag[..atoms.nlocal() as usize];
    if tags == exported.tag.as_slice() {
        fluid.f[..tags.len()].copy_from_slice(forces);
        return;
    }
    let by_tag: HashMap<u32, Vec3> = exported.tag.iter().copied().zip(forces.iter().copied()).collect();
    assert_eq!(by_tag.len(), forces.len(), "grains need unique tags to receive their forces");
    for (f, tag) in fluid.f.iter_mut().zip(tags) {
        *f = by_tag.get(tag).copied().unwrap_or_default();
    }
}

/// FIELD→SOIL: hand each grain its total fluid force, matched by tag.
pub fn import_force(world: Multi) {
    hand_over_forces(
        &world.expect_read::<InterphaseForces>("cfd"),
        &world.expect_read::<ExportedGrains>("dem"),
        &world.expect_read::<Atom>("dem"),
        &world.expect_read::<AtomDataRegistry>("dem"),
    );
}

/// Typed parent-owned FIELD→SOIL force handoff.
///
/// The explicit mesh schedule ends with [`MeshScheduleSet::Output`], so running
/// this system in the parent's [`CouplePhase::Import`] phase immediately after
/// the typed CFD tick observes the same completed force result as a child
/// adapter in `Output`. Keeping the handoff on the parent makes the coupling
/// order explicit and avoids cross-App access from inside a child scheduler.
pub fn import_force_typed(
    forces: MultiRes<InterphaseForces, CfdNs>,
    exported: MultiRes<ExportedGrains, DemNs>,
    atoms: MultiRes<Atom, DemNs>,
    registry: MultiRes<AtomDataRegistry, DemNs>,
) {
    hand_over_forces(&forces, &exported, &atoms, &registry);
}

/// The standard dynamic unresolved DEM↔CFD coupling loop.
///
/// Add independently configured DEM and CFD solvers as the `"dem"` and `"cfd"`
/// sub-Apps, then add this plugin to the parent. Neither solver needs coupling
/// code. Before either is prepared, the plugin installs the seam resources and
/// systems into both Apps. It then owns particle export, Wen–Yu/Gidaspow force
/// exchange, the equal-and-opposite gas momentum sink, fluid-force addition on
/// the DEM side, solver advancement, termination, and cleanup.
pub struct DemCfdCouplingPlugin {
    /// Radius exported with every DEM particle.
    pub particle_radius: f64,
    /// Number of coupled outer steps executed by [`App::start`].
    pub steps: u32,
    /// Reference gas density in [`SeamCtx`]; the exchange itself samples the gas.
    pub gas_density: f64,
    /// Dynamic viscosity used by the point-particle closure.
    pub gas_viscosity: f64,
    /// Body acceleration used for generalized buoyancy.
    pub gravity: Vec3,
    /// Coupling timestep used by the equal-and-opposite gas momentum sink.
    pub dt: f64,
}

impl DemCfdCouplingPlugin {
    /// Construct a coupling loop for equal-radius particles.
    pub fn new(
        particle_radius: f64,
        steps: u32,
        dt: f64,
        gas_density: f64,
        gas_viscosity: f64,
        gravity: Vec3,
    ) -> Self {
        assert!(particle_radius > 0.0, "particle radius must be positive");
        assert!(steps > 0, "coupling steps must be positive");
        assert!(dt > 0.0, "coupling timestep must be positive");
        assert!(gas_density > 0.0, "gas density must be positive");
        assert!(gas_viscosity > 0.0, "gas viscosity must be positive");
        Self {
            particle_radius,
            steps,
            gas_density,
            gas_viscosity,
            gravity,
            dt,
        }
    }

    /// Convenience constructor for the teaching case's room-temperature air
    /// (`rho = 1.2 kg/m³`, `mu = 1.8e-5 Pa·s`). Production cases should use
    /// [`new`](Self::new) with properties matching their CFD state.
    pub fn for_air(particle_radius: f64, steps: u32, dt: f64, gravity: Vec3) -> Self {
        Self::new(particle_radius, steps, dt, 1.2, 1.8e-5, gravity)
    }
}

impl Plugin for DemCfdCouplingPlugin {
    fn build(&self, app: &mut App) {
        let ctx = SeamCtx {
            mu: self.gas_viscosity,
            rho: self.gas_density,
            eps: 1.0,
            g: self.gravity,
            dt: self.dt,
            mode: SeamMode::default(),
        };
        app.configure_subapp("dem", |dem| {
            install_fluid_forces(dem);
            dem.add_update_system(add_fluid_force, ParticleSimScheduleSet::Force);
        });
        app.configure_subapp("cfd", |cfd| {
            cfd.add_resource(ctx);
            cfd.add_resource(ParticleSet::default());
            cfd.add_resource(InterphaseForces::default());
            cfd.add_update_system(point_particle_exchange, MeshScheduleSet::Output);
        });
        app.add_resource(ParticleSpec {
            radius: self.particle_radius,
        });
        app.add_update_system(prepare_dem.before(export_kinematics), CouplePhase::Export);
        app.add_update_system(export_kinematics, CouplePhase::Export);
        app.add_update_system(tick_n_times::<CfdNs>(1), CouplePhase::TickCfd);
        app.add_update_system(check_time_steps, CouplePhase::CheckTimeSteps);
        app.add_update_system(import_force_typed, CouplePhase::Import);
        app.add_update_system(tick_n_times::<DemNs>(1), CouplePhase::TickSoil);
        app.add_plugins(OuterIterStopPlugin {
            n_iters: self.steps,
            phase: CouplePhase::Check,
        });
        app.add_cleanup_with_app(|parent| {
            if let Some(cell) = parent.get_mut_resource(TypeId::of::<SubApps>()) {
                cell.borrow_mut()
                    .downcast_mut::<SubApps>()
                    .expect("SubApps resource type")
                    .cleanup_all();
            }
        });
    }
}

/// Assemble the parent App for a dynamic two-way coupling: mount the two sub-Apps
/// and wire the four-phase [`CouplePhase`] schedule (export → gas → import → bed).
/// Returns the prepared parent, ready to `update()`.
pub fn couple_two_way(soil: App, cfd: App, radius: f64) -> App {
    let mut parent = App::new();
    parent.add_subapp("dem", soil);
    parent.add_subapp("cfd", cfd);
    // Manual drivers own their loop and cleanup, so wire only the four phases
    // here. New self-driving examples should prefer DemCfdCouplingPlugin.
    parent.add_resource(ParticleSpec { radius });
    parent.add_update_system(prepare_dem.before(export_kinematics), CouplePhase::Export);
    parent.add_update_system(export_kinematics, CouplePhase::Export);
    parent.add_update_system(tick_subapp("cfd", 1), CouplePhase::TickCfd);
    parent.add_update_system(check_time_steps, CouplePhase::CheckTimeSteps);
    parent.add_update_system(import_force, CouplePhase::Import);
    parent.add_update_system(tick_subapp("dem", 1), CouplePhase::TickSoil);
    parent.prepare();
    parent
}

// ─── Driver-side access to a sub-App resource (outside any system) ────────────

/// Mutate a resource of type `T` on the named sub-App from the driver.
pub fn with_subapp_resource<T: 'static>(parent: &App, sub: &str, f: impl FnOnce(&mut T)) {
    let subs = parent.get_resource_ref::<SubApps>().unwrap();
    let participant = subs.find(sub).unwrap();
    let cell = participant.resource_cell(TypeId::of::<T>()).unwrap();
    f(cell.borrow_mut().downcast_mut::<T>().unwrap());
}

/// Read a `Copy` resource of type `T` from the named sub-App.
pub fn read_subapp_resource<T: Copy + 'static>(parent: &App, sub: &str) -> T {
    let subs = parent.get_resource_ref::<SubApps>().unwrap();
    let participant = subs.find(sub).unwrap();
    let cell = participant
        .resource_cell(TypeId::of::<T>())
        .unwrap()
        .borrow();
    *cell.downcast_ref::<T>().unwrap()
}

/// Set the imposed superficial velocity on the `cfd` sub-App.
pub fn set_superficial(parent: &App, u: Vec3) {
    with_subapp_resource::<Superficial>(parent, "cfd", |s| s.u = u);
}

/// Set the seam mode on the `cfd` sub-App.
pub fn set_seam_mode(parent: &App, mode: SeamMode) {
    with_subapp_resource::<SeamCtx>(parent, "cfd", |c| c.mode = mode);
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Grains on the planes between ranks and on the outer edges, placed as SOIL computes them.
    #[test]
    fn a_grain_on_a_rank_plane_has_gas_on_the_rank_that_owns_it() {
        for ranks in 2..=4_i32 {
            for (cells, tenths) in (1..=6).flat_map(|c| (1..=40).map(move |t| (c, t))) {
                let length = 0.0001 * f64::from(tenths) * 7.5;
                let mesh = |rank| {
                    let config = UniformMeshConfig {
                        nx: 2 * cells * ranks as usize,
                        ny: 2,
                        nz: 2,
                        ng: 1,
                        bounds_lo: [0.0; 3],
                        bounds_hi: [length, 1.0, 1.0],
                        ..Default::default()
                    };
                    UniformMesh::from_config_decomposed(&config, [ranks, 1, 1], [rank, 0, 0])
                };
                let part = length / f64::from(ranks);
                for rank in 0..ranks {
                    let low = part * f64::from(rank);
                    let high = if rank + 1 == ranks { length } else { part * f64::from(rank + 1) };
                    for x in [low, high.next_down()] {
                        for wraps in [[false; 3], [true, false, false]] {
                            let place = place_in_gas(&mesh(rank), wraps, [x, 0.3, 0.3]);
                            let place = place.expect("inside the domain")[0];
                            assert!((place - x).abs() < 1e-9 * length, "{place} is not {x}");
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn the_other_rank_stop_names_the_gas_of_this_rank_and_the_likely_causes() {
        let config = UniformMeshConfig {
            nx: 4,
            ny: 4,
            nz: 4,
            ng: 1,
            bounds_lo: [0.0; 3],
            bounds_hi: [1.0; 3],
            ..Default::default()
        };
        let mesh = UniformMesh::from_config_decomposed(&config, [2, 1, 1], [0, 0, 0]);
        let stop = std::panic::catch_unwind(|| place_in_gas(&mesh, [false; 3], [0.7, 0.5, 0.5]));
        let message = *stop.unwrap_err().downcast::<String>().unwrap();
        for part in [
            "over the gas of another rank",
            "[0.0, 0.0, 0.0] to [0.5, 1.0, 1.0]",
            "created on rank 0 in the DEM setup",
            "do not divide evenly",
            "split differs from FIELD's",
            "every = 1, check = false",
        ] {
            assert!(message.contains(part), "{part:?} is not in {message:?}");
        }
    }

    #[test]
    fn parent_imports_force_after_typed_cfd_tick() {
        let expected = [[4.0, 5.0, -6.0], [1.0, -2.0, 3.5], [0.0; 3]];

        fn publish_in_output(mut forces: ResMut<InterphaseForces>) {
            forces.force = vec![[1.0, -2.0, 3.5], [4.0, 5.0, -6.0]];
        }

        let mut dem = build_soil_bed(&[[0.0; 3]; 3], 1.0, 1.0, 0.0, 1.0);
        dem.add_resource(ExportedGrains { tag: vec![1, 0] });

        let mut cfd = App::new();
        cfd.add_resource(InterphaseForces::default());
        cfd.add_update_system(publish_in_output, MeshScheduleSet::Output);

        let mut parent = App::new();
        parent.add_subapp_typed::<DemNs>(dem);
        parent.add_subapp_typed::<CfdNs>(cfd);
        parent.add_update_system(tick_n_times::<CfdNs>(1), CouplePhase::TickCfd);
        parent.add_update_system(import_force_typed, CouplePhase::Import);
        parent.prepare();
        parent.run();

        let subs = parent.get_resource_ref::<SubApps>().unwrap();
        let dem = subs.find("dem").unwrap();
        let registry = dem
            .resource_cell(TypeId::of::<AtomDataRegistry>())
            .unwrap()
            .borrow();
        let registry = registry.downcast_ref::<AtomDataRegistry>().unwrap();
        assert_eq!(registry.expect::<FluidForces>("column").f, expected);
    }
}
