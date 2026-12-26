//! What [`DemCfdCouplingPlugin`] exchanges between grains and gas.

use std::any::TypeId;

use cfd_boundary::{BoundaryPlugin, BoundaryRegistry, Periodic};
use cfd_eos::{Eos, IdealGas, Viscosity};
use cfd_ibm::coupling::{InterphaseForces, ParticleKinematics, ParticleSet};
use cfd_solver::{
    CfdStatePlugin, FluxPlugin, IdealGasPlugin, IntegratorPlugin, SolverConfig, SolverPlugin,
};
use cfd_state::{CfdState, ConsVar, PrimVar};
use dem_cfd::seam::*;
use dem_cfd::DemCfdCouplingPlugin;
use field_core::{
    FieldDefaultPlugins, FieldRegistry, FvMesh, MeshScheduleSet, UniformMesh, UniformMeshConfig,
};
use grass_app::prelude::*;
use grass_multi::{MultiAppExt, SubApps};
use grass_scheduler::prelude::*;
use soil_core::{Atom, AtomDataRegistry, AtomPlugin, CommState, ParticleStore, ScheduleSetupSet};
use soil_verlet::VelocityVerletPlugin;

const RADIUS: f64 = 5.0e-4;
const DT: f64 = 1.0e-4;
const SIDE: f64 = 0.01;

type Vec3 = [f64; 3];

fn mesh() -> UniformMeshConfig {
    UniformMeshConfig {
        nx: 4,
        ny: 4,
        nz: 4,
        ng: 2,
        bounds_lo: [0.0; 3],
        bounds_hi: [SIDE; 3],
        ..Default::default()
    }
}

/// One glass bead, made in the setup of the DEM.
fn dem(x: Vec3, v: Vec3) -> App {
    let mut app = App::new();
    app.add_plugins(AtomPlugin)
        .add_resource(CurrentState(CommState::FullRebuild))
        .add_plugins(VelocityVerletPlugin::new());
    app.add_setup_system(
        move |mut atoms: ResMut<Atom>, registry: Res<AtomDataRegistry>| {
            ParticleStore::new(&mut atoms, &registry)
                .push_default_local(1)
                .unwrap();
            let mass = 2500.0 * 4.0 / 3.0 * std::f64::consts::PI * RADIUS.powi(3);
            atoms.dt = DT;
            atoms.pos[0] = x;
            atoms.vel[0] = v;
            atoms.mass[0] = mass;
            atoms.inv_mass[0] = 1.0 / mass;
        },
        ScheduleSetupSet::Setup,
    );
    app
}

fn gas_state([u, v, w]: Vec3) -> ConsVar {
    IdealGas::air().prim_to_cons(&PrimVar::new(1.2, u, v, w, 101_325.0, 294.0))
}

/// Air in a closed box, moving at `wind`.
fn gas(wind: Vec3) -> App {
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh() })
        .add_plugins(CfdStatePlugin::new(move |_| gas_state(wind)))
        .add_plugins(IdealGasPlugin)
        .add_resource(Viscosity::Constant(1.8e-5));
    app
}

fn run(dem: App, gas: App, steps: u32, dt: f64, gravity: Vec3) -> App {
    let mut app = App::new();
    app.add_subapp("dem", dem)
        .add_subapp("cfd", gas)
        .add_plugins(DemCfdCouplingPlugin::for_air(RADIUS, steps, dt, gravity))
        .start();
    app
}

/// Force on the bead in the last step.
fn bead_force(app: &App) -> Vec3 {
    let mut force = [0.0; 3];
    with_subapp_resource::<Atom>(app, "dem", |atoms| force = atoms.force[0]);
    force
}

/// Momentum along z of each owned gas cell, with the height of its centre.
fn gas_momentum(app: &App) -> Vec<(f64, f64)> {
    let subs = app.get_resource_ref::<SubApps>().unwrap();
    let cfd = subs.find("cfd").unwrap();
    let mesh = cfd
        .resource_cell(TypeId::of::<UniformMesh>())
        .unwrap()
        .borrow();
    let mesh = mesh.downcast_ref::<UniformMesh>().unwrap();
    let registry = cfd
        .resource_cell(TypeId::of::<FieldRegistry>())
        .unwrap()
        .borrow();
    let registry = registry.downcast_ref::<FieldRegistry>().unwrap();
    let state = registry.expect::<CfdState>("CfdState");
    (0..mesh.n_cells_total())
        .filter(|&c| mesh.is_local_cell(c))
        .map(|c| {
            (
                mesh.cell_centroid(c)[2],
                state.u[c].rho_w * mesh.cell_volume(c),
            )
        })
        .collect()
}

fn total(momentum: &[(f64, f64)]) -> f64 {
    momentum.iter().map(|m| m.1).sum()
}

#[test]
fn a_grain_made_in_the_dem_setup_feels_the_first_exchange() {
    let app = run(
        dem([0.004; 3], [0.0; 3]),
        gas([0.0, 0.0, 1.0]),
        1,
        DT,
        [0.0; 3],
    );
    assert!(bead_force(&app)[2] > 0.0, "{:?}", bead_force(&app));
}

#[test]
fn a_grain_with_no_gas_around_it_exchanges_nothing() {
    let falling = [0.0, 0.0, -1.0];
    for z in [-0.0005, SIDE + 0.0005, 5.0 * SIDE] {
        let app = run(
            dem([0.004, 0.004, z], falling),
            gas([0.0; 3]),
            1,
            DT,
            [0.0, 0.0, -9.81],
        );
        assert_eq!(bead_force(&app), [0.0; 3], "z = {z}");
        assert_eq!(total(&gas_momentum(&app)), 0.0, "z = {z}");
    }
}

#[test]
fn a_grain_inside_or_on_the_edge_takes_what_the_gas_loses() {
    for z in [0.0, 0.0063, SIDE] {
        let app = run(
            dem([0.004, 0.004, z], [0.0, 0.0, -1.0]),
            gas([0.0; 3]),
            1,
            DT,
            [0.0; 3],
        );
        let impulse = bead_force(&app)[2] * DT;
        assert!(impulse > 0.0, "z = {z}");
        let sum = total(&gas_momentum(&app)) + impulse;
        assert!(
            sum.abs() < 1e-12 * impulse,
            "z = {z}: {sum:e} of {impulse:e}"
        );
    }
}

#[test]
fn a_grain_past_a_periodic_side_meets_the_gas_of_the_other_side() {
    let mut gas = gas([0.0; 3]);
    gas.add_resource(BoundaryRegistry::default().with_axis(2, Periodic));
    let app = run(
        dem([0.004, 0.004, -0.0005], [0.0, 0.0, -1.0]),
        gas,
        1,
        DT,
        [0.0; 3],
    );
    let impulse = bead_force(&app)[2] * DT;
    assert!(impulse > 0.0);
    let top: Vec<_> = gas_momentum(&app)
        .into_iter()
        .filter(|m| m.0 > 0.75 * SIDE)
        .collect();
    assert!((total(&top) + impulse).abs() < 1e-12 * impulse);
}

#[test]
#[should_panic(expected = "over the gas of another rank")]
fn a_grain_over_the_gas_of_another_rank_is_refused() {
    let mut app = gas([0.0; 3]);
    app.add_resource(SeamCtx {
        mu: 1.8e-5,
        rho: 1.2,
        eps: 1.0,
        g: [0.0; 3],
        dt: DT,
        mode: Default::default(),
    });
    let grain = ParticleKinematics {
        center: [0.0051, 0.004, 0.004],
        radius: RADIUS,
        ..Default::default()
    };
    app.add_resource(ParticleSet {
        particles: vec![grain],
    });
    app.add_resource(InterphaseForces::default());
    app.add_update_system(
        |mut split: ResMut<UniformMesh>| {
            *split = UniformMesh::from_config_decomposed(&mesh(), [2, 1, 1], [0, 0, 0]);
        },
        MeshScheduleSet::Setup,
    );
    app.add_update_system(point_particle_exchange, MeshScheduleSet::Output);
    app.prepare();
    app.run();
}

/// Total energy of the owned gas.
fn gas_energy(app: &App) -> f64 {
    let subs = app.get_resource_ref::<SubApps>().unwrap();
    let cfd = subs.find("cfd").unwrap();
    let mesh = cfd
        .resource_cell(TypeId::of::<UniformMesh>())
        .unwrap()
        .borrow();
    let mesh = mesh.downcast_ref::<UniformMesh>().unwrap();
    let registry = cfd
        .resource_cell(TypeId::of::<FieldRegistry>())
        .unwrap()
        .borrow();
    let registry = registry.downcast_ref::<FieldRegistry>().unwrap();
    let state = registry.expect::<CfdState>("CfdState");
    let start = gas_state([0.0; 3]).rho_e;
    (0..mesh.n_cells_total())
        .filter(|&c| mesh.is_local_cell(c))
        .map(|c| (state.u[c].rho_e - start) * mesh.cell_volume(c))
        .sum()
}

/// Kinetic energy the bead lost in 10 ms of flight, the same after the half kick that velocity
/// Verlet still owes it for the last force, and the total energy the gas gained.
fn energy_budget(dt: f64) -> [f64; 3] {
    let speed = 0.5;
    let mut dem = dem([0.004, 0.004, 0.002], [0.0, 0.0, speed]);
    dem.add_setup_system(
        move |mut atoms: ResMut<Atom>| atoms.dt = dt,
        ScheduleSetupSet::PostSetup,
    );
    let app = run(dem, gas([0.0; 3]), (0.01 / dt).round() as u32, dt, [0.0; 3]);
    let mut lost = [0.0; 2];
    with_subapp_resource::<Atom>(&app, "dem", |atoms| {
        let (m, v) = (atoms.mass[0], atoms.vel[0][2]);
        let kicked = v + 0.5 * dt * atoms.force[0][2] / m;
        lost = [v, kicked].map(|v| 0.5 * m * (speed.powi(2) - v.powi(2)));
    });
    [lost[0], lost[1], gas_energy(&app)]
}

#[test]
fn the_gas_gains_the_energy_the_grain_loses() {
    let left_over = [1.0e-4, 0.5e-4, 0.25e-4].map(|dt| {
        let [lost, kicked, gained] = energy_budget(dt);
        let left_over = (lost - gained) / lost;
        let after_kick = (kicked - gained) / lost;
        println!("dt {dt:.2e}: grain lost {lost:.6e} J, gas gained {gained:.6e} J, left over {left_over:.3e}, {after_kick:.3e} after the half kick");
        assert!(lost > 0.0);
        assert!(after_kick.abs() < 0.05 * left_over.abs());
        left_over.abs()
    });
    assert!(left_over[0] < 0.01, "{left_over:?}");
    for halved in left_over.windows(2) {
        assert!(
            (0.45..0.55).contains(&(halved[1] / halved[0])),
            "first order in dt: {left_over:?}"
        );
    }
}

/// The closed box with a flow solver of time step `dt`, or one set by the CFL number.
fn flowing_gas(integrator: IntegratorPlugin, dt: impl Into<Option<f64>>) -> App {
    let mut app = gas([0.0; 3]);
    app.add_plugins(BoundaryPlugin::<UniformMesh>::new(
        BoundaryRegistry::default(),
    ))
    .add_plugins(FluxPlugin::<UniformMesh>::hllc())
    .add_plugins(integrator)
    .add_plugins(SolverPlugin::<UniformMesh>::new(SolverConfig {
        fixed_dt: dt.into(),
        ..Default::default()
    }));
    app
}

/// Time step that keeps the acoustics of the box stable.
const SHORT: f64 = 1.0e-6;

fn bead(dt: f64) -> App {
    let mut dem = dem([0.004; 3], [0.0, 0.0, 0.5]);
    dem.add_setup_system(
        move |mut atoms: ResMut<Atom>| atoms.dt = dt,
        ScheduleSetupSet::PostSetup,
    );
    dem
}

#[test]
fn equal_time_steps_run() {
    let gas = flowing_gas(IntegratorPlugin::euler(), SHORT);
    let app = run(bead(SHORT), gas, 20, SHORT, [0.0; 3]);
    assert!(bead_force(&app)[2] < 0.0);
}

#[test]
#[should_panic(expected = "the DEM advances 0.0002 s")]
fn a_dem_step_unlike_the_coupling_step_stops_the_run() {
    run(bead(2.0 * DT), gas([0.0; 3]), 1, DT, [0.0; 3]);
}

#[test]
#[should_panic(expected = "the gas advances 0.000002 s")]
fn a_gas_step_unlike_the_coupling_step_stops_the_run() {
    let gas = flowing_gas(IntegratorPlugin::euler(), 2.0 * SHORT);
    run(bead(SHORT), gas, 1, SHORT, [0.0; 3]);
}

#[test]
#[should_panic(expected = "set `fixed_dt` of the gas solver to 0.000001")]
fn a_gas_step_set_by_the_cfl_number_stops_the_run_with_the_remedy() {
    let gas = flowing_gas(IntegratorPlugin::euler(), None);
    run(bead(SHORT), gas, 1, SHORT, [0.0; 3]);
}

#[test]
#[should_panic(expected = "part of a time step")]
fn a_gas_solver_that_needs_several_ticks_per_step_stops_the_run() {
    let gas = flowing_gas(IntegratorPlugin::rk3(), SHORT);
    run(bead(SHORT), gas, 1, SHORT, [0.0; 3]);
}
