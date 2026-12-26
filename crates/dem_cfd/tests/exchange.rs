//! What [`DemCfdCouplingPlugin`] exchanges between grains and gas.

use cfd_eos::{Eos, IdealGas, Viscosity};
use cfd_solver::{CfdStatePlugin, IdealGasPlugin};
use cfd_state::PrimVar;
use dem_cfd::seam::*;
use dem_cfd::DemCfdCouplingPlugin;
use field_core::{FieldDefaultPlugins, UniformMeshConfig};
use grass_app::prelude::*;
use grass_multi::MultiAppExt;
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

/// Air in a closed box, moving at `wind`.
fn gas(wind: Vec3) -> App {
    let [u, v, w] = wind;
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh: mesh() })
        .add_plugins(CfdStatePlugin::new(move |_| {
            IdealGas::air().prim_to_cons(&PrimVar::new(1.2, u, v, w, 101_325.0, 294.0))
        }))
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
