//! A bed settled without gas restarts in a coupled run, and the other way round.

use std::path::Path;

use cfd_eos::{Eos, IdealGas, Viscosity};
use cfd_solver::{CfdStatePlugin, IdealGasPlugin};
use cfd_state::PrimVar;
use dem_cfd::seam::*;
use dem_cfd::DemCfdCouplingPlugin;
use field_core::{FieldDefaultPlugins, UniformMeshConfig};
use grass_app::prelude::*;
use grass_multi::MultiAppExt;
use grass_scheduler::prelude::*;
use soil_core::{
    Atom, AtomDataRegistry, AtomPlugin, CommResource, Config, DomainPlugin, Input, NeighborPlugin,
    ParticleStore, RunPlugin, ScheduleSetupSet, SingleProcessComm,
};
use soil_print::PrintPlugin;
use soil_verlet::VelocityVerletPlugin;

const DT: f64 = 1.0e-4;
const START: [f64; 3] = [0.004, 0.005, 0.006];

/// A DEM that writes a restart file every step, or starts from the last one.
fn dem(dir: &Path, read: bool) -> App {
    let mut app = App::new();
    app.add_resource(Config::from_str(&format!(
        "[domain]\nx_high = 0.01\ny_high = 0.01\nz_high = 0.01\n\
         [run]\nsteps = 1000\n\
         [restart]\ninterval = {}\nformat = \"json\"\nread = {read}\n",
        usize::from(!read)
    )));
    app.add_resource(Input {
        filename: "restart.toml".to_string(),
        output_dir: Some(dir.to_string_lossy().into_owned()),
    });
    app.add_plugins(AtomPlugin)
        .add_resource(CommResource(Box::new(SingleProcessComm::new())))
        .add_plugins(DomainPlugin)
        .add_plugins(NeighborPlugin)
        .add_plugins(RunPlugin)
        .add_plugins(VelocityVerletPlugin::new())
        .add_plugins(PrintPlugin);
    app.add_setup_system(
        move |mut atoms: ResMut<Atom>, registry: Res<AtomDataRegistry>| {
            atoms.dt = DT;
            if read {
                return;
            }
            for tag in 0..3 {
                ParticleStore::new(&mut atoms, &registry)
                    .push_default_local(3)
                    .unwrap();
                atoms.tag[tag] = 7 + tag as u32;
                atoms.pos[tag] = START.map(|x| x + 1.0e-3 * tag as f64);
                atoms.cutoff_radius[tag] = 1.0e-4;
            }
        },
        ScheduleSetupSet::Setup,
    );
    app
}

fn couple(dem: App) -> App {
    let mesh = UniformMeshConfig {
        nx: 4,
        ny: 4,
        nz: 4,
        ng: 2,
        bounds_lo: [0.0; 3],
        bounds_hi: [0.01; 3],
        ..Default::default()
    };
    let mut gas = App::new();
    gas.add_plugins(FieldDefaultPlugins { mesh })
        .add_plugins(CfdStatePlugin::new(|_| {
            IdealGas::air().prim_to_cons(&PrimVar::new(1.2, 0.5, 0.0, 0.0, 101_325.0, 294.0))
        }))
        .add_plugins(IdealGasPlugin)
        .add_resource(Viscosity::Constant(1.8e-5));
    let mut app = App::new();
    app.add_subapp("dem", dem)
        .add_subapp("cfd", gas)
        .add_plugins(DemCfdCouplingPlugin::for_air(1.0e-4, 2, DT, [0.0; 3]))
        .start();
    app
}

/// Tag and force along x of each grain.
fn forces(app: &App) -> Vec<(u32, f64)> {
    let mut forces = Vec::new();
    with_subapp_resource::<Atom>(app, "dem", |atoms| {
        let rows = 0..atoms.nlocal() as usize;
        forces = rows.map(|i| (atoms.tag[i], atoms.force[i][0])).collect();
    });
    forces
}

/// Restart directory of one test, removed when dropped.
struct Files(std::path::PathBuf);

impl Files {
    fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("dem_cfd_{name}_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }
}

impl Drop for Files {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn settle(files: &Files) {
    let mut app = dem(&files.0, false);
    app.prepare();
    for _ in 0..2 {
        app.run();
    }
}

#[test]
fn a_bed_settled_without_gas_starts_a_coupled_run() {
    let files = Files::new("settled");
    settle(&files);
    let forces = forces(&couple(dem(&files.0, true)));
    assert_eq!(forces.iter().map(|f| f.0).collect::<Vec<_>>(), [7, 8, 9]);
    assert!(forces.iter().all(|f| f.1 > 0.0), "{forces:?}");
}

#[test]
fn a_coupled_bed_restarts_with_and_without_gas() {
    let files = Files::new("coupled");
    couple(dem(&files.0, false));
    assert!(forces(&couple(dem(&files.0, true)))
        .iter()
        .all(|f| f.1 > 0.0));

    let mut alone = dem(&files.0, true);
    alone.prepare();
    assert_eq!(alone.get_resource_ref::<Atom>().unwrap().nlocal(), 3);
}
