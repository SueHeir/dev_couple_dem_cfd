//! Grains exactly on the planes between ranks, and on split periodic edges, find their gas.
#![cfg(feature = "mpi-routing")]

use cfd_boundary::{BoundaryRegistry, Periodic};
use cfd_eos::{Eos, IdealGas, Viscosity};
use cfd_solver::{CfdStatePlugin, IdealGasPlugin};
use cfd_state::{CfdState, PrimVar};
use dem_cfd::seam::*;
use dem_cfd::DemCfdCouplingPlugin;
use field_core::{FieldDefaultPlugins, FieldRegistry, FvMesh, UniformMesh, UniformMeshConfig};
use grass_app::prelude::*;
use grass_mpi::{get_mpi_world, CommBackend, MpiCommBackend};
use grass_multi::{Multi, MultiAppExt};
use grass_scheduler::prelude::*;
use soil_core::{
    Atom, AtomDataRegistry, AtomPlugin, CommunicationPlugin, Config, Domain, DomainPlugin,
    NeighborPlugin, ParticleStore, ScheduleSetupSet,
};
use soil_verlet::VelocityVerletPlugin;

const SIDE: f64 = 0.015;
const DT: f64 = 1.0e-5;
const WIND: [f64; 3] = [0.3, 0.2, 0.1];

/// Every combination of `planes` on the three axes.
fn grains(planes: &[f64]) -> Vec<[f64; 3]> {
    let axis = || planes.iter().copied();
    axis()
        .flat_map(|x| axis().flat_map(move |y| axis().map(move |z| [x, y, z])))
        .collect()
}

fn dem(ranks: [i32; 3], boundary: &str, grains: Vec<[f64; 3]>) -> App {
    let [px, py, pz] = ranks;
    let mut app = App::new();
    app.add_resource(Config::from_str(&format!(
        "[domain]\nx_high = {SIDE}\ny_high = {SIDE}\nz_high = {SIDE}\n\
         boundary_x = \"{boundary}\"\nboundary_y = \"{boundary}\"\nboundary_z = \"{boundary}\"\n\
         [neighbor]\nbin_size = 0.002\nevery = 1\ncheck = false\n\
         [comm]\nprocessors_x = {px}\nprocessors_y = {py}\nprocessors_z = {pz}\n"
    )));
    app.add_plugins(AtomPlugin)
        .add_plugins(DomainPlugin)
        .add_plugins(NeighborPlugin)
        .add_plugins(CommunicationPlugin)
        .add_plugins(VelocityVerletPlugin::new());
    app.add_setup_system(
        move |mut atoms: ResMut<Atom>, registry: Res<AtomDataRegistry>, domain: Res<Domain>| {
            atoms.dt = DT;
            for (tag, x) in grains.iter().enumerate() {
                let owned = |a: usize| {
                    (domain.sub_domain_low[a]..domain.sub_domain_high[a]).contains(&x[a])
                };
                if !(0..3).all(owned) {
                    continue;
                }
                ParticleStore::new(&mut atoms, &registry)
                    .push_default_local(grains.len() as u64)
                    .unwrap();
                let row = atoms.nlocal() as usize - 1;
                atoms.tag[row] = tag as u32;
                atoms.pos[row] = *x;
                atoms.cutoff_radius[row] = 2.0e-4;
            }
        },
        ScheduleSetupSet::Setup,
    );
    app
}

fn gas(periodic: bool) -> App {
    let mesh = UniformMeshConfig {
        nx: 8,
        ny: 8,
        nz: 8,
        ng: 2,
        bounds_lo: [0.0; 3],
        bounds_hi: [SIDE; 3],
        ..Default::default()
    };
    let [u, v, w] = WIND;
    let mut app = App::new();
    app.add_plugins(FieldDefaultPlugins { mesh })
        .add_plugins(CfdStatePlugin::new(move |_| {
            IdealGas::air().prim_to_cons(&PrimVar::new(1.2, u, v, w, 101_325.0, 294.0))
        }))
        .add_plugins(IdealGasPlugin)
        .add_resource(Viscosity::Constant(1.8e-5));
    if periodic {
        let sides = (0..3).fold(BoundaryRegistry::default(), |s, a| s.with_axis(a, Periodic));
        app.add_resource(sides);
    }
    app
}

/// Couples for `steps`; after the first one checks each grain and the total momentum.
fn run(ranks: [i32; 3], periodic: bool, planes: &[f64], steps: u32) {
    let grains = grains(planes);
    let count = grains.len() as f64;
    let boundary = if periodic { "periodic" } else { "fixed" };
    let mut app = App::new();
    app.add_subapp("dem", dem(ranks, boundary, grains))
        .add_subapp("cfd", gas(periodic))
        .add_plugins(DemCfdCouplingPlugin::for_air(2.0e-4, steps, DT, [0.0; 3]));
    let mut first = true;
    app.add_update_system(
        move |world: Multi| {
            if !std::mem::take(&mut first) {
                return;
            }
            let atoms = world.expect_read::<Atom>("dem");
            let n = atoms.nlocal() as usize;
            assert!(
                atoms.force[..n].iter().all(|f| f[0] > 0.0),
                "every grain feels the wind"
            );
            let mesh = world.expect_read::<UniformMesh>("cfd");
            let registry = world.expect_read::<FieldRegistry>("cfd");
            let state = registry.expect::<CfdState>("CfdState");
            let gas: f64 = (0..mesh.n_cells_total())
                .filter(|&c| mesh.is_local_cell(c))
                .map(|c| (state.u[c].rho_u - 1.2 * WIND[0]) * mesh.cell_volume(c))
                .sum();
            let grains: f64 = atoms.force[..n].iter().map(|f| f[0] * DT).sum();
            let comm = MpiCommBackend::new(get_mpi_world());
            let [all, gas, grains] = [n as f64, gas, grains].map(|v| comm.all_reduce_sum_f64(v));
            assert_eq!(all, count, "no grain is lost");
            assert!(
                (gas + grains).abs() < 1e-9 * grains,
                "gas {gas:e}, grains {grains:e}"
            );
        },
        CouplePhase::Check,
    );
    app.start();
}

#[test]
fn grains_on_rank_planes_run_on_1_2_and_4_ranks() {
    const CHILD: &str = "DEM_CFD_RANK_BOUNDARY_CHILD";
    if let Ok(case) = std::env::var(CHILD) {
        let (ranks, sides) = case.split_once(' ').unwrap();
        let grid = match ranks {
            "1" => [1, 1, 1],
            "2" => [2, 1, 1],
            _ => [2, 2, 1],
        };
        let middle = 0.5 * SIDE;
        if sides == "closed" {
            run(grid, false, &[middle], 5);
        } else {
            run(grid, true, &[0.0, middle, SIDE.next_down()], 5);
        }
        return;
    }
    let mut failed = Vec::new();
    for ranks in ["1", "2", "4"] {
        for sides in ["closed", "periodic"] {
            let status = std::process::Command::new("mpirun")
                .args(["--oversubscribe", "-np", ranks])
                .arg(std::env::current_exe().unwrap())
                .args([
                    "--exact",
                    "grains_on_rank_planes_run_on_1_2_and_4_ranks",
                    "--nocapture",
                ])
                .env(CHILD, format!("{ranks} {sides}"))
                .env("OMPI_MCA_btl", "self,vader")
                .status()
                .expect("run mpirun");
            if !status.success() {
                failed.push(format!("{ranks} ranks {sides}"));
            }
        }
    }
    assert!(failed.is_empty(), "{failed:?}");
}
