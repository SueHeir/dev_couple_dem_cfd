//! The fluid force reaches the grain it was computed for, whatever SOIL does to its rows.
//!
//! Grains cross neighbour bins and ranks, one is inserted and one removed. Every grain must
//! follow the same grain integrated on its own.

use std::any::TypeId;
use std::collections::BTreeMap;

use cfd_ibm::coupling::{InterphaseForces, ParticleSet};
use dem_cfd::seam::*;
use field_core::MeshScheduleSet;
use grass_app::prelude::*;
use grass_multi::{tick_subapp, MultiAppExt, SubApps};
use grass_scheduler::prelude::*;
use soil_core::{
    remove_ghost_atoms, Atom, AtomDataRegistry, AtomPlugin, CommResource, CommunicationPlugin,
    Config, Domain, DomainPlugin, NeighborPlugin, ParticleSimScheduleSet, ParticleStore, Real,
    ScheduleSetupSet,
};
use soil_verlet::VelocityVerletPlugin;

const DT: f64 = 1.0e-3;
const STEPS: usize = 400;
const GRAINS: u32 = 24;
const INSERTED: u32 = 900;
const INSERTED_AT: usize = 60;
const REMOVED: u32 = 5;
const REMOVED_AT: usize = 130;

type Vec3 = [f64; 3];

#[derive(Clone, Copy)]
struct Grain {
    x: Vec3,
    v: Vec3,
    f: Vec3,
}

/// Start of grain `tag`: spread over the unit box.
fn start(tag: u32) -> Grain {
    let unit = |k: f64| (0.5 + k * f64::from(tag)).fract();
    let x = [0.618_034, 0.754_878, 0.569_840].map(|k| 0.1 + 0.8 * unit(k));
    let v = [0.324_718, 0.209_876, 0.850_651].map(|k| 2.0 * unit(k) - 1.0);
    Grain { x, v, f: [0.0; 3] }
}

/// A force that differs from grain to grain and keeps them in the box.
fn fluid_force(x: Vec3, v: Vec3) -> Vec3 {
    [0, 1, 2].map(|a| -40.0 * (x[a] - 0.5) - 0.3 * v[a])
}

/// One velocity-Verlet step of a unit mass, with the force of the start of the step.
fn step_alone(g: &mut Grain) {
    let next = fluid_force(g.x, g.v);
    for a in 0..3 {
        g.v[a] += 0.5 * DT * g.f[a];
        g.x[a] += DT * g.v[a];
        g.v[a] += 0.5 * DT * next[a];
    }
    g.f = next;
}

fn expected() -> BTreeMap<u32, Grain> {
    let mut grains: BTreeMap<u32, Grain> = (0..GRAINS).map(|tag| (tag, start(tag))).collect();
    for step in 0..STEPS {
        grains.values_mut().for_each(step_alone);
        if step == INSERTED_AT {
            grains.insert(INSERTED, start(INSERTED));
        }
        if step == REMOVED_AT {
            grains.remove(&REMOVED);
        }
    }
    grains
}

fn push(atoms: &mut Atom, registry: &AtomDataRegistry, tag: u32) {
    let grain = start(tag);
    ParticleStore::new(atoms, registry)
        .push_default_local(u64::from(GRAINS))
        .unwrap();
    let row = atoms.nlocal() as usize - 1;
    atoms.tag[row] = tag;
    atoms.pos[row] = grain.x.map(|x| x as Real);
    atoms.vel[row] = grain.v.map(|v| v as Real);
    atoms.cutoff_radius[row] = 0.01;
}

fn dem(ranks: [i32; 3]) -> App {
    let mut app = App::new();
    app.add_resource(Config::from_str(&format!(
        "[domain]\nx_high = 1.0\ny_high = 1.0\nz_high = 1.0\n\
         boundary_x = \"fixed\"\nboundary_y = \"fixed\"\nboundary_z = \"fixed\"\n\
         [neighbor]\nbin_size = 0.05\nevery = 1\ncheck = false\nsort_every = 1\n\
         [comm]\nprocessors_x = {}\nprocessors_y = {}\nprocessors_z = {}\n",
        ranks[0], ranks[1], ranks[2]
    )));
    app.add_plugins(AtomPlugin)
        .add_plugins(DomainPlugin)
        .add_plugins(NeighborPlugin)
        .add_plugins(CommunicationPlugin)
        .add_plugins(VelocityVerletPlugin::new());
    app.add_setup_system(
        |mut atoms: ResMut<Atom>, registry: Res<AtomDataRegistry>, comm: Res<CommResource>| {
            atoms.dt = DT;
            for tag in (0..GRAINS).filter(|_| comm.rank() == 0) {
                push(&mut atoms, &registry, tag);
            }
        },
        ScheduleSetupSet::Setup,
    );
    let mut step = 0;
    app.add_update_system(
        (move |mut atoms: ResMut<Atom>, registry: Res<AtomDataRegistry>, domain: Res<Domain>| {
            let x = start(INSERTED).x;
            let here = (0..3)
                .all(|a| (domain.sub_domain_low[a]..domain.sub_domain_high[a]).contains(&x[a]));
            if step == INSERTED_AT && here {
                push(&mut atoms, &registry, INSERTED);
            }
            if step == REMOVED_AT {
                let row = (0..atoms.nlocal() as usize).find(|&i| atoms.tag[i] == REMOVED);
                if let Some(row) = row {
                    ParticleStore::new(&mut atoms, &registry)
                        .swap_remove(row)
                        .unwrap();
                }
            }
            step += 1;
        })
        .after(remove_ghost_atoms),
        ParticleSimScheduleSet::PreExchange,
    );
    install_fluid_forces(&mut app);
    app.add_update_system(add_fluid_force, ParticleSimScheduleSet::Force);
    app
}

fn gas() -> App {
    let mut app = App::new();
    app.add_resource(ParticleSet::default());
    app.add_resource(InterphaseForces::default());
    app.add_update_system(
        |grains: Res<ParticleSet>, mut forces: ResMut<InterphaseForces>| {
            forces.force = grains
                .particles
                .iter()
                .map(|g| fluid_force(g.center, g.velocity))
                .collect();
        },
        MeshScheduleSet::Output,
    );
    app
}

/// Couples the two on `ranks`, and returns on how many steps the rows of this rank changed.
fn run(ranks: [i32; 3]) -> usize {
    let mut app = App::new();
    app.add_subapp("dem", dem(ranks));
    app.add_subapp("cfd", gas());
    app.add_resource(ParticleSpec { radius: 0.01 });
    app.add_update_system(export_kinematics, CouplePhase::Export);
    app.add_update_system(tick_subapp("cfd", 1), CouplePhase::TickCfd);
    app.add_update_system(import_force, CouplePhase::Import);
    app.add_update_system(tick_subapp("dem", 1), CouplePhase::TickSoil);
    app.prepare();
    app.get_mut_resource(TypeId::of::<SubApps>())
        .unwrap()
        .borrow_mut()
        .downcast_mut::<SubApps>()
        .unwrap()
        .prepare("dem");

    let (mut changes, mut order) = (0, Vec::new());
    for _ in 0..STEPS {
        app.run();
        with_subapp_resource::<Atom>(&app, "dem", |atoms| {
            let now = atoms.tag[..atoms.nlocal() as usize].to_vec();
            changes += usize::from(now != order);
            order = now;
        });
    }

    let mut expected = expected();
    let mut found = 0.0;
    with_subapp_resource::<Atom>(&app, "dem", |atoms| {
        for i in 0..atoms.nlocal() as usize {
            let tag = atoms.tag[i];
            let alone = expected
                .remove(&tag)
                .unwrap_or_else(|| panic!("grain {tag} unexpected"));
            for a in 0..3 {
                let (x, v) = (atoms.pos[i][a], atoms.vel[i][a]);
                assert!(
                    (x - alone.x[a]).abs() < 1e-11,
                    "grain {tag}: x {x} not {}",
                    alone.x[a]
                );
                assert!(
                    (v - alone.v[a]).abs() < 1e-10,
                    "grain {tag}: v {v} not {}",
                    alone.v[a]
                );
            }
            found += 1.0;
        }
    });
    let subs = app.get_resource_ref::<SubApps>().unwrap();
    let dem = subs.find("dem").unwrap();
    let comm = dem
        .resource_cell(TypeId::of::<CommResource>())
        .unwrap()
        .borrow();
    let all = comm
        .downcast_ref::<CommResource>()
        .unwrap()
        .all_reduce_sum_f64(found);
    assert_eq!(
        all,
        f64::from(GRAINS),
        "one grain was inserted and one removed"
    );
    changes
}

#[cfg(not(feature = "mpi-routing"))]
#[test]
fn every_grain_gets_its_own_force_when_rows_move() {
    assert!(
        run([1, 1, 1]) > 20,
        "SOIL must reorder its rows during this test"
    );
}

#[cfg(feature = "mpi-routing")]
#[test]
fn every_grain_gets_its_own_force_on_1_2_and_4_ranks() {
    const CHILD: &str = "DEM_CFD_FORCE_FOLLOWS_GRAIN_CHILD";
    if let Ok(ranks) = std::env::var(CHILD) {
        let grid = match ranks.as_str() {
            "1" => [1, 1, 1],
            "2" => [2, 1, 1],
            _ => [2, 2, 1],
        };
        assert!(
            run(grid) > 20,
            "SOIL must reorder its rows during this test"
        );
        soil_core::finalize_mpi();
        return;
    }
    for ranks in ["1", "2", "4"] {
        let status = std::process::Command::new("mpirun")
            .args(["--oversubscribe", "-np", ranks])
            .arg(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "every_grain_gets_its_own_force_on_1_2_and_4_ranks",
                "--nocapture",
            ])
            .env(CHILD, ranks)
            .env("OMPI_MCA_btl", "self,vader")
            .status()
            .expect("run mpirun");
        assert!(status.success(), "{ranks} ranks: {status}");
    }
}
