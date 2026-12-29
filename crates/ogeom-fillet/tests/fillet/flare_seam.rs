//! A round in the crotch of an arm leaning on a tube that flares out
//! further up: the ball's contact on the tube rises with the crease
//! toward the arm's top and, over a short stretch between the stations a
//! ball's fit is read at, crosses the seam where the tube meets its flare
//! tangent.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_geom::Curve3d as _;
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn dir(v: Vector) -> Direction {
    Direction::new(v, T).unwrap()
}

/// Whether `edge` runs, at nine points along it, where `on` holds.
fn runs_on(model: &Model, edge: &Shape, on: &dyn Fn(Point) -> bool) -> bool {
    let Some((c, (a, b))) = ogeom_algo::placed_edge_curve(model, edge, T).unwrap() else {
        return false;
    };
    (0..=8).all(|i| on(c.point_at(a + (b - a) * f64::from(i) / 8.0, T).unwrap()))
}

/// A tube of radius 1 up Z from the origin, and an arm of radius 0.7 from
/// (0, 0, 2) along (cos 43°, 0, sin 43°), its seam turned `seam` degrees
/// from the arm's upward normal toward +Y, where the crease's two arcs
/// meet. With a
/// `roof`, the tube runs up into a plate, its rim rounded at 0.8, so the
/// tube flares out into a torus from 0.4 above the crease's top. The
/// crease comes back in its two arcs.
fn arm_on_a_tube(roof: bool, seam: f64) -> (Model, Shape, Vec<Shape>) {
    let mut m = Model::new();
    let beta = 43.0_f64.to_radians();
    let (z0, arm) = (2.0, 0.7);
    let top = z0 + (1.0 + arm * beta.sin()) / beta.cos() * beta.sin() + arm * beta.cos();
    let h = top + 0.4 + 0.8;
    let frame = Frame::new(Point::ORIGIN, dir(Vector::Z), dir(-Vector::X), T).unwrap();
    let mut s = ogeom_algo::make_cylinder(&mut m, frame, 1.0, if roof { h + 0.5 } else { 6.0 }, T)
        .unwrap()
        .shape;
    if roof {
        let plate =
            Frame::new(Point::new(-3.0, -3.0, h), dir(Vector::Z), dir(Vector::X), T).unwrap();
        let plate = ogeom_algo::make_box(&mut m, plate, (6.0, 6.0, 1.0), T)
            .unwrap()
            .shape;
        let joined = ogeom_bool::fuse(&mut m, &s, &plate, T).unwrap().shape;
        let rim: Vec<Shape> = explore_unique(&m, &joined, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .filter(|e| {
                runs_on(&m, e, &|p| {
                    (p.x.hypot(p.y) - 1.0).abs() < 1e-6 && (p.z - h).abs() < 1e-6
                })
            })
            .collect();
        assert_eq!(rim.len(), 2, "the tube's rim under the plate");
        s = ogeom_fillet::BlendRequest::new()
            .round(rim.iter().cloned(), 0.8)
            .build(&mut m, &joined, T)
            .unwrap()
            .shape;
    }
    let a = Vector::new(beta.cos(), 0.0, beta.sin());
    let n = Vector::new(-beta.sin(), 0.0, beta.cos());
    let seam = seam.to_radians();
    let x = n * seam.cos() + Vector::Y * seam.sin();
    let foot = Point::new(0.0, 0.0, z0);
    let frame = Frame::new(foot, dir(a), dir(x), T).unwrap();
    let branch = ogeom_algo::make_cylinder(&mut m, frame, arm, 3.0, T)
        .unwrap()
        .shape;
    let s = ogeom_bool::fuse(&mut m, &s, &branch, T).unwrap().shape;
    let s = explore_unique(&m, &s, ShapeType::Solid).unwrap()[0].clone();
    assert!(ogeom_algo::check(&m, &s, T).unwrap().is_valid());
    let crease: Vec<Shape> = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            runs_on(&m, e, &|p| {
                let d = p - foot;
                (p.x.hypot(p.y) - 1.0).abs() < 1e-6
                    && ((d - a * d.dot(a)).magnitude() - arm).abs() < 1e-5
            })
        })
        .collect();
    assert_eq!(crease.len(), 2, "the crease, in two arcs");
    (m, s, crease)
}

/// Under the flare, the ball's contact on the tube crosses the seam onto
/// the torus over the crease's top, which the arm's seam puts between 0.25
/// and 0.5 of one of the crease's arcs. A marched band does not hand its
/// support over there, and the refusal names the seam.
#[test]
fn a_contact_crossing_a_flare_s_seam_mid_edge_is_refused_by_name() {
    let (mut m, s, crease) = arm_on_a_tube(true, 80.6);
    let Err(refusal) = ogeom_fillet::BlendRequest::new()
        .round(crease.iter().cloned(), 0.2)
        .build(&mut m, &s, T)
    else {
        panic!("a band rolled under the flare was built");
    };
    let why = refusal.to_string();
    assert!(why.contains("crosses a tangent seam"), "{why}");
    assert!(!why.contains("builds no round of this kind"), "{why}");
}

/// Without the flare the same round is built, sound, with the fill it has
/// where the arm's seam splits the crease elsewhere.
#[test]
fn the_same_crotch_without_a_flare_is_rounded() {
    let fill = |seam: f64| {
        let (mut m, s, crease) = arm_on_a_tube(false, seam);
        let volume = |m: &Model, s: &Shape| {
            ogeom_algo::volume_properties(m, s, ogeom_mesh::Deflection::default(), T)
                .unwrap()
                .mass
        };
        let before = volume(&m, &s);
        let built = ogeom_fillet::BlendRequest::new()
            .round(crease.iter().cloned(), 0.2)
            .build(&mut m, &s, T)
            .unwrap();
        assert!(ogeom_algo::check(&m, &built.shape, T).unwrap().is_valid());
        volume(&m, &built.shape) - before
    };
    let (read, other) = (fill(80.6), fill(60.0));
    assert!(read > 0.0, "{read}");
    // The two marches put their stations apart; the bands they fit agree to
    // the march's fit over a fill four hundredths large.
    assert!((read - other).abs() <= 1e-6, "{read} against {other}");
}
