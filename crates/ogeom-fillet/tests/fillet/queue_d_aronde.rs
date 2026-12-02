//! A rolling ball whose centre turns tighter than its radius where it
//! comes to rest on an edge: the envelope of its balls turns back on itself
//! (a swallowtail), and the round is cut short where the band's balls
//! swallow it, or refused by name where it is not.
//!
//! A pin of radius `R` on a plate whose straight edge passes `d` from the
//! pin's axis, its foot rounded at `r`: the contact on the plate (a circle
//! of radius `rho = R + r`) leaves over the edge and the ball rests on it.
//! Just past the crossing the centre runs where the pin's offset (a
//! cylinder of radius `rho`) meets the pipe of radius `r` about the edge,
//! their normals square there, so its curvature is
//! `k^2 = (1 / rho)^2 + (sin^2 t / r)^2`, `cos t = d / rho`, pointing
//! between the two contacts: the sweep folds where
//! `(r / rho)^2 + (1 - d^2 / rho^2)^2 >= 1`.
//! With `R = 0.6`, `r = 1.4`: folds for `d < 1.0696` (`r k` = 1.0259 at
//! `d = 1`, 1.1225 at `d = 0.7`), regular beyond (0.9485 at `d = 1.2`).
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test constructions")]

use ogeom_core::Tolerances;
use ogeom_geom::SurfaceGeometry;
use ogeom_math::{Direction, Frame, Point};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The pin's radius.
const PIN: f64 = 0.6;

/// The round's radius.
const ROUND: f64 = 1.4;

/// The contact's radius on the plate, and the radius the centre runs at.
const RHO: f64 = PIN + ROUND;

/// The pin on its plate, the plate's edge `d` from the axis, and the foot's
/// edges.
fn pin_near_an_edge(model: &mut Model, d: f64) -> (Shape, Vec<Shape>) {
    let at = |x: f64, y: f64, z: f64| {
        Frame::new(Point::new(x, y, z), Direction::Z, Direction::X, T).unwrap()
    };
    let plate = ogeom_algo::make_box(model, at(-10.0, -8.0, -2.0), (20.0, 8.0 + d, 2.0), T)
        .unwrap()
        .shape;
    let pin = ogeom_algo::make_cylinder(model, at(0.0, 0.0, 0.0), PIN, 5.0, T)
        .unwrap()
        .shape;
    let solid = ogeom_bool::fuse(model, &plate, &pin, T).unwrap().shape;
    let foot = explore_unique(model, &solid, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            ogeom_algo::edge_vertices(model, e)
                .unwrap()
                .is_some_and(|(a, b)| {
                    [a, b].iter().all(|v| {
                        let p = model.node(v).unwrap().data().as_vertex().unwrap().point;
                        p.z.abs() < 1e-9 && (p.x.hypot(p.y) - PIN).abs() < 1e-6
                    })
                })
        })
        .collect();
    (solid, foot)
}

/// The exact ball resting on the edge at azimuth `phi` (between the
/// crossings): its centre, its foot on the pin and its touch on the edge.
fn resting(d: f64, phi: f64) -> (Point, Point, Point) {
    let (s, c) = phi.sin_cos();
    let z = (ROUND * ROUND - (RHO * s - d).powi(2)).sqrt();
    (
        Point::new(RHO * c, RHO * s, z),
        Point::new(PIN * c, PIN * s, z),
        Point::new(RHO * c, d, 0.0),
    )
}

/// The point at fraction `u` of the arc from `a` to `b` about `centre`.
fn on_arc(centre: Point, a: Point, b: Point, u: f64) -> Point {
    let (p, q) = ((a - centre) / ROUND, (b - centre) / ROUND);
    let axis = p.cross(q).normalized(T).unwrap();
    let theta = p.dot(q).clamp(-1.0, 1.0).acos() * u;
    centre + (p * theta.cos() + axis.cross(p) * theta.sin()) * ROUND
}

/// How far `p` stands from the nearest centre of the round's balls: the
/// band's (a radius up the pin's offset, off the run) and the run's.
fn from_the_centres(d: f64, p: Point) -> f64 {
    let first = (d / RHO).asin();
    let last = core::f64::consts::PI - first;
    // The band's: in closed form where the nearest point of its circle is
    // off the run, else at a crossing.
    let psi = p.y.atan2(p.x);
    let band = if (first..=last).contains(&psi) {
        [first, last]
            .iter()
            .map(|a| p.distance(Point::new(RHO * a.cos(), RHO * a.sin(), ROUND)))
            .fold(f64::INFINITY, f64::min)
    } else {
        (p.x.hypot(p.y) - RHO).hypot(p.z - ROUND)
    };
    // The run's: sampled, then refined about the best sample.
    let at = |phi: f64| p.distance(resting(d, phi).0);
    let n = 2000;
    let mut best = (f64::INFINITY, first);
    for k in 0..=n {
        let phi = first + (last - first) * f64::from(k) / f64::from(n);
        let r = at(phi);
        if r < best.0 {
            best = (r, phi);
        }
    }
    let h = (last - first) / f64::from(n);
    let (mut lo, mut hi) = ((best.1 - h).max(first), (best.1 + h).min(last));
    for _ in 0..100 {
        let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
        if at(a) <= at(b) {
            hi = b;
        } else {
            lo = a;
        }
    }
    band.min(at(0.5 * (lo + hi)))
}

/// The surface each face of `shape` stands on.
fn faces_on(model: &Model, shape: &Shape) -> Vec<(Shape, SurfaceGeometry)> {
    explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .map(|f| {
            let data = model.node(&f).unwrap().data().as_face().unwrap().clone();
            let surface = model.geometry().surface(data.surface).unwrap().clone();
            (f, surface)
        })
        .collect()
}

/// Folded, mildly (`r k` = 1.026 at `d = 1`) and plainly (1.12 at
/// `d = 0.7`), and down to `r k` = 1.0005 at `d = 1.068`: each end of the
/// run cut short along the curve where the band's balls swallow its sweep,
/// and the round built valid. Before the cut these were refused by name,
/// and before that `d = 1.0` and `d = 0.9` came out "valid" with the fold
/// in, `d = 0.95` and `d = 0.7` refused in other words.
#[test]
fn a_rolling_ball_whose_sweep_folds_is_cut_where_the_band_swallows_it() {
    for d in [0.7, 0.9, 0.95, 1.0, 1.05, 1.068] {
        let mut model = Model::new();
        let (solid, foot) = pin_near_an_edge(&mut model, d);
        let built = ogeom_fillet::BlendRequest::new()
        .round(foot.iter().cloned(), ROUND)
        .build(&mut model, &solid, T)
            .unwrap_or_else(|e| panic!("d {d}: {e}"));
        let check = ogeom_algo::check(&model, &built.shape, T).unwrap();
        assert!(check.is_valid(), "d {d}: {:?}", check.problems);
    }
}

/// At `d = 1` the torus and the run's piece meet at each crossing along
/// three edges (the arc to `B`, the cut `X`, the arc from `A`); past the
/// cut the result holds the exact balls' arcs within 2e-6; and no point of
/// the round near the crossings stands inside a ball by more than that.
#[test]
fn the_cut_round_holds_its_balls_and_stands_inside_none() {
    let d = 1.0;
    let mut model = Model::new();
    let (solid, foot) = pin_near_an_edge(&mut model, d);
    let built = ogeom_fillet::BlendRequest::new()
        .round(foot.iter().cloned(), ROUND)
        .build(&mut model, &solid, T)
        .unwrap()
        .shape;
    let faces = faces_on(&model, &built);
    let tori: Vec<&Shape> = faces
        .iter()
        .filter(|(_, s)| matches!(s, SurfaceGeometry::Torus(_)))
        .map(|(f, _)| f)
        .collect();
    let runs: Vec<&Shape> = faces
        .iter()
        .filter(|(_, s)| matches!(s, SurfaceGeometry::BSpline(_)))
        .map(|(f, _)| f)
        .collect();
    assert!(!tori.is_empty() && !runs.is_empty());
    let edges_of = |fs: &[&Shape]| -> Vec<Shape> {
        fs.iter()
            .flat_map(|f| explore_unique(&model, f, ShapeType::Edge).unwrap())
            .collect()
    };
    let (on_tori, on_runs) = (edges_of(&tori), edges_of(&runs));
    let shared: Vec<&Shape> = on_tori
        .iter()
        .filter(|e| on_runs.iter().any(|x| x.is_same(e)))
        .collect();
    // Past the cut (it reaches 0.0402 along the run's azimuth), the exact
    // arcs.
    let first = (d / RHO).asin();
    let last = core::f64::consts::PI - first;
    let near = ogeom_algo::PointDistance::of(&model, &built, T).unwrap();
    for k in 0..=30 {
        let phi = 0.05 + first + (last - first - 0.1) * f64::from(k) / 30.0;
        let (c, a, b) = resting(d, phi);
        for j in 0..=16 {
            let p = on_arc(c, a, b, f64::from(j) / 16.0);
            let off = near.nearest(p, T).unwrap().0;
            assert!(off <= 2e-6, "phi {phi}, u {}: {off:e} off", f64::from(j) / 16.0);
        }
    }
    // The round's points about the crossings, none inside a ball.
    let deflection = ogeom_mesh::Deflection {
        chord: 5e-5,
        ..ogeom_mesh::Deflection::default()
    };
    let mut read = 0;
    for f in tori.iter().chain(&runs) {
        for p in ogeom_mesh::triangulate_face(&model, f, deflection, T)
            .unwrap()
            .positions
        {
            let psi = p.y.atan2(p.x);
            if (psi - first).abs().min((psi - last).abs()) > 0.06 {
                continue;
            }
            read += 1;
            let gap = from_the_centres(d, p) - ROUND;
            assert!(gap >= -2e-6, "{p:?} stands {:e} inside a ball", -gap);
        }
    }
    assert!(read > 500, "{read} points read");
    assert_eq!(shared.len(), 6, "three edges at each crossing");
}

/// Folded too slightly for the cut to be read (`r k` = 1.00012 at
/// `d = 1.069`: next to the crossing's arc the band's balls swallow the
/// sweep too shallowly for `X` to be found there): not cut, and refused by
/// name.
#[test]
fn a_fold_too_slight_to_cut_is_refused_by_name() {
    let mut model = Model::new();
    let (solid, foot) = pin_near_an_edge(&mut model, 1.069);
    let refused = ogeom_fillet::BlendRequest::new()
        .round(foot.iter().cloned(), ROUND)
        .build(&mut model, &solid, T)
        .expect_err("a fold not cut is not built");
    assert!(refused.to_string().contains("folds over itself"), "{refused}");
}

/// The same pin a little farther from the edge: the centre turns no
/// tighter than the radius, and the round is built as before.
#[test]
fn a_rolling_ball_turning_no_tighter_than_its_radius_is_built() {
    for d in [1.1, 1.2] {
        let mut model = Model::new();
        let (solid, foot) = pin_near_an_edge(&mut model, d);
        let built = ogeom_fillet::BlendRequest::new()
        .round(foot.iter().cloned(), ROUND)
        .build(&mut model, &solid, T).unwrap();
        let check = ogeom_algo::check(&model, &built.shape, T).unwrap();
        assert!(check.is_valid(), "d {d}: {:?}", check.problems);
    }
}
