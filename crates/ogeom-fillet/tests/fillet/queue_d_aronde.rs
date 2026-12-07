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

use crate::on_faces::OnFaces;

const T: Tolerances = Tolerances::millimetres();

/// The pin's radius.
const PIN: f64 = 0.6;

/// The round's radius.
const ROUND: f64 = 1.4;

/// The contact's radius on the plate, and the radius the centre runs at.
const RHO: f64 = PIN + ROUND;

/// How far a point of an exact ball's arc may stand off the round:
/// measured at most 3.4e-6 (3.2e-6 where the run is cut), on the run's
/// piece a sixty-fourth of the arc from either end. The piece is fitted
/// through seventeen points of each arc, a sixteenth apart, and holds
/// those within 6e-7; it passes them on knots each the mean of three of
/// their parameters, which leaves the span at each end of the arc twice as
/// long as the others, and it strays most there. The engine's own bar for
/// that fit is 2e-5.
const ON_ITS_BALLS: f64 = 4e-6;

/// [`ON_ITS_BALLS`] for the run nearest folding that is not cut
/// (`r k` = 0.9997 at `d = 1.070`): measured 4.9e-6, beside its crossings.
const ON_ITS_BALLS_NEAR_FOLDING: f64 = 6e-6;

/// The fractions of each ball's arc, from the pin to its other touch, the
/// round is read at: the thirty-seconds, which fall at and midway between
/// the seventeen points the run's piece is fitted through, and the
/// sixty-fourths within a sixteenth of either end, where it strays most.
fn along_an_arc() -> Vec<f64> {
    (0..=64)
        .filter(|j| j % 2 == 0 || *j < 4 || *j > 60)
        .map(|j| f64::from(j) / 64.0)
        .collect()
}

/// How far past a crossing, along the run's azimuth, the exact arcs are
/// read from: the cut reaches 0.0402 there at `d = 1` (less nearer the
/// fold's least), and the arcs short of that are swallowed in part.
const PAST_THE_CUT: f64 = 0.041;

/// How far either side of a crossing, in azimuth, the exact arcs of a run
/// not cut are read too: within the thousandth of the crossing's arc the
/// whole result leaves to the edge there, and just past it.
const BESIDE_A_CROSSING: [f64; 6] = [-3e-3, -1e-3, -3e-4, 3e-4, 1e-3, 3e-3];

/// How far a normal of the round may stand off its ball's, as unit
/// vectors: measured at most 9.1e-3 at `d = 1`, beside `X`'s ends.
const NORMALS: f64 = 1e-2;

/// How far the run's piece's normal may stand off its ball's at `X`'s own
/// ends, as unit vectors. The exact sweep has no normal there (its fold
/// starts at `A` and ends at `B`), and the fitted one turns over within a
/// few ten-thousandths of the run beside them: the piece meets each at the
/// first place of its surface facing the ball within a cosine of 0.999,
/// which is `sqrt(2 * (1 - 0.999))` = 4.4722e-2 between unit vectors.
/// Measured 4.462e-2 to 4.472e-2 at the four.
const NORMALS_AT_ENDS: f64 = 4.48e-2;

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

/// The exact ball of the round at azimuth `phi`: resting on the edge
/// between the crossings, on the plate off them. Its centre, its foot on
/// the pin and its other touch.
fn ball(d: f64, phi: f64) -> (Point, Point, Point) {
    let first = (d / RHO).asin();
    if (first..=core::f64::consts::PI - first).contains(&phi) {
        return resting(d, phi);
    }
    let (s, c) = phi.sin_cos();
    (
        Point::new(RHO * c, RHO * s, ROUND),
        Point::new(PIN * c, PIN * s, ROUND),
        Point::new(RHO * c, RHO * s, 0.0),
    )
}

/// The point at fraction `u` of the arc from `a` to `b` about `centre`.
fn on_arc(centre: Point, a: Point, b: Point, u: f64) -> Point {
    let (p, q) = ((a - centre) / ROUND, (b - centre) / ROUND);
    let axis = p.cross(q).normalized(T).unwrap();
    let theta = p.dot(q).clamp(-1.0, 1.0).acos() * u;
    centre + (p * theta.cos() + axis.cross(p) * theta.sin()) * ROUND
}

/// The nearest centre to `p` of the band's balls (a radius up the pin's
/// offset, off the run), and of the run's.
fn nearest_centres(d: f64, p: Point) -> [Point; 2] {
    let first = (d / RHO).asin();
    let last = core::f64::consts::PI - first;
    // The band's: in closed form where the nearest point of its circle is
    // off the run, else at a crossing.
    let psi = p.y.atan2(p.x);
    let band = if (first..=last).contains(&psi) {
        let at = |a: f64| Point::new(RHO * a.cos(), RHO * a.sin(), ROUND);
        let (f, l) = (at(first), at(last));
        if p.distance(f) <= p.distance(l) { f } else { l }
    } else {
        Point::new(RHO * psi.cos(), RHO * psi.sin(), ROUND)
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
    [band, resting(d, 0.5 * (lo + hi)).0]
}

/// How far `p` stands from the nearest centre of the round's balls.
fn from_the_centres(d: f64, p: Point) -> f64 {
    let [band, run] = nearest_centres(d, p);
    p.distance(band).min(p.distance(run))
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
/// cut the result holds the exact balls' arcs within [`ON_ITS_BALLS`]; and
/// no point of the round near the crossings stands inside a ball by more
/// than that.
#[test]
fn the_cut_round_holds_its_balls_and_stands_inside_none() {
    for d in [1.0, 1.068] {
        holds_its_balls_and_stands_inside_none(d);
    }
}

/// [`the_cut_round_holds_its_balls_and_stands_inside_none`] at `d`.
fn holds_its_balls_and_stands_inside_none(d: f64) {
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
    // Past the cut, the exact arcs. A point the whole result reads off
    // them is read on the run's own faces: beside `X` and the crossings
    // its foot stands within the band left to the edges, and at a few
    // places (106 of 13,000 read at `d = 1`, 7e-3 to 2.2e-2 off) it
    // is not found on the face at all.
    let first = (d / RHO).asin();
    let last = core::f64::consts::PI - first;
    let near = ogeom_algo::PointDistance::of(&model, &built, T).unwrap();
    let on_runs_faces = OnFaces::of(&model, &runs, T);
    for k in 0..=30 {
        let phi = PAST_THE_CUT
            + first
            + (last - first - 2.0 * PAST_THE_CUT) * f64::from(k) / 30.0;
        let (c, a, b) = resting(d, phi);
        for u in along_an_arc() {
            let p = on_arc(c, a, b, u);
            let mut off = near.nearest(p, T).unwrap().0;
            if off > ON_ITS_BALLS {
                off = off.min(on_runs_faces.off(p, T));
            }
            assert!(off <= ON_ITS_BALLS, "d {d}, phi {phi}, u {u}: {off:e} off");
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
            assert!(gap >= -2e-6, "d {d}: {p:?} stands {:e} inside a ball", -gap);
        }
    }
    assert!(read > 500, "d {d}: {read} points read");
    assert_eq!(shared.len(), 6, "d {d}: three edges at each crossing");
}

/// At `d = 1`, meshed fine about the crossings (where `X` leaves the arcs
/// at `A` and comes back at `B`, the round's normals turning from the
/// band's balls to the run's): each point's normal is its ball's, from the
/// point to its centre; on `X`, where it stands on a ball of each, either's.
///
/// `X`'s own ends, its vertices at `A` and `B`, are read apart. The fitted
/// surface of the run's piece turns over beside them, not through them, so
/// their own place on it is on the sheet turned back; the piece's ring was
/// open in its chart there, `X` ending at that place and the section's arc
/// at one a ten-thousandth of the run away, and the mesh took the vertex's
/// normal at the former, opposite its ball's. Each is now one point of
/// each face meeting there, the band's and the run's, none turned back,
/// and the run's within [`NORMALS_AT_ENDS`] of its ball's.
#[test]
fn the_cut_round_turns_its_normals_with_its_balls() {
    let d = 1.0;
    let mut model = Model::new();
    let (solid, foot) = pin_near_an_edge(&mut model, d);
    let built = ogeom_fillet::BlendRequest::new()
        .round(foot.iter().cloned(), ROUND)
        .build(&mut model, &solid, T)
        .unwrap()
        .shape;
    let first = (d / RHO).asin();
    let last = core::f64::consts::PI - first;
    let to_crossing = |p: Point| {
        let psi = p.y.atan2(p.x);
        (psi - first).abs().min((psi - last).abs())
    };
    // `X`'s ends: the result's vertices on a crossing's arc, off its ends.
    let ends: Vec<Point> = explore_unique(&model, &built, ShapeType::Vertex)
        .unwrap()
        .into_iter()
        .map(|v| model.node(&v).unwrap().data().as_vertex().unwrap().point)
        .filter(|p| to_crossing(*p) <= 1e-6 && p.x.hypot(p.y) > PIN + 0.1 && p.z > 0.1)
        .collect();
    assert_eq!(ends.len(), 4, "{ends:?}");
    let deflection = ogeom_mesh::Deflection {
        chord: 1e-5,
        ..ogeom_mesh::Deflection::default()
    };
    let (mut read, mut at_ends, mut turned_back) = (0, 0, 0);
    let mut worst_at_ends: f64 = 0.0;
    for (f, surface) in faces_on(&model, &built) {
        if !matches!(surface, SurfaceGeometry::Torus(_) | SurfaceGeometry::BSpline(_)) {
            continue;
        }
        let mesh = ogeom_mesh::triangulate_face(&model, &f, deflection, T).unwrap();
        for (p, n) in mesh.positions.iter().zip(&mesh.normals) {
            if to_crossing(*p) > 0.01 {
                continue;
            }
            let centres = nearest_centres(d, *p);
            let nearest = centres
                .iter()
                .map(|c| p.distance(*c))
                .fold(f64::INFINITY, f64::min);
            let off = centres
                .iter()
                .filter(|c| p.distance(**c) <= nearest + 2e-6)
                .map(|c| (*n - (*c - *p) / ROUND).magnitude())
                .fold(f64::INFINITY, f64::min);
            if ends.iter().any(|e| e.distance(*p) <= 1e-9) {
                // The crossing's ball is the band's last and the run's
                // first: one centre for both faces there.
                at_ends += 1;
                if n.dot((centres[1] - *p) / ROUND) < 0.0 {
                    turned_back += 1;
                }
                let most = if matches!(surface, SurfaceGeometry::BSpline(_)) {
                    worst_at_ends = worst_at_ends.max(off);
                    NORMALS_AT_ENDS
                } else {
                    NORMALS
                };
                assert!(off <= most, "{p:?}, X's end: its normal {n:?} stands {off:e} off its ball's");
                continue;
            }
            read += 1;
            assert!(off <= NORMALS, "{p:?}: its normal {n:?} stands {off:e} off its ball's");
        }
    }
    assert!(read > 500, "{read} points read");
    // Each end once in each of the two faces meeting there: one place in
    // each chart, the ring closed through it.
    assert_eq!(at_ends, 2 * ends.len(), "{at_ends} points at X's ends");
    assert_eq!(turned_back, 0, "{turned_back} normals turned back at X's ends");
    // The bar is the engine's, met, not a slack: the run's piece stands at
    // it at one end at least.
    assert!(worst_at_ends > 4.4e-2, "{worst_at_ends:e} at most at X's ends");
}

/// Folded too slightly for the cut to be read (`r k` = 1.00012 at
/// `d = 1.069`): at a point of `X` between `A` and `B` the band's balls are
/// not found to swallow the run's ball's arc a billionth of the run past
/// the end. Not cut, and refused by name.
/// With `d = 1.068` built and `d = 1.070` not folded, the pins of a ratchet:
/// a fix that builds this one moves it to the folds cut.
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
/// tighter than the radius (from `d = 1.0696`), and the round is built as
/// before.
///
/// Not cut, it holds its exact balls' arcs from one crossing to the other
/// and through both: on each crossing's own ball, where the torus hands
/// over to the run's piece, and within [`BESIDE_A_CROSSING`] either side.
/// Within a thousandth of the crossing's arc the whole result leaves a
/// point's foot to that edge and reads the edge's distance (up to 9.9e-4
/// at `d = 1.2`, the same at `d = 1.6`): those are read on the round's own
/// faces, and stand on them as near as any other.
#[test]
fn a_rolling_ball_turning_no_tighter_than_its_radius_is_built() {
    for d in [1.070, 1.1, 1.2] {
        let mut model = Model::new();
        let (solid, foot) = pin_near_an_edge(&mut model, d);
        let built = ogeom_fillet::BlendRequest::new()
        .round(foot.iter().cloned(), ROUND)
        .build(&mut model, &solid, T).unwrap();
        let check = ogeom_algo::check(&model, &built.shape, T).unwrap();
        assert!(check.is_valid(), "d {d}: {:?}", check.problems);
        let faces = faces_on(&model, &built.shape);
        let rounds: Vec<&Shape> = faces
            .iter()
            .filter(|(_, s)| matches!(s, SurfaceGeometry::Torus(_) | SurfaceGeometry::BSpline(_)))
            .map(|(f, _)| f)
            .collect();
        let on_the_round = OnFaces::of(&model, &rounds, T);
        let near = ogeom_algo::PointDistance::of(&model, &built.shape, T).unwrap();
        let first = (d / RHO).asin();
        let last = core::f64::consts::PI - first;
        let mut azimuths: Vec<f64> = (0..=10)
            .map(|k| first + (last - first) * f64::from(k) / 10.0)
            .collect();
        for at in [first, last] {
            azimuths.extend(BESIDE_A_CROSSING.map(|beside| at + beside));
        }
        let most = if d < 1.1 {
            ON_ITS_BALLS_NEAR_FOLDING
        } else {
            ON_ITS_BALLS
        };
        let mut on_faces = 0_usize;
        for phi in azimuths {
            let (c, a, b) = ball(d, phi);
            for u in along_an_arc() {
                let p = on_arc(c, a, b, u);
                let mut off = near.nearest(p, T).unwrap().0;
                if off > most {
                    on_faces += 1;
                    off = off.min(on_the_round.off(p, T));
                }
                assert!(off <= most, "d {d}, phi {phi}, u {u}: {off:e} off");
            }
        }
        // The band is met: without the faces' own reading the crossings
        // would not be read at all.
        assert!(on_faces > 0, "d {d}: no point read on the round's own faces");
    }
}
