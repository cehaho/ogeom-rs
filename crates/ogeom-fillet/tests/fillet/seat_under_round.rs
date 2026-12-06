//! An edge standing wholly under a rim's round, within its contact ring:
//! the seat the ball rests on, or a face the round reaches without ending
//! at it.
//!
//! A pin of radius `R` stands on the top of a rib whose end is a half disc
//! (straight sides at `x = ±w`, the half circle of radius `w` about
//! `(0, c)`), its foot rounded at `r`. The contact on the rib's top is a
//! circle of radius `rho = R + r` about the pin's axis; with `c + w < rho`
//! it holds the whole half circle, leaves the top over one side and comes
//! back over the other: the ball rests on a side, rolls round the end on
//! the half circle and comes back on the other side, three edges each
//! tangent to the next. The half circle stands under the round from end to
//! end, and it is the ball's seat, not a face the round reaches.
//!
//! With `R = 0.6`, `r = 1.4`, `w = 1.2`, `c = 0.3`: the contact crosses the
//! sides at `y = -1.6`, and the centre turns no tighter than the radius
//! past the crossings (`r k` = 0.9485, as for a pin 1.2 from a straight
//! edge).
//!
//! The same rib with a small pocket sunk in its top, where the contact
//! stays on it: the pocket's mouth stands under the round too, and the ball
//! rests on none of its edges.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test constructions")]

use core::f64::consts::{PI, TAU};

use ogeom_core::Tolerances;
use ogeom_geom::{CircleCurve, Curve, LineCurve, PlaneSurface, SurfaceGeometry};
use ogeom_math::{Circle, Direction, Frame, Plane, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The pin's radius.
const PIN: f64 = 0.6;

/// The round's radius.
const ROUND: f64 = 1.4;

/// The contact's radius on the rib's top, and the radius the centre runs at.
const RHO: f64 = PIN + ROUND;

/// The rib's half width, and the radius of its end.
const HALF: f64 = 1.2;

/// Where the centre of the rib's end stands along `y`, past the pin's axis.
const END: f64 = 0.3;

/// How far the rib runs back from the pin's axis.
const BACK: f64 = 8.0;

/// How thick the rib is.
const THICK: f64 = 2.0;

/// How tall the pin is.
const TALL: f64 = 5.0;

/// How far a point of an exact ball's arc may stand off the round, and a
/// point of the round off its ball: measured at most 3.1e-6, on the run's
/// piece 0.03 of the arc from either end, between the points the piece is
/// fitted through across its arcs (at those, a sixteenth apart, 9.4e-8).
/// The engine's own bar for that fit is 2e-5.
const ON_ITS_BALLS: f64 = 5e-6;

/// Where along each ball's arc, from the pin to its other touch, the round
/// is read: the ends, beside them where the run's piece strays most, and
/// between.
const ALONG_AN_ARC: [f64; 7] = [0.0, 0.03, 0.25, 0.5, 0.75, 0.97, 1.0];

/// How far a normal of the round may stand off its ball's, as unit
/// vectors: measured at most 1.6e-4.
const NORMALS: f64 = 5e-4;

/// How near a crossing, in azimuth, the round is not read against its
/// balls: where the torus hands over to the run's piece.
const BESIDE_A_CROSSING: f64 = 0.05;

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point::new(x, y, z), Direction::Z, Direction::X, T).unwrap()
}

/// The rib's outline at height `z`: a side, its end, the other side, its
/// back.
fn outline(model: &mut Model, z: f64) -> Shape {
    let corners = [
        Point::new(HALF, -BACK, z),
        Point::new(HALF, END, z),
        Point::new(-HALF, END, z),
        Point::new(-HALF, -BACK, z),
    ];
    let vertices: Vec<Shape> = corners
        .iter()
        .map(|&p| ogeom_algo::make_vertex(model, p).shape)
        .collect();
    let mut edges = Vec::with_capacity(4);
    for i in 0..4 {
        let (from, to) = (corners[i], corners[(i + 1) % 4]);
        let (curve, range) = if i == 1 {
            let circle = Circle::new(at(0.0, END, z), HALF, T).unwrap();
            (Curve::Circle(CircleCurve::new(circle)), (0.0, PI))
        } else {
            (
                Curve::Line(LineCurve::segment(from, to, T).unwrap()),
                (0.0, from.distance(to)),
            )
        };
        edges.push(
            ogeom_algo::make_edge_between(
                model,
                curve,
                range,
                &vertices[i],
                &vertices[(i + 1) % 4],
                T,
            )
            .unwrap()
            .shape,
        );
    }
    ogeom_algo::make_wire(model, &edges, T).unwrap().shape
}

/// The pin's outline at `z = 0`: one closed edge, its vertex toward `seam`.
fn foot_outline(model: &mut Model, seam: Direction) -> Shape {
    let frame = Frame::new(Point::ORIGIN, Direction::Z, seam, T).unwrap();
    let circle = CircleCurve::new(Circle::new(frame, PIN, T).unwrap());
    let range = ogeom_geom::Curve3d::domain(&circle);
    let edge = ogeom_algo::make_edge(model, circle.into(), range, T)
        .unwrap()
        .shape;
    ogeom_algo::make_wire(model, &[edge], T).unwrap().shape
}

/// The face on the plane at height `z` within `wires`.
fn flat(model: &mut Model, z: f64, wires: &[Shape]) -> Shape {
    ogeom_algo::make_face(
        model,
        PlaneSurface::new(Plane::new(at(0.0, 0.0, z))).into(),
        wires,
        T,
    )
    .unwrap()
    .shape
}

/// The faces of the prism of `profile` along `z` by `height`: those off the
/// plane `z = 0`, and the outline of the one on it.
fn walls(model: &mut Model, profile: &Shape, height: f64) -> (Vec<Shape>, Shape) {
    let prism = ogeom_algo::make_prism(model, profile, Vector::new(0.0, 0.0, height), T)
        .unwrap()
        .shape;
    let prism = ogeom_algo::baked_shape(model, &prism, T).unwrap().shape;
    let (on, off): (Vec<Shape>, Vec<Shape>) = explore_unique(model, &prism, ShapeType::Face)
        .unwrap()
        .into_iter()
        .partition(|f| {
            explore_unique(model, f, ShapeType::Vertex)
                .unwrap()
                .iter()
                .all(|v| point_of(model, v).z.abs() < 1e-9)
        });
    let [on] = on.as_slice() else {
        panic!("one face of the prism at z = 0");
    };
    (off, model.outer_wire(on).unwrap().unwrap())
}

fn point_of(model: &Model, vertex: &Shape) -> Point {
    model.node(vertex).unwrap().data().as_vertex().unwrap().point
}

/// The pin on its rib, the rib's top at `z = 0`, and the pin's foot: one
/// closed edge, its vertex toward `seam`. Put together from its faces, the
/// top between the rib's walls and the pin's: a boolean would leave the
/// foot in two arcs, each with one crossing of its own.
fn pin_on_a_rib(model: &mut Model, seam: Direction) -> (Shape, Shape) {
    let below = outline(model, -THICK);
    let below = flat(model, -THICK, &[below]);
    let (mut faces, around) = walls(model, &below, THICK);
    let disc = foot_outline(model, seam);
    let disc = flat(model, 0.0, &[disc]);
    let (pin, foot) = walls(model, &disc, TALL);
    faces.extend(pin);
    faces.push(flat(model, 0.0, &[around, foot]));
    let sewn = ogeom_algo::sew(model, &faces, T).unwrap();
    let [shell] = sewn.shells.as_slice() else {
        panic!("the pin and its rib sew into one shell");
    };
    let solid = ogeom_algo::make_solid(model, std::slice::from_ref(shell))
        .unwrap()
        .shape;
    let solid = ogeom_algo::baked_shape(model, &solid, T).unwrap().shape;
    let check = ogeom_algo::check(model, &solid, T).unwrap();
    assert!(check.is_valid(), "{:?}", check.problems);
    let foot = foot_of(model, &solid);
    (solid, foot)
}

/// The pin's foot on `solid`: one closed edge.
fn foot_of(model: &Model, solid: &Shape) -> Shape {
    let foot: Vec<Shape> = explore_unique(model, solid, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            ogeom_algo::edge_vertices(model, e)
                .unwrap()
                .is_some_and(|(a, b)| {
                    [a, b].iter().all(|v| {
                        let p = point_of(model, v);
                        p.z.abs() < 1e-9 && (p.x.hypot(p.y) - PIN).abs() < 1e-6
                    })
                })
        })
        .collect();
    let [foot] = foot.as_slice() else {
        panic!("the pin's foot is one edge, not {}", foot.len());
    };
    let (a, b) = ogeom_algo::edge_vertices(model, foot).unwrap().unwrap();
    assert!(a.is_same(&b), "closed on itself");
    foot.clone()
}

/// What the round's ball touches besides the pin.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Seat {
    /// The rib's top.
    Top,
    /// A straight side of the top's outline.
    Side,
    /// The half circle at the rib's end.
    End,
}

/// The exact ball of the round at azimuth `phi` about the pin's axis: its
/// centre, its foot on the pin, its other touch and what that is on. The
/// touch is the contact itself where the top holds it, else the nearest
/// point of the top's outline.
fn ball(phi: f64) -> (Point, Point, Point, Seat) {
    let (s, c) = phi.sin_cos();
    let (x, y) = (RHO * c, RHO * s);
    let (touch, seat) = if y > END {
        let (dx, dy) = (x, y - END);
        let d = dx.hypot(dy);
        (
            Point::new(HALF * dx / d, END + HALF * dy / d, 0.0),
            Seat::End,
        )
    } else if x.abs() > HALF {
        (Point::new(HALF.copysign(x), y, 0.0), Seat::Side)
    } else {
        (Point::new(x, y, 0.0), Seat::Top)
    };
    let off = (x - touch.x).hypot(y - touch.y);
    let z = (ROUND * ROUND - off * off).sqrt();
    (
        Point::new(x, y, z),
        Point::new(PIN * c, PIN * s, z),
        touch,
        seat,
    )
}

/// The point at fraction `u` of the arc from `a` to `b` about `centre`.
fn on_arc(centre: Point, a: Point, b: Point, u: f64) -> Point {
    let (p, q) = ((a - centre) / ROUND, (b - centre) / ROUND);
    let axis = p.cross(q).normalized(T).unwrap();
    let theta = p.dot(q).clamp(-1.0, 1.0).acos() * u;
    centre + (p * theta.cos() + axis.cross(p) * theta.sin()) * ROUND
}

/// How far the azimuth `phi` stands from the nearer of the two where the
/// contact crosses the rib's sides.
fn to_a_crossing(phi: f64) -> f64 {
    let leaves = -(HALF / RHO).acos();
    [leaves, -PI - leaves]
        .iter()
        .map(|c| {
            let d = (phi - c).rem_euclid(TAU);
            d.min(TAU - d)
        })
        .fold(f64::INFINITY, f64::min)
}

/// The centre nearest `p` of the round's balls: sampled round the pin, then
/// refined about the best sample.
fn nearest_centre(p: Point) -> Point {
    let from = |phi: f64| p.distance(ball(phi).0);
    let n = 720;
    let step = TAU / f64::from(n);
    let mut best = (f64::INFINITY, 0.0);
    for k in 0..n {
        let phi = f64::from(k) * step;
        let r = from(phi);
        if r < best.0 {
            best = (r, phi);
        }
    }
    let (mut lo, mut hi) = (best.1 - step, best.1 + step);
    for _ in 0..100 {
        let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
        if from(a) <= from(b) {
            hi = b;
        } else {
            lo = a;
        }
    }
    ball(0.5 * (lo + hi)).0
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

/// The round is built, valid, on its exact balls: the torus where the top
/// holds the contact, and one piece where the ball rests on the outline,
/// along a side, round the end and back along the other side. Each ball's
/// arc from the pin to its other touch lies on the result, at the two
/// joints of the outline too, and the round's normals are its balls'.
///
/// The half circle stands wholly under the round. Read as a face the round
/// reaches without ending at it, it hands the round to the routes that cut
/// or fuse a far feature, none of which builds a ball rolling over an
/// edge: the round was refused.
///
/// With the foot's vertex on either side: where the contact stays on the
/// top (the torus's piece passes it), and where it is off it (the run's
/// piece does). Round a closed rim with one run, the rim's own contact on
/// the pin and the run's run between the same two points, each one way
/// round the pin.
#[test]
fn a_ball_rolling_round_a_rib_s_end_rests_on_the_edge_under_its_round() {
    // The end's far point within the contact ring: the half circle under
    // the round from end to end.
    const { assert!(END + HALF < RHO) };
    for seam in [-Direction::Y, Direction::Y] {
        let mut model = Model::new();
        let (solid, foot) = pin_on_a_rib(&mut model, seam);
        let built = ogeom_fillet::BlendRequest::new()
            .round([foot], ROUND)
            .build(&mut model, &solid, T)
            .unwrap_or_else(|e| panic!("seam {seam:?}: {e}"))
            .shape;
        let check = ogeom_algo::check(&model, &built, T).unwrap();
        assert!(check.is_valid(), "seam {seam:?}: {:?}", check.problems);
        let faces = faces_on(&model, &built);
        let count =
            |want: fn(&SurfaceGeometry) -> bool| faces.iter().filter(|(_, s)| want(s)).count();
        assert_eq!(
            count(|s| matches!(s, SurfaceGeometry::Torus(_))),
            1,
            "seam {seam:?}: the torus where the top holds the contact"
        );
        assert_eq!(
            count(|s| matches!(s, SurfaceGeometry::BSpline(_))),
            1,
            "seam {seam:?}: one piece over the three edges"
        );
        // The exact arcs, round the whole pin but beside the crossings, and
        // at the joints of the outline (the contact at `y = END`) and a
        // thousandth either side.
        let joint = (END / RHO).asin();
        let mut azimuths: Vec<f64> = (0..36)
            .map(|k| (f64::from(k) + 0.5) * TAU / 36.0)
            .collect();
        for at in [joint, PI - joint] {
            azimuths.extend([at - 1e-3, at, at + 1e-3]);
        }
        let near = ogeom_algo::PointDistance::of(&model, &built, T).unwrap();
        let mut read = [0_usize; 3];
        for phi in azimuths {
            if to_a_crossing(phi) < BESIDE_A_CROSSING {
                continue;
            }
            let (centre, on_pin, touch, seat) = ball(phi);
            read[seat as usize] += 1;
            for u in ALONG_AN_ARC {
                let off = near
                    .nearest(on_arc(centre, on_pin, touch, u), T)
                    .unwrap()
                    .0;
                assert!(
                    off <= ON_ITS_BALLS,
                    "seam {seam:?}, phi {phi}, u {u}, on {seat:?}: {off:e} off"
                );
            }
        }
        assert!(
            read.iter().all(|n| *n >= 6),
            "seam {seam:?}: {read:?} balls read on the top, a side, the end"
        );
        // The round's own points, but those of the balls beside the
        // crossings: each a radius from its ball's centre, its normal from
        // the point to that centre.
        let deflection = ogeom_mesh::Deflection {
            chord: 1e-3,
            ..ogeom_mesh::Deflection::default()
        };
        let mut points = 0_usize;
        for (f, surface) in &faces {
            if !matches!(
                surface,
                SurfaceGeometry::Torus(_) | SurfaceGeometry::BSpline(_)
            ) {
                continue;
            }
            let mesh = ogeom_mesh::triangulate_face(&model, f, deflection, T).unwrap();
            for (p, n) in mesh.positions.iter().zip(&mesh.normals) {
                let centre = nearest_centre(*p);
                if to_a_crossing(centre.y.atan2(centre.x)) < BESIDE_A_CROSSING {
                    continue;
                }
                let gap = p.distance(centre) - ROUND;
                assert!(
                    gap.abs() <= ON_ITS_BALLS,
                    "seam {seam:?}: {p:?} stands {gap:e} off its ball"
                );
                let off = (*n - (centre - *p) / ROUND).magnitude();
                assert!(
                    off <= NORMALS,
                    "seam {seam:?}: {p:?}, its normal {n:?} stands {off:e} off its ball's"
                );
                points += 1;
            }
        }
        assert!(points > 500, "seam {seam:?}: {points} points read");
    }
}

/// The same pin and rib with a pocket 0.3 square sunk half a millimetre in
/// the rib's top behind the pin (`y` from -1.45 to -1.15, between the pin
/// and the contact, where the contact stays on the top): its mouth stands
/// wholly under the round, as the rib's end does, and the ball rests on
/// none of its edges. The round reaches the pocket's walls without ending
/// at them, while its ball rolls over the rib's end: not built. The seat
/// under the round excuses its own edges, not the pocket's.
#[test]
fn a_pocket_under_the_round_beside_its_seat_is_not_built_over() {
    let mut model = Model::new();
    let (solid, _) = pin_on_a_rib(&mut model, -Direction::Y);
    let pocket = ogeom_algo::make_box(&mut model, at(-0.15, -1.45, -0.5), (0.3, 0.3, 1.0), T)
        .unwrap()
        .shape;
    let solid = ogeom_bool::cut(&mut model, &solid, &pocket, T)
        .unwrap()
        .shape;
    let check = ogeom_algo::check(&model, &solid, T).unwrap();
    assert!(check.is_valid(), "{:?}", check.problems);
    // The mouth: four edges of the top behind the pin, each wholly between
    // the pin and the contact ring.
    let mouth = explore_unique(&model, &solid, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            ogeom_algo::edge_vertices(&model, e)
                .unwrap()
                .is_some_and(|(a, b)| {
                    [a, b].iter().all(|v| {
                        let p = point_of(&model, v);
                        let rho = p.x.hypot(p.y);
                        p.z.abs() < 1e-9 && p.y < -1.0 && rho > PIN + 0.1 && rho < RHO - 0.1
                    })
                })
        })
        .count();
    assert_eq!(mouth, 4, "the pocket's mouth");
    let foot = foot_of(&model, &solid);
    let refused = ogeom_fillet::BlendRequest::new()
        .round([foot], ROUND)
        .build(&mut model, &solid, T)
        .expect_err("a round reaching a pocket while its ball rolls over an edge is not built");
    assert!(
        matches!(refused, ogeom_core::OgeomError::Construction(_)),
        "{refused}"
    );
}
