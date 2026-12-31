//! A rod whose end is the wall of an upright cylinder, both walls standing
//! well past the slab the solid is cut to: the round of the crease between
//! them runs out past both the crease's ends, along where the two walls
//! still meet. The crease is held the way an exchange file may hold it, so
//! its own curve says little of where it goes on.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_fillet::BlendRequest;
use ogeom_geom::{Curve3d as _, SurfaceGeometry};
use ogeom_math::{Direction, Frame, Point};
use ogeom_topo::{EdgeRepr, Model, NodeData, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

struct Crossing {
    /// The upright wall's radius; it touches the plane `y = 0` from `y > 0`.
    wall: f64,
    /// The rod's radius, its axis along `y` through the origin.
    rod: f64,
    /// Half the slab's height, about `z = 0`.
    half: f64,
    /// The radius of the round.
    ball: f64,
}

impl Crossing {
    /// The solid, and its crease on the side of `x > 0`.
    fn solid(&self) -> (Model, Shape, Shape) {
        let mut m = Model::new();
        let far = 4.0 * (self.rod + self.ball);
        let foot = Point::new(0.0, self.wall, -far);
        let upright = Frame::new(foot, Direction::Z, Direction::X, T).unwrap();
        let wall = ogeom_algo::make_cylinder(&mut m, upright, self.wall, 2.0 * far, T).unwrap();
        // The rod's seam runs along its top, which the slab cuts away.
        let back = Point::new(0.0, -far, 0.0);
        let lying = Frame::new(back, Direction::Y, Direction::Z, T).unwrap();
        let rod = ogeom_algo::make_cylinder(&mut m, lying, self.rod, far + self.wall, T).unwrap();
        let whole = ogeom_bool::common(&mut m, &wall.shape, &rod.shape, T).unwrap();
        let wide = 2.0 * (self.wall + far);
        let corner = Point::new(-wide, -2.0 * far, -self.half);
        let level = Frame::new(corner, Direction::Z, Direction::X, T).unwrap();
        let size = (2.0 * wide, 2.0 * far + self.wall, 2.0 * self.half);
        let slab = ogeom_algo::make_box(&mut m, level, size, T).unwrap();
        let solid = ogeom_bool::common(&mut m, &whole.shape, &slab.shape, T)
            .unwrap()
            .shape;
        // The boolean's own fit of the crease, at this part's size.
        let near = 1e-5 * self.rod.max(1.0);
        let crease = explore_unique(&m, &solid, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .find(|e| {
                let (c, (a, b)) = ogeom_algo::placed_edge_curve(&m, e, T).unwrap().unwrap();
                [a, 0.7 * a + 0.3 * b, b].iter().all(|t| {
                    let p = c.point_at(*t, T).unwrap();
                    p.x > 0.0
                        && (p.x.hypot(p.z) - self.rod).abs() < near
                        && (p.x.hypot(p.y - self.wall) - self.wall).abs() < near
                })
            })
            .expect("the rod's wall meets the upright one");
        (m, solid, crease)
    }

    /// Round the crease, its curve restated with `turned` of its curvature
    /// lost or gained at each end, and hold the round to the ball that rolls
    /// it: a ball touching both walls from inside stands its radius off each,
    /// so every point of the round, moved that radius inward along the
    /// normal, stands at a known distance from both axes.
    fn rounds_as_the_ball_rolls(&self, turned: f64) {
        let what = format!(
            "wall {} rod {} half {} ball {} turned {turned}",
            self.wall, self.rod, self.half, self.ball
        );
        let (mut m, solid, crease) = self.solid();
        restated(&mut m, &crease, 40, turned);
        let built = BlendRequest::new()
            .round([crease.clone()], self.ball)
            .build(&mut m, &solid, T)
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
        assert!(found.is_valid(), "{what}: {:?}", found.problems);
        assert!(built.history.is_deleted(&crease), "{what}");
        let rounds: Vec<Shape> = explore_unique(&m, &built.shape, ShapeType::Face)
            .unwrap()
            .into_iter()
            .filter(|f| {
                let surface = m.node(f).unwrap().data().as_face().unwrap().surface;
                let surface = m.geometry().surface(surface);
                matches!(surface, Some(SurfaceGeometry::BSpline(_)))
            })
            .collect();
        assert_eq!(rounds.len(), 1, "{what}: the walls stay cylinders");
        let chord = self.ball * 1e-3;
        let fine = ogeom_mesh::Deflection::with_chord(chord).unwrap();
        let mesh = ogeom_mesh::triangulate_face(&m, &rounds[0], fine, T).unwrap();
        // The band is a surface fitted through the ball's arcs, and its
        // normal, carried over the ball's radius, leans by the fit.
        let fit = (5e-5 * self.ball).max(1e-6);
        let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
        for (p, n) in mesh.positions.iter().zip(&mesh.normals) {
            let c = *p - *n * self.ball;
            let off_rod = c.x.hypot(c.z) - (self.rod - self.ball);
            let off_wall = c.x.hypot(c.y - self.wall) - (self.wall - self.ball);
            let off = off_rod.abs().max(off_wall.abs());
            assert!(off < fit, "{what}: {off:e} off the ball at {p:?}");
            (low, high) = (low.min(p.z), high.max(p.z));
        }
        // From one end face to the other, as finely as the mesh follows the
        // face's rim.
        assert!(
            (low + self.half).abs() < chord && (high - self.half).abs() < chord,
            "{what}: the round runs from {low} to {high}"
        );
    }
}

/// The crease's own curve replaced by the one an exchange file may hold:
/// cubic pieces joined along their tangents alone, `turned` of the
/// curvature lost or gained at each end, standing off both walls by what
/// the edge's tolerance then says.
#[allow(clippy::cast_precision_loss, reason = "a piece index")]
fn restated(m: &mut Model, crease: &Shape, pieces: usize, turned: f64) {
    let (c, (a, b)) = ogeom_algo::placed_edge_curve(m, crease, T)
        .unwrap()
        .unwrap();
    let span = (b - a) / pieces as f64;
    let at = |i: usize| {
        if i == pieces {
            b
        } else {
            span.mul_add(i as f64, a)
        }
    };
    let slope = |i: usize| {
        let d = c.d1_at(at(i), T).unwrap();
        // Turning the slope a piece in by half of what the crease turns over
        // the piece changes the end's second derivative by the whole of it.
        if i == 1 {
            d + (c.d1_at(at(1), T).unwrap() - c.d1_at(a, T).unwrap()) * (0.5 * turned)
        } else if i + 1 == pieces {
            d - (c.d1_at(b, T).unwrap() - c.d1_at(at(i), T).unwrap()) * (0.5 * turned)
        } else {
            d
        }
    };
    let mut knots = vec![a; 4];
    let mut control = vec![c.point_at(a, T).unwrap()];
    for i in 0..pieces {
        control.push(c.point_at(at(i), T).unwrap() + slope(i) * (span / 3.0));
        control.push(c.point_at(at(i + 1), T).unwrap() - slope(i + 1) * (span / 3.0));
        let copies = if i + 1 == pieces { 4 } else { 2 };
        knots.extend(std::iter::repeat_n(at(i + 1), copies));
    }
    control.push(c.point_at(b, T).unwrap());
    let knots = ogeom_math::KnotVector::new(knots, 3).unwrap();
    let held = ogeom_geom::BSplineCurve::new(knots, control, T).unwrap();
    let off = (0..=400)
        .map(|i| a + (b - a) * f64::from(i) / 400.0)
        .map(|t| {
            let p = held.point_at(t, T).unwrap();
            p.distance(c.point_at(t, T).unwrap())
        })
        .fold(0.0, f64::max);
    let held = m.geometry_mut().add_curve(held.into());
    let NodeData::Edge(data) = m.node_mut(crease).unwrap().data_mut() else {
        panic!("a crease is an edge");
    };
    for repr in &mut data.representations {
        if let EdgeRepr::Curve3d { curve, .. } = repr {
            *curve = held;
        }
    }
    let wide = ogeom_core::Tolerance::new(1.1 * off.max(1e-7)).unwrap();
    m.widen(crease, wide).unwrap();
}

/// The ball from a fortieth of the rod's radius to half of it, on a wall
/// little wider than the rod and on one all but flat, over a crease that
/// turns through most of a right angle and over one a sixteenth as long.
#[test]
fn a_crease_whose_ends_misstate_its_bend_is_rounded_between_crossing_walls() {
    for (wall, half, ball) in [
        (8.0, 0.6, 0.05),
        (8.0, 0.6, 0.2),
        (8.0, 0.6, 1.0),
        (8.0, 0.06, 0.8),
        (3.0, 0.6, 0.8),
        (500.0, 0.6, 0.8),
    ] {
        for turned in [-0.9, -0.5, 0.5] {
            Crossing {
                wall,
                rod: 2.0,
                half,
                ball,
            }
            .rounds_as_the_ball_rolls(turned);
        }
    }
}

/// One part a hundred times larger and a hundred times smaller: the steps
/// the continuation is followed in grow with the ball, the distance it may
/// stand off the walls does not.
#[test]
fn a_misstated_crease_between_crossing_walls_is_rounded_at_any_size() {
    for size in [100.0, 0.01] {
        for turned in [-0.5, 0.5] {
            Crossing {
                wall: 8.0 * size,
                rod: 2.0 * size,
                half: 0.6 * size,
                ball: 0.8 * size,
            }
            .rounds_as_the_ball_rolls(turned);
        }
    }
}
