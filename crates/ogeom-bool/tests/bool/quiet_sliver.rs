//! A sliver of a face, all its edges short, that a boolean leaves alone.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn point_of(model: &Model, v: &Shape) -> Point {
    model.node(v).unwrap().data().as_vertex().unwrap().point
}

/// A 10 mm cube with its corner (10, 10, 10) cut off `legs` along x and
/// y and `down` along z: a triangular sliver, its side across the top
/// `legs` × √2.
fn cube_with_a_sliver(model: &mut Model, legs: f64, down: f64) -> Shape {
    let cube = ogeom_algo::make_box(model, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let normal = Vector::new(1.0 / legs, 1.0 / legs, 1.0 / down);
    let n = normal / normal.magnitude();
    let x = Vector::new(1.0, -1.0, 0.0) / 2.0_f64.sqrt();
    let y = n.cross(x);
    let corner = Point::new(10.0, 10.0, 10.0);
    let foot = corner - n * n.dot(corner - Point::new(10.0 - legs, 10.0, 10.0));
    let origin = foot - x * 2.0 - y * 2.0;
    let frame = Frame::new(origin, Direction::new(n, T).unwrap(), Direction::new(x, T).unwrap(), T)
        .unwrap();
    let tool = ogeom_algo::make_box(model, frame, (4.0, 4.0, 4.0), T).unwrap().shape;
    ogeom_bool::cut(model, &cube, &tool, T).unwrap().shape
}

/// The face of `solid` whose every vertex stands within `near` of the
/// corner (10, 10, 10).
fn sliver_of(model: &Model, solid: &Shape, near: f64) -> Shape {
    let corner = Point::new(10.0, 10.0, 10.0);
    let found: Vec<Shape> = explore_unique(model, solid, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| {
            explore_unique(model, f, ShapeType::Vertex)
                .unwrap()
                .iter()
                .all(|v| point_of(model, v).distance(corner) <= near)
        })
        .collect();
    assert_eq!(found.len(), 1, "one sliver");
    found[0].clone()
}

/// A slot 1 wide and 1 deep across the top along the line x + y = 10,
/// running out through the two sides at the corner, 7 mm from it.
fn slot(model: &mut Model) -> Shape {
    let half = core::f64::consts::FRAC_1_SQRT_2;
    let (along, across) = (Vector::new(half, -half, 0.0), Vector::new(half, half, 0.0));
    let origin = Point::new(5.0, 5.0, 9.0) - along * 8.0 - across * 0.5;
    let frame = Frame::new(origin, Direction::Z, Direction::new(along, T).unwrap(), T).unwrap();
    ogeom_algo::make_box(model, frame, (16.0, 1.0, 2.0), T).unwrap().shape
}

fn volume(model: &Model, s: &Shape) -> f64 {
    ogeom_algo::volume_properties(model, s, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

#[test]
fn a_sliver_no_boolean_reaches_is_kept_as_it_was() {
    // A sliver of sides 7e-3, shorter than a quiet face's edges must be,
    // with nothing of the slot on it, nor on its edges or corners. No
    // chart collapses any of its edges: it is left alone and comes out a
    // copy of itself, not split and arranged for nothing.
    let mut model = Model::new();
    let solid = cube_with_a_sliver(&mut model, 5e-3, 5e-3);
    let sliver = sliver_of(&model, &solid, 1e-2);
    let before = volume(&model, &solid);
    let tool = slot(&mut model);
    let cut = ogeom_bool::cut(&mut model, &solid, &tool, T).unwrap();
    let found = ogeom_algo::check(&model, &cut.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    assert!(
        cut.history.copy_of(&sliver).is_some(),
        "the sliver was rebuilt, not kept"
    );
    let kept = sliver_of(&model, &cut.shape, 1e-2);
    let edges = |f: &Shape| explore_unique(&model, f, ShapeType::Edge).unwrap().len();
    assert_eq!(edges(&kept), 3);
    let pristine = ogeom_algo::make_box(&mut model, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let other = slot(&mut model);
    let slotted = ogeom_bool::cut(&mut model, &pristine, &other, T).unwrap().shape;
    let taken = volume(&model, &pristine) - volume(&model, &slotted);
    let got = volume(&model, &cut.shape);
    assert!(
        (got - (before - taken)).abs() <= 1e-6 * before,
        "{got} for {}",
        before - taken
    );
}
