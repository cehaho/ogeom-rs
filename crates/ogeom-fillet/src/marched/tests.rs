use super::*;

/// A crease bowed off the line its two plane hosts meet along, so its
/// continuation as itself strays off them, between hosts that end five
/// radii past the crease's ends: the meeting cannot be followed over
/// the eight-radius continuation, and the continuation is kept whole,
/// on its own parameters out to both its ends, rather than refitted
/// over the stretch the hosts hold.
#[test]
#[allow(clippy::unwrap_used, reason = "test code")]
fn a_crease_continuation_its_hosts_end_short_of_is_kept_whole() {
    use ogeom_math::{Direction, Frame, KnotVector, Plane};
    let tol = Tolerances::default();
    let radius = 1.0;
    let crease = ogeom_geom::BSplineCurve::new(
        KnotVector::clamped_uniform(3, 4).unwrap(),
        vec![
            Point::new(0.0, 0.0, 0.0),
            Point::new(7.0, 0.0, 1e-3),
            Point::new(13.0, 0.0, 1e-3),
            Point::new(20.0, 0.0, 0.0),
        ],
        tol,
    )
    .unwrap();
    let floor: SurfaceGeometry =
        ogeom_geom::PlaneSurface::over(Plane::XY, (-5.0, 25.0), (-5.0, 5.0))
            .unwrap()
            .into();
    let wall_frame = Frame::new(Point::ORIGIN, -Direction::Y, Direction::X, tol).unwrap();
    let wall: SurfaceGeometry =
        ogeom_geom::PlaneSurface::over(Plane::new(wall_frame), (-5.0, 25.0), (-5.0, 5.0))
            .unwrap()
            .into();
    let longer = continued_curve(crease.clone(), radius * CREASE_REACH, tol);
    let continued =
        crease_continued(&crease, longer.clone(), [&floor, &wall], radius, tol).unwrap();
    assert_eq!(continued.domain(), longer.domain());
    for t in [longer.domain().0, longer.domain().1] {
        let (kept, own) = (
            continued.point_at(t, tol).unwrap(),
            longer.point_at(t, tol).unwrap(),
        );
        assert!(
            kept.distance(own) <= tol.confusion(),
            "{kept:?} against {own:?}"
        );
    }
}

/// A branch fused on a drum meets it in a saddle the boolean splits
/// at the two walls' seams: each arc's crease walks back to its start
/// through the others, whichever way the arc's occurrence runs. Read
/// in the occurrence's order against the stored curve, a reversed arc
/// set off from its far end and found no way round.
#[test]
#[allow(clippy::unwrap_used, reason = "test code")]
fn a_reversed_arc_of_a_saddle_finds_its_loop() {
    use ogeom_math::{Direction, Frame};
    let tol = Tolerances::millimetres();
    let mut model = Model::new();
    let main = Frame::new(Point::new(-20.0, 0.0, 0.0), Direction::X, Direction::Y, tol)
        .unwrap();
    let drum = ogeom_algo::make_cylinder(&mut model, main, 10.0, 40.0, tol).unwrap();
    let branch = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, 5.0, 20.0, tol).unwrap();
    let joined = ogeom_bool::fuse(&mut model, &drum.shape, &branch.shape, tol).unwrap();
    let curved: Vec<Shape> = explore(&model, &joined.shape, Filter::OfType(ShapeType::Face))
        .unwrap()
        .into_iter()
        .filter(|f| {
            model
                .node(f)
                .and_then(|n| n.data().as_face())
                .and_then(|d| model.geometry().surface(d.surface))
                .is_some_and(|g| matches!(g, SurfaceGeometry::Cylinder(_)))
        })
        .collect();
    let mut arcs = 0;
    for (i, first) in curved.iter().enumerate() {
        for second in &curved[i + 1..] {
            let on_second = explore(&model, second, Filter::OfType(ShapeType::Edge)).unwrap();
            for edge in explore(&model, first, Filter::OfType(ShapeType::Edge)).unwrap() {
                if !on_second.iter().any(|e| e.node() == edge.node()) {
                    continue;
                }
                let (guide, range) = edge_curve(&model, &edge, tol).unwrap();
                if guide
                    .point_at(range.0, tol)
                    .unwrap()
                    .distance(guide.point_at(range.1, tol).unwrap())
                    <= tol.confusion()
                {
                    continue;
                }
                arcs += 1;
                for occurrence in [
                    edge.oriented(Orientation::Forward),
                    edge.oriented(Orientation::Reversed),
                ] {
                    let found = crease_loop(
                        &model,
                        &occurrence,
                        &guide,
                        range,
                        [first, second],
                        tol,
                    )
                    .unwrap();
                    assert!(
                        found.is_some(),
                        "the {:?} arc finds no loop",
                        occurrence.orientation()
                    );
                }
            }
        }
    }
    assert!(arcs >= 2, "the saddle is split into {arcs} arcs");
}

/// A strip one long and a hundredth wide, closed on its first point,
/// encloses its own area wherever it stands in its chart, up to 2e7
/// from the chart's origin.
#[test]
fn a_ring_far_out_in_its_chart_encloses_its_own_area() {
    for o in [0.0, 1e6, 1e7, 2e7] {
        let (x, y) = (o, -0.7 * o);
        let ring = [(0.0, 0.0), (1.0, 0.0), (1.0, 0.01), (0.0, 0.01), (0.0, 0.0)]
            .map(|(dx, dy)| Point2::new(x + dx, y + dy));
        let area = chart_area(&ring);
        assert!((area - 0.01).abs() < 1e-9, "o {o:e}: area {area}");
    }
}
