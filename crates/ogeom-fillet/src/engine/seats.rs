//! A round's ball re-seated where its contact leaves its face (ADR 0001,
//! section 13, question 8).
//!
//! The ball touches the solid's boundary on each side at a seat: a face, an
//! edge of that face, or a vertex. Its centre runs where the two seats'
//! offsets meet, and the round is the envelope of those balls. Where a
//! contact crosses its face's edge `E` (a [`RollOver`]), the ball's seat on
//! that side moves from the face to `E`: its centre stays a radius off the
//! other face and comes a radius from `E`, on the pipe about it. The face's
//! offset and `E`'s pipe are tangent along the curve a radius in from `E`,
//! so the centre's path runs on tangent across the change, and the two
//! pieces of the round share the section there.
//!
//! [`edge_run`] reads one such run, from the crossing where the contact
//! leaves its face to the one where it comes back, station by station on
//! the strip's own spine: each station's plane (square to the spine there)
//! holds the centre, found where both distances are the radius. The run's
//! surface is the balls' arcs fitted along the stations; the contact on the
//! other face and the centre's path are fitted through the stations too; the
//! seat on `E` is `E` itself between the crossings, exact. The fits are read
//! against the exact balls midway between the stations, which thicken
//! where they stray; where the seat passes from one edge into the next on
//! tangent, a station stands at the joint and the fits are broken there.

use ogeom_core::{OgeomResult, Tolerances};
use ogeom_geom::{Curve, Curve3d as _, SurfaceGeometry};
use ogeom_math::{Point, Vector};

use super::Id;
use super::curved::Curved;
use super::setbacks::RollOver;

/// One run of a round's ball resting on an edge `over` of the face its
/// contact left, between the two crossings: what [`edge_run`] reads.
#[derive(Debug, Clone)]
pub(crate) struct EdgeRun {
    /// The edges the ball rests on, in the run's order: one, or several
    /// running on tangent into each other (a circle a seam splits).
    pub over: Vec<Id>,
    /// Where on them each ball touches: the edge's place in `over` and its
    /// parameter on that edge's curve.
    pub on_over: Vec<(usize, f64)>,
    /// The ball's centre at each station, from the first crossing's to the
    /// second's.
    pub centres: Vec<Point>,
    /// Where each ball touches the other face.
    pub feet: Vec<Point>,
    /// Where each ball touches `over`.
    pub on_edge: Vec<Point>,
    /// The balls' arcs fitted along the stations, from the other face's
    /// contact across to `over`.
    pub surface: SurfaceGeometry,
    /// The contact on the other face, fitted through the feet.
    pub contact: Curve,
    /// How far the fitted surface and contact stand off the exact balls at
    /// most: at the stations, and midway between each two.
    pub off: f64,
    /// Where the sweep folds over itself at the first crossing and at the
    /// second: the curve along which the band's balls swallow it.
    pub swallowed: [Option<Swallowed>; 2],
}

/// The curve `X` a run's sweep is cut short along at a crossing where it
/// folds over itself (a swallowtail).
///
/// Just past such a crossing the sweep runs back into the balls of the
/// strip's band before it (a torus or a cylinder about the spine short of
/// the crossing) over the middle of its arcs, and the band runs into the
/// run's balls. The boundary of the balls is the band, cut short of the
/// crossing's arc, and then the sweep's forward sheet: they meet along
/// `X`, from `A` on the crossing's arc, out into the run and back to `B`
/// on the arc. Each of its points is the ball's arc's point at fraction
/// `u` (from the other face's contact, 0, to the edge, 1) of the station
/// at spine parameter `s`, `s` running out to its furthest and back as
/// `u` runs from `A`'s to `B`'s.
#[derive(Debug, Clone)]
pub(crate) struct Swallowed {
    /// `X`'s points from `A` to `B`, `A` and `B` the first and last.
    pub points: Vec<Point>,
    /// Each point's `(u, s)`.
    pub at: Vec<(f64, f64)>,
    /// `X` fitted through its points at their `u`, its parameter: its `s`
    /// leaves the end's in proportion to `u`'s distance from `A`'s or `B`'s
    /// there, so it has a finite speed at both ends.
    pub curve: Curve,
    /// `X` in the chart of the run's fitted surface, at the same parameter
    /// as [`Self::curve`]: each point's `(u, s)` there, or, where the
    /// fitted surface is still turned back at it, its [`facing_place`].
    pub on_run: ogeom_geom::PlanarCurve,
    /// How far [`Self::on_run`] lifted onto the run's surface stands off
    /// [`Self::curve`] at most, sampled between the points.
    pub off: f64,
    /// How far the run's surface stands off `X`'s points at their places
    /// on it at most: its own fit's miss there.
    pub miss: f64,
    /// Which way the run's surface's own normal stands to its balls where
    /// the sweep runs forward: +1 toward their centres, -1 away.
    pub side: f64,
}

/// Why a run is not built: a seat change this milestone refuses by name.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum NotSeated {
    /// The two crossings are over different edges: the ball would pass a
    /// vertex, a seat of its own.
    PastAVertex,
    /// The ball's touch on the edge reaches the edge's end.
    OffTheEdge,
    /// The ball comes down on the face beyond the edge.
    OntoTheFaceBeyond,
    /// No centre a radius from both seats at a station.
    NoCentre,
    /// The centre's path turns tighter than the radius toward the ball's
    /// arc: the balls' envelope turns back on itself there (a swallowtail).
    FoldsOver,
}

impl NotSeated {
    /// The refusal's name.
    pub(crate) const fn name(self) -> &'static str {
        match self {
            Self::PastAVertex => {
                "a round's ball would roll past a vertex of the edge it rests on, a seat not built"
            }
            Self::OffTheEdge => {
                "a round's ball would run off the end of the edge it rests on, a seat not built"
            }
            Self::OntoTheFaceBeyond => {
                "a round's ball would come down on the face beyond the edge it rests on"
            }
            Self::NoCentre => "a round's ball cannot rest on the edge its contact leaves over",
            Self::FoldsOver => {
                "the rolling ball's sweep folds over itself where it rests on an edge: its centre turns tighter than its radius"
            }
        }
    }
}

/// How close the fit holds the run to its exact stations: twice the
/// confusion distance.
fn run_fit(tol: Tolerances) -> f64 {
    tol.confusion() * 2.0
}

/// The stations a run is first read at; thickened where the fit misses.
const FIRST_STATIONS: usize = 33;

/// The most stations a run is read at.
const MOST_STATIONS: usize = 1025;

/// The points each ball's arc is read at across the run.
const ACROSS: usize = 17;

/// The run of the round whose face-to-face centre path is `spine` (its
/// station planes square to it), radius `radius`, its contact on face
/// `left` leaving over `enter.over` at `enter` and coming back at `leave`
/// through `through` (the contact off its face between them), its other
/// face `other`: the ball resting on the edge between.
///
/// `Ok(Err(..))` names a seat change not built here.
///
/// # Errors
///
/// As evaluating and fitting the curves and surfaces.
#[allow(clippy::too_many_arguments, reason = "the run's whole reading")]
pub(crate) fn edge_run(
    model: &ogeom_topo::Model,
    curved: &Curved,
    spine: &Curve,
    radius: f64,
    left: usize,
    other: usize,
    enter: &RollOver,
    leave: &RollOver,
    through: Point,
    tol: Tolerances,
) -> OgeomResult<Result<EdgeRun, NotSeated>> {
    let Some(chain) = seat_chain(curved, left, enter.over, leave.over, tol)? else {
        return Ok(Err(NotSeated::PastAVertex));
    };
    let curves: Vec<Curve> = chain
        .iter()
        .map(|e| {
            let c = &curved.edges[e];
            trimmed(&c.curve, c.range, tol)
        })
        .collect::<OgeomResult<_>>()?;
    let nearest = |p: Point| -> OgeomResult<(usize, ogeom_algo::Projection)> {
        let mut best: Option<(usize, ogeom_algo::Projection)> = None;
        for (k, c) in curves.iter().enumerate() {
            let near = ogeom_algo::project_on_curve(c, p, 32, tol)?;
            if best
                .as_ref()
                .is_none_or(|(_, b)| near.distance < b.distance)
            {
                best = Some((k, near));
            }
        }
        best.ok_or_else(|| ogeom_core::OgeomError::Construction("a seat of no edge".into()))
    };
    let face = &curved.faces[other].surface;
    let beyond: Vec<(&SurfaceGeometry, ogeom_algo::PointDistance)> = (0..curved.faces.len())
        .filter(|fi| *fi != left)
        .filter(|fi| {
            curved.faces[*fi]
                .loops
                .iter()
                .flatten()
                .any(|(e, _)| chain.contains(e))
        })
        .map(|fi| {
            let f = &curved.faces[fi];
            Ok((
                &f.surface,
                ogeom_algo::PointDistance::of(model, &f.shape, tol)?,
            ))
        })
        .collect::<OgeomResult<_>>()?;
    let (s0, s1) = (
        super::trimmed::param_on(spine, spine.domain(), enter.point, tol)?,
        super::trimmed::param_on(spine, spine.domain(), leave.point, tol)?,
    );
    let s1 = the_way_through(spine, s0, s1, through, tol)?;
    // A station's ball, its centre found to within `settle` of both seats.
    let ball_to = |s: f64, guess: Option<Point>, settle: f64| -> OgeomResult<Option<Ball>> {
        let o = spine.point_at(s, tol)?;
        let t = spine.d1_at(s, tol)?.normalized(tol)?;
        let Some(c) = centre_in(
            face,
            &nearest,
            o,
            t,
            guess.unwrap_or(o),
            radius,
            settle,
            tol,
        )?
        else {
            return Ok(None);
        };
        let foot = ogeom_geom::project::project_on_surface(face, c, 16, tol)?;
        Ok(Some((c, foot.point, nearest(c)?)))
    };
    let ball = |s: f64, guess: Option<Point>| -> OgeomResult<Option<Ball>> {
        ball_to(s, guess, tol.confusion() * 1e-3)
    };
    // How far a point stands outside the balls of the strip's band beyond
    // the run (centred on the spine outside the run's span): its distance
    // to that part of the spine less the radius; and how far it stands off
    // the band's own surface (the torus or cylinder about the whole spine),
    // 0 where its nearest centre is inside that part, else where it is one
    // of the run's ends. In closed form on a circle or a line; `None` on
    // another spine.
    let band_gap = |p: Point| -> OgeomResult<Option<(f64, f64)>> {
        let mut basis = spine;
        while let Curve::Trimmed(t) = basis {
            basis = t.basis();
        }
        let foot = match basis {
            Curve::Circle(c) => {
                let circle = c.circle();
                let o = circle.centre();
                let n = circle.frame().z().vector();
                let v = p - o;
                let w = v - n * v.dot(n);
                let l = w.magnitude();
                if l <= tol.confusion() {
                    return Ok(None);
                }
                o + w * (circle.radius() / l)
            }
            Curve::Line(_) => ogeom_algo::project_on_curve(spine, p, 32, tol)?.point,
            _ => return Ok(None),
        };
        let t = super::trimmed::param_on(spine, spine.domain(), foot, tol)?;
        let (lo, hi) = (s0.min(s1), s0.max(s1));
        let t = if spine.is_periodic() {
            let (a, b) = spine.domain();
            lo + (t - lo).rem_euclid(b - a)
        } else {
            t
        };
        if t > lo && t < hi {
            let to_end = p
                .distance(spine.point_at(s0, tol)?)
                .min(p.distance(spine.point_at(s1, tol)?));
            return Ok(Some((to_end - radius, (p.distance(foot) - radius).abs())));
        }
        Ok(Some((p.distance(foot) - radius, 0.0)))
    };
    // Where the chain passes from one edge into the next (a line into its
    // tangent arc) the seat's offset passes from a cylinder onto a torus
    // tangent to it: the run turns its curvature at once there, and a
    // cubic smooth across that station sags off the balls between the
    // stations about it however close they stand. Each joint gets a
    // station of its own, found from the first stations, and the fits are
    // broken there.
    let joints: Vec<(Point, Vector)> = (0..chain.len().saturating_sub(1))
        .map(|k| {
            let (lo, hi) = curves[k].domain();
            let at = if forward_of(curved, &chain, k) {
                hi
            } else {
                lo
            };
            Ok((curves[k].point_at(at, tol)?, curves[k].d1_at(at, tol)?))
        })
        .collect::<OgeomResult<_>>()?;
    let mut at_joints: Option<Vec<f64>> = None;
    let mut folds_read = false;
    // The length along the spine of FOLD_STEP radii along the centre's path.
    let step = |s: f64| -> OgeomResult<f64> {
        Ok(FOLD_STEP * radius / spine.d1_at(s, tol)?.magnitude().max(tol.confusion()))
    };
    let mut cuts: [Option<Cut>; 2] = [None, None];
    let mut stations = spread(s0, s1, &[], FIRST_STATIONS - 1);
    loop {
        let n = stations.len();
        let mut centres = Vec::with_capacity(n);
        let mut feet = Vec::with_capacity(n);
        let mut on_edge = Vec::with_capacity(n);
        let mut on_params = Vec::with_capacity(n);
        let mut guess: Option<Point> = None;
        for (i, &s) in stations.iter().enumerate() {
            let Some((c, foot, (k, near))) = ball(s, guess)? else {
                return Ok(Err(NotSeated::NoCentre));
            };
            // The touch on the chain inside it, short of its outer ends.
            let (lo, hi) = curves[k].domain();
            let first_end = if forward_of(curved, &chain, 0) {
                lo
            } else {
                hi
            };
            let last_end = if forward_of(curved, &chain, chain.len() - 1) {
                hi
            } else {
                lo
            };
            if i > 0
                && i < n - 1
                && ((k == 0 && (near.parameter - first_end).abs() <= tol.parametric())
                    || (k == chain.len() - 1
                        && (near.parameter - last_end).abs() <= tol.parametric()))
            {
                return Ok(Err(NotSeated::OffTheEdge));
            }
            // The ball comes down on a face beyond the edge where that
            // face's own foot of the centre stands on the face, nearer than
            // the radius.
            for (surface, face) in &beyond {
                let at = ogeom_geom::project::project_on_surface(surface, c, 16, tol)?;
                if at.distance < radius - tol.confusion()
                    && face.nearest(at.point, tol)?.0 <= tol.confusion()
                {
                    return Ok(Err(NotSeated::OntoTheFaceBeyond));
                }
            }
            centres.push(c);
            feet.push(foot);
            on_edge.push(near.point);
            on_params.push((k, near.parameter));
            guess = Some(c);
        }
        let Some(at_joints) = &at_joints else {
            let found = joint_stations(&ball, &joints, &stations, &centres, &on_params)?;
            stations = spread(s0, s1, &found, FIRST_STATIONS - 1);
            at_joints = Some(found);
            continue;
        };
        // Once, on the stations the joints stand among: whether the sweep
        // folds anywhere along the run.
        if !folds_read {
            folds_read = true;
            let whole = |_: f64| -> OgeomResult<Option<(f64, f64)>> { Ok(None) };
            match folds(
                &ball,
                &step,
                &stations,
                &centres,
                radius,
                &whole,
                [false, false],
                tol,
            )? {
                None => {}
                // Each end where the sweep folds is cut short along the
                // curve the band's balls swallow it to, and what is kept
                // is read again: it must not fold anywhere.
                Some(NotSeated::FoldsOver) => {
                    for (e, (end, other, guess)) in [(s0, s1, centres[0]), (s1, s0, centres[n - 1])]
                        .into_iter()
                        .enumerate()
                    {
                        match swallowed_at(
                            &ball_to,
                            &band_gap,
                            (end, other),
                            guess,
                            step(end)?,
                            radius,
                            ACROSS_FOLD,
                            tol,
                        )? {
                            EndFold::Clear => {}
                            EndFold::Cut(c) => cuts[e] = Some(c),
                            EndFold::Refused => return Ok(Err(NotSeated::FoldsOver)),
                        }
                    }
                    if cuts.iter().all(Option::is_none) {
                        return Ok(Err(NotSeated::FoldsOver));
                    }
                    let kept = |s: f64| -> OgeomResult<Option<(f64, f64)>> {
                        for c in cuts.iter().flatten() {
                            let gone = (s - c.end) * c.way;
                            if gone > 0.0 && gone < c.reach {
                                return swallowed_across(
                                    &ball_to, &band_gap, s, c.guess, radius, tol,
                                );
                            }
                        }
                        Ok(None)
                    };
                    let ends = [cuts[0].is_some(), cuts[1].is_some()];
                    if folds(&ball, &step, &stations, &centres, radius, &kept, ends, tol)?.is_some()
                    {
                        return Ok(Err(NotSeated::FoldsOver));
                    }
                }
                Some(why) => return Ok(Err(why)),
            }
        }
        let joint_rows: Vec<usize> = at_joints
            .iter()
            .filter_map(|j| stations.iter().position(|s| s == j))
            .collect();
        let target = run_fit(tol);
        let rows: Vec<Vec<Point>> = (0..n)
            .map(|i| arc_points(centres[i], feet[i], on_edge[i], radius, tol))
            .collect::<OgeomResult<_>>()?;
        // Along the run, the spine's own parameter: the balls follow it C1
        // across a joint, where a chord-length parameter averaged over the
        // arcs (each passing the joint at its own speed) turns its speed at
        // once, and a fit C1 in it could not follow.
        let (us, _) = ogeom_geom::fit::grid_parameters(&rows, (true, true))?;
        let vs: Vec<f64> = stations.iter().map(|s| (s - s0) / (s1 - s0)).collect();
        let surface = ogeom_geom::fit::fit_surface_grid_through_joints(
            &us,
            &vs,
            &rows,
            3,
            &joint_rows,
            3,
            target,
            tol,
        )?;
        let contact =
            ogeom_geom::fit::fit_points_through_joints(&vs, &feet, 3, &joint_rows, 3, target, tol)?;
        let surface_geometry = SurfaceGeometry::BSpline(surface.curve);
        let contact_curve = Curve::BSpline(contact.curve);
        // The fits pass the stations; between them each is read against
        // the ball midway, its arc's ends and middle and its foot, and the
        // stations are thickened where it strays.
        let mut off = surface.error.max(contact.error);
        let mut strays = Vec::new();
        for i in 0..n - 1 {
            let m = 0.5 * (stations[i] + stations[i + 1]);
            let Some((c, foot, (_, near))) = ball(m, Some(centres[i]))? else {
                return Ok(Err(NotSeated::NoCentre));
            };
            let arc = arc_points(c, foot, near.point, radius, tol)?;
            let mut miss = ogeom_algo::project_on_curve(&contact_curve, foot, 32, tol)?.distance;
            for p in [arc[0], arc[ACROSS / 2], arc[ACROSS - 1]] {
                let d = ogeom_geom::project::project_on_surface(&surface_geometry, p, 16, tol)?;
                miss = miss.max(d.distance);
            }
            off = off.max(miss);
            if miss > target {
                strays.push(i);
            }
        }
        if off <= target {
            // Each `X` read at more points until its curve on the run's
            // surface lifts within the run's fit of its curve, beyond what
            // the surface itself misses the balls by there.
            let mut swallowed: [Option<Swallowed>; 2] = [None, None];
            for (e, cut) in cuts.iter().enumerate() {
                let Some(cut) = cut else {
                    continue;
                };
                let other = if e == 0 { s1 } else { s0 };
                let mut found = None;
                for pieces in [
                    ACROSS_FOLD,
                    2 * ACROSS_FOLD,
                    4 * ACROSS_FOLD,
                    8 * ACROSS_FOLD,
                ] {
                    let read = if pieces == ACROSS_FOLD {
                        cut.clone()
                    } else {
                        match swallowed_at(
                            &ball_to,
                            &band_gap,
                            (cut.end, other),
                            cut.guess,
                            step(cut.end)?,
                            radius,
                            pieces,
                            tol,
                        )? {
                            EndFold::Cut(c) => c,
                            EndFold::Clear | EndFold::Refused => break,
                        }
                    };
                    if let Some(x) = fit_swallowed(&read, &us, (s0, s1), &surface_geometry, tol)?
                        && {
                            // The curve meets the surface at its points, so
                            // the drift between them is at least the miss
                            // at them.
                            debug_assert!(x.miss <= x.off + 1e-10, "{} > {}", x.miss, x.off);
                            x.off <= x.miss + target
                        }
                    {
                        found = Some(x);
                        break;
                    }
                }
                let Some(found) = found else {
                    return Ok(Err(NotSeated::FoldsOver));
                };
                swallowed[e] = Some(found);
            }
            return Ok(Ok(EdgeRun {
                swallowed,
                over: chain,
                on_over: on_params,
                centres,
                feet,
                on_edge,
                surface: surface_geometry,
                contact: contact_curve,
                off,
            }));
        }
        if strays.is_empty() || n + strays.len() > MOST_STATIONS {
            ogeom_core::ogeom_bail!(
                NotDone,
                "a round's ball resting on an edge fits within {off} of its balls, against {target}"
            );
        }
        for i in strays.into_iter().rev() {
            stations.insert(i + 1, 0.5 * (stations[i] + stations[i + 1]));
        }
    }
}

/// A station's ball: its centre, its foot on the other face, and its touch
/// on the chain (the edge's place in it and the projection on that edge).
type Ball = (Point, Point, (usize, ogeom_algo::Projection));

/// The stations of a run from `s0` to `s1` on its spine: `per` intervals
/// spread evenly, and a station on each of `joints` (in the run's order,
/// strictly between the two), the intervals then shared out between the
/// pieces by their lengths, four at least to a piece.
fn spread(s0: f64, s1: f64, joints: &[f64], per: usize) -> Vec<f64> {
    let ends: Vec<f64> = std::iter::once(s0)
        .chain(joints.iter().copied())
        .chain(std::iter::once(s1))
        .collect();
    let whole = (s1 - s0).abs();
    let mut stations = vec![s0];
    for w in ends.windows(2) {
        #[expect(
            clippy::cast_precision_loss,
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            reason = "a few stations"
        )]
        let m = if joints.is_empty() {
            per
        } else {
            ((per as f64 * (w[1] - w[0]).abs() / whole).round() as usize).max(4)
        };
        for i in 1..=m {
            #[expect(clippy::cast_precision_loss, reason = "a few stations")]
            let s = if i == m {
                w[1]
            } else {
                w[0] + (w[1] - w[0]) * (i as f64) / (m as f64)
            };
            stations.push(s);
        }
    }
    stations
}

/// The spine parameter of each of `joints` (a vertex of the chain and its
/// tangent there), in the run's order, where the ball touches the chain at
/// the vertex itself: its centre in the plane square to the chain there.
/// Found between the two stations whose touches stand on either side of
/// it, by bisection on the side of that plane the centre stands. A joint no
/// two stations bracket, or one on the run's end, is left out.
///
/// # Errors
///
/// As reading the balls.
fn joint_stations(
    ball: &dyn Fn(f64, Option<Point>) -> OgeomResult<Option<Ball>>,
    joints: &[(Point, Vector)],
    stations: &[f64],
    centres: &[Point],
    on_params: &[(usize, f64)],
) -> OgeomResult<Vec<f64>> {
    let mut found = Vec::with_capacity(joints.len());
    let room = (stations[1] - stations[0]).abs() * 1e-3;
    let (first, last) = (stations[0], stations[stations.len() - 1]);
    for (k, (v, t)) in joints.iter().enumerate() {
        let Some(i) =
            (0..stations.len() - 1).find(|&i| on_params[i].0 <= k && on_params[i + 1].0 > k)
        else {
            continue;
        };
        let side = |c: Point| (c - *v).dot(*t);
        let (mut a, mut b) = (stations[i], stations[i + 1]);
        let (mut ga, gb) = (side(centres[i]), side(centres[i + 1]));
        if ga.signum() == gb.signum() {
            continue;
        }
        let mut guess = centres[i];
        for _ in 0..80 {
            let m = 0.5 * (a + b);
            if m == a || m == b {
                break;
            }
            let Some((c, _, _)) = ball(m, Some(guess))? else {
                break;
            };
            let g = side(c);
            if g.signum() == ga.signum() {
                (a, ga) = (m, g);
            } else {
                b = m;
            }
            guess = c;
        }
        let at = 0.5 * (a + b);
        if (at - first).abs() > room && (at - last).abs() > room {
            found.push(at);
        }
    }
    Ok(found)
}

/// The length along the centre's path, in radii, its curvature is read
/// over.
const FOLD_STEP: f64 = 1e-3;

/// What two neighbouring stations' readings reach, at least, for the
/// greatest between them to be searched for.
const FOLD_NEAR: f64 = 0.9;

/// Whether the balls' envelope folds anywhere along a run read at
/// `stations` (their centres `centres`): `Some(FoldsOver)` where it does,
/// `Some(NoCentre)` where a ball read for it is not found.
///
/// The envelope's point a radius from the centre along `d` (a direction of
/// the ball's arc, square to the path) moves on with the ball only while
/// `1 - radius * k . d > 0`, `k` the path's curvature vector: at or past
/// it the point runs back into balls already passed. The path's curvature
/// jumps where a seat changes (the crossings, a joint of the chain, each
/// a station), so at a station it is read on each side: from the balls at
/// `s`, `s + h`, `s + 2 h` and `s + 4 h`, the curvatures at `s + h` and
/// `s + 2 h` carried back to `s`. Between two stations either of whose
/// readings toward the other reaches [`FOLD_NEAR`], the greatest is
/// searched for. The threshold is 1 itself.
///
/// Where the run is cut short at an end ([`Swallowed`]), each ball's arc
/// is read without the part `cut` leaves out of it at its station (from
/// and to fractions of the arc), and the end named in `ends` (the first
/// station's, the last's) is read a step inside the run rather than
/// carried back to it: at the crossing itself what is kept reaches 1 at
/// `A` and `B`, where it is cut.
///
/// # Errors
///
/// As reading the balls.
#[allow(clippy::too_many_arguments, reason = "the run's reading")]
fn folds(
    ball: &dyn Fn(f64, Option<Point>) -> OgeomResult<Option<Ball>>,
    step: &dyn Fn(f64) -> OgeomResult<f64>,
    stations: &[f64],
    centres: &[Point],
    radius: f64,
    cut: &dyn Fn(f64) -> OgeomResult<Option<(f64, f64)>>,
    ends: [bool; 2],
    tol: Tolerances,
) -> OgeomResult<Option<NotSeated>> {
    let tiny = tol.confusion() * 1e-3;
    let bent = |a: Point, b: Point, c: Point| bent(a, b, c, tiny);
    // The greatest of `radius * k . d` over the ball's arc at `s`, from
    // its foot round to its touch on the edge, less what `cut` leaves out:
    // on each piece, where `k` points within it its length in their plane,
    // at the nearer end otherwise.
    let reach = |k: Vector, b: &Ball, s: f64| -> OgeomResult<f64> {
        let (p, q) = ((b.1 - b.0) / radius, (b.2.1.point - b.0) / radius);
        let axis = p.cross(q).normalized(tol)?;
        let side = axis.cross(p);
        let sweep = p.dot(q).clamp(-1.0, 1.0).acos();
        let (x, y) = (k.dot(p), k.dot(side));
        let toward = y.atan2(x);
        let most = |a: f64, z: f64| {
            if (a..=z).contains(&toward) {
                x.hypot(y)
            } else {
                (x * a.cos() + y * a.sin()).max(x * z.cos() + y * z.sin())
            }
        };
        Ok(radius
            * match cut(s)? {
                None => most(0.0, sweep),
                Some((a, z)) => most(0.0, a * sweep).max(most(z * sweep, sweep)),
            })
    };
    // At station `s`, read toward `towards`, within an eighth of the way;
    // at an end cut short, about `s + 2 h`.
    let one_sided =
        |s: f64, towards: f64, guess: Point, cut_end: bool| -> OgeomResult<Option<f64>> {
            let h = step(s)?.min(0.125 * (towards - s).abs()) * (towards - s).signum();
            if cut_end {
                let mut balls = Vec::with_capacity(3);
                let mut near = guess;
                for at in [s + h, s + 2.0 * h, s + 3.0 * h] {
                    let Some(b) = ball(at, Some(near))? else {
                        return Ok(None);
                    };
                    near = b.0;
                    balls.push(b);
                }
                return Ok(Some(
                    bent(balls[0].0, balls[1].0, balls[2].0)
                        .map_or(Ok(0.0), |k| reach(k, &balls[1], s + 2.0 * h))?,
                ));
            }
            let mut balls = Vec::with_capacity(4);
            let mut near = guess;
            for at in [s, s + h, s + 2.0 * h, s + 4.0 * h] {
                let Some(b) = ball(at, Some(near))? else {
                    return Ok(None);
                };
                near = b.0;
                balls.push(b);
            }
            let (Some(k1), Some(k2)) = (
                bent(balls[0].0, balls[1].0, balls[2].0),
                bent(balls[0].0, balls[2].0, balls[3].0),
            ) else {
                return Ok(Some(0.0));
            };
            Ok(Some(reach(k1 * 2.0 - k2, &balls[0], s)?))
        };
    // Between stations, about `m` each way.
    let central = |m: f64, guess: Point| -> OgeomResult<Option<f64>> {
        let h = step(m)?;
        let (Some(a), Some(b), Some(c)) = (
            ball(m - h, Some(guess))?,
            ball(m, Some(guess))?,
            ball(m + h, Some(guess))?,
        ) else {
            return Ok(None);
        };
        Ok(Some(
            bent(a.0, b.0, c.0).map_or(Ok(0.0), |k| reach(k, &b, m))?,
        ))
    };
    let n = stations.len();
    let mut ahead = vec![0.0; n];
    let mut behind = vec![0.0; n];
    for i in 0..n {
        for (j, read) in [(i + 1, &mut ahead[i]), (i.wrapping_sub(1), &mut behind[i])] {
            let Some(&towards) = stations.get(j) else {
                continue;
            };
            let cut_end = (i == 0 && ends[0]) || (i == n - 1 && ends[1]);
            let Some(f) = one_sided(stations[i], towards, centres[i], cut_end)? else {
                return Ok(Some(NotSeated::NoCentre));
            };
            if f >= 1.0 {
                return Ok(Some(NotSeated::FoldsOver));
            }
            *read = f;
        }
    }
    for i in 0..n.saturating_sub(1) {
        if ahead[i].max(behind[i + 1]) < FOLD_NEAR {
            continue;
        }
        // Golden-section search for the greatest reading between the two,
        // clear of each by a step (their own readings cover that).
        let (a, b) = (stations[i], stations[i + 1]);
        let way = (b - a).signum();
        let (mut lo, mut hi) = (a + step(a)? * way, b - step(b)? * way);
        if (hi - lo) * way <= 0.0 {
            continue;
        }
        let guess = centres[i].midpoint(centres[i + 1]);
        let gold = 0.5 * (5.0_f64.sqrt() - 1.0);
        let at = |x: f64| -> OgeomResult<Option<f64>> { central(x, guess) };
        let (mut x1, mut x2) = (hi - gold * (hi - lo), lo + gold * (hi - lo));
        let (Some(mut f1), Some(mut f2)) = (at(x1)?, at(x2)?) else {
            return Ok(Some(NotSeated::NoCentre));
        };
        for _ in 0..60 {
            if f1.max(f2) >= 1.0 {
                return Ok(Some(NotSeated::FoldsOver));
            }
            if (hi - lo).abs() <= step(x1)? {
                break;
            }
            if f1 >= f2 {
                (hi, x2, f2) = (x2, x1, f1);
                x1 = hi - gold * (hi - lo);
                let Some(f) = at(x1)? else {
                    return Ok(Some(NotSeated::NoCentre));
                };
                f1 = f;
            } else {
                (lo, x1, f1) = (x1, x2, f2);
                x2 = lo + gold * (hi - lo);
                let Some(f) = at(x2)? else {
                    return Ok(Some(NotSeated::NoCentre));
                };
                f2 = f;
            }
        }
        if f1.max(f2) >= 1.0 {
            return Ok(Some(NotSeated::FoldsOver));
        }
    }
    Ok(None)
}

/// The curvature vector at `b` of the path through `a`, `b` and `c`; `None`
/// where two of them stand within `tiny`.
fn bent(a: Point, b: Point, c: Point, tiny: f64) -> Option<Vector> {
    let (u, v) = (b - a, c - b);
    let (lu, lv) = (u.magnitude(), v.magnitude());
    (lu > tiny && lv > tiny).then(|| (v / lv - u / lu) / (0.5 * (lu + lv)))
}

/// The point at fraction `u` of ball `b`'s arc, from its foot on the other
/// face round to its touch on the edge.
fn arc_at(b: &Ball, u: f64, radius: f64, tol: Tolerances) -> OgeomResult<Point> {
    let (p, q) = ((b.1 - b.0) / radius, (b.2.1.point - b.0) / radius);
    let axis = p.cross(q).normalized(tol)?;
    let theta = p.dot(q).clamp(-1.0, 1.0).acos() * u;
    Ok(b.0 + (p * theta.cos() + axis.cross(p) * theta.sin()) * radius)
}

/// A station's ball found to within a given distance of both seats.
type BallTo<'a> = dyn Fn(f64, Option<Point>, f64) -> OgeomResult<Option<Ball>> + 'a;

/// How far a point stands outside the band's balls, and how far off the
/// band's own surface.
type BandGap<'a> = dyn Fn(Point) -> OgeomResult<Option<(f64, f64)>> + 'a;

/// How many pieces `X` is first read in between `A` and `B`, closer toward
/// them: doubled, three times at most, while its fit misses.
const ACROSS_FOLD: usize = 32;

/// One end of a run whose sweep folds there, read: [`Swallowed`]'s points
/// before they are fitted, and how far along the run they reach.
#[derive(Debug, Clone)]
struct Cut {
    /// The end's spine parameter.
    end: f64,
    /// The way into the run along the spine, +1 or -1.
    way: f64,
    /// How far into the run, along the spine, `X` reaches.
    reach: f64,
    /// The ball's centre at the end.
    guess: Point,
    /// `X`'s points from `A` to `B`.
    points: Vec<Point>,
    /// Each point's `(u, s)`.
    at: Vec<(f64, f64)>,
    /// The centre of each point's ball.
    centres: Vec<Point>,
}

/// What an end of a run comes to where its sweep may fold.
enum EndFold {
    /// It does not fold there.
    Clear,
    /// It folds, and is cut short along `X`.
    Cut(Cut),
    /// It folds in a way not cut here.
    Refused,
}

/// The end at `ends.0` of a run running on to `ends.1`, its ball's centre
/// near `guess`, read where its sweep folds: `X`, from `A` on its arc out
/// into the run and back to `B` on it, at `pieces` pieces of `u` closer
/// toward `A` and `B` (where its `s` turns back to the end's).
///
/// At the end the run's balls fold where `radius * k . d >= 1` over their
/// arc, `k` the centre path's curvature on the run's side (read as
/// [`folds`] reads it): `A` and `B` are the arc's fractions where it is 1.
/// Each fraction `u` between them is swallowed by the band's balls just
/// past the end, out to where the run's ball's point at `u` comes out of
/// them: `X`'s point there, found by bisection on `band_gap` along the
/// spine. `X` must stand on the band's own surface (the torus or cylinder
/// its pcurve is read on) within the run's fit, and within half the run,
/// and `A` and `B` strictly inside the arc; otherwise the end is not cut
/// here. Beside `A` and `B` its points leave the end's arc so slightly
/// that their nearest centre may be the end's ball itself: on its sphere,
/// a hair past the end, they stand off the band's torus by the square of
/// that hair, and are taken.
///
/// # Errors
///
/// As reading the balls.
#[allow(
    clippy::too_many_arguments,
    reason = "the run's end as the seat reads it"
)]
fn swallowed_at(
    ball_to: &BallTo<'_>,
    band_gap: &BandGap<'_>,
    (end, other): (f64, f64),
    guess: Point,
    step: f64,
    radius: f64,
    pieces: usize,
    tol: Tolerances,
) -> OgeomResult<EndFold> {
    let way = (other - end).signum();
    let span = (other - end).abs();
    // The gap is read where it is a few parts in a billion of the radius
    // near `A` and `B`: each ball as close as Newton's steps settle.
    let settle = 0.0;
    let h = step.min(0.125 * span) * way;
    let mut balls = Vec::with_capacity(5);
    let mut near = guess;
    for at in [end, end + h, end + 2.0 * h, end + 4.0 * h, end + 8.0 * h] {
        let Some(b) = ball_to(at, Some(near), settle)? else {
            return Ok(EndFold::Refused);
        };
        near = b.0;
        balls.push(b);
    }
    let tiny = tol.confusion() * 1e-3;
    let (Some(k1), Some(k2), Some(k3)) = (
        bent(balls[0].0, balls[1].0, balls[2].0, tiny),
        bent(balls[0].0, balls[2].0, balls[3].0, tiny),
        bent(balls[0].0, balls[3].0, balls[4].0, tiny),
    ) else {
        return Ok(EndFold::Refused);
    };
    let k = k1 * 2.0 - k2;
    // How far the reading may stand off the end's own curvature: the same
    // reading at twice the steps stands off it about four times as far,
    // and this takes the whole of their difference.
    let doubt = radius * (k - (k2 * 2.0 - k3)).magnitude();
    let b0 = &balls[0];
    let (p, q) = ((b0.1 - b0.0) / radius, (b0.2.1.point - b0.0) / radius);
    let axis = p.cross(q).normalized(tol)?;
    let side = axis.cross(p);
    let sweep = p.dot(q).clamp(-1.0, 1.0).acos();
    let (x, y) = (k.dot(p), k.dot(side));
    let toward = y.atan2(x);
    let most = if (0.0..=sweep).contains(&toward) {
        radius * x.hypot(y)
    } else {
        radius * x.max(x * sweep.cos() + y * sweep.sin())
    };
    if most < 1.0 {
        return Ok(EndFold::Clear);
    }
    let rk = radius * x.hypot(y);
    let half = (1.0 / rk).acos();
    // `A` and `B` as read stand off the fold's true ends by up to the
    // doubt carried through `toward` and `half`: they are taken that much
    // inside it, where the band's balls swallow the sweep, never outside,
    // where they do not and no `X` is found. What that leaves of the fold
    // beside each is bounded below.
    let pull = doubt / rk + doubt / (rk * (rk * rk - 1.0).sqrt());
    let (ta, tb) = (toward - half, toward + half);
    if !(ta - pull > 0.0 && tb + pull < sweep && ta + pull < tb - pull) {
        return Ok(EndFold::Refused);
    }
    let (ua, ub) = ((ta + pull) / sweep, (tb - pull) / sweep);
    let centre = b0.0;
    let gap_at = |t: f64, u: f64| -> OgeomResult<Option<(f64, Point, f64, Point)>> {
        let Some(b) = ball_to(way.mul_add(t, end), Some(centre), settle)? else {
            return Ok(None);
        };
        let e = arc_at(&b, u, radius, tol)?;
        Ok(band_gap(e)?.map(|(g, off)| (g, e, off, b.0)))
    };
    let mut points = vec![arc_at(b0, ua, radius, tol)?];
    let mut at = vec![(ua, end)];
    let mut centres = vec![centre];
    let mut reach: f64 = 0.0;
    for j in 1..pieces {
        #[expect(clippy::cast_precision_loss, reason = "a few points")]
        let theta = core::f64::consts::PI * j as f64 / pieces as f64;
        let u = (ub - ua).mul_add(0.5 * (1.0 - theta.cos()), ua);
        // Bracket the way out: swallowed at `lo`, out at `hi`.
        let mut t = span / 1024.0;
        let Some((g, ..)) = gap_at(t, u)? else {
            return Ok(EndFold::Refused);
        };
        let (mut lo, mut hi);
        if g >= 0.0 {
            hi = t;
            loop {
                t *= 0.5;
                if t < span * 1e-9 {
                    return Ok(EndFold::Refused);
                }
                let Some((g, ..)) = gap_at(t, u)? else {
                    return Ok(EndFold::Refused);
                };
                if g < 0.0 {
                    lo = t;
                    break;
                }
                hi = t;
            }
        } else {
            lo = t;
            loop {
                t *= 2.0;
                if t > 0.5 * span {
                    return Ok(EndFold::Refused);
                }
                let Some((g, ..)) = gap_at(t, u)? else {
                    return Ok(EndFold::Refused);
                };
                if g >= 0.0 {
                    hi = t;
                    break;
                }
                lo = t;
            }
        }
        for _ in 0..80 {
            let m = 0.5 * (lo + hi);
            if m <= lo || m >= hi {
                break;
            }
            let Some((g, ..)) = gap_at(m, u)? else {
                return Ok(EndFold::Refused);
            };
            if g < 0.0 {
                lo = m;
            } else {
                hi = m;
            }
        }
        let tx = 0.5 * (lo + hi);
        let Some((_, e, off, c)) = gap_at(tx, u)? else {
            return Ok(EndFold::Refused);
        };
        if off > run_fit(tol) {
            return Ok(EndFold::Refused);
        }
        points.push(e);
        at.push((u, way.mul_add(tx, end)));
        centres.push(c);
        reach = reach.max(tx);
    }
    points.push(arc_at(b0, ub, radius, tol)?);
    at.push((ub, end));
    centres.push(centre);
    // Beside `A` and `B`, from as far out as the fold may truly end to
    // where `X` starts, the sweep is left uncut: no deeper in the band's
    // balls there, out to twice `X`'s reach beside them, than the run is
    // fitted to its balls.
    let beside = 2.0 * (at[1].1 - end).abs().max((at[at.len() - 2].1 - end).abs());
    let mut deepest: f64 = 0.0;
    for (from, to) in [((ta - pull) / sweep, ua), ((tb + pull) / sweep, ub)] {
        for i in 0..=8 {
            let u = (to - from).mul_add(f64::from(i) / 8.0, from);
            for k in 0..=16 {
                let t = beside * 0.5_f64.powi(k);
                let Some((g, ..)) = gap_at(t, u)? else {
                    return Ok(EndFold::Refused);
                };
                deepest = deepest.min(g);
            }
        }
    }
    if -deepest > run_fit(tol) {
        return Ok(EndFold::Refused);
    }
    Ok(EndFold::Cut(Cut {
        end,
        way,
        reach,
        guess: centre,
        points,
        at,
        centres,
    }))
}

/// The part of the ball's arc at spine parameter `s` (its centre near
/// `guess`) the band's balls swallow, from and to fractions of the arc;
/// `None` where they swallow none of it.
///
/// # Errors
///
/// As reading the ball.
fn swallowed_across(
    ball_to: &BallTo<'_>,
    band_gap: &BandGap<'_>,
    s: f64,
    guess: Point,
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<Option<(f64, f64)>> {
    const SAMPLES: usize = 128;
    let Some(b) = ball_to(s, Some(guess), 0.0)? else {
        return Ok(None);
    };
    let g = |u: f64| -> OgeomResult<f64> {
        Ok(band_gap(arc_at(&b, u, radius, tol)?)?.map_or(f64::INFINITY, |(g, _)| g))
    };
    #[expect(clippy::cast_precision_loss, reason = "a few samples")]
    let at = |i: usize| i as f64 / SAMPLES as f64;
    let mut inside: Vec<usize> = Vec::new();
    for i in 0..=SAMPLES {
        if g(at(i))? < 0.0 {
            inside.push(i);
        }
    }
    let (Some(&first), Some(&last)) = (inside.first(), inside.last()) else {
        return Ok(None);
    };
    // Each boundary between a sample out and one in, by bisection; the
    // fraction kept, just out.
    let boundary = |mut out: f64, mut into: f64| -> OgeomResult<f64> {
        for _ in 0..60 {
            let m = 0.5 * (out + into);
            if g(m)? < 0.0 {
                into = m;
            } else {
                out = m;
            }
        }
        Ok(out)
    };
    let from = if first == 0 {
        0.0
    } else {
        boundary(at(first - 1), at(first))?
    };
    let to = if last == SAMPLES {
        1.0
    } else {
        boundary(at(last + 1), at(last))?
    };
    Ok(Some((from, to)))
}

/// [`Swallowed`] from its read points: `X` fitted at its `u`, and its curve
/// on the run's surface (fitted at `us` across the arcs, and along at the
/// stations' share of the run from `s0` to `s1`) from each point's
/// `(u, s)`. `None` where the fit misses its points by more than the run's
/// own fit.
///
/// # Errors
///
/// As fitting and evaluating the curves.
fn fit_swallowed(
    cut: &Cut,
    us: &[f64],
    (s0, s1): (f64, f64),
    surface: &SurfaceGeometry,
    tol: Tolerances,
) -> OgeomResult<Option<Swallowed>> {
    use ogeom_geom::{Curve2d as _, Surface as _};
    let read_at: Vec<f64> = cut.at.iter().map(|(u, _)| *u).collect();
    let fitted =
        ogeom_geom::fit::fit_points_at(&read_at, &cut.points, 3, tol.confusion() * 1e-3, tol)?;
    if fitted.error > run_fit(tol) {
        return Ok(None);
    }
    // The surface's `u` at a fraction of the arcs: they are read at even
    // fractions, `us` their shared parameters.
    let chart_u = |u: f64| {
        #[expect(clippy::cast_precision_loss, reason = "a few points")]
        let x = u * (us.len() - 1) as f64;
        #[expect(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            reason = "within the arc"
        )]
        let i = (x.floor().max(0.0) as usize).min(us.len() - 2);
        #[expect(clippy::cast_precision_loss, reason = "a few points")]
        let f = x - i as f64;
        (us[i + 1] - us[i]).mul_add(f, us[i])
    };
    let nominal: Vec<ogeom_math::Point2> = cut
        .at
        .iter()
        .map(|(u, s)| ogeom_math::Point2::new(chart_u(*u), (s - s0) / (s1 - s0)))
        .collect();
    let curve = Curve::BSpline(fitted.curve);
    // Which way the surface's normal stands to the balls, read at `X`'s
    // furthest from the end, where the sweep runs plainly forward.
    let middle = cut.points.len() / 2;
    let side = surface
        .normal_at(nominal[middle].x, nominal[middle].y, tol)?
        .vector()
        .dot(cut.centres[middle] - cut.points[middle])
        .signum();
    // The exact sweep faces its balls all along `X`; the fitted surface
    // turns over a little aside of where the exact one does, so beside `A`
    // and `B` a point's own `(u, s)` may still stand on the sheet turned
    // back. Each point is placed where the surface faces its ball, and the
    // first and last pieces, where `X` leaves the end's arc, are read at
    // more points of the fitted curve, each against its neighbours' balls.
    let inward = if cut.end == s0 { 1.0 } else { -1.0 };
    let n = cut.points.len();
    if n < 2 {
        return Ok(None);
    }
    let mut params: Vec<f64> = Vec::with_capacity(n + 2 * BESIDE_ENDS);
    let mut chart: Vec<ogeom_math::Point2> = Vec::with_capacity(n + 2 * BESIDE_ENDS);
    let mut miss: f64 = 0.0;
    for i in 0..n {
        // `A` and `B` stand on the end's row: from the nearest of it, as
        // the points of the section's pieces that end there are placed.
        let own = if i == 0 || i == n - 1 {
            ogeom_math::Point2::new(
                along_the_row(surface, cut.points[i], nominal[i].x, nominal[i].y, tol)?,
                nominal[i].y,
            )
        } else {
            nominal[i]
        };
        let Some(place) = facing_place(
            surface,
            cut.points[i],
            cut.centres[i],
            own,
            inward,
            side,
            tol,
        )?
        else {
            return Ok(None);
        };
        // At its points, the run's surface stands off the exact balls by
        // its own fit's miss there.
        miss = miss.max(
            surface
                .point_at(place.x, place.y, tol)?
                .distance(cut.points[i]),
        );
        if i == n - 1 {
            for k in 1..=BESIDE_ENDS {
                let f = 1.0 - 0.5_f64.powi(i32::try_from(k).unwrap_or(i32::MAX));
                let Some((t, between)) = beside_an_end(
                    surface,
                    &curve,
                    cut,
                    &nominal,
                    (n - 2, f),
                    inward,
                    side,
                    tol,
                )?
                else {
                    return Ok(None);
                };
                params.push(t);
                chart.push(between);
            }
        }
        params.push(cut.at[i].0);
        chart.push(place);
        if i == 0 {
            for k in (1..=BESIDE_ENDS).rev() {
                let f = 0.5_f64.powi(i32::try_from(k).unwrap_or(i32::MAX));
                let Some((t, between)) =
                    beside_an_end(surface, &curve, cut, &nominal, (0, f), inward, side, tol)?
                else {
                    return Ok(None);
                };
                params.push(t);
                chart.push(between);
            }
        }
    }
    let on_run = through_in_chart(surface, &params, &chart, tol)?;
    // Sampled between its points, it must stay on the run's surface, on
    // the sheet facing its balls, and lifted onto it, by the curve.
    let ((u0, u1), (v0, v1)) = surface.domain();
    let mut off: f64 = 0.0;
    for w in params.windows(2) {
        for k in 0..=8 {
            let t = (w[1] - w[0]).mul_add(f64::from(k) / 8.0, w[0]);
            let uv = on_run.point_at(t, tol)?;
            if !((u0..=u1).contains(&uv.x) && (v0..=v1).contains(&uv.y)) {
                return Ok(None);
            }
            let lifted = surface.point_at(uv.x, uv.y, tol)?;
            off = off.max(lifted.distance(curve.point_at(t, tol)?));
            // The ball of the nearer of `X`'s own points either side.
            let j = cut.at.partition_point(|(u, _)| *u < t).clamp(1, n - 1);
            let near = if (t - cut.at[j - 1].0).abs() <= (cut.at[j].0 - t).abs() {
                j - 1
            } else {
                j
            };
            if facing(surface, lifted, cut.centres[near], uv, side, tol) <= 0.0 {
                return Ok(None);
            }
        }
    }
    Ok(Some(Swallowed {
        points: cut.points.clone(),
        at: cut.at.clone(),
        curve,
        on_run,
        off,
        miss,
        side,
    }))
}

/// The curve in `surface`'s chart fitted through `chart` at `params`, its
/// ends the first and last of them to the last bit, and kept within the
/// chart: a fit through points along the chart's side stands a hair off
/// it between them, either way, and its control points are brought back
/// onto the side (the curve stays within their hull).
///
/// # Errors
///
/// As fitting the curve.
fn through_in_chart(
    surface: &SurfaceGeometry,
    params: &[f64],
    chart: &[ogeom_math::Point2],
    tol: Tolerances,
) -> OgeomResult<ogeom_geom::PlanarCurve> {
    let fitted = ogeom_geom::fit::fit_points_2d_at(params, chart, 3, 1e-10, tol)?.curve;
    let (Some(&first), Some(&last)) = (chart.first(), chart.last()) else {
        return Ok(fitted.into());
    };
    in_chart(surface, &fitted, (first, last), tol)
}

/// How near, in the chart's own measure, a section's piece is fitted to
/// its points' places on a run's surface.
const IN_CHART: f64 = 1e-9;

/// The places a section's piece starts and ends at, in the order of its
/// `params`: `shared` at the vertex's, the row's end at the other.
fn shared_ends(
    params: &[f64],
    from_vertex: f64,
    shared: ogeom_math::Point2,
    far_u: f64,
    row: f64,
) -> (ogeom_math::Point2, ogeom_math::Point2) {
    let far = ogeom_math::Point2::new(far_u, row);
    if params.first() == Some(&from_vertex) {
        (shared, far)
    } else {
        (far, shared)
    }
}

/// `fitted` with its ends at `ends` to the last bit and its control points
/// brought within `surface`'s chart.
///
/// # Errors
///
/// As building the curve.
fn in_chart(
    surface: &SurfaceGeometry,
    fitted: &ogeom_geom::BSpline2d,
    (first, last): (ogeom_math::Point2, ogeom_math::Point2),
    tol: Tolerances,
) -> OgeomResult<ogeom_geom::PlanarCurve> {
    use ogeom_geom::Surface as _;
    let ((u0, u1), (v0, v1)) = surface.domain();
    let mut control: Vec<ogeom_math::Point2> = fitted
        .control_points()
        .iter()
        .map(|w| {
            let p = w.point();
            ogeom_math::Point2::new(p.x.clamp(u0, u1), p.y.clamp(v0, v1))
        })
        .collect();
    let n = control.len();
    if n >= 2 && !fitted.is_rational() {
        control[0] = first;
        control[n - 1] = last;
    }
    Ok(ogeom_geom::BSpline2d::new(fitted.knots().clone(), control, tol)?.into())
}

/// How many more points `X`'s first and last pieces are read at, each
/// halfway nearer its end than the one before.
const BESIDE_ENDS: usize = 8;

/// How squarely a place of a run's fitted surface must face its ball to be
/// taken for the sweep's forward sheet: the cosine between the surface's
/// normal there and the way to the ball's centre.
///
/// Across the line the fitted surface turns over along, its normal swings
/// from the ball's opposite to the ball's within a few ten-thousandths of
/// the run, and the rows across it pass one point of space until the
/// normal is about this near the ball's, then leave it. Measured on a
/// pin's foot beside a plate's edge, at four distances between them: the
/// first place facing within 0.999 lifts no more than 2e-8 further from
/// the point than its place on the sheet turned back, a tenth of the
/// run's fit; one facing within 0.99995, up to 2.4e-6 further, over ten
/// times that fit.
const FACING: f64 = 0.999;

/// The cosine between `surface`'s normal at `uv`, turned by `side`, and
/// the way from `p` to its ball's `centre`; -1 where it has none.
fn facing(
    surface: &SurfaceGeometry,
    p: Point,
    centre: Point,
    uv: ogeom_math::Point2,
    side: f64,
    tol: Tolerances,
) -> f64 {
    use ogeom_geom::Surface as _;
    let (Ok(n), Ok(to)) = (
        surface.normal_at(uv.x, uv.y, tol),
        (centre - p).normalized(tol),
    ) else {
        return -1.0;
    };
    side * n.vector().dot(to)
}

/// The parameter along `surface`'s row at `v` nearest `p`, from `u`.
///
/// # Errors
///
/// As evaluating the surface.
fn along_the_row(
    surface: &SurfaceGeometry,
    p: Point,
    mut u: f64,
    v: f64,
    tol: Tolerances,
) -> OgeomResult<f64> {
    use ogeom_geom::Surface as _;
    let ((u0, u1), _) = surface.domain();
    for _ in 0..32 {
        let (su, _) = surface.d1_at(u, v, tol)?;
        let speed = su.dot(su);
        if speed <= 0.0 {
            break;
        }
        let step = (p - surface.point_at(u, v, tol)?).dot(su) / speed;
        let next = (u + step).clamp(u0, u1);
        let moved = (next - u).abs();
        u = next;
        if moved <= 1e-15 * (u1 - u0) {
            break;
        }
    }
    Ok(u)
}

/// Where a point `p` of the ball centred `centre` stands on the sheet of a
/// run's fitted `surface` that faces its balls, `nominal` its own place in
/// the chart: `nominal` itself where the surface faces the ball there
/// (within [`FACING`]), else the first place that does along the line of
/// places nearest `p` on the rows `inward` (+1 or -1 along `v`) of it.
///
/// Where the exact sweep turns over, the fitted surface turns over beside
/// it, and a point of the fold's very edge (`A`, `B`, and what stands
/// beside them of `X` and of the end's arc) has its own place on the sheet
/// turned back. The two sheets part there slower than any fit reads: the
/// rows next to it pass the same point of space, and the first of them
/// that faces the ball is that point's place on the forward sheet. `None`
/// where no row within an eighth of the run does.
///
/// # Errors
///
/// As evaluating the surface.
fn facing_place(
    surface: &SurfaceGeometry,
    p: Point,
    centre: Point,
    nominal: ogeom_math::Point2,
    inward: f64,
    side: f64,
    tol: Tolerances,
) -> OgeomResult<Option<ogeom_math::Point2>> {
    use ogeom_geom::Surface as _;
    if facing(surface, p, centre, nominal, side, tol) >= FACING {
        return Ok(Some(nominal));
    }
    let (_, (v0, v1)) = surface.domain();
    let span = v1 - v0;
    let at = |dv: f64, from: f64| -> OgeomResult<Option<ogeom_math::Point2>> {
        let v = inward.mul_add(dv, nominal.y);
        if !(v0..=v1).contains(&v) {
            return Ok(None);
        }
        Ok(Some(ogeom_math::Point2::new(
            along_the_row(surface, p, from, v, tol)?,
            v,
        )))
    };
    let mut back = (0.0, nominal);
    let mut dv = span * 1e-6;
    while dv <= 0.125 * span {
        let Some(here) = at(dv, back.1.x)? else {
            return Ok(None);
        };
        if facing(surface, p, centre, here, side, tol) >= FACING {
            // The first row that faces it, between the last that did not
            // and this one.
            let mut front = (dv, here);
            for _ in 0..40 {
                let m = 0.5 * (back.0 + front.0);
                if m <= back.0 || m >= front.0 {
                    break;
                }
                let Some(mid) = at(m, back.1.x)? else {
                    break;
                };
                if facing(surface, p, centre, mid, side, tol) >= FACING {
                    front = (m, mid);
                } else {
                    back = (m, mid);
                }
            }
            return Ok(Some(front.1));
        }
        back = (dv, here);
        dv *= 2.0;
    }
    Ok(None)
}

/// A point of `X`'s fitted `curve` in its piece from its point `piece.0`
/// to the next, at fraction `piece.1` of it: its parameter and its
/// [`facing_place`], against the ball between those of the piece's ends.
///
/// # Errors
///
/// As evaluating the curve and the surface.
#[allow(clippy::too_many_arguments, reason = "X's piece as the fit reads it")]
fn beside_an_end(
    surface: &SurfaceGeometry,
    curve: &Curve,
    cut: &Cut,
    nominal: &[ogeom_math::Point2],
    (i, f): (usize, f64),
    inward: f64,
    side: f64,
    tol: Tolerances,
) -> OgeomResult<Option<(f64, ogeom_math::Point2)>> {
    let t = (cut.at[i + 1].0 - cut.at[i].0).mul_add(f, cut.at[i].0);
    let p = curve.point_at(t, tol)?;
    let centre = cut.centres[i].lerp(cut.centres[i + 1], f);
    let from = ogeom_math::Point2::new(
        (nominal[i + 1].x - nominal[i].x).mul_add(f, nominal[i].x),
        (nominal[i + 1].y - nominal[i].y).mul_add(f, nominal[i].y),
    );
    // Its own place is not read, only met: the nearest on its row.
    let from = ogeom_math::Point2::new(along_the_row(surface, p, from.x, from.y, tol)?, from.y);
    Ok(facing_place(surface, p, centre, from, inward, side, tol)?.map(|place| (t, place)))
}

/// The curve on a run's fitted surface of `arc`, a piece of the section at
/// its end `end` (0 or 1) left beside `X` there (to `B`, or from `A`),
/// over `range`, at the arc's own parameter.
///
/// The piece runs along the surface's end row, and ends at `A` or `B`
/// where `X`'s curve on the surface does, to the last bit: one place for
/// the vertex they share. Toward it, where the fitted surface is turned
/// back on that row, each point is placed where the surface faces the
/// end's ball ([`facing_place`]), as `X`'s are. `None` where the run is
/// not cut at that end, the piece ends at neither `A` nor `B`, a point has
/// no such place, or the curve lifted stands further off the arc than
/// `width`, or turned back, between the points.
///
/// # Errors
///
/// As evaluating and fitting the curves and the surface.
pub(crate) fn arc_on_run(
    run: &EdgeRun,
    end: usize,
    arc: &Curve,
    range: (f64, f64),
    width: f64,
    tol: Tolerances,
) -> OgeomResult<Option<ogeom_geom::PlanarCurve>> {
    use ogeom_geom::{Curve2d as _, Surface as _};
    // How many points the piece is read at evenly, and how many more
    // toward the vertex, each halfway nearer it than the one before.
    const EVEN: usize = 32;
    const NEARER: usize = 16;
    let (Some(x), Some(&centre)) = (
        run.swallowed.get(end).and_then(Option::as_ref),
        if end == 0 {
            run.centres.first()
        } else {
            run.centres.last()
        },
    ) else {
        return Ok(None);
    };
    let surface = &run.surface;
    let ((u0, u1), (v0, v1)) = surface.domain();
    let (row, inward) = if end == 0 { (v0, 1.0) } else { (v1, -1.0) };
    // The vertex: which of the piece's ends, and which of `X`'s.
    let (Some(&a), Some(&b)) = (x.points.first(), x.points.last()) else {
        return Ok(None);
    };
    let (low, high) = (arc.point_at(range.0, tol)?, arc.point_at(range.1, tol)?);
    let (span_lo, span_hi) = x.on_run.domain();
    let reach = tol.confusion();
    let (from_vertex, to_far, shared) = if low.distance(a) <= reach {
        (range.0, range.1, x.on_run.point_at(span_lo, tol)?)
    } else if low.distance(b) <= reach {
        (range.0, range.1, x.on_run.point_at(span_hi, tol)?)
    } else if high.distance(a) <= reach {
        (range.1, range.0, x.on_run.point_at(span_lo, tol)?)
    } else if high.distance(b) <= reach {
        (range.1, range.0, x.on_run.point_at(span_hi, tol)?)
    } else {
        return Ok(None);
    };
    // The far end's place along the row, and each point's between.
    let far = arc.point_at(to_far, tol)?;
    let nearer = |a: f64, b: f64| -> OgeomResult<f64> {
        let off = |u: f64| -> OgeomResult<f64> { Ok(surface.point_at(u, row, tol)?.distance(far)) };
        Ok(if off(a)? <= off(b)? { a } else { b })
    };
    let far_u = along_the_row(surface, far, nearer(u0, u1)?, row, tol)?;
    // The row's ends are the piece's far end, to the last bit.
    let far_u = if (far_u - u0).abs() <= 1e-12 * (u1 - u0) {
        u0
    } else if (u1 - far_u).abs() <= 1e-12 * (u1 - u0) {
        u1
    } else {
        far_u
    };
    let missing = core::cell::Cell::new(false);
    let place = |t: f64| -> OgeomResult<ogeom_math::Point2> {
        if t == from_vertex {
            return Ok(shared);
        }
        if t == to_far {
            return Ok(ogeom_math::Point2::new(far_u, row));
        }
        let f = (t - from_vertex) / (to_far - from_vertex);
        let p = arc.point_at(t, tol)?;
        let u = along_the_row(
            surface,
            p,
            (far_u - shared.x).mul_add(f, shared.x),
            row,
            tol,
        )?;
        let own = ogeom_math::Point2::new(u, row);
        Ok(
            facing_place(surface, p, centre, own, inward, x.side, tol)?.unwrap_or_else(|| {
                missing.set(true);
                own
            }),
        )
    };
    // Read evenly along the piece, and toward the vertex at fractions each
    // half the one before; refined wherever the fit strays between.
    let mut fractions: Vec<f64> = vec![0.0];
    for k in (1..=NEARER).rev() {
        #[expect(clippy::cast_precision_loss, reason = "a few points")]
        let f = 0.5_f64.powi(i32::try_from(k).unwrap_or(i32::MAX)) / EVEN as f64;
        fractions.push(f);
    }
    for k in 1..=EVEN {
        #[expect(clippy::cast_precision_loss, reason = "a few points")]
        fractions.push(k as f64 / EVEN as f64);
    }
    let mut params: Vec<f64> = fractions
        .iter()
        .map(|f| (to_far - from_vertex).mul_add(*f, from_vertex))
        .collect();
    let count = params.len();
    params[0] = from_vertex;
    params[count - 1] = to_far;
    if to_far < from_vertex {
        params.reverse();
    }
    let fitted = ogeom_geom::fit::fit_curve_2d_sampled(place, &params, false, 3, IN_CHART, tol)?;
    if missing.get() {
        return Ok(None);
    }
    let ends = shared_ends(&params, from_vertex, shared, far_u, row);
    let pcurve = in_chart(surface, &fitted.curve, ends, tol)?;
    for w in params.windows(2) {
        for k in 0..=4 {
            let t = (w[1] - w[0]).mul_add(f64::from(k) / 4.0, w[0]);
            let uv = pcurve.point_at(t, tol)?;
            let lifted = surface.point_at(uv.x, uv.y, tol)?;
            if lifted.distance(arc.point_at(t, tol)?) > width
                || facing(surface, lifted, centre, uv, x.side, tol) <= 0.0
            {
                return Ok(None);
            }
        }
    }
    Ok(Some(pcurve))
}

/// `X` in the chart of the band's `surface`, at the same parameter as its
/// curve: each of its points' parameters there (in closed form on the
/// band's torus or cylinder, the points standing on it), carried across a
/// period where the chart wraps, fitted at the points' `u`; and how far it
/// stands off `X`'s curve lifted, sampled between the points. `None` where
/// a point stands off the surface by more than the run's fit.
///
/// # Errors
///
/// As projecting, fitting and evaluating.
pub(crate) fn chart_through(
    surface: &SurfaceGeometry,
    x: &Swallowed,
    tol: Tolerances,
) -> OgeomResult<Option<(ogeom_geom::PlanarCurve, f64)>> {
    use ogeom_geom::{Curve2d as _, Surface as _};
    let ((u0, u1), (v0, v1)) = surface.domain();
    let periods = (
        surface.is_periodic_u().then_some(u1 - u0),
        surface.is_periodic_v().then_some(v1 - v0),
    );
    let near = |value: f64, before: f64, period: Option<f64>| {
        period.map_or(value, |p| value + ((before - value) / p).round() * p)
    };
    let mut chart: Vec<ogeom_math::Point2> = Vec::with_capacity(x.points.len());
    for p in &x.points {
        let foot = ogeom_geom::project::project_on_surface(surface, *p, 16, tol)?;
        if foot.distance > run_fit(tol) {
            return Ok(None);
        }
        let (mut u, mut v) = foot.parameters;
        if let Some(last) = chart.last() {
            u = near(u, last.x, periods.0);
            v = near(v, last.y, periods.1);
        }
        chart.push(ogeom_math::Point2::new(u, v));
    }
    let params: Vec<f64> = x.at.iter().map(|(u, _)| *u).collect();
    let fitted = ogeom_geom::fit::fit_points_2d_at(&params, &chart, 3, 1e-10, tol)?;
    let pcurve = ogeom_geom::PlanarCurve::BSpline(fitted.curve);
    let mut off: f64 = 0.0;
    for w in params.windows(2) {
        for k in 0..=8 {
            let t = (w[1] - w[0]).mul_add(f64::from(k) / 8.0, w[0]);
            let uv = pcurve.point_at(t, tol)?;
            let lifted = surface.point_at(uv.x, uv.y, tol)?;
            off = off.max(lifted.distance(x.curve.point_at(t, tol)?));
        }
    }
    Ok(Some((pcurve, off)))
}

/// Where a run from `s0` to `s1` on `spine` ends, the way round passing
/// beside `through` on a closed spine: `s1` itself, or moved a period so
/// the run crosses the spine's own start (a rim's contact off its face
/// over the rim's one vertex). The way whose middle stands nearer
/// `through` is the run's.
///
/// # Errors
///
/// As evaluating the spine.
fn the_way_through(
    spine: &Curve,
    s0: f64,
    s1: f64,
    through: Point,
    tol: Tolerances,
) -> OgeomResult<f64> {
    if !(spine.is_periodic() || spine.is_closed(tol)) {
        return Ok(s1);
    }
    let (lo, hi) = spine.domain();
    let period = hi - lo;
    let other = if s1 >= s0 { s1 - period } else { s1 + period };
    let off = |end: f64| -> OgeomResult<f64> {
        Ok(spine.point_at(0.5 * (s0 + end), tol)?.distance(through))
    };
    Ok(if off(other)? < off(s1)? { other } else { s1 })
}

/// The edges of face `face`'s loop from `first` to `last`, each running on
/// tangent into the next at the vertex they share, the shorter way round
/// the loop that does: the seat a ball rests on across a seam. `None`
/// where neither way runs on tangent (the ball would pass a vertex).
///
/// # Errors
///
/// As evaluating the edges' curves.
fn seat_chain(
    curved: &Curved,
    face: usize,
    first: Id,
    last: Id,
    tol: Tolerances,
) -> OgeomResult<Option<Vec<Id>>> {
    if first == last {
        return Ok(Some(vec![first]));
    }
    let Some(walk) = curved.faces[face]
        .loops
        .iter()
        .find(|w| w.iter().any(|(e, _)| *e == first))
    else {
        return Ok(None);
    };
    let n = walk.len();
    let start = walk.iter().position(|(e, _)| *e == first).unwrap_or(0);
    let mut best: Option<Vec<Id>> = None;
    for step in [1, n - 1] {
        let mut chain = vec![first];
        let mut k = start;
        let mut ok = true;
        while chain.last() != Some(&last) {
            let next = (k + step) % n;
            if next == start {
                ok = false;
                break;
            }
            let (a, b) = (walk[k].0, walk[next].0);
            if !runs_on(curved, a, b, tol)? {
                ok = false;
                break;
            }
            chain.push(b);
            k = next;
        }
        if ok && best.as_ref().is_none_or(|c| chain.len() < c.len()) {
            best = Some(chain);
        }
    }
    Ok(best)
}

/// Whether edges `a` and `b` share a vertex where they run on tangent into
/// each other.
fn runs_on(curved: &Curved, a: Id, b: Id, tol: Tolerances) -> OgeomResult<bool> {
    let (ea, eb) = (&curved.edges[&a], &curved.edges[&b]);
    for (va, ta) in [(ea.ends.0, ea.range.0), (ea.ends.1, ea.range.1)] {
        for (vb, tb) in [(eb.ends.0, eb.range.0), (eb.ends.1, eb.range.1)] {
            if va != vb {
                continue;
            }
            let (da, db) = (ea.curve.d1_at(ta, tol)?, eb.curve.d1_at(tb, tol)?);
            if da.cross(db).magnitude()
                <= super::setbacks::TANGENT * da.magnitude() * db.magnitude()
            {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Whether the chain's `k`th edge runs, along its curve, away from the
/// edge before it (toward the one after): read at the vertex it shares
/// with its neighbour.
fn forward_of(curved: &Curved, chain: &[Id], k: usize) -> bool {
    let e = &curved.edges[&chain[k]];
    if chain.len() == 1 {
        return true;
    }
    if k + 1 < chain.len() {
        let next = &curved.edges[&chain[k + 1]];
        e.ends.1 == next.ends.0 || e.ends.1 == next.ends.1
    } else {
        let prev = &curved.edges[&chain[k - 1]];
        e.ends.0 == prev.ends.0 || e.ends.0 == prev.ends.1
    }
}

/// `curve` over `range`, as a bounded curve: itself where the range is its
/// whole domain.
fn trimmed(curve: &Curve, range: (f64, f64), tol: Tolerances) -> OgeomResult<Curve> {
    let (lo, hi) = curve.domain();
    if (range.0 - lo).abs() <= tol.parametric() && (range.1 - hi).abs() <= tol.parametric() {
        return Ok(curve.clone());
    }
    Ok(ogeom_geom::TrimmedCurve::new(curve.clone(), range.0, range.1, tol)?.into())
}

/// The point of the plane through `o` square to the unit `t` a `radius` from
/// both `face` and the seat `edge` measures to, by Newton from `start`, to
/// within `settle` of both; `None` where it does not converge.
#[allow(
    clippy::too_many_arguments,
    reason = "the seat's own, and how close to settle"
)]
fn centre_in(
    face: &SurfaceGeometry,
    edge: &impl Fn(Point) -> OgeomResult<(usize, ogeom_algo::Projection)>,
    o: Point,
    t: Vector,
    start: Point,
    radius: f64,
    settle: f64,
    tol: Tolerances,
) -> OgeomResult<Option<Point>> {
    let u = ogeom_math::Direction::new(t, tol)?
        .any_perpendicular()
        .vector();
    let w = t.cross(u);
    let at = |x: f64, y: f64| o + u * x + w * y;
    let residual = |p: Point| -> OgeomResult<[f64; 2]> {
        let f = ogeom_geom::project::project_on_surface(face, p, 16, tol)?;
        let (_, e) = edge(p)?;
        Ok([f.distance - radius, e.distance - radius])
    };
    let (mut x, mut y) = ((start - o).dot(u), (start - o).dot(w));
    let h = radius * 1e-7;
    for _ in 0..50 {
        let r = residual(at(x, y))?;
        if r[0].abs().max(r[1].abs()) <= settle {
            return Ok(Some(at(x, y)));
        }
        let (rx, ry) = (residual(at(x + h, y))?, residual(at(x, y + h))?);
        let j = [
            [(rx[0] - r[0]) / h, (ry[0] - r[0]) / h],
            [(rx[1] - r[1]) / h, (ry[1] - r[1]) / h],
        ];
        let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
        if det.abs() <= f64::EPSILON {
            return Ok(None);
        }
        let dx = (r[0] * j[1][1] - r[1] * j[0][1]) / det;
        let dy = (j[0][0] * r[1] - j[1][0] * r[0]) / det;
        x -= dx;
        y -= dy;
        if dx.abs().max(dy.abs()) <= radius * 1e-14 {
            return Ok(Some(at(x, y)));
        }
    }
    Ok(None)
}

/// The ball's arc from `a` to `b` about `centre`, at [`ACROSS`] points.
fn arc_points(
    centre: Point,
    a: Point,
    b: Point,
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<Vec<Point>> {
    let (p, q) = ((a - centre) / radius, (b - centre) / radius);
    let axis = p.cross(q).normalized(tol)?;
    let sweep = p.dot(q).clamp(-1.0, 1.0).acos();
    Ok((0..ACROSS)
        .map(|k| {
            #[expect(clippy::cast_precision_loss, reason = "a few points")]
            let theta = sweep * (k as f64) / ((ACROSS - 1) as f64);
            centre + (p * theta.cos() + axis.cross(p) * theta.sin()) * radius
        })
        .collect())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, reason = "test code")]
    use super::*;
    use crate::engine::curved::read;
    use crate::engine::setbacks::{curved_corners, roll_overs};
    use ogeom_core::FastMap;
    use ogeom_geom::{LineCurve, Surface as _};
    use ogeom_math::{Direction, Frame};
    use ogeom_topo::Model;

    const T: Tolerances = Tolerances::millimetres();

    /// A shelf (a box beside a taller cylinder) rounded at 3 on the box's
    /// top front edge: between the crossings at y = ±2.8 the ball rests on
    /// the cylinder's rim, its
    /// centre (9.6, y, 21 - sqrt(9 - (10 - rho)²)), rho = |(9.6, y)|, its
    /// arc from (12.6, y, z) to the rim's point (96 / rho, 10 y / rho, 21).
    /// The run's surface holds every such arc within 1e-6 and the contact
    /// its feet.
    #[test]
    fn a_shelf_s_ball_rests_on_the_cylinder_s_rim_between_the_crossings() {
        let mut model = Model::new();
        let up = |x: f64, y: f64, z: f64| {
            Frame::new(Point::new(x, y, z), Direction::Z, Direction::X, T).unwrap()
        };
        let block = ogeom_algo::make_box(&mut model, up(0.0, -5.0, 0.0), (12.6, 10.0, 21.0), T)
            .unwrap()
            .shape;
        let cylinder = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, 10.0, 26.0, T)
            .unwrap()
            .shape;
        let solid = ogeom_bool::fuse(&mut model, &cylinder, &block, T)
            .unwrap()
            .shape;
        let curved = read(&model, &solid, T).unwrap().unwrap();
        let edge = *curved
            .edges
            .iter()
            .find(|(_, e)| {
                [e.ends.0, e.ends.1].iter().all(|v| {
                    let p = curved.points[v];
                    (p.x - 12.6).abs() < 1e-7 && (p.z - 21.0).abs() < 1e-7
                })
            })
            .unwrap()
            .0;
        let faces = crate::engine::trimmed::faces_of(&curved, edge);
        let line = |a: Point, b: Point| -> Curve { LineCurve::segment(a, b, T).unwrap().into() };
        let top_contact = line(Point::new(9.6, -10.0, 21.0), Point::new(9.6, 10.0, 21.0));
        let front_contact = line(Point::new(12.6, -10.0, 18.0), Point::new(12.6, 10.0, 18.0));
        let is_top = |fi: usize| {
            matches!(&curved.faces[fi].surface, SurfaceGeometry::Plane(p)
                if p.plane().normal().vector().z.abs() > 0.5)
        };
        let (top, front) = if is_top(faces[0]) {
            (faces[0], faces[1])
        } else {
            (faces[1], faces[0])
        };
        let mut contacts: FastMap<(usize, Id), Curve> = FastMap::default();
        contacts.insert((top, edge), top_contact);
        contacts.insert((front, edge), front_contact);
        let corners = curved_corners(&curved, &contacts, T).unwrap().unwrap();
        let rolls = roll_overs(&curved, &contacts, &corners, T).unwrap();
        assert_eq!(rolls.len(), 2);
        let spine = line(Point::new(9.6, -10.0, 18.0), Point::new(9.6, 10.0, 18.0));
        let run = edge_run(
            &model,
            &curved,
            &spine,
            3.0,
            top,
            front,
            &rolls[0],
            &rolls[1],
            Point::new(9.6, 0.0, 21.0),
            T,
        )
        .unwrap()
        .unwrap();
        assert!(run.off <= 1e-6, "{}", run.off);
        let SurfaceGeometry::BSpline(surface) = &run.surface else {
            panic!("fitted");
        };
        let _ = surface.domain();
        for k in 0..=40 {
            let y = -2.8 + 5.6 * f64::from(k) / 40.0;
            let rho = 9.6_f64.hypot(y);
            let over = 10.0 - rho;
            let centre = Point::new(9.6, y, 21.0 - (9.0 - over * over).sqrt());
            let rim = Point::new(96.0 / rho, 10.0 * y / rho, 21.0);
            let foot = Point::new(12.6, y, centre.z);
            let arc = arc_points(centre, foot, rim, 3.0, T).unwrap();
            for p in arc {
                let d = ogeom_geom::project::project_on_surface(&run.surface, p, 16, T)
                    .unwrap()
                    .distance;
                assert!(d < 1e-6, "y {y}: {p:?} is {d} off the run");
            }
            let on_contact = ogeom_algo::project_on_curve(&run.contact, foot, 64, T).unwrap();
            assert!(
                on_contact.distance < 1e-6,
                "y {y}: foot {}",
                on_contact.distance
            );
        }
    }
}
