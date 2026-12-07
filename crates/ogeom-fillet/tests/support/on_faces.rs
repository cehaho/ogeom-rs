//! A point read against faces one by one, each on its own surface and
//! within its own outline.
//!
//! `ogeom_algo::PointDistance` reads a point against a whole shape, and
//! leaves two places of a face to its edges: a foot within a thousandth
//! of the face's outline (ten thousand confusion distances, the band its
//! rings are drawn within), where it answers the distance to the edge and
//! not to the face, and a foot it does not find on the face (some points
//! of a long fitted face, read 7e-3 to 2.2e-2 off it). A point of a face
//! there reads as far off as the nearest edge stands. [`OnFaces`] reads
//! those: the foot on the face's whole surface, kept where the face's
//! outline in its chart holds it.

use ogeom_core::Tolerances;
use ogeom_geom::{Surface as _, SurfaceGeometry};
use ogeom_math::{Point, Point2};
use ogeom_mesh::Deflection;
use ogeom_topo::{Model, Shape};

/// How near its edges each face's outline is drawn, in space.
const OUTLINE: f64 = 1e-5;

/// Faces to read points against: each one's surface and its outline in
/// the surface's chart.
pub struct OnFaces(Vec<(SurfaceGeometry, Vec<Vec<Point2>>)>);

impl OnFaces {
    /// `faces` of `model`, each standing where its surface is stored.
    pub fn of(model: &Model, faces: &[&Shape], tol: Tolerances) -> Self {
        let deflection = Deflection {
            chord: OUTLINE,
            ..Deflection::default()
        };
        Self(
            faces
                .iter()
                .map(|f| {
                    let data = model.node(f).unwrap().data().as_face().unwrap().clone();
                    let surface = model.geometry().surface(data.surface).unwrap().clone();
                    let rings =
                        ogeom_mesh::face_boundary_in_chart(model, f, deflection, tol).unwrap();
                    (surface, rings)
                })
                .collect(),
        )
    }

    /// How far `p` stands from the nearest of the faces whose outline
    /// holds its foot on the face's surface; infinite where none does.
    pub fn off(&self, p: Point, tol: Tolerances) -> f64 {
        let mut least = f64::INFINITY;
        for (surface, rings) in &self.0 {
            let foot = ogeom_geom::project::project_on_surface(surface, p, 32, tol).unwrap();
            let (u, v) = foot.parameters;
            let ((u0, u1), (v0, v1)) = surface.domain();
            // A periodic chart's outline may stand a turn from the foot.
            let turns = |periodic: bool, span: f64| {
                if periodic {
                    vec![-span, 0.0, span]
                } else {
                    vec![0.0]
                }
            };
            let held = turns(surface.is_periodic_u(), u1 - u0).iter().any(|du| {
                turns(surface.is_periodic_v(), v1 - v0)
                    .iter()
                    .any(|dv| ogeom_mesh::inside_boundary(rings, Point2::new(u + du, v + dv)))
            });
            if held {
                least = least.min(foot.distance);
            }
        }
        least
    }
}
