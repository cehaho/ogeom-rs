//! An edge a STEP file closes on one vertex over a curve that does not
//! close: a sliver shorter than the vertex's tolerance, its two ends merged,
//! drawn on a curve that runs far past it.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_mesh::Deflection;
use ogeom_topo::{EdgeRepr, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// Half the sliver's length.
const HALF: f64 = 3e-7;

/// A square sheet of side ten in the plane `z = 0`, its loop holding a
/// sliver at the corner `(10, 10)`. The sliver's curve is a spline a
/// millimetre long over `[0, 1]`, through the corner at a half; its pcurve
/// covers only `window`, as the edge does.
fn sheet(window: (f64, f64)) -> String {
    let mut out = String::from(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('test'),'2;1');\n\
         FILE_NAME('t.step','2026-01-01T00:00:00',(''),(''),'','','');\n\
         FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n\
         #1=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n\
         #2=( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) );\n\
         #3=( NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT() );\n\
         #5=( GEOMETRIC_REPRESENTATION_CONTEXT(3) \
         GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3)) REPRESENTATION_CONTEXT('','3D') );\n\
         #6=(GEOMETRIC_REPRESENTATION_CONTEXT(2)PARAMETRIC_REPRESENTATION_CONTEXT()\
         REPRESENTATION_CONTEXT('2D SPACE',''));\n\
         #14=CARTESIAN_POINT('',(0.,0.,0.));\n#15=DIRECTION('',(0.,0.,1.));\n\
         #16=DIRECTION('',(1.,0.,0.));\n#17=AXIS2_PLACEMENT_3D('',#14,#15,#16);\n\
         #18=PLANE('',#17);\n",
    );
    let corners = [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)];
    for (i, (x, y)) in corners.iter().enumerate() {
        let (dx, dy) = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)][i];
        let (id, next) = (20 + i, 20 + (i + 1) % 4);
        out.push_str(&format!(
            "#{id}=CARTESIAN_POINT('',({x:?},{y:?},0.));\n#3{i}=VERTEX_POINT('',#{id});\n\
             #4{i}=DIRECTION('',({dx:?},{dy:?},0.));\n#5{i}=VECTOR('',#4{i},1.);\n\
             #6{i}=LINE('',#{id},#5{i});\n\
             #7{i}=EDGE_CURVE('',#3{i},#{},#6{i},.T.);\n#8{i}=ORIENTED_EDGE('',*,*,#7{i},.T.);\n",
            next + 10
        ));
    }
    let (a, b) = window;
    out.push_str(&format!(
        "#100=CARTESIAN_POINT('',(10.5,10.,0.));\n#101=CARTESIAN_POINT('',(9.5,10.,0.));\n\
         #102=B_SPLINE_CURVE_WITH_KNOTS('',1,(#100,#101),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),\
         .UNSPECIFIED.);\n\
         #103=CARTESIAN_POINT('',({:?},10.));\n#104=CARTESIAN_POINT('',({:?},10.));\n\
         #105=B_SPLINE_CURVE_WITH_KNOTS('',1,(#103,#104),.UNSPECIFIED.,.F.,.F.,(2,2),({a:?},{b:?}),\
         .UNSPECIFIED.);\n\
         #106=DEFINITIONAL_REPRESENTATION('',(#105),#6);\n#107=PCURVE('',#18,#106);\n\
         #108=SURFACE_CURVE('',#102,(#107),.CURVE_3D.);\n\
         #109=EDGE_CURVE('',#32,#32,#108,.T.);\n#110=ORIENTED_EDGE('',*,*,#109,.T.);\n\
         #111=EDGE_LOOP('',(#80,#81,#110,#82,#83));\n#112=FACE_OUTER_BOUND('',#111,.T.);\n\
         #113=ADVANCED_FACE('',(#112),#18,.T.);\n#114=OPEN_SHELL('',(#113));\n\
         #115=SHELL_BASED_SURFACE_MODEL('',(#114));\n\
         #116=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#17,#115),#5);\n\
         ENDSEC;\nEND-ISO-10303-21;\n",
        10.5 - a,
        10.5 - b,
    ));
    out
}

/// The sliver runs the window its pcurve states, both its ends at the
/// vertex, and the square keeps its area and a valid boundary.
#[test]
fn an_edge_closing_on_one_vertex_over_an_open_curve_runs_its_pcurves_window() {
    let window = (0.5 - HALF, 0.5 + HALF);
    let import = ogeom_io::read_step(&sheet(window), T).unwrap();
    let model = import.document.model();
    let shell = &import.shells[0];
    let edges = explore_unique(model, shell, ShapeType::Edge).unwrap();
    assert_eq!(edges.len(), 5, "{:?}", import.report.warnings);
    let shortest = edges
        .iter()
        .filter_map(|edge| {
            let data = model.node(edge)?.data().as_edge()?;
            data.representations.iter().find_map(|r| match r {
                EdgeRepr::Curve3d { range, .. } => Some(range.1 - range.0),
                _ => None,
            })
        })
        .fold(f64::INFINITY, f64::min);
    // The spline runs a millimetre over its unit of parameter; the window is
    // stated to the last digit, its difference to rounding.
    assert!(
        (shortest - 2.0 * HALF).abs() < 1e-15,
        "the sliver runs {shortest:e}: {:?}",
        import.report.warnings
    );
    for vertex in explore_unique(model, shell, ShapeType::Vertex).unwrap() {
        let data = model.node(&vertex).unwrap().data().as_vertex().unwrap();
        // Widened to the sliver's half length and a confusion distance.
        assert!(
            data.tolerance.get() <= HALF + 2.0 * T.confusion(),
            "{:e}",
            data.tolerance.get()
        );
    }
    let diagnosis = ogeom_algo::check(model, &import.faces[0].1, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let area =
        ogeom_algo::surface_properties(model, shell, Deflection::with_chord(1e-3).unwrap(), T)
            .unwrap()
            .mass;
    // The corner is known to the sliver's length, over the square's side.
    assert!((area - 100.0).abs() < 1e-5, "{area}");
}
