//! A body with a shape that cannot be evaluated where the check samples it.

use super::*;
use geometry::{
    Curve2, Curve2Derivatives, GeometryError, Line, Line2, ParameterRange, Plane, Point2, Surface,
    Vector2,
};
use std::any::Any;
use std::sync::Arc;
use topology::{Corner, EdgeGeometry};

/// A p-curve that is a `Line2`, but fails at one parameter.
struct Holed {
    line: Line2,
    at: f64,
}

impl Curve2 for Holed {
    fn domain(&self) -> ParameterRange {
        self.line.domain()
    }
    fn evaluate(&self, t: f64) -> Result<Point2, GeometryError> {
        if t == self.at {
            return Err(GeometryError::Overflow);
        }
        self.line.evaluate(t)
    }
    fn derivatives(&self, t: f64, order: usize) -> Result<Curve2Derivatives, GeometryError> {
        self.line.derivatives(t, order)
    }
    fn breaks(&self) -> Vec<f64> {
        Vec::new()
    }
    fn as_any(&self) -> &dyn Any {
        self
    }
    fn restricted(
        &self,
        range: ParameterRange,
    ) -> Result<Arc<dyn Curve2 + Send + Sync>, GeometryError> {
        self.line.restricted(range)
    }
}

/// A square of side 2 with a face on each side. The p-curve of its first side,
/// whose parameter runs from 0 to 2, fails at an eighth, which is one of the
/// samples of the check and not an end.
fn pillow() -> Body {
    let side = ParameterRange::new(0.0, 4.0).unwrap();
    let plane: Arc<dyn Surface + Send + Sync> =
        Arc::new(Plane::new(world(), side, side, tolerance()).unwrap());
    let corners = [[1.0, 1.0], [3.0, 1.0], [3.0, 3.0], [1.0, 3.0]];
    let point = |[x, y]: [f64; 2]| p([x, y, 0.0]);
    let mut sides = (0..4).map(|i| {
        let (a, b) = (corners[i], corners[(i + 1) % 4]);
        let velocity = Vector2::new((b[0] - a[0]) / 2.0, (b[1] - a[1]) / 2.0);
        let domain = ParameterRange::new(0.0, 2.0).unwrap();
        let line = Line2::new(Point2::new(a[0], a[1]), velocity, domain).unwrap();
        let along: Arc<dyn Curve2 + Send + Sync> = if i == 0 {
            Arc::new(Holed { line, at: 0.125 })
        } else {
            Arc::new(line)
        };
        EdgeGeometry {
            curve: Arc::new(Line::between(point(a), point(b), tolerance()).unwrap()),
            along,
            against: Arc::new(line),
        }
    });
    let mut body = Body::new(IdSource::new());
    let lone = body
        .make_vertex_face_shell(point(corners[0]), plane)
        .unwrap();
    // It encloses nothing, which a solid may not.
    body.set_kind(topology::BodyKind::Sheet);
    let twin = |body: &Body, h| body.halfedges().get(h).unwrap().twin();
    let mut last = Corner::LoneVertex(lone);
    let mut made = Vec::new();
    for &corner in &corners[1..] {
        let edge = body
            .make_edge_vertex(last, point(corner), sides.next().unwrap())
            .unwrap();
        last = Corner::Before(twin(&body, edge));
        made.push(edge);
    }
    let closing = body
        .make_edge_face(last, Corner::Before(made[0]), sides.next().unwrap(), None)
        .unwrap();
    let back = twin(&body, closing);
    let back = body.halfedges().get(back).unwrap().parent_loop().unwrap();
    let back = body.loops().get(back).unwrap().face();
    body.set_face_sense(back, false).unwrap();
    body
}

#[test]
fn a_shape_that_cannot_be_evaluated_is_refused_with_its_misfit() {
    let body = pillow();
    assert_eq!(body.validate(tolerance()), Ok(()));
    assert_eq!(misfit(body), MisfitKind::NotEvaluable);
}
