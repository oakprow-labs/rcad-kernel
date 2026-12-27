//! A point of a face that is well inside it.

use crate::LocateError;
use geometry::Point3;
use numeric::Tolerance;
use topology::{Body, Face, Handle};

pub(super) struct Outline;

impl Outline {
    pub(super) fn of(
        _body: &Body,
        _face: Handle<Face>,
        _tolerance: Tolerance,
    ) -> Result<Self, LocateError> {
        Ok(Self)
    }

    pub(super) fn find(&self, _from: Option<Point3>) -> Result<Option<Point3>, LocateError> {
        Ok(None)
    }
}
