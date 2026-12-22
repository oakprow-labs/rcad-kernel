use crate::StableId;
use std::fmt;

/// Error returned by fallible operations in the `topology` crate.
///
/// Non-exhaustive so that new failure modes are not a breaking change.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum TopologyError {
    /// A handle's entity has been removed, or was never in this arena.
    StaleHandle,
    /// An arena has no slot left to give out.
    ArenaFull,
    /// An ID's entity has been removed, or was never in this store.
    UnknownId,
    /// An ID source has given out every ID.
    IdsExhausted,
    /// The operation needs a loop that is a lone vertex, and this one has
    /// edges.
    LoopHasEdges,
    /// The operation would remove a vertex that other edges still use, or
    /// needs a vertex where exactly two edges meet and more than two edge
    /// ends are there.
    VertexHasOtherEdges,
    /// The operation needs a vertex where two edges meet, and only one edge
    /// ends at this one.
    VertexHasOneEdge,
    /// The operation would remove a shell that has more than one face.
    ShellHasOtherFaces,
    /// The operation would remove a face that has holes.
    FaceHasOtherLoops,
    /// The operation needs the outer loop of a face, and this loop is a hole.
    NotOuterLoop,
    /// The operation needs an edge with two different vertices, and both ends
    /// of this one are the same vertex.
    ClosedEdge,
    /// The operation needs two corners of one loop.
    CornersInDifferentLoops,
    /// The operation needs a hole in the same face as the other corner, and
    /// not that corner's own loop.
    NotAnotherHole,
    /// The operation needs an edge between two loops, and both sides of this
    /// one are in the same loop.
    EdgeInsideLoop,
    /// The operation needs an edge with one loop on both sides, and the sides
    /// of this one are in different loops.
    EdgeBetweenLoops,
    /// The operation needs a halfedge on a face, and this one is free: it has
    /// no loop and no p-curve.
    FreeHalfEdge,
    /// The operation needs a loop with edges, and this one is a lone vertex.
    LoopHasNoEdges,
    /// The operation would remove the only face of a shell.
    OnlyFaceOfShell,
    /// The operation would leave an edge with no face on either side.
    EdgeWouldBeWire,
    /// The operation would leave two free halfedges starting at one vertex.
    PinchedBoundary,
    /// The operation needs a free halfedge, and this one is on a face.
    NotFreeHalfEdge,
    /// The number of p-curves is not the number of halfedges that would move
    /// to another face.
    WrongPcurveCount,
    /// The operation needs two different faces, and these are the same face.
    SameFace,
    /// The operation needs two faces of one shell, and these are in different
    /// shells.
    DifferentShells,
    /// The operation needs a hole, and this loop is the outer loop of its
    /// face.
    NotInnerLoop,
    /// The operation would leave a shell in more than one part.
    ShellWouldSplit,
    /// A position has a NaN or infinite coordinate.
    NonFinitePosition,
    /// Saving needs a record of every curve and surface, and this one has
    /// none.
    NoGeometryRecord,
    /// A tolerance is not positive and finite.
    InvalidTolerance,
    /// A move would put a coordinate at or past the dynamic range from the
    /// origin, or a shape is too large to move.
    TooFarFromOrigin,
    /// The operation needs two different halfedges, and these are the same
    /// halfedge.
    SameHalfEdge,
    /// The vertices named would pair two halfedges running the same way: a
    /// vertex at one end of the other halfedge is named at the opposite end.
    /// Raised from the vertices the caller names, not from the halfedges
    /// alone, so a same-way pair named with the first halfedge's own vertices
    /// is not detected. Where the two halfedges share a vertex, that vertex
    /// counts as the second halfedge's at its end, so naming it at the other
    /// end is this error and not [`Self::VertexNotAtEnd`].
    HalfEdgesRunSameWay,
    /// A vertex named to survive is not one of the vertices at its end of the
    /// sewn edge, or the ends are one vertex and the two named differ.
    VertexNotAtEnd,
    /// The operation would attach at, remove or move to another surface a
    /// corner that has a [`CollapsedSideMarker`](crate::CollapsedSideMarker).
    /// Take it off first with
    /// [`Body::remove_collapsed_side`](crate::Body::remove_collapsed_side).
    CornerHasMarker,
    /// Both bodies hold an entity with this ID, and they take their IDs from
    /// one source. The smallest such ID is named.
    #[non_exhaustive]
    SharedId { id: StableId },
    /// The bodies take their IDs from unrelated sources, and this ID, the
    /// smallest offender, is not above every ID the target's source has given
    /// out. It may name a live entity or a retired one.
    #[non_exhaustive]
    IdNotFresh { id: StableId },
}

impl fmt::Display for TopologyError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::StaleHandle => write!(f, "handle does not refer to a live entity"),
            Self::ArenaFull => write!(f, "arena has no free slots left"),
            Self::UnknownId => write!(f, "ID does not refer to a live entity"),
            Self::IdsExhausted => write!(f, "no stable IDs left"),
            Self::LoopHasEdges => write!(f, "loop has edges, expected a lone vertex"),
            Self::VertexHasOtherEdges => write!(f, "vertex is used by other edges"),
            Self::VertexHasOneEdge => write!(f, "vertex is the end of only one edge"),
            Self::ShellHasOtherFaces => write!(f, "shell has other faces"),
            Self::FaceHasOtherLoops => write!(f, "face has holes"),
            Self::NotOuterLoop => write!(f, "loop is a hole, not the outer loop of its face"),
            Self::ClosedEdge => write!(f, "both ends of the edge are the same vertex"),
            Self::CornersInDifferentLoops => write!(f, "corners are in different loops"),
            Self::NotAnotherHole => write!(f, "corner is not in another hole of the face"),
            Self::EdgeInsideLoop => write!(f, "both sides of the edge are in one loop"),
            Self::EdgeBetweenLoops => write!(f, "sides of the edge are in different loops"),
            Self::FreeHalfEdge => write!(f, "halfedge is free, not on a face"),
            Self::LoopHasNoEdges => write!(f, "loop is a lone vertex, expected edges"),
            Self::OnlyFaceOfShell => write!(f, "face is the only one in its shell"),
            Self::EdgeWouldBeWire => write!(f, "an edge would be left with no face"),
            Self::PinchedBoundary => write!(f, "two free halfedges would start at one vertex"),
            Self::NotFreeHalfEdge => write!(f, "halfedge is on a face, expected a free one"),
            Self::WrongPcurveCount => write!(f, "expected one p-curve per moved halfedge"),
            Self::SameFace => write!(f, "the two faces are the same face"),
            Self::DifferentShells => write!(f, "faces are in different shells"),
            Self::NotInnerLoop => {
                write!(
                    f,
                    "loop is the outer loop of its face, expected an inner loop"
                )
            }
            Self::ShellWouldSplit => write!(f, "the shell would fall apart"),
            Self::NonFinitePosition => write!(f, "position has a NaN or infinite coordinate"),
            Self::NoGeometryRecord => write!(f, "geometry has no record to save"),
            Self::InvalidTolerance => write!(f, "tolerance must be positive and finite"),
            Self::TooFarFromOrigin => write!(f, "the move would go past the dynamic range"),
            Self::SameHalfEdge => write!(f, "the two halfedges are the same halfedge"),
            Self::HalfEdgesRunSameWay => {
                write!(
                    f,
                    "the vertices named pair the halfedges running the same way"
                )
            }
            Self::VertexNotAtEnd => write!(f, "a vertex named is not at its end of the sewn edge"),
            Self::CornerHasMarker => write!(f, "a corner has a collapsed-side marker"),
            Self::SharedId { id } => write!(f, "both bodies have an entity with ID {}", id.get()),
            Self::IdNotFresh { id } => {
                write!(
                    f,
                    "ID {} is not above every ID the target has given out",
                    id.get()
                )
            }
        }
    }
}

impl std::error::Error for TopologyError {}
