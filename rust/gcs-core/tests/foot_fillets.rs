//! **A rib's foot filled across shapes that go on into each other** (#1874): the pieces of the
//! fill end where the crease says, so none leaves a face between it and the next that the export's
//! file cannot tell from none.

use crate::common::rounds::built;

/// A nose into a drum, their crease rounded, and a rib standing on all three: on the drum, on the
/// nose and on the fillet between them, whose face is fitted.
const RIB_ON_A_FILLET: &str = "unit mm
use std
use std.solids (union)
use std.rounds (round)

in std.front {
  sec := step(v: 30mm) (n0 := line) -> step(u: 120mm) (side := line) ->
    step(v: 0mm) (n1 := line) -> step(u: 0mm) (ax := line) -> close
  web := step(u: 40mm, v: 10mm) (r4 := line) -> step(v: 55mm) (r0 := line) ->
    step(u: 110mm, v: 10mm) (top := line) -> close
}
in std.top {
  half := step(u: 60mm, v: -50mm) (d0 := line) -> step(v: 50mm) (barrel := line) ->
    step(u: 0mm) (d1 := line) -> step(v: -50mm) (ay := line) -> close
}
drum := solid(std.solids.Revolution(face(half), about: std.y))
nose := solid(std.solids.Revolution(face(sec), about: std.x))
rib := solid(std.solids.Prism(face(web), from: -4mm, to: 4mm))
body := solid(drum)
nose union body
body.nose round(r: 6mm) body.drum
part := solid(body)
rib union part
part.rib round(r: 3mm) part.body
";

/// **A ball rolled along a fitted fillet's face ends in the plane the ring beside it ends in**
/// (`BodyFaces::run_cuts`): the crease goes on from the first fillet's face onto the drum along an
/// exact circle, whose ring ends square to it, and the run on the fitted face is cut square to that
/// circle too. Cut square to its own fitted edge, 1.35e-6 of a radian off, it left a strip of the
/// rib's side 4.036 nm wide between the two ends. The solid is sound, its STEP and STL written
/// (`built` refuses any sliver), and of the volume it had to 1e-4 mm³.
#[test]
fn a_foot_fillet_goes_on_from_a_fillets_face_onto_the_drum_in_one_plane() {
    let volume = built(RIB_ON_A_FILLET, "part");
    assert!((volume - 1310275.3803).abs() < 1e-4, "{volume}");
}
