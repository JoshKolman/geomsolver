//! **A mistake made in a call or a use is said there, once** (#1970): what a component, a set or a
//! relation word is given is held to what its body asks, the library's and an author's own by one
//! rule, and what the body would make of it is not said besides.

use crate::common::parse;
use gcs_core::program::elaborate;

const SHEET: &str = "\
unit mm
use std
use std.sets
use std.solids (cut)
use std.place (horizontal)
use std.rounds (round, chamfer, shell)
in std.front {
  a := point
  b := point hint((9mm, 2mm))
  fix((0mm, 0mm)) a
  fix((9mm, 2mm)) b
  ring := circle(center: a)
  radius(4mm) ring
  p0 := point hint((0, 0))
  p1 := point hint((20, 0))
  p2 := point hint((20, 20))
  p3 := point hint((0, 20))
  fix((0mm, 0mm)) p0
  fix((20mm, 0mm)) p1
  fix((20mm, 20mm)) p2
  fix((0mm, 20mm)) p3
  pa := line(p0, p1)
  pb := line(p1, p2)
  pc := line(p2, p3)
  pd := line(p3, p0)
}
p := face(pa, pb, pc, pd)
body := solid(std.solids.Prism(p, from: 0mm, to: 10mm))
";

/// What is said of `SHEET` and `doc`, and the text each is said at, as it is written.
fn said(doc: &str) -> Vec<(String, String)> {
    let (p, errs) = parse(&format!("{SHEET}{doc}\n"));
    assert!(errs.is_empty(), "{doc}: {errs:?}");
    let mut says: Vec<_> = elaborate(&p).diags.iter().map(|d| (d.span.lo, (
        p.span_text(d.span).unwrap_or("").to_string(),
        format!("{} {}", d.code.as_str(), d.message)))).collect();
    says.sort();
    says.into_iter().map(|(_, s)| s).collect()
}

/// The ends of an interval were refused for being no number, whatever was wrong with them.
#[test]
fn an_interval_whose_ends_do_not_add_says_so() {
    for (range, end, x, y) in [("(1mm, 3mm + 2deg)", "3mm + 2deg", "Length", "Angle"),
                               ("(1mm + 2, 3mm)", "1mm + 2", "Length", "Scalar")] {
        let says = said(&format!("in std.front {{ a distance(in: {range}) b }}"));
        assert_eq!(says.iter().map(|(_, m)| m.clone()).collect::<Vec<_>>(),
                   [format!("E103 `{end}`: `{x}` and `{y}` cannot be added: + needs one dimension, \
                             not two")], "{range}");
    }
}
