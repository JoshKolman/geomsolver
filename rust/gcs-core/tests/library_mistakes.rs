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

fn told(doc: &str, says: &[(&str, &str)]) {
    let want: Vec<_> = says.iter().map(|(at, m)| (at.to_string(), m.to_string())).collect();
    assert_eq!(said(doc), want, "{doc}");
}

/// A second mistake beside the first is said as well.
#[test]
fn two_mistakes_are_two() {
    let none = "E101 no such entity: `nob`";
    let way = "E040 `along` is a direction — `u`, `v` or `n`, an axis or a line — not `nowhere`";
    told("in std.front { a distance(3deg) nob }",
         &[("3deg", "E103 `3deg`: `d` is Length, and this is Angle"), ("nob", none)]);
    told("in std.front { a distance(3mm, along: nowhere) nob }",
         &[("nowhere", way), ("nob", none)]);
}

/// A relation with nothing to relate was refused besides for not knowing what its operands are.
#[test]
fn a_relation_of_what_is_nothing_is_said_of_that() {
    for stated in ["a distance(3mm) nob", "a distance(3mm, along: u) nob", "a coincident nob",
                   "pa parallel nob", "a distance(<= 3mm) nob", "radius(3mm) nob"] {
        told(&format!("in std.front {{ {stated} }}"), &[("nob", "E101 no such entity: `nob`")]);
    }
}

/// A curve over a body a relation was left out of would be told what is left free in it, which
/// follows from that: of an instance, or along a parameter of the whole drawing.
#[test]
fn nothing_is_traced_of_what_a_relation_was_left_out_of() {
    let body = "component Arm(a: point, t: Length) {\n  c := point hint((5mm, 1mm))\n  a \
                distance(t, along: u) c\n  c distance(1mm) nob\n}\n";
    let none = ("nob", "E101 no such entity: `nob`");
    told(&format!("{body}in std.front {{ k := Arm(a, t: 2mm) }}\nw := trace(k.c over t in (1mm, \
                   4mm))"), &[none]);
    told(&format!("param s: Length over (1mm, 4mm)\n{body}in std.front {{ k := Arm(a, t: s) }}\n\
                   w := trace(k.c over s)"), &[none]);
}

/// A solid of what is nothing says so once, in the list as in what is printed of it.
#[test]
fn a_solid_of_what_is_nothing_is_said_once() {
    told("bb := solid(std.solids.Prism(nosuch, from: 0mm, to: 5mm))",
         &[("nosuch", "E101 no such entity: `nosuch`")]);
    told("bb := solid(std.solids.Revolution(p, about: nosuch))",
         &[("nosuch", "E101 no such entity: `nosuch`")]);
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

/// A direction that is none was told, in a traced body, that it was one in space.
#[test]
fn a_traced_direction_that_is_none_is_told_so() {
    let body = "component Arm(a: point, t: Length) {\n  c := point hint((5mm, 1mm))\n  a \
                distance(t, along: v) c\n  a distance(1mm, along: nob) c\n}\n";
    let why = "E040 `along` is a direction — `u`, `v` or `n`, an axis or a line — not `nob`";
    told(&format!("{body}k := trace(Arm(a).c over t in (1mm, 4mm))"), &[("nob", why)]);
    told(&format!("{body}in std.front {{ k := Arm(a, t: 2mm) }}"), &[("nob", why)]);
}
