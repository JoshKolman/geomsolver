//! **A spline through corners that runs against the line its end is held along** (§6.1 [0.111]): the
//! report says which end, and nothing of one that runs with it.
use gcs_core::report::against_texts;

use crate::common::text::solved;

fn said(src: &str) -> Vec<String> {
    let e = solved(src);
    against_texts(&e.sketch, &e.map)
}

/// A cable over four corners in space, its last at `x`, the socket behind it still at 80.
fn cable(x: u32, ends: &str) -> String {
    format!("unit mm\nuse std\np0 := fix((0, 0, 0)) point\np1 := fix((30, 15, 10)) point\np2 := \
             fix((60, 0, 25)) point\np3 := fix(({x}, -20, 50)) point\nq0 := fix((0, -10, 0)) \
             point\nq3 := fix((80, -20, 60)) point\nroute := line(p0, p1) -> line(p1, p2) -> \
             line(p2, p3)\nplug := line(q0, p0)\nback := line(p0, q0)\nsocket := line(p3, \
             q3)\ncable := spline(through: route, {ends})\n")
}

const WHY: &str = "the least bending through these corners runs the other way there";

#[test]
fn an_end_against_its_line_is_said() {
    assert_eq!(said(&cable(100, "end: socket")),
               [format!("cable: arrives at p3 against socket (p3 to q3): {WHY}")]);
    assert_eq!(said(&cable(80, "start: back")),
               [format!("cable: leaves p0 against back (p0 to q0): {WHY}")]);
    assert_eq!(said(&cable(100, "start: back, end: socket")).len(), 2);
}

/// The same with an axis, which has no ends to name, and in a plane.
#[test]
fn an_axis_and_a_drawn_line_are_read_alike() {
    let down = "unit mm\nuse std\nin std.front {\n  a := fix((0, 0)) point\n  b := fix((5, 30)) point\n\
                \x20 c := fix((0, 60)) point\n  rims := line(a, b) -> line(b, c)\n  fall := line(c, a)\n\
                \x20 rail := spline(through: rims, start: fall, end: fall)\n}\n";
    assert_eq!(said(down), [format!("rail: leaves a against fall (c to a): {WHY}"),
                            format!("rail: arrives at c against fall (c to a): {WHY}")]);
    assert!(said(&down.replace("fall := line(c, a)", "fall := line(a, c)")).is_empty());
    let s = said(&cable(100, "end: std.x").replace("(100, -20, 50)", "(20, -20, 50)"));
    assert_eq!(s, [format!("cable: arrives at p3 against std.x: {WHY}")]);
}

/// The library's two, which run the right way, and an end with no line, say nothing.
#[test]
fn a_curve_that_runs_with_its_lines_says_nothing() {
    assert!(said(&cable(80, "start: plug, end: socket")).is_empty());
    assert!(said(&cable(100, "start: plug")).is_empty());
    for src in [include_str!("../../examples/paths/cable.sv"),
                include_str!("../../examples/lofts/bottle.sv")] {
        assert!(said(src).is_empty());
    }
}

/// Each copy of a component by its own name.
#[test]
fn a_copy_is_said_by_its_own_name() {
    let src = cable(100, "end: socket").replace("cable := spline(through: route, end: socket)",
        "component Lead(a: point, b: point, c: point, to: line) {\n  way := line(a, b) -> line(b, \
         c)\n  run := spline(through: way, end: to)\n}\none := Lead(p1, p2, p3, socket)");
    let s = said(&src);
    assert!(s.len() == 1 && s[0].starts_with("one.run: arrives at p3 against socket (p3 to q3): "),
            "{s:?}");
}
