//! One namespace for a number's names, and **an unknown is declared** (issue #77).
//!
//! A number is named one way, `w := 60` — or, as one of the document's inputs, `param w := 60` —
//! and a dimension's number only reads names.  An unknown the solve answers for is declared too:
//! an input nothing binds (`param w: Length`) or a component's formal no call binds.  A name
//! nothing declares is E101 wherever it is read — in a dimension, a fold or a pin — and never an
//! unknown of its own making, which turned a misspelling into a degree of freedom.

use std::collections::BTreeMap;

use gcs_core::modules::link;
use gcs_core::program::{elaborate, Elaborated};
use gcs_core::solve::{solve, SolveOpts};
use crate::common::{lenient::read, parse};

const BASE: &str = "\
use std
use std.place (horizontal, vertical)
in std.front {
a := point
b := point hint((60, 0))
c := point hint((60, 40))
fix((0, 0)) a
a horizontal b
b vertical c
}
";

fn solved(e: Elaborated) -> gcs_core::model::Sketch {
    let mut sk = e.sketch;
    assert!(solve(&mut sk, SolveOpts::default()).success);
    sk
}

fn dist(sk: &gcs_core::model::Sketch, i: usize, j: usize) -> f64 {
    let (px, py) = sk.point_xy(i);
    let (qx, qy) = sk.point_xy(j);
    ((px - qx).powi(2) + (py - qy).powi(2)).sqrt()
}

/// An input is read like any other number: by dimensions, and by the values defined over it.
#[test]
fn an_input_is_read_like_any_number() {
    let src = format!("{BASE}param w := 60\na distance(w) b\nh := w / 2\nb distance(h) c\n");
    let (e, d) = read(&src);
    assert!(d.is_empty(), "{d:?}");
    let sk = solved(e);
    assert!((dist(&sk, 1, 2) - 30.0).abs() < 1e-9);
}

/// A name defined as a value and as an input is declared twice, and that is the one thing said.
#[test]
fn a_name_defined_both_ways_is_declared_twice() {
    let (_, d) = read(&format!("w := 60\n{BASE}param w := 60\na distance(w) b\n"));
    assert_eq!(d.len(), 1, "{d:?}");
    assert!(d[0].starts_with("E001") && d[0].contains("`w` is declared twice"), "{d:?}");
}

/// A bare name a component never declares is E101: a component's unknowns are its formals, and a
/// formal no call binds is the instance's own — `t1.w`, `t2.w` — so two instances have two.
#[test]
fn a_name_a_component_never_declares_is_refused() {
    let doc = format!(
        "component T(p: point, q: point) {{ p distance(w) q }}\n{BASE}d := point hint((0, 40))\n\
         t1 := T(a, b)\nt2 := T(b, c)\nt3 := T(c, d)\n"
    );
    let (e, d) = read(&doc);
    assert!(d.iter().any(|m| m.starts_with("E101") && m.contains("`w` is not defined")), "{d:?}");
    assert!(e.sketch.free_vars.is_empty(), "{:?}", e.sketch.free_vars);
    // the same drawing with `w` a formal left unbound has one unknown per instance, and says
    // nothing: a declared formal is no misspelling
    let formal = doc.replace("q: point)", "q: point, w: Length)");
    let (e2, d2) = read(&formal);
    assert!(d2.is_empty(), "{d2:?}");
    let names: Vec<String> = e2.sketch.free_vars.keys().cloned().collect();
    assert_eq!(names, ["t1.w", "t2.w", "t3.w"]);
}

/// An input nothing binds is one unknown, however many dimensions read it, and is no warning.
#[test]
fn an_unbound_input_is_one_unknown() {
    let (e, d) = read(&format!(
        "{BASE}param w: Length\na distance(w) b\nb distance(w) c\na distance(2 * w) c\n"
    ));
    assert!(d.is_empty(), "{d:?}");
    assert_eq!(e.sketch.free_vars.keys().collect::<Vec<_>>(), vec!["w"]);
    // undeclared, the same three dimensions are three refusals and no unknown
    let (e, d) = read(&format!("{BASE}a distance(w) b\nb distance(w) c\na distance(2 * w) c\n"));
    assert_eq!(d.iter().filter(|m| m.starts_with("E101")).count(), 3, "{d:?}");
    assert!(e.sketch.free_vars.is_empty());
}

/// The document's numbers reach a component through an explicit numeric argument.
#[test]
fn a_component_receives_an_input_as_an_argument() {
    let doc = format!(
        "component T(p: point, w: Length) {{ q := point hint((60, 30))\n  p level(u) q\n  \
         p distance(w / 2, along: v) q }}\n\
         {BASE}param w := 60\na distance(w) b\nt := T(b, w: w) in std.front\n"
    );
    let (e, d) = read(&doc);
    assert!(d.is_empty(), "{d:?}");
    let q = e.map.ent_named("t.q").unwrap().i();
    let sk = solved(e);
    assert!((dist(&sk, 1, q) - 30.0).abs() < 1e-9);
}

/// A module's component cannot reach into the document that draws it: `w` there is the
/// instance's own unknown, whatever the caller calls its dimensions.
#[test]
fn a_modules_component_does_not_read_the_callers_names() {
    let mut shelf: BTreeMap<&str, &str> = BTreeMap::new();
    shelf.insert("lib.t", "component T(p: point, q: point, w: Length) { p distance(w) q }\n");
    let src = format!("use lib.t\n{BASE}param w := 60\na distance(w) b\nt := lib.t.T(b, c)\n");
    let (mut prog, errs) = parse(&src);
    assert!(errs.is_empty(), "{errs:?}");
    let linked = link(&mut prog, &mut |name| shelf.get(name).map(|t| t.to_string()).or_else(|| gcs_core::library::resolve(name)));
    assert!(linked.is_empty(), "{linked:?}");
    let e = elaborate(&prog);
    // a formal left unbound is declared, so nothing is said of it
    assert!(e.diags.is_empty(), "{:?}", e.diags);
    assert!(e.sketch.free_vars.contains_key("t.w"), "{:?}", e.sketch.free_vars);
}

/// An instance's unknown — a formal its call left unbound, `u.t.w` — is read by dotted path from
/// the body around it and from the sheet, like anything else an instance makes; a dotted name
/// nothing made is E101, as a bare one is.
#[test]
fn an_instances_unknown_is_read_by_its_dotted_path() {
    let doc = format!(
        "component T(p: point, q: point, w: Length) {{ p distance(w) q }}\n\
         component U(p: point, q: point) {{ t := T(p, q)\n  r := point hint((60, 30))\n  \
         q level(u) r\n  q distance(t.w / 2, along: v) r }}\n\
         {BASE}in std.front {{\nd := point hint((0, 40))\n}}\nu := U(a, b) in std.front\n\
         c distance(u.t.w) d\na distance(60) b\n"
    );
    let (e, d) = read(&doc);
    assert!(d.is_empty(), "{d:?}");
    let r = e.map.ent_named("u.r").unwrap().i();
    let sk = solved(e);
    assert!((dist(&sk, 0, 1) - 60.0).abs() < 1e-9);
    assert!((dist(&sk, 1, r) - 30.0).abs() < 1e-9);
    assert!((dist(&sk, 2, 3) - 60.0).abs() < 1e-9);
    let (e, d) = read(&doc.replace("c distance(u.t.w) d", "c distance(u.t.ww) d"));
    assert!(d.iter().any(|m| m.starts_with("E101") && m.contains("`u.t.ww`")), "{d:?}");
    assert!(!e.sketch.free_vars.contains_key("u.t.ww"));
}

/// A name declared inside a `cycle` is each copy's own — `#N.k.w` — so a value defined in a
/// block is defined once per copy rather than N times over, and the document's unknown read in
/// the block is one, shared by every copy.
#[test]
fn a_block_copy_declares_its_own_names_and_shares_the_documents_unknowns() {
    let (e, d) = read(
        "\
use std
in std.front {
o := point
fix((0, 0)) o
}
param s: Length
in std.front {
cycle 2 { z := point hint((5, 5))
  y := point hint((9, 2))
x := point hint((3, 8))
  w := 60
o distance(w) z
  o distance(w / 2) y
  o distance(s) x }
}
",
    );
    assert!(d.is_empty(), "{d:?}");
    // one shared unknown `s`, and no complaint about `w`
    assert_eq!(e.sketch.free_vars.keys().collect::<Vec<_>>(), vec!["s"]);
    let sk = solved(e);
    for k in 0..2 {
        assert!((dist(&sk, 0, 1 + 3 * k) - 60.0).abs() < 1e-9);
        assert!((dist(&sk, 0, 2 + 3 * k) - 30.0).abs() < 1e-9);
    }
    assert!((dist(&sk, 0, 3) - dist(&sk, 0, 6)).abs() < 1e-9);
}

/// An instance inside a block leaving a formal unbound is `#N.k.t.w`, which the expression
/// graph now reads — it used to stop at the `#`.
#[test]
fn an_unbound_formal_inside_a_block_is_a_name_the_graph_reads() {
    let (e, d) = read(
        "\
use std
component T(p: point, q: point, w: Length) { p distance(w) q }
in std.front {
o := point
fix((0, 0)) o
cycle 3 { a := point hint((10, 0))
  t := T(o, a) }
}
",
    );
    assert!(d.is_empty(), "{d:?}");
    assert_eq!(e.sketch.free_vars.len(), 3, "{:?}", e.sketch.free_vars);
    assert!(e.sketch.free_vars.keys().all(|k| k.starts_with('#') && k.ends_with(".t.w")));
}

/// A value may read an unknown, and is then that unknown scaled (`q := s * 2`), read by
/// dimensions as the unknown is; a value reading a name nothing declares is refused.
#[test]
fn a_value_over_an_unknown_is_the_unknown_scaled() {
    let src = format!("{BASE}param s: Length\nq := s * 2\na distance(q) b\nb distance(s) c\n");
    let (e, d) = read(&src);
    assert!(d.is_empty(), "{d:?}");
    let sk = solved(e);
    assert!((dist(&sk, 0, 1) - 2.0 * dist(&sk, 1, 2)).abs() < 1e-9);
    let (_, d) = read(&format!("{BASE}q := s * 2\na distance(q) b\n"));
    assert!(!d.is_empty(), "{d:?}");
}

/// **A name declared over a built-in is said** (issue #48, item 2).  `tau := 35deg` read
/// 35° where the flattener substituted the text and a full turn where `expr::eval` worked a
/// number out, so one name had two values and the lever it turned stood at 360° with nothing
/// said.  W112 at every declaration of a number's name: a `param`, a formal, a block's index or
/// item.
#[test]
fn a_name_that_shadows_a_built_in_is_said() {
    let w112 = |src: &str| -> Vec<String> {
        read(src).1.into_iter().filter(|m| m.starts_with("W112")).collect()
    };
    let d = w112(&format!("tau := 35deg\n{BASE}"));
    assert_eq!(d.len(), 1, "{d:?}");
    assert!(d[0].contains("`tau`") && d[0].contains("a `param`"), "{d:?}");
    // a formal, in a component nothing instantiates: the name is wrong wherever it is written
    let d = w112("component Lever(o: point, tau: Angle) { q := point hint(x: o.x + cos(tau)) }\n");
    assert_eq!(d.len(), 1, "{d:?}");
    assert!(d[0].contains("a formal"), "{d:?}");
    // a block's index
    let d = w112(&format!("{BASE}cycle 3 as pi {{ p := point hint((10 * pi, 0)) }}\n"));
    assert_eq!(d.len(), 1, "{d:?}");
    assert!(d[0].contains("a block's index"), "{d:?}");
    // and a list's item (§12.10)
    let d = w112(&format!("{BASE}repeat tau in [1mm, 2mm] {{ p := point }}\n"));
    assert_eq!(d.len(), 1, "{d:?}");
    assert!(d[0].contains("a block's item"), "{d:?}");
    // a function's name is built in as much as a constant's
    let d = w112(&format!("min := 3\n{BASE}"));
    assert!(d[0].contains("a built-in function"), "{d:?}");
    // an input is a declaration like any other
    let d = w112(&format!("param tau := 35deg\n{BASE}"));
    assert_eq!(d.len(), 1, "{d:?}");
    // and every other name is a name: said once, at the declaration, and about nothing else
    assert!(w112(&format!("taut := 35deg\npit := 2\n{BASE}")).is_empty());
}

/// **A dimension reads no geometry outside a trace** (§6.5).  `distance(c.r)` names the circle's
/// radius, which the expression graph cannot read: it used to mint `c.r` a free variable of its
/// own, warned and solved, so a drawn instance and the trace of the same component disagreed
/// about what the body says.  Refused where the text is settled, on the sheet and in a drawn
/// body alike; a traced body still reads it (`gear_trace.sv`'s `c.r * u`).
#[test]
fn a_dimension_reading_geometry_is_refused_outside_a_trace() {
    let sheet = format!("{BASE}k := circle(center: a) hint(r: 10)\nradius(10) k\na distance(k.r) b\n");
    let (_, d) = read(&sheet);
    assert!(d.iter().any(|m| m.starts_with("E103") && m.contains("`k.r` is a number of the geometry")), "{d:?}");
    let drawn = format!(
        "component L(k: circle, p: point, q: point) {{ p distance(k.r) q }}\n\
         {BASE}k := circle(center: a) hint(r: 10)\nradius(10) k\nl := L(k, a, b)\n"
    );
    let (_, d) = read(&drawn);
    assert!(d.iter().any(|m| m.starts_with("E103") && m.contains("`k.r` is a number of the geometry")), "{d:?}");

    let traced = format!(
        "component L(k: circle, u: Length) {{ p := point hint((1, 1))\n  \
         horizontal line(k.center, p)\n  k.center distance(k.r + u) p }}\n\
         {BASE}k := circle(center: a) hint(r: 10)\nradius(10) k\ne := trace(L(k).p over u in (0, 5))\n"
    );
    let (_, d) = read(&traced);
    assert!(d.is_empty(), "{d:?}");
}

/// **An input stands at the top of a document and says what it is** (§6.3, issue #77).  One with
/// no value is an unknown, so it names its type — a length, an angle or a plain number, never a
/// count — and a seed is for an unknown alone.  A component's inputs are its formals, a block's
/// copies share the document's, and a module's numbers are read by documents that do not draw
/// it, so an unknown there has no drawing to belong to.  A preview is the top of its document.
#[test]
fn an_input_stands_at_the_top_and_says_what_it_is() {
    let said = |src: &str, code: &str, what: &str| {
        let (_, d) = read(src);
        assert!(d.iter().any(|m| m.starts_with(code) && m.contains(what)), "{code} {what}: {d:?}");
    };
    said(&format!("{BASE}param w\na distance(w) b\n"), "E040", "say what it is");
    said(&format!("{BASE}param n: Int\n"), "E040", "is an unknown, so a `Length`");
    said(&format!("{BASE}param w := 60 hint(50)\n"), "E040", "a seed is for an unknown");
    said(&format!("{BASE}param w: Length hint(30deg)\na distance(w) b\n"), "E103", "30deg");
    said(&format!("{BASE}param w: Length := 30deg\na distance(w) b\n"), "E103", "Length");
    let comp = "component T(p: point) { param w := 3 }\n";
    said(comp, "syntax", "a component's inputs are its formals");
    said(&format!("{BASE}cycle 2 {{ param w := 3 }}\n"), "syntax", "it stands at the top level");
    said(&format!("{BASE}param w: point\n"), "syntax", "a `param` is a number");
    // a preview's statements are its document's top level
    let (_, d) = read(&format!("{BASE}preview {{\n  param w := 60\n  a distance(w) b\n}}\n"));
    assert!(d.is_empty(), "{d:?}");
    // and a module's number has a value, or no drawing to belong to
    let mut shelf: BTreeMap<&str, &str> = BTreeMap::new();
    shelf.insert("lib.u", "param k: Length\nparam j := 4\n");
    let (mut prog, errs) = parse(&format!("use lib.u\n{BASE}a distance(lib.u.j) b\n"));
    assert!(errs.is_empty(), "{errs:?}");
    assert!(link(&mut prog, &mut |name| shelf.get(name).map(|t| t.to_string()).or_else(|| gcs_core::library::resolve(name))).is_empty());
    let e = elaborate(&prog);
    let d: Vec<String> =
        e.diags.iter().map(|d| format!("{}: {}", d.code.as_str(), d.message)).collect();
    let refused = d.iter().any(|m| m.starts_with("E040") && m.contains("belongs to the document"));
    assert!(refused, "{d:?}");
}

/// **A solve writes an unknown's seed back where it is declared**, as it writes a point's: the
/// literal inside `param w: Length hint(…)` becomes the number the solve came to, in the unit it
/// was written in, and nothing else in the text moves.
#[test]
fn a_solve_writes_an_unknowns_seed_back_to_its_declaration() {
    let src = format!("{BASE}param w: Length hint(10)\na distance(w) b\nb distance(w / 2) c\n\
                       fix((80, 0)) b\n");
    let (e, d) = read(&src);
    assert!(d.is_empty(), "{d:?}");
    let mut sk = e.sketch.clone();
    assert!(solve(&mut sk, SolveOpts::default()).success);
    let ed = gcs_core::edit::commit_seeds(&e, &sk, &e.program);
    assert!(ed.text.contains("param w: Length hint(80)"), "{}", ed.text);
    assert!(ed.text.contains("a distance(w) b\nb distance(w / 2) c"), "{}", ed.text);
    // an unknown with no seed written gets one, where the clause would go
    let (e, _) = read(&src.replace(" hint(10)", ""));
    let mut sk = e.sketch.clone();
    assert!(solve(&mut sk, SolveOpts::default()).success);
    let ed = gcs_core::edit::commit_seeds(&e, &sk, &e.program);
    assert!(ed.text.contains("param w: Length hint(80)\n"), "{}", ed.text);
}

/// **An unknown starts at its seed**, wherever it is read: a dimension's unknown at the number in
/// its `hint(…)` rather than where a walk from the pose would put it, and one turning a plane's
/// axis likewise.  An angle misspelling its unknown is E101 and nothing more — the plane stands,
/// so what is drawn in it is not refused after it.
#[test]
fn an_unknown_starts_at_its_seed_and_a_misspelt_one_is_said_once() {
    let (e, d) = read(&format!("{BASE}param w: Length hint(25)\na distance(w) b\n"));
    assert!(d.is_empty(), "{d:?}");
    assert_eq!(e.sketch.params[e.sketch.free_vars["w"] as usize].value, 25.0);
    let views = "use std\nparam beta: Angle hint(20deg)\n";
    let side = "tilt := axis hint(dir: (0, 0.9396926207859084, 0.3420201433256687))\n\
                std.x perpendicular tilt\nstd.y angle(beta) tilt\n\
                side := plane(u: std.x, v: tilt)\nfix(origin == (0, 0, 0)) side\n\
                p := point hint((5, 5)) in side\n";
    let (e, d) = read(&format!("{views}{side}"));
    assert!(d.is_empty(), "{d:?}");
    assert!((e.sketch.params[e.sketch.free_vars["beta"] as usize].value - 20.0).abs() < 1e-12);
    let (_, d) = read(&format!("{views}{}", side.replace("angle(beta)", "angle(betta)")));
    assert_eq!(d.len(), 1, "{d:?}");
    assert!(d[0].starts_with("E101") && d[0].contains("`betta`"), "{d:?}");
}

/// **A lifted program declares an instance's unknown under a name it can write**: `c.w`, a call's
/// formal left unbound and read by a dimension, is declared `c_w_2` beside the document's own
/// `c_w`, and every dimension reading it says so — so the program reads back to the drawing.
#[test]
fn a_lifted_program_names_an_instances_unknown_it_can_declare() {
    let e = crate::common::read(
        "unit mm\nuse std\ncomponent Gap(w: Length) {\n}\nparam c_w: Length hint(5mm)\n\
         in std.front {\n  a := point\n  fix((0, 0)) a\n  b := point hint((10, 0))\n\
         q := point hint((0, 10))\n}\nc := Gap(w: hint(12mm))\n\
         a distance(c.w) b\na distance(c_w) q\nb distance(20) q\n",
    );
    let mut sk = e.sketch.clone();
    assert!(solve(&mut sk, SolveOpts::default()).success);
    let lifted = gcs_core::program::to_program(&sk).text().to_string();
    for want in ["param c_w: Length hint(", "param c_w_2: Length hint(", "distance(c_w_2)"] {
        assert!(lifted.contains(want), "{want}\n{lifted}");
    }
    let mut back = crate::common::read(&lifted).sketch;
    assert!(solve(&mut back, SolveOpts::default()).success);
    for i in 0..sk.points.len() {
        let (x, y) = (sk.world_point(i), back.world_point(i));
        assert!((0..3).all(|t| (x[t] - y[t]).abs() < 1e-9), "p{i}: {x:?} {y:?}\n{lifted}");
    }
}

/// **A name a value reads that nothing answers is E101, naming it** (#824): read as a plain
/// number of no dimension, `6mm + shieldd_top` used to be said as a length added to a scalar,
/// which is not the mistake.  The names in scope nearest its spelling are offered, and nothing
/// more is said — no E103 on the value, nothing where a dimension, a claim, a `when`, a call, a
/// seed, a parameter's interval or another value reads it.
#[test]
fn a_value_reading_a_name_nothing_declares_names_it() {
    let doc = format!(
        "{BASE}component T(p: point, q: point, w: Length) {{ p distance(w) q }}\n\
         shield_top := 2mm\nshield_z := 6mm + shieldd_top\nlifted := shield_z * 2\n\
         claim shield_z >= 1mm\na distance(shield_z) b\nt := T(b, c, w: shield_z)\n\
         when shield_z > 1mm {{\n  a distance(40) c\n}}\nd := point hint((shield_z, 0))\n\
         param s: Length over (0mm, shield_z)\n"
    );
    let (_, d) = read(&doc);
    assert_eq!(d.len(), 1, "{d:?}");
    assert!(d[0].starts_with("E101") && d[0].contains("no such entity: `shieldd_top`")
        && d[0].contains("nearest in scope: `shield_top`"), "{d:?}");
    // a misspelling near nothing in scope is named alone
    let (_, d) = read(&format!("{BASE}w := 6 + wdth\n"));
    assert_eq!(d.len(), 1, "{d:?}");
    assert!(d[0].starts_with("E101") && d[0].ends_with("no such entity: `wdth`"), "{d:?}");
    // a dimension mismatch between names that are there is still E103
    let (_, d) = read(&format!("{BASE}s := 6mm\nr := 2deg\nw := s + r\n"));
    assert_eq!(d.len(), 1, "{d:?}");
    assert!(d[0].starts_with("E103") && d[0].contains("cannot be added"), "{d:?}");
}

/// **A field of an instance no longer drawn** (#824): `shield.top` with no `shield` names
/// `shield` as the thing missing, for each value reading one, and the values' uses say nothing.
#[test]
fn a_value_reading_a_field_of_an_instance_not_drawn_names_the_instance() {
    let doc = format!(
        "{BASE}board_z := 3mm\nboard_oy := 1mm\nshield_z := board_z + shield.top\n\
         jack_y := board_oy + redboard.jack_y\na distance(shield_z) b\nb distance(jack_y) c\n"
    );
    let (e, d) = read(&doc);
    assert_eq!(d.len(), 2, "{d:?}");
    assert!(d.iter().all(|m| m.starts_with("E101")), "{d:?}");
    assert!(d.iter().any(|m| m.contains("no such entity: `shield` (read as `shield.top`)")),
        "{d:?}");
    assert!(d.iter().any(|m| m.contains("no such entity: `redboard`")), "{d:?}");
    assert!(e.sketch.free_vars.is_empty(), "{:?}", e.sketch.free_vars);
}

/// **A value written as the name of what is drawn** (#318): `O := std.origin` says what
/// `std.origin` is and that `:=` gives it no second name, and what names `O` says nothing.
#[test]
fn a_value_naming_geometry_says_what_it_names() {
    let part = "component Part(c: point) {\nd := point hint((5, 1))\nc distance(5mm) d\n}\n";
    for (named, what) in [
        ("std.origin", "a point"), ("std.x", "an axis"), ("std.front", "a plane"),
        ("std.front.u", "an axis"), ("std.front.origin", "a point"),
        ("a", "a point"), ("l", "a line"), ("l.p1", "a point"),
    ] {
        let (_, d) = read(&format!(
            "{BASE}{part}in std.front {{\nl := line(a, c)\nO := {named}\nO distance(5) b\n\
             m := line(O, b)\nlength(5) m\n}}\ni := Part(c: O)\n"));
        assert_eq!(d.len(), 1, "{named}: {d:?}");
        assert!(d[0].starts_with("E103") && d[0].contains(&format!("`{named}` is {what}, and `O := …`")),
            "{named}: {d:?}");
    }
    // a number of what is drawn, and a name for nothing, are what they were; and quiet downstream
    for (text, says) in [("l.p1.x", "`l.p1.x` is not a number here"), ("nosuch", "no such entity: `nosuch`")] {
        let (_, d) = read(&format!(
            "{BASE}in std.front {{\nl := line(a, c)\nO := {text}\nO distance(5) b\n}}\n"));
        assert_eq!(d.len(), 1, "{text}: {d:?}");
        assert!(d[0].contains(says), "{text}: {d:?}");
    }
}

/// A plate, its body, a bore, and a pattern of pins cut from it.
const PLATE: &str = "\
unit mm
use std
use std.solids (cut)
use std.rounds (round, chamfer)
in std.top {
  loop := step(u: 40mm, v: 0mm) (r := line) -> step(v: 40mm) (b := line) ->
    step(u: 0mm) (l := line) -> step(v: 0mm) (f := line) -> close
  ring := circle hint(r: 5)
  radius(5mm) ring
}
block := solid(std.solids.Prism(face(loop), from: 0mm, to: 20mm))
bore := solid(std.solids.Prism(face(ring), from: 0mm, to: 20mm))
part := solid(block)
repeat 2 as i {
  pin := solid(std.solids.Prism(face(ring), from: 0mm, to: 20mm))
  pin cut part
}
";

/// What is said of `PLATE` with `body` after it, each with the text it points at.
fn said_of(body: &str) -> Vec<(String, String)> {
    let (p, errs) = parse(&format!("{PLATE}{body}"));
    assert!(errs.is_empty(), "{body}: {errs:?}");
    let e = elaborate(&p);
    e.diags.iter().map(|d| (p.span_text(d.span).unwrap_or("").to_string(),
                            format!("{} {}", d.code.as_str(), d.message))).collect()
}

/// **A value written as a face's path, or a body's reached through another** (#1876), is refused
/// as one naming a solid is: once, at its definition, whatever then reads the name.
#[test]
fn a_value_naming_a_face_says_what_it_names() {
    for (path, what, write) in [
        ("part.block.r", "a face", "side := { a | a in part.block.r.faces }"),
        ("block.r", "a face", "side := { a | a in block.r.faces }"),
        ("part.pin[0].ring", "a face", "side := { a | a in part.pin[0].ring.faces }"),
        ("part.pin.ring", "a group of faces", "side := { a | a in part.pin.ring.faces }"),
        ("part.pin", "a group of faces", "side := { a | a in part.pin.faces }"),
        ("part.block.faces", "a set of faces", "side := { a | a in part.block.faces }"),
        ("part.block", "a body reached through another", "the body's own name in a `cut`"),
        ("part.pin[1]", "a body reached through another", "the body's own name in a `cut`"),
        ("part", "a solid", "write `part` where it is read"),
        ("pin[1]", "a solid", "write `pin[1]` where it is read"),
    ] {
        let reads = ["", "side round(r: 1mm) part.block.b", "side.r round(r: 1mm) side.b",
                     "bore cut side", "part.block.b round(r: 1mm) side", "round(r: 1mm) side",
                     "side chamfer(d: 1mm) part.block.b", "side cut part",
                     "repeat s in side { s round(r: 1mm) part.block.b }",
                     "repeat s in [side] { s round(r: 1mm) part.block.b }"];
        // (every reader of a face and of a body, and the first of them of the rest)
        let all = matches!(path, "part.block.r" | "part.block");
        for read in &reads[..if all { reads.len() } else { 2 }] {
            let d = said_of(&format!("side := {path}\n{read}\n"));
            assert_eq!(d.len(), 1, "{path}, {read}: {d:?}");
            assert_eq!(d[0].0, path, "{read}: {d:?}");
            assert!(d[0].1.starts_with(&format!("E103 `{path}` is {what}, and `side := …` gives it \
                no second name: ")) && d[0].1.contains(write), "{path}, {read}: {d:?}");
        }
    }
    // in a component, in the words its body wrote, once for its two instances
    let d = said_of("component C(b: solid) {\nside := b.block.r\nside round(r: 1mm) b.block.b\n}\n\
                     p := C(part)\nq := C(part)\n");
    assert_eq!(d.len(), 1, "{d:?}");
    assert!(d[0].1.starts_with("E103 `b.block.r` is a face"), "{d:?}");
}

/// What `a_value_naming_a_face_says_what_it_names` has the refusal advise: each is taken, and
/// makes the round the path written out makes.
#[test]
fn what_a_name_for_a_face_is_told_to_write_is_taken() {
    let volume = |body: &str| {
        let e = crate::common::lenient::solved(&format!("{PLATE}{body}"));
        assert!(e.diags.is_empty(), "{body}: {:?}", e.diags);
        crate::common::gestures::volume(&e, "part")
    };
    let plain = volume("");
    let by_hand = volume("part.block.r round(r: 5mm) part.block.b\n");
    assert!(by_hand < plain - 1.0, "{by_hand} of {plain}");
    for body in [
        "side := { a | a in part.block.r.faces }\nside round(r: 5mm) part.block.b\n",
        "component R(a: face, b: face) { a round(r: 5mm) b }\nR(part.block.r, part.block.b)\n",
        "component R(b: solid) { b.r round(r: 5mm) b.b }\nR(part.block)\n",
    ] {
        assert!((volume(body) - by_hand).abs() < 1e-6 * plain, "{body}");
    }
    // the body's own name, in a `cut`
    volume("bore cut block\n");
}

/// A name for nothing, and a number missing, are said as they were, and nothing at a line of
/// `std.rounds` where a round or a chamfer reads the name (#1876).
#[test]
fn a_round_over_a_name_for_nothing_is_said_once_where_it_is_written() {
    for (body, at, says) in [
        ("side := part.block.nosuch\nside round(r: 1mm) part.block.b", "part.block.nosuch",
         "E103 `side`: `part.block.nosuch` is not a number here — nothing in scope gives it one"),
        ("side := part.volume\nside round(r: 1mm) part.block.b", "part.volume",
         "E103 `side`: `part.volume` is not a number here — nothing in scope gives it one"),
        ("side := part.block.r + 1mm\nside round(r: 1mm) part.block.b", "part.block.r + 1mm",
         "E103 `side`: `part.block.r` is not a number here — nothing in scope gives it one"),
        ("side := nosuch.r\nside round(r: 1mm) part.block.b", "nosuch.r",
         "E101 `side`: no such entity: `nosuch` (read as `nosuch.r`)"),
        ("side := 5mm\nside round(r: 1mm) part.block.b", "side", "E101 no such entity: `side`"),
        ("nosuch round(r: 1mm) part.block.b", "nosuch", "E101 no such entity: `nosuch`"),
        ("part.block.b chamfer(d: 1mm) nosuch", "nosuch", "E101 no such entity: `nosuch`"),
        ("round(r: 1mm) nosuch", "nosuch", "E101 no such entity: `nosuch`"),
        // and what no word is given is said where it stands
        ("repeat s in nosuch { p := point }", "nosuch", "E101 no such entity: `nosuch`"),
        ("repeat s in [nosuch] { p := point }", "nosuch", "E101 no such entity: `nosuch`"),
        ("s := { a | a in nosuch.faces }", "nosuch", "E101 no such entity: `nosuch`"),
    ] {
        let d = said_of(&format!("{body}\n"));
        assert_eq!(d, [(at.to_string(), says.to_string())], "{body}");
    }
}

/// **A second name for a chain** (#1892) is refused as one for a face is: open or closed, handed
/// to a component or made in one, once, whatever then reads the name.
#[test]
fn a_value_naming_a_chain_says_what_it_names() {
    let open = "in std.top { open := step(u: 9mm) (s := line) -> step(v: 9mm) (t := line) }\n";
    let within = "component I() {\nin std.top { lp := step(u: 9mm) (g := line) -> step(v: 9mm) \
                  (h := line) }\n}\nj := I()\n";
    for (body, path, name) in [
        ("side := loop\n".to_string(), "loop", "side"),
        ("in std.top {\nside := loop\n}\n".to_string(), "loop", "side"),
        ("side := loop\nrepeat e in side { length(40mm) e }\n".to_string(), "loop", "side"),
        ("side := loop\nx := solid(std.solids.Prism(face(side), from: 0mm, to: 5mm))\n".to_string(),
         "loop", "side"),
        (format!("{open}side := open\n"), "open", "side"),
        (format!("{within}side := j.lp\n"), "j.lp", "side"),
        (format!("{open}component C(p: path) {{\nq := p\nrepeat e in q {{ m := point }}\n}}\n\
                  c := C(open)\nd := C(loop)\n"), "p", "q"),
    ] {
        assert_eq!(said_of(&body), [(path.to_string(), format!("E103 `{path}` is a chain, and \
            `{name} := …` gives it no second name: write `{path}` where it is read, or hand it to \
            a component as an argument"))], "{body}");
    }
}

/// **A set of the points of a face, run over as faces** (#1892), is refused where it is defined,
/// with what to write there: whichever word reads it, on whichever side, and through a component.
#[test]
fn a_set_of_points_run_over_as_faces_is_said_where_it_is_defined() {
    let says = |of: &str, more: &str| format!("E103 `side` is a set of points, those in `{of}`, and \
        it is run over as a set of faces, which is of `.faces`: write `side := {{ a | a in \
        {of}.faces{more} }}`");
    for read in ["side round(r: 5mm) part.block.b", "part.block.b round(r: 5mm) side",
                 "round(r: 5mm) side", "side chamfer(d: 5mm) part.block.b",
                 "side round(r: 5mm) side", "side.r round(r: 5mm) part.block.b",
                 "side round(r: 5mm) part.block.b\nside round(r: 5mm) part.block.f",
                 "repeat s in side { s round(r: 5mm) part.block.b }",
                 "repeat s in [side] { s round(r: 5mm) part.block.b }",
                 "top := { b | b in side.faces }",
                 "component R(a: face, b: face) { a round(r: 5mm) b }\nR(side, part.block.b)"] {
        let d = said_of(&format!("side := {{ a | a in part.block.r }}\n{read}\n"));
        assert_eq!(d, [("{ a | a in part.block.r }".to_string(), says("part.block.r", ""))], "{read}");
    }
    for (set, of, more) in [("{ a | a in part }", "part", ""),
                            ("{ a | a in part.pin }", "part.pin", ""),
                            ("{ a | a in part.block.r; a in part.block.b }", "part.block.r", "; …")] {
        let d = said_of(&format!("side := {set}\nside round(r: 5mm) part.block.b\n"));
        assert_eq!(d, [(set.to_string(), says(of, more))], "{set}");
    }
    // in a component, in the words its body wrote, once for its two instances
    let d = said_of("component C(b: solid) {\nside := { a | a in b.block.r }\nside round(r: 1mm) \
                     b.block.b\n}\np := C(part)\nq := C(part)\n");
    assert_eq!(d, [("{ a | a in b.block.r }".to_string(), says("b.block.r", ""))]);
}

/// The same set read as the points it is stands as it did (#1892): defined and read by nothing, and
/// measured from.
#[test]
fn a_set_of_the_points_of_a_face_is_still_one() {
    for read in ["", "w := solid({ p | p in block; distance(p, side) >= 1mm })\n"] {
        let d = said_of(&format!("side := {{ a | a in part.block.r }}\n{read}"));
        assert!(d.is_empty(), "{read}: {d:?}");
    }
}

/// **What a word runs over and has no faces is said at its use** (#1892), never at a line of the
/// library: a set of points of no face, or what is no set.
#[test]
fn what_a_word_cannot_run_over_is_said_at_its_use() {
    let set = "is a set of points, and the word it is given to runs over faces or edges";
    for (define, given, what) in [
        ("ball := { a | a distance(<= 5mm) std.origin }\n", "ball", set),
        ("off := { a | a not in part.block.r }\n", "off", set),
        ("component S(f: face) := { p | p in f }\ns := S(part.block.r)\n", "s", set),
        ("", "std.origin", "has no faces nor edges, and the word it is given to runs over them"),
    ] {
        for read in [format!("{given} round(r: 5mm) part.block.b"),
                     format!("part.block.b round(r: 5mm) {given}"),
                     format!("round(r: 5mm) {given}")] {
            assert_eq!(said_of(&format!("{define}{read}\n")), [(given.to_string(), format!(
                "E103 `{given}` {what}: name a solid or a path past one (`part.plate.near`), a set of \
                 faces (`{{ a | a in part.faces; … }}`), or a chain"))], "{read}");
        }
    }
}

/// **A body read by a path past another** (#1892) is refused naming what the path is and what to
/// write: the body's own name as the statement reads it, or the one the path is past.
#[test]
fn a_body_reached_through_another_says_what_to_write() {
    let reached = "is a body reached through another";
    let either = |own: &str, whole: &str| format!(": write `{own}`, or `{whole}`, the body it is \
        reached through");
    let of = ": write `part`, the body it is of";
    let c = "component C(b: solid, t: solid) {\n";
    for (body, at, path, what, word, write) in [
        ("bore cut part.block", "", "part.block", reached, "cut", either("block", "part")),
        ("part.block cut bore", "", "part.block", reached, "cut", either("block", "part")),
        ("part.block or { p | p in bore }", "", "part.block", reached, "union", either("block", "part")),
        ("part.block and { p | p in bore }", "", "part.block", reached, "common",
         either("block", "part")),
        ("bore cut part.pin[1]", "", "part.pin[1]", reached, "cut", either("pin[1]", "part")),
        ("w := solid(part.block)", "part.block", "part.block", reached, "solid(…)",
         either("block", "part")),
        // each copy's by the name its block reads, and said once
        ("repeat 2 as k {\nbore cut part.pin[k]\n}", "bore cut part.pin[k]", "part.pin[k]", reached,
         "cut", either("pin[k]", "part")),
        ("repeat 2 as k {\nx := solid(block)\ny := solid(x)\nbore cut y.x\n}", "bore cut y.x",
         "y.x", reached, "cut", either("x", "y")),
        // in a component, which reads what it is given and what it makes, once for its instances
        (&format!("{c}t cut b.block\n}}\np := C(part, bore)\nq := C(part, bore)"), "t cut b.block",
         "b.block", reached, "cut", ": hand the component that body itself as an argument, or write \
         `b`, the body it is reached through".to_string()),
        (&format!("{c}t cut b\n}}\np := C(part.block, bore)"), "t cut b", "b", reached, "cut",
         ": hand the component that body itself as an argument".to_string()),
        (&format!("{c}core := solid(b)\nout := solid(core)\nt cut out.core\n}}\np := C(block, bore)"),
         "t cut out.core", "out.core", reached, "cut", either("core", "out")),
        ("component W(t: solid) {\ncore := solid(t)\nout := solid(core)\n}\nw := W(block)\n\
          bore cut w.out.core", "bore cut w.out.core", "w.out.core", reached, "cut",
         either("w.core", "w.out")),
        // a private one has no name outside, and neither would be a body cut from itself
        ("component W(t: solid) {\nprivate core := solid(t)\nout := solid(core)\n}\nw := W(block)\n\
          bore cut w.out.core", "bore cut w.out.core", "w.out.core", reached, "cut",
         ": write `w.out`, the body it is reached through".to_string()),
        ("block cut part.block", "", "part.block", reached, "cut", String::new()),
        // and what is no body
        ("bore cut part.block.r", "", "part.block.r", "is a face", "cut", of.to_string()),
        ("bore cut part.pin", "", "part.pin", "is a group of faces", "cut", of.to_string()),
        ("w := solid(part.block.r)", "part.block.r", "part.block.r", "is a face", "solid(…)",
         of.to_string()),
        ("bore cut part.nosuch", "", "part.nosuch", "names neither a face nor a body", "cut",
         ": write `part`".to_string()),
    ] {
        let (at, code) = (if at.is_empty() { body } else { at },
                          if word == "solid(…)" { "E101" } else { "E080" });
        assert_eq!(said_of(&format!("{body}\n")), [(at.to_string(), format!(
            "{code} `{path}` {what}, and `{word}` reads a body by its own name{write}"))], "{body}");
    }
    // the solid a face is of is a body by its path, as it was
    assert_eq!(said_of("bore cut part.block.body\n"), []);
}

/// What the three above have the refusals advise (#1892): each is taken, and makes what it says.
#[test]
fn what_a_name_for_a_chain_a_set_or_a_body_is_told_to_write_is_taken() {
    let volumes = |body: &str| {
        let e = crate::common::lenient::solved(&format!("{PLATE}{body}"));
        assert!(e.diags.is_empty(), "{body}: {:?}", e.diags);
        ["block", "part"].map(|n| crate::common::gestures::volume(&e, n))
    };
    let same = |body: &str, want: [f64; 2]| {
        let got = volumes(body);
        // (a mesh's, whose sag is the whole drawing's; each cut told apart is of three times this)
        assert!(got.iter().zip(&want).all(|(a, b)| (a - b).abs() < 1e-3 * b), "{body}: {got:?}, {want:?}");
    };
    let plain = volumes("");
    // a chain where it is read, and handed to a component
    same("repeat e in loop {\nm := point in std.top\nm midpoint e\n}\n", plain);
    same("component C(p: path) {\nrepeat e in p {\nm := point\nm midpoint e\n}\n}\nC(loop)\n", plain);
    // a set of faces, on either side of each word and in a component
    let round = volumes("part.block.r round(r: 5mm) part.block.b\n");
    let flat = volumes("part.block.r chamfer(d: 5mm) part.block.b\n");
    assert!(round[1] < plain[1] - 1.0 && flat[1] < round[1] - 1.0, "{plain:?}, {round:?}, {flat:?}");
    let side = "side := { a | a in part.block.r.faces }\n";
    same(&format!("{side}side round(r: 5mm) part.block.b\n"), round);
    same(&format!("{side}part.block.b round(r: 5mm) side\n"), round);
    same(&format!("{side}repeat s in side {{ s round(r: 5mm) part.block.b }}\n"), round);
    same(&format!("{side}side chamfer(d: 5mm) part.block.b\n"), flat);
    same("component C(b: solid) {\nside := { a | a in b.block.r.faces }\nside round(r: 5mm) \
          b.block.b\n}\nC(part)\n", round);
    // a body by its own name, and the one it is reached through: which of the two is cut tells
    // (the pins cut from `part` already stand where the bore does)
    let own = [plain[1], plain[1]];
    assert!(own[0] < plain[0] * 0.995, "{plain:?}");
    same("bore cut block\n", own);
    same("bore cut part\n", plain);
    same("component C(b: solid, t: solid) { t cut b }\nC(block, bore)\n", own);
    same("component C(b: solid, t: solid) { t cut b }\nC(part, bore)\n", plain);
    same("component W(t: solid) {\ncore := solid(t)\nout := solid(core)\n}\nw := W(block)\n\
          bore cut w.core\nbore cut w.out\n", plain);
    // (a pin is the bore's own shape, so nothing of it is left to cut `part` with)
    same("repeat 2 as k {\nbore cut pin[k]\nx := solid(block)\ny := solid(x)\nbore cut x\n}\n",
         [plain[0], plain[0]]);
    same("w := solid(block)\nv := solid(part)\n", plain);
}

/// **A path past a set of faces names nothing, and is said to** (#1890): once for each written,
/// where it is written, whatever reads it, and never at a line of `std.rounds`.  A block over one
/// made no copies and said nothing, so a round over one was never made.
#[test]
fn a_path_past_a_set_of_faces_is_refused_where_it_is_written() {
    let formals = "use std.rounds (sharp, shell)\n\
        component Lens(a: face, b: face) := { p | p in a.smooth; p in b.smooth }\n\
        component W(f: face, g: face) { f round(r: 1mm) g }\n\
        component G(o: group) { repeat e in o.f { e round(r: 1mm) o.g } }\n\
        component H(o: group) { G(o: o) }\n\
        component S(s: face, b: solid) { s.r round(r: 1mm) b.block.b }\n\
        component U(f: face) { q := point }\n\
        skin := { a | a in part.block.faces }\n";
    let says = |past: &str| {
        let (set, name) = past.split_once('.').unwrap();
        (past.to_string(), format!("E101 `{set}` is a set of faces, and has no `{name}`: a face in \
            it is put a name to by `repeat a in {set}`, or by a set of its own"))
    };
    for (body, past) in [
        // the issue's six
        ("skin.r round(r: 5mm) skin.b", &["skin.r", "skin.b"][..]),
        ("skin.r round(r: 5mm) part.block.b", &["skin.r"]),
        ("skin.nosuch round(r: 5mm) skin.b", &["skin.nosuch", "skin.b"]),
        ("round(r: 1mm) skin.nosuch", &["skin.nosuch"]),
        ("repeat e in skin.r { e round(r: 5mm) part.block.b }", &["skin.r"]),
        ("claim skin.r parallel std.front", &["skin.r"]),
        // the other words, on either side
        ("part.block.r round(r: 5mm) skin.b", &["skin.b"]),
        ("skin.r chamfer(d: 1mm) skin.b", &["skin.r", "skin.b"]),
        ("chamfer(d: 1mm) skin.r", &["skin.r"]),
        ("skin sharp skin.r", &["skin.r"]),
        ("skin.r sharp skin", &["skin.r"]),
        ("skin.r shell(t: 1mm) part", &["skin.r"]),
        ("part.block.r shell(t: 1mm) skin.b", &["skin.b"]),
        ("bore cut skin.r", &["skin.r"]),
        // a list with one in it, a formal given one, itself or in a group, and one read off a
        // formal given the set
        ("repeat e in [skin.r, part.block.r] { e round(r: 1mm) part.block.b }", &["skin.r"]),
        ("fs := [part.block.r, skin.r]\nrepeat e in fs { e round(r: 1mm) part.block.b }",
         &["skin.r"]),
        ("W(skin.r, part.block.b)", &["skin.r"]),
        ("W(part.block.b, skin.r)", &["skin.r"]),
        ("U(skin.r)", &["skin.r"]),
        ("lens := Lens(skin.r, part.block.b)", &["skin.r"]),
        ("lens := solid(Lens(skin.r, part.block.b))", &["skin.r"]),
        ("G(o: { f: skin.r, g: part.block.b })", &["skin.r"]),
        ("H(o: { f: part.block.b, g: skin.r })", &["skin.r"]),
        ("held := { f: skin.r, g: part.block.b }\nG(o: held)", &["skin.r"]),
        // in a block's copies, and in walks in step
        ("repeat 2 { repeat e in skin.r { e round(r: 1mm) part.block.b } }", &["skin.r"]),
        ("repeat 2 { skin.r round(r: 1mm) part.block.b }", &["skin.r"]),
        ("repeat e in part.block.r { e round(r: 1mm) skin.b }", &["skin.b"]),
        ("cycle e in skin.r { q := point }", &["skin.r"]),
        ("repeat (e, g) in (skin.r, loop) { q := point }", &["skin.r"]),
        // and each statement's own
        ("skin.r round(r: 1mm) part.block.b\nskin.r chamfer(d: 1mm) part.block.f",
         &["skin.r", "skin.r"]),
    ] {
        let d = said_of(&format!("{formals}{body}\n"));
        assert_eq!(d, past.iter().map(|p| says(p)).collect::<Vec<_>>(), "{body}");
    }
    // off a formal given the set, in the words its body wrote, once for its two instances
    let d = said_of(&format!("{formals}S(skin, part)\nS(skin, part)\n"));
    assert_eq!(d, [("s.r".to_string(), says("skin.r").1)]);
    // a set of faces of one, and a condition or a claim that asks of one: at the set, or the claim
    for (body, at) in [
        ("t := { a | a in skin.r.faces }", "skin.r"),
        ("t := { a | a in skin.faces; a in skin.r }", "{ a | a in skin.faces; a in skin.r }"),
        ("t := { a | a in skin.faces; every b in skin.r.faces: area(b) <= area(a) }",
         "{ a | a in skin.faces; every b in skin.r.faces: area(b) <= area(a) }"),
        ("claim every b in skin.r.faces: area(b) <= 1mm^2",
         "claim every b in skin.r.faces: area(b) <= 1mm^2"),
    ] {
        let d = said_of(&format!("{formals}{body}\n"));
        assert_eq!(d, [(at.to_string(), says("skin.r").1)], "{body}");
    }
    // a member of the set's faces is no path to a face, and there are none by it to run over
    for (body, at) in [
        ("repeat e in skin.smooth { q := point }", "skin.smooth"),
        ("skin.smooth round(r: 1mm) part.block.b", "skin.smooth round(r: 1mm) part.block.b"),
    ] {
        let d = said_of(&format!("{formals}{body}\n"));
        assert_eq!(d, [(at.to_string(), "E101 `skin.smooth` names no faces: they are those of \
            `skin`".to_string())], "{body}");
    }
}

/// A set of faces is read as it was (#1890): `skin.faces` is the set, and one that holds no face
/// makes no copies, with nothing said but that it is empty (W116, at the set).
#[test]
fn a_set_of_faces_read_whole_makes_its_copies() {
    let skin = "skin := { a | a in part.block.faces }\n";
    for body in ["skin round(r: 1mm) part.block.b", "skin.faces round(r: 1mm) part.block.b",
                 "repeat e in skin { q := point }"] {
        assert_eq!(said_of(&format!("{skin}{body}\n")), [], "{body}");
    }
    let none = "none := { a | a in skin.faces; a parallel std.z; a perpendicular std.z }\n";
    for body in ["", "none round(r: 1mm) skin", "repeat e in none { q := point }",
                 "repeat e in none.faces { q := point }"] {
        let d = said_of(&format!("{skin}{none}{body}\n"));
        assert_eq!(d.len(), 1, "{body}: {d:?}");
        assert!(d[0].1.starts_with("W116 `none` holds none of the faces of `skin`"), "{d:?}");
    }
}
