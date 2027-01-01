//! **"For all" is one word** (#1924): `every t: …` all along something that runs, `every q in path:
//! …` of every point of a set or a curve, and `claim` before either judges it and moves nothing.
//! `over t { … }`, as the first was written through 0.410, is refused naming it.  What each says is
//! held elsewhere (`limits`, `claimed_bounds`, `claim`, `ranged_bounds`, `claims_along`); here, that
//! it is said the one way.

use gcs_core::diagnose::{diagnose, judge_solids, SolidVerdict};
use gcs_core::model::{MotionDef, Sketch};
use gcs_core::program::Elaborated;
use gcs_core::solve::{ranged::proved::Outcome, solve};

use crate::common::{parse, read, refused};

/// A crank of 10 turned by `t` about `a`, its rod of 25 to a slider on a rail to `e`, 60 off: the
/// crank's pin `b` is from 50 to 70 of `e`, and the rod's every point from 25 to 50 of it at `t =
/// 0`, where it lies along the rail.  `bar` is the rod between its ends.
const CRANK: &str = "unit mm\nuse std\nuse std.sets\nparam t: Angle over (0deg, 360deg)\nin std.front {\n  \
                     a := point\n  e := point\n  b := point hint((10, 0))\n  s := point hint((35, \
                     0))\n  fix((0, 0)) a\n  fix((60, 0)) e\n  rail := line(a, e)\n  crank := \
                     line(a, b)\n  rod := line(b, s)\n  length(10) crank\n  length(25) rod\n  s \
                     in rail\n  rail angle(t) crank\n}\nbar := std.sets.Segment(rod.p1, rod.p2)\n";

fn run(statement: &str) -> (Elaborated, gcs_core::diagnose::Diagnosis) {
    let mut e = read(&format!("{CRANK}{statement}\n"));
    assert!(solve(&mut e.sketch, Default::default()).success, "{statement}");
    let d = diagnose(&mut e.sketch, Default::default());
    (e, d)
}

/// What the report says of `statement` where it is a limit, or a claimed one.
fn told(statement: &str) -> Vec<String> {
    let (e, d) = run(statement);
    let said = |id: u32| gcs_core::io::describe_with(
        e.sketch.constraint(id).unwrap(), e.map.word_of(id), &|r| e.map.said(r));
    let mut out = gcs_core::report::limits_text(&e.sketch, &d, &said);
    out.extend(gcs_core::report::claims_over_texts(&e.sketch, &d, &said));
    out
}

/// What the parser says of `statement` in the crank's document: each message, and where it stands.
fn told_off(statement: &str) -> Vec<(String, String)> {
    let src = format!("{CRANK}{statement}\n");
    parse(&src).1.iter()
        .map(|d| (d.message.clone(), src[d.span.lo as usize..d.span.hi as usize].to_string()))
        .collect()
}

/// Each row of the issue's table: one statement or a block of them, stated or claimed, over the
/// whole or a stretch, against the crank's closed form.
#[test]
fn what_holds_all_along_a_parameter_is_every() {
    let one = told("every t: b distance(<= 80mm) e");
    assert_eq!(one, ["limit met over t: b distance(<= 80mm) e: 70mm at the least, at t = 180deg"]);
    assert_eq!(told("every t: { b distance(<= 80mm) e }"), one, "a block of one is the one");
    assert_eq!(told("every t:\n  b distance(<= 80mm) e"), one, "and it may start on the next line");
    assert_eq!(told("every t: { b distance(<= 80mm) e; b distance(>= 20mm) e }").len(), 2);

    let one = told("claim every t: b distance(<= 80mm) e");
    assert_eq!(one, ["claim every t: b distance(<= 80mm) e — holds, its least room at t = 180deg: \
                      it reads 70mm"]);
    assert_eq!(told("claim every t: { b distance(<= 80mm) e }"), one);
    let stretch = told("claim every t in (0deg, 90deg): b distance(<= 80mm) e");
    assert!(stretch[0].contains("its least room at t = 90deg"), "{stretch:?}");

    let (e, _) = run("claim every t: { b distance(<= 80mm) e; distance(b, e) <= 71mm }");
    assert_eq!(e.measured_claims.len(), 1, "a comparison beside a bound");
}

/// `over` opens no statement: refused where it stands naming `every`, its block passed over, and
/// nothing after it lost.  A thing named `over` is one, and what a parameter, a trace or an envelope
/// runs over is written as it was.
#[test]
fn over_opens_no_statement() {
    for (was, now) in [
        ("over t { b distance(<= 80mm) e }", "`every t: …`"),
        ("over t in (0deg, 90deg) { b distance(<= 80mm) e }", "`every t in (a, b): …`"),
        ("claim over t { b distance(<= 80mm) e; b distance(>= 1mm) e }", "`claim every t: …`"),
        ("claim over t in (0deg, 90deg) {\n  b distance(<= 80mm) e\n}", "`claim every t in (a, b): …`"),
    ] {
        let said = told_off(was);
        assert_eq!(said.len(), 1, "{was}: {said:?}");
        assert!(said[0].0.contains(now) && said[0].1 == "over", "{was}: {said:?}");
    }
    let said = told_off("claim over t seen_from crank { b distance(<= 80mm) e }");
    assert!(said.len() == 1 && said[0].0.contains("where it is placed"), "{said:?}");
    run("in std.front { over := fix((0, 5)) point }\nover distance(5mm) a\nm := trace(b over t)");
}

/// The quantifier says what runs and nothing of whose view a solid is in.
#[test]
fn the_view_is_not_the_quantifiers() {
    for s in ["every t seen_from crank: b distance(<= 80mm) e",
              "claim every t seen_from crank in (0deg, 90deg): b distance(<= 80mm) e"] {
        assert!(told_off(s)[0].0.contains("whose view a solid is in is said where it is placed"), "{s}");
    }
}

/// A block after a curve's quantifier is each of its statements said of every point, stated or
/// claimed, and a block of a containment each within: what the statements say written apart.
#[test]
fn a_block_of_a_curves_points_is_a_quantifier_of_each_statement() {
    let rod = |s: &str| {
        let (e, d) = run(s);
        let mut out = gcs_core::report::ranged_texts(&e.sketch, &e.map);
        out.extend(gcs_core::report::claims_along_texts(&e.sketch, &d, &e.map));
        assert_eq!(out.len(), 2, "{s}");
        out
    };
    for claim in ["", "claim "] {
        let apart = rod(&format!("{claim}every q in bar: q distance(<= 60mm) e\n\
                                  {claim}every q in bar: q distance(>= 20mm) e"));
        for block in ["{ q distance(<= 60mm) e; q distance(>= 20mm) e }",
                      "{\n  q distance(<= 60mm) e\n\n  q distance(>= 20mm) e // within\n}"] {
            assert_eq!(rod(&format!("{claim}every q in bar: {block}")), apart, "{claim}{block}");
        }
    }
    let (_, d) = run("claim every q in bar: { q distance(<= 60mm) e; q distance(<= 30mm) e }");
    let came: Vec<_> = d.claims_along.iter().map(|j| j.outcome.clone()).collect();
    assert_eq!(came, [Outcome::Holds, Outcome::Broken], "each is judged by itself");
}

/// What a quantifier does not take is refused where it stands, saying what to write.
#[test]
fn a_refusal_says_what_is_wanted() {
    for (s, wants, at) in [
        ("every q in bar: distance(q, e) <= 80mm", "`every q in path: q distance(<= 2mm) l`", "distance"),
        ("claim every q in bar: distance(q, e) <= 80mm", "`every q in path: q distance(<= 2mm) l`",
         "distance"),
        ("some q in bar: { q distance(<= 80mm) e }", "take one statement", "{"),
        ("claim every f in S.faces: { area(f) >= 1mm^2 }", "join two with `and`", "{"),
        ("every q in bar: every r in bar: q distance(<= 80mm) e", "one quantifier at a time", "every"),
        ("s := { p | every t: p in rod }", "a set of points asks none of them", "every"),
        ("every t { b distance(<= 80mm) e }", "`every t: …`", "t"),
    ] {
        let said = told_off(s);
        assert!(said.iter().any(|(m, on)| m.contains(wants) && on == at), "{s}: {said:?}");
    }
    let over = |s: &str| format!("{CRANK}{s}\n");
    refused(&over("every t: distance(b, e) <= 80mm"), "E040", "each a bound on a distance", "distance(b, e) <= 80mm");
    refused(&over("every nob: b distance(<= 80mm) e"), "E103", "names no parameter declared", "nob");
    refused(&over("claim every t: b coincident e"), "E040", "judges solids", "b coincident e");
}

/// A name after `every` with nothing it is `in`, or an interval in parentheses, is what runs; one
/// `in` a curve is new, and so may not be the parameter's.
#[test]
fn whose_name_it_is_is_read_off_the_head() {
    let said = told_off("every t in bar: t distance(<= 80mm) e");
    assert!(said[0].0.contains("takes a name of its own"), "{said:?}");
}

/// Written out, a stretch is its quantifier again, and is the same drawing read back.
#[test]
fn a_statement_over_what_runs_is_written_back() {
    let (e, _) = run("every t in (0deg, 90deg): b distance(<= 80mm) e\n\
                      claim every t: b distance(>= 20mm) e");
    let text = gcs_core::program::dumps(&e.sketch);
    assert!(text.contains("\nevery t in (0deg, 90deg): p2 distance(<= 80mm) p1")
            && text.contains("\nclaim every t in (0deg, 360deg): p2 distance(>= 20mm) p1"), "{text}");
    let back = read(&text);
    let over = |sk: &Sketch| sk.constraints.iter()
        .filter_map(|c| c.over.clone().map(|o| (o, c.claim))).collect::<Vec<_>>();
    assert_eq!(over(&back.sketch), over(&e.sketch), "{text}");
}

/// The editor draws each as ∀, a name of an instance's too, and the caret on what runs lights the
/// parameter it is.
#[test]
fn every_is_one_sign_and_its_name_the_parameters() {
    let src = "param t: Angle over (0deg, 90deg)\nevery t: a distance(>= 3mm) b\n\
               claim every leg.reach in (1mm, 2mm): { a distance(>= 3mm) b }\n\
               every q in bar: q distance(<= 2mm) e\n";
    let signs: Vec<_> = gcs_core::syntax::ligatures(src).into_iter()
        .filter(|(_, s)| &src[s.lo as usize..s.hi as usize] == "every").map(|(l, _)| l.glyph()).collect();
    assert_eq!(signs, ["∀"; 3]);
    let index = gcs_core::syntax::symbols(src);
    let given = index.at(6).expect("the parameter");
    let read = index.at(src.find("every t").unwrap() + 6).expect("what runs is a name");
    assert_eq!(read.symbol, given.symbol);
}

/// A peg 2 across turned about the origin at 10 off by `arm`, `seen` by a frame `other` that turns
/// at `rate`, and a post on the axis `x` at 15: `{claim}` names the peg as it is placed.
fn peg(rate: f64, seen: bool, stretch: &str) -> (Sketch, SolidVerdict) {
    let from = if seen { ", seen_from: other" } else { "" };
    let e = read(&format!("\
unit mm
use std
use std.solids
use std.motion (spins)
in std.top {{
  p := fix((10, 0)) point
  q := fix((15, 0)) point
  p_r := radius(1mm) circle(center: p)
  q_r := radius(1mm) circle(center: q)
}}
pin := solid(std.solids.Prism(face(p_r), from: 0mm, to: 5mm))
post := solid(std.solids.Prism(face(q_r), from: 0mm, to: 5mm))
arm := frame
arm spins(1) std.top.origin
other := frame
other spins({rate}) std.top.origin
construction pin_at := pin at(under: arm{from}) 0deg
claim every arm in {stretch}: pin_at clear(1mm) post
"));
    assert!(e.diags.is_empty(), "{:?}", e.diags);
    let mut sk = e.sketch.clone();
    let _ = solve(&mut sk, Default::default());
    let v = judge_solids(&sk).remove(0);
    (sk, v)
}

/// **A roll is run as the solids are placed** (#1924): the claim says `arm`, and the pin placed
/// where `other` sees it goes round as `other` sees it — here three times as fast, `other` turning
/// twice as fast the other way — against the closed form of the pin's room at each sample.
#[test]
fn a_claim_runs_the_roll_as_its_solids_are_placed() {
    for (rate, seen, ratio) in [(-2.0, true, 3.0), (-2.0, false, 1.0), (0.5, true, 0.5)] {
        let (sk, v) = peg(rate, seen, "(0deg, 360deg)");
        let swept = sk.solid_claims[0].over().as_ref().and_then(|o| o.motion()).expect("a roll");
        assert_eq!(matches!(sk.motions[swept as usize].def, MotionDef::Relative { .. }), seen);
        assert_eq!(v.holds(), Some(true), "5 apart less both radii at the nearest");
        let poses = v.poses();
        assert_eq!(poses.len(), 37);
        for p in poses {
            let at = p.parameter().expect("a sample");
            let measured = p.evaluation().expect("read").measured().expect("measured");
            let a = (ratio * at).to_radians();
            let room = (15.0 - 10.0 * a.cos()).hypot(10.0 * a.sin()) - 2.0;
            assert!((measured - room).abs() < 0.05, "{rate} {seen} at {at}: {measured}, {room}");
        }
    }
}

/// A statement of a block deleted in the app goes alone, the last leaving a block that says nothing,
/// and a number in one is rewritten where it stands: what is left reads as it did.
#[test]
fn a_deletion_or_a_new_number_leaves_the_rest_as_it_read() {
    for (s, left) in [
        ("every q in bar: {\n  q distance(<= 80mm) e\n  q distance(>= 20mm) e\n}\n",
         "every q in bar: {\n    q distance(>= 20mm) e\n}\n"),
        ("every q in bar: { q distance(<= 80mm) e }", "every q in bar: { }"),
    ] {
        let src = format!("{CRANK}{s}\n");
        let e = read(&src);
        let c = e.sketch.constraints.iter()
            .find(|c| c.ranged.is_some()).expect("the bound");
        let mut d = gcs_core::edit::remove(&e, &e.program, &e.sketch, &[], &[c.id]);
        assert_eq!((d.refused, d.text.split_off(CRANK.len()).trim_end()), (None, left.trim_end()), "{s}");
        let n = gcs_core::edit::set_dimension(&e, &e.program, c.id, "value", "75mm");
        assert_eq!(n.text, src.replace("80mm", "75mm"), "{s}");
    }
}

/// **A set written in place at a block's head is one set** (#1924): each statement is of its
/// points, and is told by its text; one deleted leaves the rest as they read.
#[test]
fn a_block_over_a_set_written_in_place_reads_it_once() {
    let block = "claim every q in std.sets.Segment(rod.p1, rod.p2): {\n  q distance(<= 60mm) e\n  \
        q distance(<= 30mm) e\n}";
    let (e, d) = run(block);
    let said = gcs_core::report::claims_over_texts(&e.sketch, &d, &|id| gcs_core::io::describe_with(
        e.sketch.constraint(id).unwrap(), e.map.word_of(id), &|r| e.map.said(r)));
    assert_eq!((d.claims_theorem.len() + d.claims_consuming.len(), d.claims_violated.len()), (1, 1), "{said:?}");
    let id = d.claims_violated[0];
    let out = gcs_core::edit::remove(&e, &e.program, &e.sketch, &[], &[id]);
    assert_eq!(out.refused, None);
    assert!(!out.text.contains("30mm") && out.text.contains("q distance(<= 60mm) e"), "{}", out.text);
    let (e, d) = run(&out.text[CRANK.len()..]);
    assert!(d.claims_violated.is_empty());
    // the first deleted, the set is the second's
    let (first, _) = run(block);
    let id = first.sketch.constraints.iter().find(|c| c.ranged.is_some()).expect("the first").id;
    let out = gcs_core::edit::remove(&first, &first.program, &first.sketch, &[], &[id]);
    assert_eq!((out.refused, read(&out.text).sketch.constraints.len()), (None, e.sketch.constraints.len()));
}
