//! **Rounds taken off** (#993, [0.394]): `std.rounds`' `walls sharp rounds`, the walls either side of
//! each round run on until they meet (`solid::unrounded`). Each solid is rounded, its rounds taken
//! off, and held to the one it was: its volume, its faces and their names.
use crate::common::linked::{linked_with, solving};
use crate::common::solid_named;
use gcs_core::program::{elaborate, solid_diagnostics, Code, Diag, Elaborated};

/// A block 40 × 30 × 20 on its floor, its faces read as `part`'s once `rounds` are made, and `then`.
fn block(rounds: &str, then: &str) -> String {
    format!("unit mm\nuse std\nuse std.solids (cut, union)\nuse std.rounds (round, sharp)\n\
        in std.top {{\n  a := point\n  b := point\n  c := point\n  d := point\n\
          fix((0, 0)) a\n  fix((40, 0)) b\n  fix((40, 30)) c\n  fix((0, 30)) d\n\
          (s := line(a, b)) -> (e := line(b, c)) -> (n := line(c, d)) -> (w := line(d, a)) -> close\n\
          f := face(s, e, n, w)\n}}\n\
        block := solid(std.solids.Prism(f, from: 0mm, to: 20mm))\n{rounds}\npart := solid(block)\n{then}")
}

/// A drawn point at `at`, called `name`.
fn point(name: &str, at: [f64; 3]) -> String {
    format!("{name} := point\nfix(({}mm, {}mm, {}mm)) {name}\n", at[0], at[1], at[2])
}

/// The one face of `solid` through `at`, as the set `name`.
fn through(name: &str, solid: &str, at: [f64; 3]) -> String {
    format!("{}{name} := {{ q | q in {solid}.faces; on_{name} in q }}\n", point(&format!("on_{name}"), at))
}

fn read(src: &str) -> (Elaborated, Vec<Diag>) {
    let (p, mut diags) = linked_with(src, &|_| None);
    let e = elaborate(&p);
    diags.extend(e.diags.iter().cloned());
    if !diags.is_empty() { return (e, diags) }
    let e = solving(e);
    diags.extend(solid_diagnostics(&e.sketch, &e.map, &p));
    (e, diags)
}

fn volume(e: &Elaborated, name: &str) -> f64 {
    let b = e.sketch.exact_solid(solid_named(e, name)).unwrap_or_else(|why| panic!("{name}: {why}"));
    gcs_core::brep::props::volume(&b.brep)
}

/// The middle of the block's edge rounded to 5 along its corner at (40, 0).
const BLEND: [f64; 3] = [40.0 - 5.0 * (1.0 - std::f64::consts::FRAC_1_SQRT_2), 5.0 * (1.0 - std::f64::consts::FRAC_1_SQRT_2), 10.0];

const WALLS: &str = "walls := { q | q in part.faces; (q in part.block.s or q in part.block.e) }\n";

#[test]
fn an_edges_round_comes_off_and_is_laid_again() {
    let src = block("block.s round(r: 5mm) block.e", &format!("{}{WALLS}walls sharp blend\ntip := solid(part)\n\
        tip.part.block.s round(r: 8mm) tip.part.block.e\n", through("blend", "part", BLEND)));
    let (e, diags) = read(&src);
    assert!(diags.is_empty(), "{diags:?}");
    let off = 1.0 - std::f64::consts::FRAC_PI_4;
    assert!((volume(&e, "block") - (24000.0 - 25.0 * off * 20.0)).abs() < 1e-6);
    assert!((volume(&e, "part") - 24000.0).abs() < 1e-6, "{}", volume(&e, "part"));
    assert!((volume(&e, "tip") - (24000.0 - 64.0 * off * 20.0)).abs() < 1e-6, "{}", volume(&e, "tip"));
    // each wall one face, by the name it had
    let b = e.sketch.exact_solid(solid_named(&e, "part")).unwrap();
    let mut names: Vec<String> = b.brep.faces().iter().map(|f| f.name.to_string()).collect();
    names.sort();
    assert_eq!(names.len(), 6, "{names:?}");
    assert!(names.iter().any(|n| n.ends_with("block.s")) && names.iter().any(|n| n.ends_with("block.e")), "{names:?}");
}

#[test]
fn a_foots_round_comes_out_of_it() {
    // a post standing on the block's top, its foot rounded by 3 along one side
    let post = "in std.top {\n  g0 := point\n  g1 := point\n  g2 := point\n  g3 := point\n  \
        fix((0, 0)) g0\n  fix((15, 0)) g1\n  fix((15, 30)) g2\n  fix((0, 30)) g3\n  \
        (gs := line(g0, g1)) -> (ge := line(g1, g2)) -> (gn := line(g2, g3)) -> (gw := line(g3, g0)) -> close\n  \
        g := face(gs, ge, gn, gw)\n}\npost := solid(std.solids.Prism(g, from: 10mm, to: 35mm))\n\
        post union block\nblock.post.ge round(r: 3mm) block.near\n";
    let c = 1.0 - std::f64::consts::FRAC_1_SQRT_2;
    let walls = format!("{}{}", through("wall", "part", [15.0, 15.0, 30.0]), through("top", "part", [30.0, 15.0, 20.0]));
    let src = block(post, &format!("{walls}walls := {{ q | q in part.faces; (on_wall in q or on_top in q) }}\n{}walls sharp blend\n",
        through("blend", "part", [15.0 + 3.0 * c, 15.0, 20.0 + 3.0 * c])));
    let (e, diags) = read(&src);
    assert!(diags.is_empty(), "{diags:?}");
    let sharp = 24000.0 + 15.0 * 30.0 * 15.0;
    assert!((volume(&e, "block") - (sharp + 9.0 * (1.0 - std::f64::consts::FRAC_PI_4) * 30.0)).abs() < 1e-6);
    assert!((volume(&e, "part") - sharp).abs() < 1e-6, "{}", volume(&e, "part"));
}

/// A region written by hand to say the corner is built as the word's is: by what it says.
#[test]
fn the_corner_written_by_hand_is_built_alike() {
    let own = "component Taken(g: face, a: face, b: face) := { p |\n  along_b := { q | q in b; q in g }\n  \
        along_a := { q | q in g; q in a }\n  reach := { q | q in along_b.ends; q in boundary(g.side); q in along_a.ends }\n  \
        distance(p, g) <= distance(p, reach)\n  p in along_b.ends\n  p not in g.side\n  p in b.side\n  p in a.side\n  \
        p in along_a.ends\n}\nrepeat g in blend {\n  off := Taken(g, part.block.s, part.block.e)\n  \
        corner := solid({ p | p in off })\n  corner union part\n}\n";
    let src = block("block.s round(r: 5mm) block.e", &format!("{}{own}", through("blend", "part", BLEND)));
    let (e, diags) = read(&src);
    assert!(diags.is_empty(), "{diags:?}");
    assert!((volume(&e, "part") - 24000.0).abs() < 1e-6, "{}", volume(&e, "part"));
}

/// Why body `name` of `src` is not built exactly: what an export of it says.
fn refused(src: &str, name: &str) -> String {
    let (e, diags) = read(src);
    assert!(diags.iter().all(|d| d.code == Code::E080), "{diags:?}");
    e.sketch.exact_solid(solid_named(&e, name)).err().unwrap_or_else(|| panic!("`{name}` is built"))
}

const ALL: &str = "walls := { q | q in part.faces; (q in part.block.s or q in part.block.e or q in part.block.near) }\n";

/// One of three rounds that meet at a corner comes off and leaves the two others, mitred.
#[test]
fn one_round_of_three_comes_off_alone() {
    let three = "one := block.s round(r: 5mm) block.e\ntwo := block.s round(r: 5mm) block.near\nthree := block.e round(r: 5mm) block.near\n";
    let src = block(three, &format!("{}{ALL}walls sharp blend\n", through("blend", "part", BLEND)));
    let (e, diags) = read(&src);
    assert!(diags.is_empty(), "{diags:?}");
    let pi = std::f64::consts::PI;
    // two quarter rounds 40 and 30 long, less what both take of the corner: (5 - √(25 - u²))² over 5
    let both = 250.0 - 250.0 * pi / 4.0 - 125.0 / 3.0;
    let left = 24000.0 - 25.0 * (1.0 - pi / 4.0) * 70.0 + both;
    assert!((volume(&e, "part") - left).abs() < 1e-6, "{} against {left}", volume(&e, "part"));
}

/// A round that goes on tangent into one not listed is refused, both told.
#[test]
fn what_a_round_goes_on_into_is_listed() {
    let src = "unit mm\nuse std\nuse std.solids\nuse std.rounds (round, sharp)\nin std.top {\n  a := point\n  b := point\n  c := point\n  d := point\n  \
        k := point\n  o := point\n  fix((0, 0)) a\n  fix((30, 0)) b\n  fix((40, 10)) c\n  fix((40, 30)) d\n  fix((0, 30)) k\n  fix((30, 10)) o\n  \
        (s := line(a, b)) -> (t := arc(start: b, end: c, center: o)) -> (e := line(c, d)) -> (n := line(d, k)) -> (w := line(k, a)) -> close\n  \
        f := face(s, t, e, n, w)\n}\nblock := solid(std.solids.Prism(f, from: 0mm, to: 20mm))\n\
        one := block.s round(r: 2mm) block.near\ntwo := block.t round(r: 2mm) block.near\npart := solid(block)\n\
        walls := { q | q in part.faces; (q in part.block.s or q in part.block.near) }\n\
        blend := { q | q in part.faces; q in part.block.one }\nwalls sharp blend\n";
    let why = refused(src, "part");
    assert!(why.contains("goes on into") && why.contains("neither a round listed with it nor a wall"), "{why}");
}

/// Another round over the same faces of the same body is refused, naming the way it is written.
#[test]
fn a_round_beside_one_taken_off_is_over_the_body_that_makes() {
    let src = block("block.s round(r: 5mm) block.e", &format!("{}{WALLS}walls sharp blend\n\
        part.block.s round(r: 2mm) part.block.w\n", through("blend", "part", BLEND)));
    let why = refused(&src, "part");
    assert!(why.contains("write it over the body this makes"), "{why}");
}

/// Walls that never meet past a round (a slab's rounded nose) are refused, and nothing is made.
#[test]
fn walls_that_do_not_meet_are_refused() {
    let nose = "in std.top {\n  k0 := point\n  k1 := point\n  k2 := point\n  k3 := point\n  o := point\n  \
        fix((0, 0)) k0\n  fix((40, 0)) k1\n  fix((40, 10)) k2\n  fix((0, 10)) k3\n  fix((40, 5)) o\n  \
        (ks := line(k0, k1)) -> (kr := arc(start: k1, end: k2, center: o)) -> (kn := line(k2, k3)) -> (kw := line(k3, k0)) -> close\n  \
        k := face(ks, kr, kn, kw)\n}\nslab := solid(std.solids.Prism(k, from: 0mm, to: 20mm))\nhalf := solid(slab)\n\
        walls := { q | q in half.faces; (q in half.slab.ks or q in half.slab.kn) }\n\
        blend := { q | q in half.faces; q in half.slab.kr }\nwalls sharp blend\n";
    let why = refused(&block("", nose), "half");
    assert!(why.contains("do not meet past"), "{why}");
}

/// A block whose east side is a spline, its corner drawn as an arc of 5 tangent to both sides, so
/// that the spline ends where the round begins: as a file gives it, with no more of the surface.
fn sided() -> String {
    use gcs_core::brep::{export, sweep::Say};
    let e = solving(elaborate(&linked_with("unit mm\nuse std\nuse std.solids\nin std.top {\n  a := point\n  b := point\n  \
        c := point\n  o := point\n  k1 := point\n  k2 := point\n  d := point\n  w := point\n  \
        fix((0, 0)) a\n  fix((35, 0)) b\n  fix((40, 5)) c\n  fix((35, 5)) o\n  fix((40, 12)) k1\n  fix((44, 22)) k2\n  \
        fix((42, 30)) d\n  fix((0, 30)) w\n  s := line(a, b)\n  r := arc(start: b, end: c, center: o)\n  \
        e := spline(c, k1, k2, d)\n  n := line(d, w)\n  l := line(w, a)\n  f := face(s, r, e, n, l)\n}\n\
        part := solid(std.solids.Prism(f, from: 0mm, to: 20mm))\n", &|_| None).0));
    let say = Say { stage: &|_: &str| {}, mark: &|_| {} };
    let x = export::exact(&e.sketch, solid_named(&e, "part"), None, None, &say).unwrap_or_else(|m| panic!("{m:?}"));
    export::step(&x, "part", None, &say).unwrap_or_else(|m| panic!("{m:?}"))
}

/// The file `sided` as `part`, its east and south sides and its round by points on them, and `then`.
fn of_sided(then: &str) -> (Elaborated, Vec<Diag>) {
    let file = sided();
    let src = format!("unit mm\nuse std\nuse std.rounds (sharp)\nuse sided\npart := solid(sided)\n{}{}{}{then}",
        through("south", "part", [10.0, 0.0, 10.0]), through("east", "part", [41.75, 17.125, 10.0]), through("blend", "part", BLEND));
    let (p, mut diags) = linked_with(&src, &|name| (name == "sided").then(|| file.clone()));
    let e = elaborate(&p);
    diags.extend(e.diags.iter().cloned());
    assert!(diags.is_empty(), "{diags:?}");
    let e = solving(e);
    let diags = solid_diagnostics(&e.sketch, &e.map, &p);
    (e, diags)
}

/// A spline's side ends where its round began: it is run on along its tangent, straight here, and
/// the drawing is told, the file saying nothing of it.
#[test]
fn a_side_run_on_past_its_end_is_told() {
    let (e, diags) = of_sided("walls := { q | q in part.faces; (on_south in q or on_east in q) }\nwalls sharp blend\n");
    let [d] = &diags[..] else { panic!("{diags:?}") };
    assert_eq!(d.code, Code::N081, "{d:?}");
    assert!(d.message.ends_with("it is run on along its tangent, which the file does not say"), "{}", d.message);
    let was = {
        let (e, diags) = of_sided("");
        assert!(diags.is_empty(), "{diags:?}");
        volume(&e, "part")
    };
    let gained = 25.0 * (1.0 - std::f64::consts::FRAC_PI_4) * 20.0;
    assert!((volume(&e, "part") - was - gained).abs() < 1e-5, "{} gained, against {gained}", volume(&e, "part") - was);
}

/// A round listed that lies between no two of the walls listed stays, and is said to: beside one
/// that comes off, and alone.
#[test]
fn a_round_with_no_two_walls_listed_is_left_and_said() {
    let c = 5.0 * (1.0 - std::f64::consts::FRAC_1_SQRT_2);
    let two = format!("{}{}blends := {{ q | q in part.faces; (on_blend in q or on_other in q) }}\n",
        point("on_blend", BLEND), point("on_other", [c, 30.0 - c, 10.0]));
    let src = block("one := block.s round(r: 5mm) block.e\ntwo := block.n round(r: 5mm) block.w", &format!("{two}{WALLS}walls sharp blends\n"));
    let (e, diags) = read(&src);
    let [d] = &diags[..] else { panic!("{diags:?}") };
    assert_eq!(d.code, Code::W120, "{d:?}");
    assert!(d.message.contains("two") && d.message.contains("goes on into no two of the walls listed, so it is left as it is"), "{}", d.message);
    let left = 24000.0 - 25.0 * (1.0 - std::f64::consts::FRAC_PI_4) * 20.0;
    assert!((volume(&e, "part") - left).abs() < 1e-6, "{}", volume(&e, "part"));
    let (e, diags) = of_sided("walls := { q | q in part.faces; on_south in q }\nwalls sharp blend\n");
    let [d] = &diags[..] else { panic!("{diags:?}") };
    assert!(d.code == Code::W120 && d.message.ends_with("so nothing is made over them"), "{d:?}");
    let (bare, _) = of_sided("");
    assert!((volume(&e, "part") - volume(&bare, "part")).abs() < 1e-9);
}
