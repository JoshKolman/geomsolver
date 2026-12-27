//! **`std.sheet`'s beads and gussets** (#1581): ribs pressed into sheet, which keeps its thickness.
//! `rust/examples/sheet/bead.sv` and `gusset.sv` and their variants held to closed forms worked
//! here, and what each refuses to pass, said in its own numbers: a rib with no flat, one that runs
//! off the sheet, one the bend's round is deeper than, a crest its rounds cannot reach.

use crate::common::{built, read, text::solved};
use gcs_core::brep::props;
use gcs_core::program::Elaborated;
use std::f64::consts::PI;

const BEAD: &str = include_str!("../../examples/sheet/bead.sv");
const GUSSET: &str = include_str!("../../examples/sheet/gusset.sv");
const T: f64 = 2.0;
/// The plate both are cut from, 60 by 40.
const PLATE: f64 = 60.0 * 40.0 * T;

/// `src` with each `was` in it made `now`.
#[track_caller]
fn with(src: &str, changes: &[(&str, &str)]) -> String {
    changes.iter().fold(src.to_string(), |s, (was, now)| {
        assert!(s.contains(was), "{was}");
        s.replace(was, now)
    })
}

/// Everything `e` claims that does not hold, as the report says it.
fn refuted(e: &Elaborated) -> Vec<String> {
    let numbers = e.value_claims.iter().filter(|c| !c.holds)
        .map(|c| gcs_core::report::value_claim_text(e.sketch.units, c));
    let volumes = gcs_core::report::measure_answers(&e.sketch, &e.measures).into_iter()
        .map(|a| a.text).filter(|l| !l.ends_with("kept"));
    let apart = gcs_core::diagnose::judge_solids(&e.sketch).into_iter()
        .filter(|v| v.holds() != Some(true)).map(|v| v.text().to_string());
    numbers.chain(volumes).chain(apart).collect()
}

/// The volume of `name`, built by the export, in a drawing whose every claim holds.
#[track_caller]
fn volume(src: &str, name: &str) -> f64 {
    let e = solved(src);
    let bad = refuted(&e);
    assert!(bad.is_empty(), "{bad:?}");
    props::volume(&built(&e, name).0.solid)
}

/// What a bead adds to its sheet: `long` between its ends' centres, its section two arcs tangent.
fn bead(long: f64, depth: f64, punch: f64, die: f64) -> f64 {
    let c = punch + die + T;
    let a = (1.0 - depth / c).acos();
    let w = c * a.sin();
    let cubes = (punch + T).powi(3) - punch.powi(3) - (die + T).powi(3) + die.powi(3);
    2.0 * T * long * c * (a - a.sin()) - PI * w * w * T
        + 2.0 * PI * ((1.0 - a.cos()) * cubes / 3.0
                      + w * a * ((die + T).powi(2) - die * die) / 2.0)
}

/// A bead holds its closed form, pressed either way, shallow and to the most its rounds allow, and
/// with `bent: 0` the plate is as it was.
#[test]
fn a_bead_holds_its_closed_form() {
    for (depth, punch, die) in [(2.0, 2.0, 2.0), (1.0, 3.0, 0.5), (6.0, 2.0, 2.0)] {
        let src = with(BEAD, &[("depth: 2mm", &format!("depth: {depth}mm")),
                               ("punch: 2mm", &format!("punch: {punch}mm")),
                               ("die: 2mm", &format!("die: {die}mm"))]);
        let want = PLATE + bead(34.0, depth, punch, die);
        for name in ["up.body", "under.body"] {
            let got = volume(&src, name);
            assert!((got - want).abs() <= 1e-7 * want, "{depth} {punch} {die} {name}: {got} {want}");
        }
    }
    let flat = volume(&with(BEAD, &[("of: steel)", "of: steel, bent: 0)")]), "up.body");
    assert!((flat - PLATE).abs() <= 1e-9 * PLATE, "{flat}");
}

/// A bead whose foot runs off the plate, one across a hole, one higher than its rounds can stand
/// and one with no round at its foot are each refuted, naming what is wrong.
#[test]
fn a_bead_that_cannot_be_pressed_is_refuted() {
    let off = solved(&with(BEAD, &[("(15mm, 8mm)", "(26mm, 8mm)")]));
    assert!(refuted(&off).iter().any(|l| l.contains("missing_too: 2.54")), "{:?}", refuted(&off));
    let holed = solved(&with(BEAD, &[
        ("  rib := line(a, b)\n", "  rib := line(a, b)\n  m := point hint((0, 0))\n  \
                                   m midpoint rib\n  hole := circle(center: m)\n  radius(1mm) hole\n"),
        ("face(outline)", "face(outline, holes: hole)")]));
    let gone = refuted(&holed);
    assert!(gone.iter().filter(|l| l.contains("missing")).count() == 4, "{gone:?}");
    for (was, now, said) in [("depth: 2mm", "depth: 6.5mm", "up.depth = 6.5 mm"),
                             ("depth: 2mm", "depth: 0mm", "up.depth = 0 mm"),
                             ("die: 2mm", "die: 0mm", "up.die = 0 mm")] {
        let bad = refuted(&read(&with(BEAD, &[(was, now)])));
        assert!(bad.iter().any(|l| l.contains(said)), "{now}: {bad:?}");
    }
}

/// The metal between a bend's flanges and a face square to its bisector, `deep` from the corner they
/// meet in, short of the bend's own round `r`: cut across at each distance `u` from the corner, as
/// long there as the flanges are apart, or as the round is past them, and as broad as a section
/// `wide` at the face, its sides leaning out by `lean`, their edges there rounded by `edge`.
fn between(deep: f64, wide: f64, edge: f64, lean: f64, half: f64, r: f64) -> f64 {
    let middle = r / half.sin(); // the round's own, from the corner
    let clear = middle - r * half.sin(); // where it leaves the flanges
    let turn = deep - edge; // the edges' rounds, about here
    let steps = 200_000;
    let du = deep / steps as f64;
    (0..steps).map(|i| {
        let u = (i as f64 + 0.5) * du;
        let long = if u >= clear {
            2.0 * u * half.tan()
        } else {
            2.0 * (r * r - (u - middle).powi(2)).max(0.0).sqrt()
        };
        let side = |u: f64| wide / 2.0 + (deep - u) * lean.tan();
        let broad = if u <= turn + edge * lean.sin() {
            side(u)
        } else {
            side(turn) - edge / lean.cos() + (edge * edge - (u - turn).powi(2)).sqrt()
        };
        2.0 * broad * long * du
    }).sum()
}

/// What a gusset with a sharp foot adds to the bend it is pressed across, through `angle` (degrees)
/// to the inside radius `r`: its rib, less what its hole takes, the punch's faces `T` behind it.
fn gusset(deep: f64, wide: f64, punch: f64, lean: f64, angle: f64, r: f64) -> f64 {
    let (half, lean) = ((180.0 - angle).to_radians() / 2.0, lean.to_radians());
    let rib = between(deep, wide, punch + T, lean, half, r);
    // the same rounds' centres, so the same flat, and `T` in square to each side
    let inner = wide + 2.0 * T * lean.tan() - 2.0 * T / lean.cos();
    rib - between(deep - T + T / half.sin(), inner, punch, lean, half, r + T)
}

/// A gusset holds what is worked here as its foot's radius goes to nothing, whichever way and however
/// far its bend turns and whether or not its sides lean, and the foot's own metal goes as its radius
/// squared; with `bent: 0` it adds nothing.
#[test]
fn a_gusset_holds_the_metal_between_its_faces() {
    for (angle, down, r, deep, wide, punch, lean) in [
        (90.0f64, 0, 3.0, 8.0, 8.0, 1.0, 0.0), (90.0, 1, 3.0, 8.0, 8.0, 1.0, 0.0),
        (90.0, 0, 3.0, 8.0, 8.0, 1.0, 15.0), (60.0, 0, 2.0, 6.0, 10.0, 2.0, 0.0),
        (120.0, 1, 2.0, 9.0, 7.0, 1.0, 10.0),
    ] {
        let at = |die: f64| volume(&with(GUSSET, &[
            ("angle: 90deg, r: 3mm, of: steel", &format!("angle: {angle}deg, r: {r}mm, of: steel, down: {down}")),
            ("depth: 8mm, width: 8mm, punch: 1mm, die: 1mm",
             &format!("depth: {deep}mm, width: {wide}mm, punch: {punch}mm, die: {die}mm, side: {lean}deg"))]),
            "rib.body");
        let bend = angle.to_radians() * T * T * 40.0 * (0.5 - 0.44);
        let sharp = PLATE + bend + gusset(deep, wide, punch, lean, angle, r);
        let (least, half, whole) = (at(0.01) - sharp, at(0.5) - sharp, at(1.0) - sharp);
        assert!((0.0..3e-3).contains(&least), "{angle} {down} {lean}: {least}");
        assert!((3.4..4.8).contains(&(whole / half)), "{angle} {down} {lean}: {half} {whole}");
    }
    let bent = volume(&with(GUSSET, &[("                        of: steel)", "of: steel, bent: 0)")]), "rib.body");
    assert!((bent - PLATE - PI / 2.0 * T * T * 40.0 * 0.06).abs() <= 1e-8 * PLATE, "{bent}");
}

/// Gauss's points and weights on `[0, 1]`, twelve of them, in `parts` equal parts.
fn gauss(parts: usize) -> Vec<(f64, f64)> {
    const HALF: [(f64, f64); 6] = [
        (0.1252334085114689, 0.2491470458134028), (0.3678314989981802, 0.2334925365383548),
        (0.5873179542866175, 0.2031674267230659), (0.7699026741943047, 0.1600783285433462),
        (0.9041172563704749, 0.1069393259953184), (0.9815606342467192, 0.0471753363865118)];
    let n = parts as f64;
    (0..parts).flat_map(|i| HALF.iter().flat_map(move |&(x, w)| [-x, x].map(|x|
        ((i as f64 + 0.5 + 0.5 * x) / n, 0.5 * w / n)))).collect()
}

/// What the foot's radius `die` adds to a gusset with a sharp foot (`gusset`'s numbers): the metal a
/// ball of that radius leaves between the rib and the inside of the bend.  Worked without the solids.
/// About the bend's axis, `d` toward the corner along its bisector, `e` across that and `y` along the
/// fold, the ball's centre runs `die` off both: off the sheet, two lines and an arc of `r - die`;
/// off the rib, a line along its sloping face, an arc about its long edge's and a line along its
/// side.  Every point of the foot is on one ray from the nearest centre, square to that path, so the
/// foot is the sum over the path of `(1 - rho k.u) rho` along each ray, from `die` out to the
/// first of the two it meets.  A quarter of it, four times over.
fn foot(deep: f64, wide: f64, punch: f64, lean: f64, angle: f64, r: f64, die: f64) -> f64 {
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let unit = |a: [f64; 3]| a.map(|x| x / dot(a, a).sqrt());
    let (half, lean, edge) = (angle.to_radians() / 2.0, lean.to_radians(), punch + T);
    let ((sh, ch), (sl, cl)) = (half.sin_cos(), lean.sin_cos());
    let flat = wide / 2.0 - edge * (PI / 4.0 - lean / 2.0).tan();
    let top = r / ch - deep;
    let (mid, q, g) = (top + edge, r - die, edge + die);
    // the centre's path off the sheet at `s` along it from the bisector: where, which way, its bend
    let along = |s: f64| if s <= q * half {
        let (sa, ca) = (s / q).sin_cos();
        ([q * ca, q * sa], [-sa, ca], [-ca / q, -sa / q])
    } else {
        let t = s - q * half;
        ([q * ch - t * sh, q * sh + t * ch], [-sh, ch], [0.0; 2])
    };
    // and off the rib, how far out it is at `d`, with its first two derivatives
    let turn = mid - g * sl;
    let out = |d: f64| if d >= turn {
        (flat + g * cl + (d - turn) * sl / cl, sl / cl, 0.0)
    } else {
        let f = mid - d;
        let w = (g * g - f * f).sqrt();
        (flat + w, f / w, -1.0 / w - f * f / w.powi(3))
    };
    // how far a ray from `c` along `u` goes to the sheet, and to the rib
    let sheet = |c: [f64; 3], u: [f64; 3]| {
        let mut best = f64::INFINITY;
        let (a, b) = (u[0] * u[0] + u[1] * u[1], c[0] * u[0] + c[1] * u[1]);
        let t = (-b + (b * b - a * (c[0] * c[0] + c[1] * c[1] - r * r)).max(0.0).sqrt()) / a;
        let (d, e) = (c[0] + t * u[0], c[1] + t * u[1]);
        if e.abs() * ch <= d * sh + 1e-14 { best = t; }
        for s in [1.0, -1.0] {
            let v = ch * u[0] + s * sh * u[1];
            let t = (r - ch * c[0] - s * sh * c[1]) / v;
            let past = -sh * (c[0] + t * u[0]) + s * ch * (c[1] + t * u[1]);
            if v > 0.0 && past >= -1e-14 { best = best.min(t); }
        }
        best
    };
    let rib = |c: [f64; 3], u: [f64; 3]| {
        let mut best = f64::INFINITY;
        let v = -sl * u[0] + cl * u[2];
        let t = (edge + sl * (c[0] - mid) - cl * (c[2] - flat)) / v;
        if v < 0.0 && t > 0.0 && cl * (c[0] + t * u[0] - mid) + sl * (c[2] + t * u[2] - flat) >= 0.0 {
            best = t;
        }
        let t = (top - c[0]) / u[0];
        if u[0] > 0.0 && t > 0.0 && (c[2] + t * u[2]).abs() <= flat { best = best.min(t); }
        for s in [1.0, -1.0] {
            let (d, y) = (c[0] - mid, s * c[2] - flat);
            let (a, b, k) = (u[0] * u[0] + u[2] * u[2], d * u[0] + s * y * u[2], d * d + y * y - edge * edge);
            if b >= 0.0 || b * b < a * k { continue; }
            let t = (-b - (b * b - a * k).sqrt()) / a;
            let (d, y) = (d + t * u[0], y + s * t * u[2]);
            if d * cl + y * sl <= 1e-13 && y >= -1e-13 { best = best.min(t); }
        }
        best
    };
    let across = |c: [f64; 3], k: [f64; 3], ns: [f64; 3]| {
        let nr = if c[0] >= turn { [sl, 0.0, -cl] } else if c[2] <= flat { [1.0, 0.0, 0.0] } else {
            unit([mid - c[0], 0.0, flat - c[2]])
        };
        let w = dot(ns, nr).acos();
        let on = unit(std::array::from_fn(|i| nr[i] - dot(ns, nr) * ns[i]));
        let ray = |x: f64| -> [f64; 3] { std::array::from_fn(|i| x.cos() * ns[i] + x.sin() * on[i]) };
        // where the ray to the sheet and the one to the rib are as long
        let (mut lo, mut hi) = (0.0, w);
        for _ in 0..60 {
            let m = (lo + hi) / 2.0;
            if sheet(c, ray(m)) < rib(c, ray(m)) { lo = m } else { hi = m }
        }
        let sum = |a: f64, b: f64, reach: &dyn Fn([f64; 3], [f64; 3]) -> f64| gauss(6).iter().map(|&(x, g)| {
            let u = ray(a + (b - a) * x);
            let t = reach(c, u);
            g * (b - a) * ((t * t - die * die) / 2.0 - dot(k, u) * (t.powi(3) - die.powi(3)) / 3.0)
        }).sum::<f64>();
        sum(0.0, lo, &sheet) + sum(lo, w, &rib)
    };
    // the path in parts, each smooth: round the bend, along the flange, and where the rib's side
    // gives way to its long edge's round; then half the sloping face
    let end = q * half + (q * ch - (top - die)) / sh;
    let mut parts = vec![0.0, q * half, end];
    if q * ch > turn { parts.push(q * half + (q * ch - turn) / sh); } else if q > turn { parts.push(q * (turn / q).acos()); }
    parts.sort_by(f64::total_cmp);
    let mut sum = 0.0;
    for ab in parts.windows(2) {
        for (w, g) in gauss(12) {
            // (the path turns to run along the sloping face at `end`, its rate there past bound)
            let s = ab[1] - (ab[1] - ab[0]) * w * w;
            let (p, t, k) = along(s);
            let (y, y1, y2) = out(p[0]);
            let (v, a) = ([t[0], t[1], y1 * t[0]], [k[0], k[1], y2 * t[0] * t[0] + y1 * k[0]]);
            let n = dot(v, v);
            let bend: [f64; 3] = std::array::from_fn(|i| (a[i] - dot(a, v) / n * v[i]) / n);
            let ns = if s <= q * half { [-k[0] * q, -k[1] * q, 0.0] } else { [ch, sh, 0.0] };
            sum += g * 2.0 * w * (ab[1] - ab[0]) * n.sqrt() * across([p[0], p[1], y], bend, ns);
        }
    }
    let p = along(end).0;
    4.0 * (sum + flat * across([p[0], p[1], flat / 2.0], [0.0; 3], [ch, sh, 0.0]))
}

/// A gusset's foot fills what its ball leaves (`foot`), up to a ball nearly as wide as the bend
/// (#1771: its centre round an arc of 0.75, the field's search for the nearest centre gave up a hair
/// short of it and read a nearer one's metal as none; round an arc of a twentieth of the bend's, it
/// swung for good at the join of the arc and the flat), its sides upright or leaning: a leaning
/// side's contact crosses the bend's seam in another section than its edge does, and its stretch of
/// the bend is cut from the roll round the whole foot.
#[test]
fn a_gussets_foot_is_what_its_ball_leaves() {
    for (angle, r, deep, wide, lean, die) in [
        (90.0, 3.0, 8.0, 8.0, 0.0, 2.0), (90.0, 3.0, 8.0, 8.0, 15.0, 2.0),
        (120.0, 5.0, 10.0, 10.0, 0.0, 4.25), (120.0, 5.0, 10.0, 10.0, 10.0, 1.5),
        (120.0, 5.0, 10.0, 10.0, 25.0, 4.75), (90.0, 3.0, 8.0, 8.0, 10.0, 2.85), (60.0, 5.0, 10.0, 10.0, 0.0, 4.75),
    ] {
        let at = |die: f64| volume(&with(GUSSET, &[
            ("angle: 90deg, r: 3mm", &format!("angle: {angle}deg, r: {r}mm")),
            ("depth: 8mm, width: 8mm, punch: 1mm, die: 1mm",
             &format!("depth: {deep}mm, width: {wide}mm, punch: 1mm, die: {die}mm, side: {lean}deg"))]),
            "rib.body");
        let foot = |die: f64| foot(deep, wide, 1.0, lean, angle, r, die);
        let (got, want) = (at(die) - at(0.5), foot(die) - foot(0.5));
        assert!((got - want).abs() <= 1e-5 * want, "{angle} {r} {lean} {die}: {got} {want}");
    }
}

/// The roundest foot a gusset claims it can have is built, at any size and turn of its bend.
#[test]
fn a_gusset_as_round_at_its_foot_as_it_claims_is_built() {
    for r in [1.0, 3.0, 5.0] {
        for angle in [60, 90, 120] {
            volume(&with(GUSSET, &[
                ("angle: 90deg, r: 3mm", &format!("angle: {angle}deg, r: {r}mm")),
                ("depth: 8mm, width: 8mm, punch: 1mm, die: 1mm",
                 &format!("depth: 10mm, width: 10mm, punch: 1mm, die: {}mm", 0.95 * r))]), "rib.body");
        }
    }
}

/// What a gusset cannot be is refuted in its own numbers: too narrow to keep a flat between its
/// rounds, too shallow to clear the bend's, with no round at its foot or one the bend is tighter
/// than; and one that runs past the end of a flange, off the side of the sheet by its foot alone, or
/// that is nowhere on the bend.  One too shallow is not pressed at all.
#[test]
fn a_gusset_that_cannot_be_pressed_is_refuted() {
    for (was, now, said) in [("width: 8mm", "width: 6mm", "rib.width = 6 mm"),
                             ("width: 8mm", "width: 5mm", "rib.width = 5 mm"),
                             ("depth: 8mm", "depth: 2mm", "rib.depth = 2 mm"),
                             ("die: 1mm", "die: 0mm", "rib.die = 0 mm"),
                             ("die: 1mm", "die: 2.9mm", "rib.die = 2.9 mm"),
                             ("die: 1mm", "die: 3mm", "rib.die = 3 mm"),
                             ("die: 1mm,", "die: 1mm, side: -5deg,", "rib.side = -5 deg")] {
        let e = read(&with(GUSSET, &[(was, now)]));
        let bad: Vec<String> = e.value_claims.iter().filter(|c| !c.holds)
            .map(|c| gcs_core::report::value_claim_text(e.sketch.units, c)).collect();
        assert!(bad.len() == 1 && bad[0].contains(said), "{now}: {bad:?}");
    }
    let shallow = solved(&with(GUSSET, &[("depth: 8mm", "depth: 2mm")]));
    let (as_is, bend) = (built(&shallow, "rib.body").0.solid, built(&shallow, "one.body").0.solid);
    assert!((props::volume(&as_is) - props::volume(&bend)).abs() < 1e-9);

    let along = |y: &str| [("  mid midpoint fold\n", format!("  fix((0mm, {y}mm)) mid\n"))];
    for (y, on) in [("14.9", true), ("15.5", false), ("40", false)] {
        let [(was, now)] = along(y);
        let e = solved(&with(GUSSET, &[(was, &now)]));
        let bad = refuted(&e);
        assert_eq!(bad.is_empty(), on, "{y}: {bad:?}");
        assert!(bad.iter().all(|l| l.contains("off_sheet")), "{y}: {bad:?}");
    }
    let past = refuted(&solved(&with(GUSSET, &[("depth: 8mm", "depth: 40mm")])));
    assert!(past.len() == 1 && past[0].contains("off_sheet"), "{past:?}");
}
