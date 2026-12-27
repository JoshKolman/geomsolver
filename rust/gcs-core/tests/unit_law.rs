//! **A document's unit names its bare numbers and nothing more** (#61 §3, §3.3): with every length
//! carrying its own unit, the document reads, solves and is judged the same under `unit mm` and
//! `unit in`, its numbers a 25.4th as many.
//!
//! A bare number is a length only where a slot takes it for one, since two operands never mix
//! (`Dim::fits`, `Dim::agree`).  So a document is brought to that form by giving each expression
//! that fills a slot its unit wherever the elaborator takes it so, which the document's own unit
//! cannot tell from the bare number.
//!
//! What is compared is what is said (each diagnostic's code), the starts where every one is given,
//! and the solution where the drawing leaves no freedom.
//!
//! **And its parts' files are what they are in either** ([0.383]): a document's modules stay as they
//! are written, in millimetres, whatever the document is in; and so do the components of a document
//! put, as they are written, in a file of their own (`parted`).

use std::collections::{BTreeMap, BTreeSet};

use gcs_core::model::{EntKind, Sketch, SolidDef, SolidE};
use gcs_core::program::{elaborate, Elaborated};
use gcs_core::solid::ApproximationPolicy;
use gcs_core::syntax::{Program, StmtKind};
use gcs_core::units::Dim;
use gcs_core::{modules, solve, syntax};
use crate::guarantees::{held_of, sampled};

/// The expressions `text` fills a slot with, outermost: what stands after an opening bracket, a
/// comma, a colon, `:=` or a comparison, up to where it closes.  Those that are a number alone come
/// first, so a name takes its unit from what it is defined as and not from each of its uses.
fn slots(text: &str) -> Vec<(usize, usize)> {
    let b = text.as_bytes();
    let (mut out, mut i) = (Vec::new(), 0);
    while i < b.len() {
        if b[i..].starts_with(b"//") {
            i = text[i..].find('\n').map_or(b.len(), |k| i + k);
            continue;
        }
        let opens = matches!(b[i], b'(' | b',' | b':' | b'=' | b'<' | b'>');
        let groups = b[i] == b'(' && groups(text, i);
        i += 1;
        if !opens || groups || matches!(b.get(i), Some(b'=')) {
            continue;
        }
        let from = i + text[i..].len() - text[i..].trim_start_matches(' ').len();
        let (mut depth, mut to) = (0, from);
        while to < b.len() {
            match b[to] {
                b'(' => depth += 1,
                b')' if depth == 0 => break,
                b')' => depth -= 1,
                b',' | b']' | b'}' | b'{' | b'=' | b'<' | b'>' | b':' if depth == 0 => break,
                b'\n' => break,
                b'/' if b[to..].starts_with(b"//") => break,
                b' ' if b[to..].starts_with(b" hint(") && depth == 0 => break,
                _ => {}
            }
            to += 1;
        }
        // (what stands before a colon is a slot's name)
        let label = b.get(to) == Some(&b':') && b.get(to + 1) != Some(&b'=');
        let said = text[from..to].trim_end();
        if !label && said.chars().any(|c| c.is_alphanumeric()) && !said.contains('"') {
            out.push((from, from + said.len()));
        }
    }
    let number = |&(a, z): &(usize, usize)| text[a..z].parse::<f64>().is_ok();
    let (mut first, rest): (Vec<_>, Vec<_>) = out.into_iter().partition(number);
    first.extend(rest);
    first
}

/// Whether the bracket at `at` is arithmetic's own, and opens no slot: `2 * (a + b)`, `sin(…)`.  A
/// place is written in one too, `== (0, 1)`, by its comma.
fn groups(text: &str, at: usize) -> bool {
    let before = text[..at].trim_end();
    let word = before.rsplit(|c: char| !(c.is_alphanumeric() || c == '_')).next().unwrap_or("");
    if ["sin", "cos", "tan", "sqrt", "abs", "min", "max", "asin", "acos", "atan", "atan2", "hypot"]
        .contains(&word) {
        return true;
    }
    let (mut depth, mut comma) = (0, false);
    for c in text[at + 1..].bytes() {
        match c {
            b'(' => depth += 1,
            b')' if depth == 0 => break,
            b')' => depth -= 1,
            b',' if depth == 0 => comma = true,
            _ => {}
        }
    }
    word.is_empty() && !comma && before.ends_with(['+', '-', '*', '/', '=', '(', ','])
}

/// `text` with each expression at `at` said in `unit`.
fn said_in(text: &str, at: &[(usize, usize)], unit: &str) -> String {
    let mut at = at.to_vec();
    at.sort();
    let mut out = text.to_string();
    for &(a, z) in at.iter().rev() {
        let with = match text[a..z].parse::<f64>() {
            Ok(_) => format!("{}{unit}", &text[a..z]),
            Err(_) => format!("({}) * 1{unit}", &text[a..z]),
        };
        out.replace_range(a..z, &with);
    }
    out
}

/// `text` read beside the modules `like` links, where it parses.
fn read(text: &str, like: &Program) -> Option<Elaborated> {
    let (mut p, errs) = syntax::parse(text);
    if !errs.is_empty() || !modules::relink(&mut p, like).is_empty() {
        return None;
    }
    Some(elaborate(&p))
}

fn values(sk: &Sketch) -> Vec<f64> {
    sk.params.iter().map(|p| p.value).collect()
}

/// `text` with every length it writes bare given `unit`, the document's own.
fn stated(text: &str, prog: &Program, e: &Elaborated, unit: &str) -> String {
    let same = |at: &[(usize, usize)]| {
        read(&said_in(text, at, unit), prog).is_some_and(|x| {
            let codes = |e: &Elaborated| e.diags.iter().map(|d| d.code.as_str()).collect::<Vec<_>>();
            let (a, b) = (values(&e.sketch), values(&x.sketch));
            codes(&x) == codes(e) && x.sketch.constraints.len() == e.sketch.constraints.len()
                && a.len() == b.len()
                && a.iter().zip(&b).all(|(p, q)| (p - q).abs() <= 1e-9 * (1.0 + p.abs()))
        })
    };
    let mut held: Vec<(usize, usize)> = Vec::new();
    let all = slots(text);
    let all = all.into_iter().filter(|&(a, _)| !silent(text, a));
    let (said, all): (Vec<_>, Vec<_>) = all.partition(|&(a, z)| has_unit(&text[a..z]));
    let numbers = all.iter().take_while(|&&(a, z)| text[a..z].parse::<f64>().is_ok()).count();
    settle(all[..numbers].to_vec(), &mut held, &same);
    // a name is a length once what it is defined as is: then what it is in has its unit, and only
    // the numbers it is added to want one
    let mut known: BTreeSet<&str> = held.iter().chain(&said)
        .filter_map(|h| defines(text, h.0)).collect();
    let mut rest = all[numbers..].to_vec();
    rest.sort();
    for at in rest {
        let said = &text[at.0..at.1];
        if known.iter().any(|n| mentions(said, n)) {
            settle(terms(text, at), &mut held, &same);
            known.extend(defines(text, at.0));
        } else {
            let had = held.len();
            settle(vec![at], &mut held, &same);
            if held.len() > had {
                known.extend(defines(text, at.0));
            }
        }
    }
    said_in(text, &held, unit)
}

/// `group` taken into `held` where the document stays the `same`, else by halves.
fn settle(group: Vec<(usize, usize)>, held: &mut Vec<(usize, usize)>,
          same: &impl Fn(&[(usize, usize)]) -> bool) {
    let mut asked = vec![group];
    while let Some(group) = asked.pop() {
        // (an expression within one that has its unit)
        let group: Vec<_> = group.into_iter()
            .filter(|g| !held.iter().any(|h| g.0 < h.1 && h.0 < g.1)).collect();
        let nested = group.iter().enumerate()
            .any(|(i, g)| group[..i].iter().any(|h| g.0 < h.1 && h.0 < g.1));
        if group.is_empty() {
            continue;
        }
        let tried: Vec<_> = held.iter().chain(&group).copied().collect();
        if !nested && same(&tried) {
            *held = tried;
        } else if group.len() > 1 {
            let (a, b) = group.split_at(group.len() / 2);
            asked.push(b.to_vec());
            asked.push(a.to_vec());
        }
    }
}

/// Whether a number in `text` carries a unit of length: `80mm`, `1' 6"`.
fn has_unit(text: &str) -> bool {
    let b = text.as_bytes();
    (1..b.len()).any(|i| b[i - 1].is_ascii_digit() && (b[i] == b'\''
        || b[i].is_ascii_alphabetic() && !["deg", "rad", "grad"].iter().any(|u| text[i..].starts_with(u))))
}

/// The name `text` defines by what stands at `at`: `w` of `w := 80`.
fn defines(text: &str, at: usize) -> Option<&str> {
    let line = &text[text[..at].rfind('\n').map_or(0, |k| k + 1)..at];
    let name = line.trim_end().strip_suffix(":=")?.trim().rsplit([' ', '{', ';']).next()?;
    (!name.is_empty()).then_some(name)
}

fn mentions(text: &str, name: &str) -> bool {
    text.split(|c: char| !(c.is_alphanumeric() || c == '_')).any(|w| w == name)
}

/// Whether what stands at `at` is no length and would not say so: a contact's place `t`, a
/// meshing's `lag`, a copy's index, and a `param` of no type, which is what its number is.
fn silent(text: &str, at: usize) -> bool {
    let before = &text[..at];
    let line = &before[before.rfind('\n').map_or(0, |k| k + 1)..];
    ["t ==", "lag =="].iter().any(|slot| before.trim_end().ends_with(slot))
        || line.rfind('[') > line.rfind(']')
        || line.trim_start().starts_with("param ") && line.trim_end().ends_with(":=")
        || defines(text, at).is_some_and(|n| indexes(text, n))
}

/// Whether `text` counts copies by `name`: `ti[name]`.
fn indexes(text: &str, name: &str) -> bool {
    text.split('[').skip(1).any(|t| mentions(t.split(']').next().unwrap_or(""), name))
}

/// The numbers written in a sum within `text[a..z]`.
fn terms(text: &str, (a, z): (usize, usize)) -> Vec<(usize, usize)> {
    let b = text.as_bytes();
    let mut out = Vec::new();
    let mut i = a;
    while i < z {
        let number = b[i].is_ascii_digit()
            && !(i > 0 && (b[i - 1].is_ascii_alphanumeric() || b"_.".contains(&b[i - 1])));
        if !number {
            i += 1;
            continue;
        }
        let mut to = i;
        while to < z && (b[to].is_ascii_digit() || b[to] == b'.') {
            to += 1;
        }
        let before = text[a..i].trim_end().chars().last();
        let after = text[to..z].trim_start().chars().next();
        let sum = |c: Option<char>| matches!(c, Some('+' | '-'));
        let edge = |c: Option<char>| matches!(c, None | Some('+' | '-' | '(' | ')' | ','));
        if (sum(before) || sum(after)) && edge(before) && edge(after) {
            out.push((i, to));
        }
        i = to.max(i + 1);
    }
    out
}

/// Where the points stand and how large the circles and arcs are, in millimetres.  (An axis's
/// second point is its direction, one of the document's unit away.)
fn lengths(e: &Elaborated, sk: &Sketch) -> BTreeMap<String, Vec<f64>> {
    let mm = sk.units.mm_per();
    e.map.said_each().into_iter().filter_map(|(r, n)| {
        let towards = n.strip_suffix(".p2").and_then(|a| e.map.ent_named(a));
        let at = match r.kind {
            EntKind::Point if towards.is_some_and(|a| a.kind == EntKind::Axis) => return None,
            EntKind::Point => sk.world_point(r.i()).to_vec(),
            EntKind::Circle | EntKind::Arc => {
                sk.own_params(r).iter().map(|&p| sk.params[p as usize].value).collect()
            }
            _ => return None,
        };
        Some((n, at.into_iter().map(|v| v * mm).collect()))
    }).collect()
}

/// How large the solids are and where they reach, and where the curves start and end, in
/// millimetres: what a number no relation holds comes to.
fn extents(e: &Elaborated, sk: &Sketch) -> BTreeMap<String, Vec<f64>> {
    let mm = sk.units.mm_per();
    e.map.said_each().into_iter().filter_map(|(r, n)| {
        let at = match r.kind {
            EntKind::Solid => match sk.evaluated_solid(r.i(), ApproximationPolicy::Report) {
                Ok(s) => {
                    let b = s.world_bounds();
                    if b.is_empty() {
                        return None;
                    }
                    [[s.volume().cbrt(), 0.0, 0.0], b.lo, b.hi].concat()
                }
                Err(_) => Vec::new(),
            },
            EntKind::Curve => {
                let line = sk.curve_polyline(r.i());
                // (a curve refused on its way has no line)
                [line.first()?, line.last()?].iter().flat_map(|p| [p.0, p.1]).collect()
            }
            EntKind::Traced => sk.traced[r.i()].over.iter().filter(|o| o.dim == Dim::LENGTH)
                .flat_map(|o| o.span()).collect(),
            _ => return None,
        };
        Some((n, at.into_iter().map(|v| v * mm).collect()))
    }).collect()
}

fn apart(a: &BTreeMap<String, Vec<f64>>, b: &BTreeMap<String, Vec<f64>>, tol: f64)
    -> Option<String> {
    let size = a.values().flatten().fold(1.0f64, |m, v| m.max(v.abs()));
    if a.len() != b.len() {
        return Some(format!("names {} things and not {}", b.len(), a.len()));
    }
    a.iter().find_map(|(n, v)| {
        let w = &b[n];
        let near = v.len() == w.len() && v.iter().zip(w).all(|(x, y)| (x - y).abs() <= tol * size);
        (!near).then(|| format!("puts `{n}` at {w:?} mm and not {v:?}"))
    })
}

fn in_inches(name: &str, prog: &Program, e: &Elaborated) -> Option<String> {
    let text = prog.text();
    if !text.contains("unit mm\n") {
        return None;
    }
    let mm = stated(text, prog, e, "mm");
    let inches = mm.replacen("unit mm\n", "unit in\n", 1);
    let show = |why: String| match std::env::var("SHOW") {
        Ok(n) if n == name => format!("{why}\n{inches}"),
        _ => why,
    };
    match (read(&mm, prog), read(&inches, prog)) {
        (Some(a), Some(b)) => other_in_inches(&a, &b, text.contains("scenario "), false).map(show),
        _ => Some("does not read with its lengths' units written".into()),
    }
}

/// How `b`, in inches, is another drawing than `a`, in millimetres; `meshed` where a mesh is
/// solved, and `built` to compare the solids too.
fn other_in_inches(a: &Elaborated, b: &Elaborated, meshed: bool, built: bool)
    -> Option<String> {
    let codes = |e: &Elaborated| e.diags.iter()
        .map(|d| format!("{} {}", d.code.as_str(), d.message)).collect::<Vec<_>>();
    let (ca, cb) = (codes(a), codes(b));
    // (a plain number of a part's file read for a length is refused in a drawing of another unit:
    // `tests/part_units.rs`)
    if cb.iter().any(|m| m.contains("is a plain number of a file in `mm`")) {
        return None;
    }
    if ca.iter().map(|c| &c[..4]).ne(cb.iter().map(|c| &c[..4])) {
        let new: Vec<_> = cb.iter().filter(|m| !ca.contains(m)).take(2).collect();
        return Some(format!("says {new:?} in inches, {} and not {}", cb.len(), ca.len()));
    }
    // (what is given no start stands at one of the core's own, a number of the document's unit,
    // and another start may read it: a document that leaves one unsaid is held to its solution)
    let starts = |e: &Elaborated| lengths(e, &e.sketch);
    let (sa, sb) = (starts(a), starts(b));
    let unsaid = sa.iter().filter_map(|(n, v)| Some((v, sb.get(n)?))).any(|(v, w)| {
        v.iter().zip(w).any(|(x, y)| *x != 0.0 && (y - x * 25.4).abs() <= 1e-9 * y.abs())
    });
    if let Some(m) = (!unsaid).then(|| apart(&sa, &sb, 1e-9)).flatten() {
        return Some(format!("starts otherwise in inches: {m}"));
    }
    let (mut ka, mut kb) = (a.sketch.clone(), b.sketch.clone());
    let (ra, rb) = (solve::solve(&mut ka, Default::default()),
                    solve::solve(&mut kb, Default::default()));
    if ra.success != rb.success {
        return Some(format!("solves: {} in inches and not {}", rb.success, ra.success));
    }
    if !ra.success {
        return None;
    }
    // (a drawing solved against a mesh is where it is to the mesh's own error)
    let tol = if meshed { 1e-3 } else { 1e-6 };
    let other = apart(&lengths(a, &ka), &lengths(b, &kb), tol)
        .or_else(|| {
            let (mut x, mut y) = built.then(|| (extents(a, &ka), extents(b, &kb)))?;
            x.retain(|n, _| y.contains_key(n));
            y.retain(|n, _| x.contains_key(n));
            apart(&x, &y, 1e-3)
        })?;
    // (one with a freedom left rests where the solve's shortest steps leave it, and a step weighs a
    // length in the document's unit against a direction in none)
    if gcs_core::diagnose::diagnose(&mut ka, Default::default()).dof > 0 {
        return None;
    }
    Some(format!("solved in inches, {other}"))
}

/// The document with its components, words and interfaces in a file of their own, `parts`, as they
/// are written, beside the numbers of the document they may read; `None` where it has none, or
/// where they do not stand there (a body reading what the drawing draws).
fn parted(prog: &Program, e: &Elaborated) -> Option<(Program, Elaborated)> {
    let text = prog.text();
    let root = prog.components.len() - 1;
    let mut taken: Vec<_> = prog.components[..root].iter().filter(|c| c.module.is_none())
        .filter_map(|c| Some((c.span, c.name.as_ref()?.text.clone())))
        .chain(prog.words.iter().filter(|w| w.module.is_none())
            .map(|w| (w.span, w.word.text.clone())))
        .chain(prog.interfaces.iter().filter(|i| i.module.is_none())
            .map(|i| (i.span, i.name.text.clone())))
        .collect();
    if taken.is_empty() {
        return None;
    }
    taken.sort_by_key(|t| t.0.lo);
    let uses: String = text.lines().filter(|l| l.starts_with("use ")).map(|l| format!("{l}\n"))
        .collect();
    let numbers: String = prog.root().body.iter().filter_map(|st| match &st.kind {
        StmtKind::Param(d) if d.input.is_none() && !d.name.text.starts_with('#') => {
            Some(format!("{} := {}\n", d.name.text, d.text))
        }
        _ => None,
    }).collect();
    let (mut rest, mut parts) = (text.to_string(), String::new());
    for (span, _) in &taken {
        parts += &format!("{}\n", &text[span.lo as usize..span.hi as usize]);
    }
    for (span, _) in taken.iter().rev() {
        rest.replace_range(span.lo as usize..span.hi as usize, "");
    }
    let names: BTreeSet<&str> = taken.iter().map(|t| t.1.as_str()).collect();
    let names = names.into_iter().collect::<Vec<_>>().join(", ");
    let rest = rest.replacen("unit mm\n", &format!("unit mm\nuse parts ({names})\n"), 1);
    let parts = format!("unit mm\n{uses}{numbers}{parts}");
    let (mut p, errs) = syntax::parse(&rest);
    let linked = modules::link(&mut p, &mut |name| match name {
        "parts" => Some(parts.clone()),
        _ => prog.module_text(name).or_else(|| gcs_core::library::resolve(name)),
    });
    if !errs.is_empty() || !linked.is_empty() {
        return None;
    }
    let x = elaborate(&p);
    let codes = |e: &Elaborated| e.diags.iter().map(|d| d.code.as_str()).collect::<Vec<_>>();
    (codes(&x) == codes(e)).then_some((p, x))
}

/// `in_inches`, of the document `parted`.
fn of_parts(name: &str, prog: &Program, e: &Elaborated) -> Option<String> {
    let Some((p, x)) = parted(prog, e) else {
        return std::env::var("SHOW").is_ok().then(|| "is not parted".into());
    };
    in_inches(name, &p, &x)
}

/// `text` using the library's words from files that are no library's, so theirs are a part's too:
/// `std.place` is `words_place`.
fn own_words(text: &str) -> String {
    ["place", "motion", "measures", "shapes"].iter().fold(text.to_string(), |t, w| {
        t.replace(&format!("std.{w}"), &format!("words_{w}"))
    })
}

/// `text[lo..hi]` taken out, what is after it standing where it stood.
fn blank(text: &mut String, lo: usize, hi: usize) {
    text.replace_range(lo..hi, &" ".repeat(hi - lo));
}

/// **A document whole in a part's file is itself in a drawing in inches**: what it draws in the
/// body of one component of a file in millimetres, beside its own definitions and its numbers, so
/// each slot it fills with a bare number is a part's.
fn whole(name: &str, prog: &Program, e: &Elaborated) -> Option<String> {
    let text = prog.text();
    let skip = |why: &str| std::env::var("SHOW").is_ok()
        .then(|| format!("is left out: {why}"));
    let unit = |u: &str| text.contains(&format!("unit {u}\n"));
    if ["m", "cm", "in", "ft"].iter().any(|u| unit(u)) || e.program.root().body.is_empty() {
        return skip("another unit");
    }
    let root = prog.components.len() - 1;
    let mut apart: Vec<(syntax::Span, Option<String>)> = prog.components[..root].iter()
        .filter(|c| c.module.is_none() && c.name.is_some()).map(|c| (c.span, None))
        .chain(prog.words.iter().filter(|w| w.module.is_none()).map(|w| (w.span, None)))
        .chain(prog.interfaces.iter().filter(|i| i.module.is_none()).map(|i| (i.span, None)))
        .collect();
    for st in &prog.root().body {
        match &st.kind {
            StmtKind::Param(d) if d.over().is_none() && !d.name.text.starts_with('#') => {
                apart.push((st.span, Some(format!("{} := {}", d.name.text, d.text))));
            }
            StmtKind::Unit(_) => apart.push((st.span, Some(String::new()))),
            _ => {}
        }
    }
    apart.sort_by_key(|t| std::cmp::Reverse(t.0.lo));
    let (mut body, mut file) = (text.to_string(), Vec::new());
    for (span, said) in apart {
        let (lo, hi) = (span.lo as usize, span.hi as usize);
        file.push(said.unwrap_or_else(|| text[lo..hi].to_string()));
        blank(&mut body, lo, hi);
    }
    file.reverse();
    // what a part shows itself in stands in the body with the rest
    if let Some(p) = prog.preview {
        let (lo, hi) = (p.lo as usize, p.hi as usize);
        if let Some(open) = body.get(lo..hi).and_then(|t| t.find('{')) {
            blank(&mut body, hi - 1, hi);
            blank(&mut body, lo, lo + open + 1);
        }
    }
    let (uses, body): (Vec<_>, Vec<_>) = body.lines().partition(|l| l.starts_with("use "));
    let parts = format!("{}\n{}\ncomponent Whole() {{\n{}\n}}\n", uses.join("\n"),
                        file.join("\n"), body.join("\n"));
    let read = |unit: &str| {
        let (mut p, errs) = syntax::parse(
            &format!("unit {unit}\nuse parts (Whole)\nwhole := Whole()\n"));
        assert!(errs.is_empty());
        let linked = modules::link(&mut p, &mut |name| match name {
            "parts" => Some(own_words(&parts)),
            _ => match name.strip_prefix("words_") {
                Some(file) => gcs_core::library::resolve(&format!("std.{file}")),
                None => prog.module_text(name).or_else(|| gcs_core::library::resolve(name)),
            }.map(|t| own_words(&t)),
        });
        linked.is_empty().then(|| elaborate(&p)).ok_or(linked)
    };
    let (a, b) = match (read("mm"), read("in")) {
        (Ok(a), Ok(b)) => (a, b),
        (Err(m), _) | (_, Err(m)) => return skip(&m[0].message),
    };
    // (what only a document says, a scenario or an input, is no part's)
    let faults = |e: &Elaborated| e.diags.iter().map(|d| d.code.as_str()).collect::<Vec<_>>();
    // (a definition's freedoms and its rows past them are counted against it, E108 and E109, and it
    // is drawn: what is compared is the drawing)
    let own = |c: &&str| !["E108", "E109"].contains(c);
    if faults(&a).iter().filter(|c| own(c)).ne(faults(e).iter()) {
        return skip(&a.diags.first().map_or(String::new(), |d| d.message.clone()));
    }
    let meshed = text.contains("scenario ");
    // (a sweep is meshed to a tolerance of the document's unit, and takes its time)
    let swept = |s: &SolidE| matches!(s.def, SolidDef::Swept { .. } | SolidDef::Family { .. });
    let built = !a.sketch.solids.iter().any(swept);
    other_in_inches(&a, &b, meshed, built).map(|why| match std::env::var("SHOW") {
        Ok(n) if n == name => format!("{why}\n{parts}"),
        _ => why,
    })
}

#[test]
fn a_document_whole_in_a_part_is_itself_in_inches() {
    held_of(sampled, whole);
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow tier, minutes: the heavy documents")]
fn every_document_whole_in_a_part_is_itself_in_inches() {
    held_of(|at, name| !sampled(at, name), whole);
}

#[test]
fn a_documents_parts_are_themselves_in_inches() {
    held_of(sampled, of_parts);
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow tier, minutes: the heavy documents")]
fn every_documents_parts_are_themselves_in_inches() {
    held_of(|at, name| !sampled(at, name), of_parts);
}

#[test]
fn a_document_in_inches_is_the_document() {
    held_of(sampled, in_inches);
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow tier, a quarter of an hour: the heavy documents")]
fn every_document_in_inches_is_the_document() {
    // (which of their numbers are lengths takes an hour to ask of these two, whose modules are many:
    // each is held `whole`)
    let dear = ["benchy/benchy.sv", "shaft_drive/drive.sv"];
    held_of(|at, name| !sampled(at, name) && !dear.contains(&name), in_inches);
}
