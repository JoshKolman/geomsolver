//! **What a drag's move costs, over the library** (#1761): each document of `rust/examples` as it is
//! written, and with each `fix` let go in turn, one point of each statement that moves dragged aside
//! and back in small moves on the document's own plan, as the page drags, and its curves traced
//! again at each, as the page draws them.  The drags whose slowest
//! move passes 10 ms are said, the slowest first; past 50 ms the page lags behind the hand.
//!
//!     cargo run --release -p gcs-core --example drag_moves -- [part of a document's name] [lines]
//!
//! With `lines`, every line is taken out in turn and not the `fix`es alone, as somebody editing the
//! drawing leaves it.

use std::collections::BTreeSet;
use std::time::Instant;

use gcs_core::decompose::{PlanDrag, PlanSolver};
use gcs_core::model::{EntKind, EntRef};
use gcs_core::newton::Method;
use gcs_core::{diagnose, modules, program, solve, syntax};

const SAID: f64 = 10.0;
const LAGS: f64 = 50.0;
const MOVES: i32 = 12;

struct Dragged {
    slowest: f64,
    median: f64,
    start: f64,
    settled: f64,
    good: i32,
    what: String,
}

fn ms(t: Instant) -> f64 {
    t.elapsed().as_secs_f64() * 1e3
}

/// `text` elaborated and each point of it that moves dragged; `None` where it is no drawing.
fn drags(name: &str, text: &str, gone: &str) -> Option<Vec<Dragged>> {
    let path = fixtures::examples_root().join(name);
    let (mut prog, errors) = syntax::parse(text);
    let missing = modules::link(&mut prog, &mut |m: &str| {
        fixtures::module_beside(path.parent().unwrap(), name, m)
    });
    if !errors.is_empty() || !missing.is_empty() {
        return None;
    }
    let e = program::elaborate(&prog);
    let mut sk = e.sketch.clone();
    if e.errors().next().is_some() || !solve::solve(&mut sk, Default::default()).success {
        return None;
    }
    let movable = diagnose::movable(&mut sk.clone(), diagnose::NUMERIC_MAX);
    let mut seen = BTreeSet::new();
    let points: Vec<usize> = e.map.of_entity.iter()
        .filter(|(r, _)| r.kind == EntKind::Point && sk.points[r.i()].z.is_none())
        .filter(|(r, _)| sk.point_params(r.i()).iter().any(|p| movable.contains(p)))
        .filter(|(_, site)| seen.insert(site.stmt)).map(|(r, _)| r.i()).collect();
    Some(points.into_iter().map(|p| {
        let mut at = sk.clone();
        let mut plan = PlanSolver::new(&at, true);
        plan.solve(&mut at, 1e-9, true, Method::DogLeg);
        let ((x, y), step) = (at.point_xy(p), 0.004 * at.extent());
        let t0 = Instant::now();
        let mut d = PlanDrag::on(&mut at, &mut plan, p, x, y, None, 0.05);
        let (start, mut good) = (ms(t0), 0);
        let mut took: Vec<f64> = (1..=MOVES).map(|k| {
            let far = step * (MOVES / 2 - (k - MOVES / 2).abs()) as f64;
            let t0 = Instant::now();
            good += d.move_to(&mut at, Some(&plan.plan), x + far, y + 0.6 * far).success as i32;
            for c in 0..at.curves.len() {
                at.curve_polyline(c);
            }
            ms(t0)
        }).collect();
        let t0 = Instant::now();
        d.settle(&mut at);
        let settled = ms(t0);
        took.sort_by(f64::total_cmp);
        let who = e.map.said(EntRef::point(p)).unwrap_or_else(|| format!("point {p}"));
        Dragged { slowest: took[took.len() - 1], median: took[took.len() / 2], start,
                  settled, good,
                  what: format!("{name}{gone}: {who}") }
    }).collect())
}

fn main() {
    let only = std::env::args().nth(1).unwrap_or_default();
    let every = std::env::args().nth(2).as_deref() == Some("lines");
    let mut all = Vec::new();
    for name in fixtures::example_names().into_iter().filter(|n| n.contains(&only)) {
        let text = std::fs::read_to_string(fixtures::examples_root().join(&name)).unwrap();
        let taken = |l: &str| {
            let l = l.trim();
            l.starts_with("fix(") || every && !l.is_empty() && !l.starts_with("//")
        };
        let gone = text.lines().enumerate().filter(|(_, l)| taken(l)).map(|(i, _)| Some(i));
        for gone in std::iter::once(None).chain(gone) {
            let kept: String = text.lines().enumerate()
                .map(|(i, l)| if Some(i) == gone { "\n".into() } else { format!("{l}\n") }).collect();
            let said = gone.map_or(String::new(), |i| {
                format!(" without `{}`", text.lines().nth(i).unwrap().trim())
            });
            let t0 = Instant::now();
            let found = drags(&name, &kept, &said).unwrap_or_default();
            let most = found.iter().fold(0.0, |m: f64, d| m.max(d.slowest));
            eprintln!("{name}{said}: {} drags in {:.1} s, {most:.1} ms at most", found.len(),
                      ms(t0) / 1e3);
            all.extend(found);
        }
    }
    all.sort_by(|a, b| b.slowest.total_cmp(&a.slowest));
    let past = |most: f64| all.iter().filter(|d| d.slowest > most).count();
    println!("{} drags; {} past {SAID} ms at the slowest move, {} past {LAGS} ms",
             all.len(), past(SAID), past(LAGS));
    println!("{:>9}{:>9}{:>9}{:>9}   good  drag", "slowest", "median", "start", "let go");
    for d in all.iter().take_while(|d| d.slowest > SAID) {
        println!("{:9.1}{:9.1}{:9.1}{:9.1}  {:>2}/{MOVES}  {}", d.slowest, d.median, d.start,
                 d.settled, d.good, d.what);
    }
}
