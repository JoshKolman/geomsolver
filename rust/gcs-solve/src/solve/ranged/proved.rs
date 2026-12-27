//! **A claim of every point of a curve, or of some, proved** (§9.7, #1669): `claim every q in path:
//! q distance(<= 2mm) l`.  Its reading is a stated bound's (`ranged`): where it comes nearest to
//! breaking, or to holding.  What a claim adds is that **nothing between the places read is taken
//! on trust**: the curve is enclosed a stretch at a time, the bound's measure read over what holds
//! the stretch, and a stretch over which it is not told is halved.
//!
//! - **`every`** holds where every stretch keeps the bound, and is refuted by one place that breaks
//!   it.
//! - **`some`** holds at one place, itself enclosed, and is refuted where every stretch breaks it.
//! - **Neither told, it is open**, with why and where, and is no claim that holds.
//!
//! It is judged to the tolerance a stated bound is (`bound_tol`), so a band the drawing was moved to
//! keep holds, claimed.  The curve and what it is measured from stand where the drawing has them,
//! the doubles it is held in.

use super::{domain, put, Along, Place};
use crate::constraints::{Arg, Bound, CKind, Constraint};
use crate::enclosure::{self, between, block, Ranged};
use crate::interval::Iv;
use crate::kernels::Kernel;
use crate::model::{CurveBody, EntKind, EntRef, Sketch};
use crate::path::Path;
use crate::solve::bounds::{bound_tol, reads_angle};
use crate::vocab::Cmp;

/// Stretches a curve is first cut in, and the most it is ever.
const FIRST: usize = 16;
const MOST: usize = 1 << 15;

/// The narrowest stretch, over the whole curve.
const LEAST: f64 = 1.0 / (1u64 << 26) as f64;

/// What a claim along a curve came to.
#[derive(Clone, Debug, PartialEq)]
pub enum Outcome {
    /// It holds: of every point proved, or at a point proved.
    Holds,
    /// It does not: at one place, or, of some, anywhere.
    Broken,
    /// It is not told, and why.
    Open(String),
}

/// A claim along a curve, judged: by its constraint, with the place it comes nearest to breaking, or
/// to holding — of one that is open, the place it is not told at.
#[derive(Clone, Debug)]
pub struct Judged {
    pub id: u32,
    pub outcome: Outcome,
    pub place: Option<Place>,
}

/// Every claim of the drawing along a curve, judged where it stands.
pub fn judge(sk: &Sketch) -> Vec<Judged> {
    sk.constraints.iter().filter(|c| c.claim && c.ranged.is_some())
        .map(|c| {
            let (outcome, place) = one(sk, c);
            Judged { id: c.id, outcome, place }
        })
        .collect()
}

fn one(sk: &Sketch, c: &Constraint) -> (Outcome, Option<Place>) {
    let open = |why: &str, at| (Outcome::Open(why.to_string()), at);
    let (Some(r), Some(mut along)) = (c.ranged, Along::new(sk, c)) else {
        return open("the curve is not read", None);
    };
    // where it has a point, and whether it has one at every place read: that a march stops is no
    // proof there is none, so it refutes nothing
    let places = along.near();
    let gap = places.iter().any(|p| !p.reading.is_finite());
    let near = places.into_iter().filter(|p| p.reading.is_finite())
        .max_by(|p, q| p.over.total_cmp(&q.over));
    let Some(near) = near else { return open("the curve has no point found on it", None) };
    let tol = if reads_angle(c) { bound_tol(sk) / sk.extent() } else { bound_tol(sk) };
    // one place is enough to refute what holds of all
    if r.every && !(near.over <= tol) {
        return (Outcome::Broken, Some(near));
    }
    if gap && (r.every || near.over > tol) {
        return open("the curve has no point somewhere along it", Some(near));
    }
    let mut proof = match Measure::of(sk, &mut along, near) {
        Ok(m) => m,
        Err(why) => return open(&why, Some(near)),
    };
    let told = with_curve(sk, r.on, |curve| {
        if !r.every && near.over <= tol {
            // and one to prove what holds of some
            let at = curve.over(near.at, near.at, None).and_then(|s| proof.past(&s));
            return match at {
                Some([_, most]) if most <= tol => (Outcome::Holds, near),
                _ => (Outcome::Open("it is not enclosed there".into()), near),
            };
        }
        whole(&mut along, curve, &mut proof, tol, r.every, near)
    });
    match told {
        Ok((outcome, at)) => (outcome, Some(at)),
        Err(why) => open(&why, Some(near)),
    }
}

/// The whole curve gone over, from its start: whether every stretch keeps the bound (`every`), or
/// every stretch breaks it.
fn whole(along: &mut Along, curve: &mut dyn Curve, m: &mut Measure, tol: f64, every: bool,
         near: Place) -> (Outcome, Place) {
    let Some((a, b)) = domain(&along.sk, along.r.on) else {
        return (Outcome::Open("the curve is not read".into()), near);
    };
    let mut cuts: Vec<f64> = (0..=FIRST).map(|k| a + (b - a) * k as f64 / FIRST as f64).collect();
    cuts[FIRST] = b;
    cuts.extend(curve.knots().into_iter().filter(|&u| u > a && u < b));
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let mut left: Vec<[f64; 2]> = cuts.windows(2).rev().map(|w| [w[0], w[1]]).collect();
    let mut last: Option<block::Cell> = None;
    let mut read = 0;
    while let Some([from, to]) = left.pop() {
        read += 1;
        let stretch = curve.over(from, to, last.as_ref());
        let past = stretch.as_ref().and_then(|s| m.past(s));
        if past.is_some_and(|[least, most]| if every { most <= tol } else { least > tol }) {
            last = stretch.and_then(|s| s.cell);
            continue;
        }
        let mid = 0.5 * (from + to);
        let at = along.at(mid);
        // read here though not where it was sampled, one place tells
        if at.over.is_finite() && (at.over > tol) == every {
            if every {
                return (Outcome::Broken, at);
            }
            if curve.over(mid, mid, None).and_then(|s| m.past(&s))
                .is_some_and(|[_, most]| most <= tol) {
                return (Outcome::Holds, at);
            }
        }
        if read >= MOST || to - from <= LEAST * (b - a) || !(from < mid && mid < to) {
            let why = match (at.over.is_finite(), past) {
                (false, _) => "the curve has no point there",
                (true, None) => "the curve is not enclosed there",
                (true, Some(_)) => "it comes too near its edge there to be told",
            };
            return (Outcome::Open(why.into()), at);
        }
        left.push([mid, to]);
        left.push([from, mid]);
    }
    (if every { Outcome::Holds } else { Outcome::Broken }, near)
}

/* -- the measure -------------------------------------------------------------------------- */

/// A number of the bound's columns as the point it is read at moves: `held + by·(x − about)`, to
/// within `slack`, a rounding of it.
struct Column {
    held: f64,
    by: [f64; 3],
    slack: f64,
}

/// What the bound measures, by the row it would state with its number nought.
struct Measure {
    kn: Kernel,
    consts: Vec<f64>,
    about: [f64; 3],
    cols: Vec<Column>,
    /// What the row reads.
    reads: Reads,
    bound: Bound,
    lo: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Reads {
    /// the measure, or the measure turned about nought
    Signed(f64),
    /// its square
    Square,
    /// how far a point stands from a line in space, squared: read apart from its kernel, whose
    /// root has no slope where the point is on the line
    FromLine { ends: bool },
    /// its cosine
    Cosine,
}

impl Measure {
    /// The bound of `along`, about where it was read; or why it is not read in intervals.
    fn of(sk: &Sketch, along: &mut Along, near: Place) -> Result<Measure, String> {
        let not = || "what it measures is not read in intervals".to_string();
        let slot = along.c.kind.dimension_slot().ok_or_else(not)?;
        let bound = along.c.bound.ok_or_else(not)?;
        let mut c = Constraint { free: None, ..along.c.clone() };
        c.args[slot] = Arg::Num(0.0);
        let about = near.point;
        // where its columns stand as the point moves: a step either way along each axis, a power
        // of two, of a drawing's size
        let step = sk.extent().max(1.0).log2().ceil().exp2();
        let q = along.r.point.i();
        let read = |along: &mut Along, x: [f64; 3]| {
            put(&mut along.sk, q, x, &along.group);
            let v: Vec<f64> =
                c.params(&along.sk).iter().map(|&p| along.sk.params[p as usize].value).collect();
            (v, c.consts(&along.sk))
        };
        let (held, consts) = read(along, about);
        let mut cols: Vec<Column> = held.iter()
            .map(|&held| Column { held, by: [0.0; 3], slack: 0.0 }).collect();
        for k in 0..3 {
            let moved = |s: f64| {
                let mut x = about;
                x[k] += s * step;
                x
            };
            let ((up, a), (down, b)) = (read(along, moved(1.0)), read(along, moved(-1.0)));
            if a != consts || b != consts {
                return Err(not());
            }
            for (col, (u, d)) in cols.iter_mut().zip(up.iter().zip(&down)) {
                col.by[k] = (u - d) / (2.0 * step);
                // on a straight line, or it is not read as one
                if (u + d - 2.0 * col.held).abs() > 1e-9 * step.max(col.held.abs()) {
                    return Err(not());
                }
            }
        }
        for col in cols.iter_mut().filter(|c| c.by != [0.0; 3]) {
            let size = about.iter().fold(col.held.abs(), |m, v| m.max(v.abs())).max(step);
            col.slack = 64.0 * f64::EPSILON * size;
        }
        let kn = c.kernel_in(&along.sk);
        let reads = match c.kind {
            CKind::Distance | CKind::Distance3 => Reads::Square,
            CKind::PointLine3 => Reads::FromLine { ends: true },
            CKind::PointAxisDistance => Reads::FromLine { ends: false },
            CKind::Angle3 => Reads::Cosine,
            _ => {
                // the row less its number, whichever way round it is written
                let at = |d: f64| {
                    let mut c = c.clone();
                    c.args[slot] = Arg::Num(d);
                    (kn.n_res == 1).then(|| c.residual(&along.sk, &held)[0])
                };
                let turn = at(1.0).zip(at(0.0)).map(|(a, b)| a - b).ok_or_else(not)?;
                if (turn.abs() - 1.0).abs() > 1e-6 {
                    return Err(not());
                }
                Reads::Signed(-turn.signum())
            }
        };
        let lo = along.c.args[slot].num();
        let m = Measure { kn, consts, about, cols, reads, bound, lo };
        // read at the place in floats and in intervals, it is one number
        let there = m.reading(&about.map(|x| Ranged::held(Iv::point(x))), None).ok_or_else(not)?;
        let grain = 1e-6 * if reads == Reads::Cosine { 1.0 } else { sk.extent() };
        let same = there.lo() - grain <= near.reading && near.reading <= there.hi() + grain;
        same.then_some(m).ok_or_else(not)
    }

    /// The row, or its square, over the point `x`.
    fn row(&self, x: &[Ranged; 3]) -> Option<Ranged> {
        let v: Vec<Ranged> = self.cols.iter().map(|c| {
            let mut v = Ranged::held(Iv::point(c.held) + between(-c.slack, c.slack));
            for k in (0..3).filter(|&k| c.by[k] != 0.0) {
                let off = x[k] - Ranged::held(Iv::point(self.about[k]));
                let by = Iv::point(c.by[k]);
                v = v + Ranged { v: off.v * by, d: off.d * by };
            }
            v
        }).collect();
        if let Reads::FromLine { ends } = self.reads {
            if v.len() < 9 {
                return None;
            }
            let e: [Ranged; 3] =
                std::array::from_fn(|k| if ends { v[6 + k] - v[3 + k] } else { v[6 + k] });
            let w: [Ranged; 3] = std::array::from_fn(|k| v[k] - v[3 + k]);
            let cross: [Ranged; 3] = std::array::from_fn(|k| {
                let (i, j) = ((k + 1) % 3, (k + 2) % 3);
                w[i] * e[j] - w[j] * e[i]
            });
            let size = |a: [Ranged; 3]| a[0].square() + a[1].square() + a[2].square();
            return Some(size(cross) / size(e));
        }
        Some(enclosure::rows(&self.kn, &v, &self.consts)?[0])
    }

    /// What it measures over the point `x`, where it is by the mean value from the point `mid`, a
    /// step `du` of the parameter away.
    fn reading(&self, x: &[Ranged; 3], from: Option<([Iv; 3], Iv)>) -> Option<Iv> {
        let r = self.row(x)?;
        let mut v = r.v;
        if let Some((mid, du)) = from {
            let there = self.row(&mid.map(Ranged::held))?.v + r.d * du;
            if there.bounds().is_some() {
                v = v.meet(there);
            }
        }
        let [lo, hi] = v.bounds()?;
        Some(match self.reads {
            Reads::Signed(s) => v.times(s),
            Reads::Square | Reads::FromLine { .. } => {
                between(lo.max(0.0).sqrt().next_down().max(0.0), hi.max(0.0).sqrt().next_up())
            }
            Reads::Cosine => {
                use crate::fmath::Det;
                // the number nought, whose cosine is one; an arc cosine to a rounding or so
                let at = |c: f64| (c + 1.0).clamp(-1.0, 1.0).dacos();
                let slack = 8.0 * f64::EPSILON;
                // steep at either end, where a rounding of the cosine is a root of it
                let loose = |c: f64| if (c + 1.0).abs() > 1.0 - 1e-12 { 2e-6 } else { slack };
                between(at(hi) - loose(hi), at(lo) + loose(lo))
            }
        })
    }

    /// The least and the most the bound is past its edge by over a stretch.
    fn past(&mut self, s: &Stretch) -> Option<[f64; 2]> {
        let m = self.reading(&s.all, Some((s.middle, s.du)))?;
        let (lo, hi) = match self.bound.cmp {
            Cmp::Ge => (self.lo, f64::INFINITY),
            Cmp::Le => (f64::NEG_INFINITY, self.lo),
            Cmp::In => (self.lo, self.bound.hi.unwrap_or(self.lo)),
        };
        let most = (lo - m.lo()).max(m.hi() - hi).next_up();
        let least = (lo - m.hi()).max(m.lo() - hi).next_down();
        debug_assert!(most.is_nan() || most >= least);
        Some([least, most])
    }
}

/* -- the curve ---------------------------------------------------------------------------- */

/// A stretch of the curve: its points over it with how they move, the point at its middle, how far
/// from there the parameter runs, and the block it is traced by enclosed.
struct Stretch {
    all: [Ranged; 3],
    middle: [Iv; 3],
    du: Iv,
    cell: Option<block::Cell>,
}

/// A curve over stretches of its parameter.
trait Curve {
    /// The stretch, on the branch `last` was on where it is known; `None` where it is not enclosed.
    fn over(&mut self, from: f64, to: f64, last: Option<&block::Cell>) -> Option<Stretch>;
    /// Where the curve is one polynomial and then another: a stretch is of one.
    fn knots(&self) -> Vec<f64>;
}

/// How far from the middle of a stretch the parameter runs.
fn about([from, to]: [f64; 2]) -> (f64, Iv) {
    let mid = if from == to { from } else { 0.5 * (from + to) };
    (mid, between((from - mid).next_down(), (to - mid).next_up()))
}

/// One read by a formula of its parameter, and one traced.
struct Read<F: Fn(Ranged) -> Option<[Ranged; 3]>> {
    at: F,
    knots: Vec<f64>,
}

impl<F: Fn(Ranged) -> Option<[Ranged; 3]>> Curve for Read<F> {
    fn over(&mut self, from: f64, to: f64, _: Option<&block::Cell>) -> Option<Stretch> {
        let (mid, du) = about([from, to]);
        let all = (self.at)(Ranged::along(between(from, to)))?;
        let middle = (self.at)(Ranged::held(Iv::point(mid)))?.map(|x| x.v);
        Some(Stretch { all, middle, du, cell: None })
    }
    fn knots(&self) -> Vec<f64> {
        self.knots.clone()
    }
}

struct Traced<'a, const N: usize, F: Fn([Ranged; N]) -> [Ranged; 3]> {
    block: block::Block<'a>,
    /// the point the block traces, in space
    lift: F,
}

impl<const N: usize, F: Fn([Ranged; N]) -> [Ranged; 3]> Curve for Traced<'_, N, F> {
    fn over(&mut self, from: f64, to: f64, last: Option<&block::Cell>) -> Option<Stretch> {
        let cell = self.block.over(from, to, last)?;
        if last.is_some_and(|l| !self.block.follows(l, &cell)) {
            return None;
        }
        let all = (self.lift)(cell.point());
        let middle = (self.lift)(cell.middle().map(Ranged::held)).map(|x| x.v);
        Some(Stretch { all, middle, du: about([from, to]).1, cell: Some(cell) })
    }
    fn knots(&self) -> Vec<f64> {
        Vec::new()
    }
}

/// `ask` of curve `on`, read in intervals; or why it is not.
fn with_curve<T>(sk: &Sketch, on: EntRef, ask: impl FnOnce(&mut dyn Curve) -> T)
    -> Result<T, String> {
    let held = |v: f64| Ranged::held(Iv::point(v));
    if on.kind == EntKind::Traced {
        if let Path::Traced { k, theta, .. } = Path::read(sk, on)? {
            let block = crate::traced::enclosed(&k, &theta)?;
            return Ok(ask(&mut Traced { block, lift: |x: [Ranged; 3]| x }));
        }
    }
    if on.kind != EntKind::Curve {
        let path = Path::read(sk, on)?;
        let knots = path.spans();
        return Ok(ask(&mut Read { at: |u| path.over(u), knots }));
    }
    // drawn in a plane: a ring's copy where the curve it copies is, turned
    let b = sk.curve_view(on.i()).map_or_else(crate::plane::Basis::page, |v| sk.basis(v));
    let (i, turn) = match sk.curve_turn(on.i()) {
        Some((r, t)) => (r, Some(t)),
        None => (on.i(), None),
    };
    // the turn as the two columns and the place of its map, each a rounding of a number of its size
    let map = turn.map(|t| {
        let f = sk.turn_in_view(&t);
        let (o, x, y) = (f((0.0, 0.0)), f((1.0, 0.0)), f((0.0, 1.0)));
        let of = |o: f64, p: f64| {
            let slack = 4.0 * f64::EPSILON * (1.0 + o.abs());
            Ranged::held(between(p - o - slack, p - o + slack))
        };
        [[held(o.0), of(o.0, x.0), of(o.0, y.0)], [held(o.1), of(o.1, x.1), of(o.1, y.1)]]
    });
    let lift = move |p: [Ranged; 2]| -> [Ranged; 3] {
        let [x, y] = match map {
            Some(m) => m.map(|[o, a, b]| o + p[0] * a + p[1] * b),
            None => p,
        };
        std::array::from_fn(|k| held(b.o[k]) + x * held(b.u[k]) + y * held(b.v[k]))
    };
    match &sk.curve_defs[sk.curves[i].def as usize].body {
        CurveBody::Exprs { x, y } => {
            let vars = sk.curve_vars(i, 0.0);
            let at = |u: Ranged| -> Option<[Ranged; 3]> {
                let mut boxes = vars.iter().map(|&v| Iv::point(v).0).collect::<Option<Vec<_>>>()?;
                boxes[0] = u.v.0?;
                let read = |t: &crate::tape::Tape| -> Option<Ranged> {
                    let [v, d] = crate::tape::eval_interval(&t.flat, &boxes, 0).ok()?;
                    Some(Ranged { v: Iv(Some(v)), d: Iv(Some(d)) * u.d })
                };
                Some(lift([read(x)?, read(y)?]))
            };
            Ok(ask(&mut Read { at, knots: Vec::new() }))
        }
        CurveBody::Trace(l) | CurveBody::Followed(Some(l)) => {
            let pose = sk.curve_pose(i);
            let anchor = crate::locus::Anchor { u: sk.curve_home(i), pose: pose.as_deref() };
            let block = crate::locus::enclosed(&l.flat, sk.curve_vars(i, 0.0), anchor)?;
            let mut curve = Traced { block, lift };
            let told = ask(&mut curve);
            Ok(told)
        }
        CurveBody::Followed(None) => Err("the drawing it is traced on is not read as one block of \
            equations".into()),
        CurveBody::Envelope(_) => Err("it is an envelope, which is found and not enclosed".into()),
        CurveBody::Extremal(_) => Err("it is a free curve, which is integrated and not enclosed"
            .into()),
        CurveBody::Developed(_) => Err("it is a panel's edge laid flat, which is integrated and \
            not enclosed".into()),
    }
}
