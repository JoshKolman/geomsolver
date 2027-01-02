//! **A few rows of a drawing with what they read, as a drawing of its own** (#1986): what a part
//! of a drawing, tied to the rest by nothing it moves, is solved in, at the cost of the part and
//! not of the drawing it stands in.
//!
//! Everything a solve of the rows reads comes along in the order the drawing holds it — so the
//! rows, the unknowns and every sum over either come in the order they would, and the part solved
//! here comes to the same bits as solved where it stands — and nothing else does.  What a solve
//! reads of the whole drawing comes as what it comes to: how wide the drawing is, as two points at
//! its corners; that an axis's place is read by a row solved elsewhere, as a row carried for it;
//! and the stated orientations the part moves or that are broken, which fail a solve wherever they
//! stand.

use std::collections::{BTreeMap, BTreeSet};

use super::*;
use crate::constraints::{Arg, CKind, Constraint};

/// A part of a drawing as a drawing (`Excerpts::of`).
pub struct Excerpt {
    pub sk: Sketch,
    /// Which of the drawing's numbers each of its own is; those past the last are its alone.
    pub params: Vec<u32>,
    /// How many of its points are the drawing's: those past them are how wide the rest of it is.
    pub points: usize,
}

/// **A drawing to take excerpts of**: what each needs to be found without walking the drawing,
/// read once and kept as the parts solved are written back (`Excerpts::write`).
pub struct Excerpts {
    /// The first of the rows carried for the place they give an axis, by axis.
    placing: BTreeMap<u32, usize>,
    /// The numbers worked out from others, and those worked out from each.  Those not yet worked
    /// out as the drawing stands are by the first solve of it (`unsettled`).
    derived: BTreeMap<u32, Derivation>,
    unsettled: BTreeSet<u32>,
    follows: BTreeMap<u32, Vec<u32>>,
    /// The copies of each axis that is turned, mirrored: where it stands is read where theirs is.
    copies: BTreeMap<u32, Vec<u32>>,
    /// The points' coordinates in order, and of each number the points it is a coordinate of.
    spread: [BTreeSet<(i64, u32)>; 2],
    points: BTreeMap<u32, Vec<(usize, u32)>>,
    /// The point each twin is of, itself among them.
    twin: BTreeMap<usize, usize>,
    /// The stated orientations, each with the points it names and every number it is read from;
    /// those each number is read by; and those broken as the drawing stands.
    orientations: Vec<(String, [usize; 3])>,
    oriented: BTreeMap<u32, Vec<usize>>,
    broken: BTreeSet<usize>,
    /// Whether a circle's gauge is taken again after each solve (`Sketch::retake_round_gauges`).
    gauged: bool,
}

/// What an excerpt holds, by the drawing's own numbering.
#[derive(Default)]
struct Held {
    of: BTreeMap<EntKind, BTreeSet<u32>>,
    lifts: BTreeSet<u32>,
    params: BTreeSet<u32>,
    next: Vec<EntRef>,
}

impl Held {
    fn entity(&mut self, kind: EntKind, i: u32) {
        if self.of.entry(kind).or_default().insert(i) {
            self.next.push(EntRef::new(kind, i as usize));
        }
    }

    fn has(&self, kind: EntKind, i: u32) -> bool {
        self.of.get(&kind).is_some_and(|s| s.contains(&i))
    }

    fn list(&self, kind: EntKind) -> Vec<u32> {
        self.of.get(&kind).into_iter().flatten().copied().collect()
    }

    /// Everything `next` reads, and what that reads; `None` where something is of a kind no
    /// excerpt holds.
    fn close(&mut self, sk: &Sketch, from: &Excerpts) -> Option<()> {
        while let Some(e) = self.next.pop() {
            match e.kind {
                EntKind::Point => {
                    let p = &sk.points[e.i()];
                    self.params.extend([p.x, p.y].into_iter().chain(p.z));
                    for f in p.plane.into_iter().chain(p.chart) {
                        self.entity(EntKind::Frame, f);
                    }
                    if let Some(k) = sk.lift_of(e.i()) {
                        self.lifts.insert(k as u32);
                        self.params.extend(sk.lifts[k].x);
                    }
                }
                EntKind::Line => {
                    let l = &sk.lines[e.i()];
                    self.entity(EntKind::Point, l.p1);
                    self.entity(EntKind::Point, l.p2);
                }
                EntKind::Circle => {
                    let c = &sk.circles[e.i()];
                    self.entity(EntKind::Point, c.center);
                    self.params.insert(c.radius);
                    self.round(c.round.as_ref());
                }
                EntKind::Arc => {
                    let a = &sk.arcs[e.i()];
                    for p in [a.center, a.start, a.end] {
                        self.entity(EntKind::Point, p);
                    }
                    self.params.insert(a.radius);
                    self.round(a.round.as_ref());
                }
                EntKind::Axis => {
                    let a = &sk.axes[e.i()];
                    self.params.extend(a.d.into_iter().chain(a.a));
                }
                EntKind::Frame => {
                    let Some(c) = &sk.frames[e.i()].chart else { continue };
                    self.params.extend(c.o);
                    for k in c.axes() {
                        self.entity(EntKind::Axis, k);
                    }
                    self.entity(EntKind::Point, c.origin);
                }
                _ => return None,
            }
        }
        // (what a number is worked out from is never itself worked out)
        let bases: Vec<u32> = self.params.iter().filter_map(|q| from.derived.get(q))
            .flat_map(|d| d.terms.iter().map(|t| t.0)).collect();
        self.params.extend(bases);
        Some(())
    }

    fn round(&mut self, round: Option<&RoundIn>) {
        let Some(r) = round else { return };
        self.entity(EntKind::Frame, r.plane);
        for &p in r.ties.iter().flatten() {
            self.entity(EntKind::Point, p);
        }
        if let Some((n, g)) = r.normal {
            self.entity(n.kind, n.idx);
            self.entity(EntKind::Axis, g);
        }
    }
}

/// Where `i` stands in a list in order.
fn place(of: &[u32], i: u32) -> Option<u32> {
    of.binary_search(&i).ok().map(|k| k as u32)
}

/// `v` as a number that orders as it does.
fn ordered(v: f64) -> i64 {
    let b = v.to_bits() as i64;
    b ^ (((b >> 63) as u64) >> 1) as i64
}

fn unordered(k: i64) -> f64 {
    f64::from_bits((k ^ (((k >> 63) as u64) >> 1) as i64) as u64)
}

/// What a number worked out from others comes to (`Sketch::settle_derivation`).
fn worked_out(sk: &Sketch, d: &Derivation) -> f64 {
    d.terms.iter().fold(0.0, |v, &(b, w)| v + w * sk.params[b as usize].value) + d.plus
}

impl Excerpts {
    /// Of `sk`, whose rows are `rows`; `None` where its rows read it in a way no excerpt says.
    pub fn new(sk: &Sketch, rows: &[Constraint]) -> Option<Excerpts> {
        let whole = |c: &Constraint| c.bound.is_some() || c.over.is_some() || c.ranged.is_some();
        if rows.iter().any(whole) {
            return None;
        }
        let mut placing = BTreeMap::new();
        for (i, c) in rows.iter().enumerate().filter(|(_, c)| c.carried) {
            for r in c.axes_placed_by() {
                placing.entry(r as u32).or_insert(i);
            }
        }
        let derived: BTreeMap<u32, Derivation> =
            sk.derived().into_iter().map(|d| (d.param, d)).collect();
        let mut follows: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
        for d in derived.values() {
            for &(b, _) in &d.terms {
                follows.entry(b).or_default().push(d.param);
            }
        }
        let unsettled: BTreeSet<u32> = derived.values()
            .filter(|d| worked_out(sk, d).to_bits() != sk.params[d.param as usize].value.to_bits())
            .map(|d| d.param).collect();
        let mut copies: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
        for (c, r) in sk.turns.iter().map(|t| (t.copy, t.rep))
            .chain(sk.mirrors.iter().map(|m| (m.copy, m.rep)))
            .filter(|(c, _)| c.kind == EntKind::Axis)
        {
            copies.entry(r.idx).or_default().push(c.idx);
        }
        let mut points: BTreeMap<u32, Vec<(usize, u32)>> = BTreeMap::new();
        let mut spread: [BTreeSet<(i64, u32)>; 2] = Default::default();
        for (i, p) in sk.points.iter().enumerate() {
            for (k, q) in [p.x, p.y].into_iter().enumerate() {
                points.entry(q).or_default().push((k, i as u32));
                spread[k].insert((ordered(sk.params[q as usize].value), i as u32));
            }
        }
        let twin = sk.twins.iter()
            .flat_map(|(&p, ts)| std::iter::once(p).chain(ts.iter().copied()).map(move |t| (t, p)))
            .collect();
        let gauged = sk.circles.iter().map(|c| &c.round).chain(sk.arcs.iter().map(|a| &a.round))
            .any(|r| r.as_ref().is_some_and(|r| r.normal.is_some()));
        let mut all = Excerpts {
            placing, derived, unsettled, follows, copies, spread, points, twin, orientations: Vec::new(),
            oriented: BTreeMap::new(), broken: BTreeSet::new(), gauged,
        };
        for key in sk.orientations.keys() {
            // (one naming no points is read by nothing)
            let Some(t) = crate::solve::orientation_triangle(sk, key) else { continue };
            let mut held = Held::default();
            all.triangle(sk, &mut held, t);
            held.close(sk, &all)?;
            for q in held.params {
                all.oriented.entry(q).or_default().push(all.orientations.len());
            }
            all.orientations.push((key.clone(), t));
        }
        // (one the whole drawing is measured by moves under the first solve, which no excerpt says)
        let measured = |q: &u32| all.points.contains_key(q) || all.oriented.contains_key(q);
        if all.unsettled.iter().any(measured) {
            return None;
        }
        all.broken = all.broken_now(sk);
        Some(all)
    }

    /// The orientations broken as the drawing stands.
    fn broken_now(&self, sk: &Sketch) -> BTreeSet<usize> {
        if self.orientations.is_empty() {
            return BTreeSet::new();
        }
        let broken: BTreeSet<String> = crate::solve::orientations_broken(sk).into_iter().collect();
        (0..self.orientations.len()).filter(|&i| broken.contains(&self.orientations[i].0))
            .collect()
    }

    /// An orientation's three points, each with its twins.
    fn triangle(&self, sk: &Sketch, held: &mut Held, t: [usize; 3]) {
        for p in t {
            held.entity(EntKind::Point, p as u32);
            if let Some((&of, ts)) = self.twin.get(&p).and_then(|of| sk.twins.get_key_value(of)) {
                held.entity(EntKind::Point, of as u32);
                for &t in ts {
                    held.entity(EntKind::Point, t as u32);
                }
            }
        }
    }

    /// **The rows `own` of `rows`, moving the numbers `free`, as a drawing**, `sk` as it stands;
    /// `None` where one of them reads what no excerpt holds — a curve, a solid, a motion, a number
    /// of the document's own — and is solved where it stands.
    pub fn of(
        &self, sk: &Sketch, rows: &[Constraint], own: &[usize], free: &BTreeSet<u32>,
    ) -> Option<Excerpt> {
        let mut held = Held::default();
        for &i in own {
            let c = &rows[i];
            if c.soft || c.free.is_some() || c.along.is_some() || c.witness.is_some() {
                return None;
            }
            for a in &c.args {
                match a {
                    Arg::Ent(e) => held.entity(e.kind, e.idx),
                    Arg::Param(q) => {
                        held.params.insert(*q);
                    }
                    Arg::Num(_) | Arg::Int(_) | Arg::Bool(_) | Arg::Str(_) | Arg::Expr(_) => {}
                    _ => return None,
                }
            }
        }
        held.params.extend(sk.zero);
        held.params.extend(free);
        // the orientations it may turn, or that fail it
        let mut turns = self.broken.clone();
        turns.extend(free.iter().filter_map(|q| self.oriented.get(q)).flatten());
        for &k in &turns {
            self.triangle(sk, &mut held, self.orientations[k].1);
        }
        held.close(sk, self)?;
        let [points, lines, circles, arcs, axes, frames] = [
            EntKind::Point, EntKind::Line, EntKind::Circle, EntKind::Arc, EntKind::Axis,
            EntKind::Frame,
        ].map(|k| held.list(k));
        let params: Vec<u32> = held.params.iter().copied().collect();
        let map = |e: EntRef| -> Option<EntRef> {
            let of = match e.kind {
                EntKind::Point => &points,
                EntKind::Line => &lines,
                EntKind::Circle => &circles,
                EntKind::Arc => &arcs,
                EntKind::Axis => &axes,
                EntKind::Frame => &frames,
                _ => return None,
            };
            place(of, e.idx).map(|i| EntRef::new(e.kind, i as usize))
        };
        let at = |kind: EntKind, i: u32| map(EntRef::new(kind, i as usize)).map(|e| e.idx);
        let number = |q: u32| place(&params, q);
        let three = |qs: [u32; 3]| -> Option<[u32; 3]> {
            Some([number(qs[0])?, number(qs[1])?, number(qs[2])?])
        };
        let class = Classes::default;
        let round = |r: &Option<RoundIn>| match r {
            Some(r) => r.remapped(&map).map(Some),
            None => Some(None),
        };
        let mut out = Sketch { units: sk.units, ..Sketch::default() };
        out.params = params.iter().map(|&q| {
            let p = &sk.params[q as usize];
            Param { value: p.value, fixed: p.fixed, name: String::new(), scale: p.scale }
        }).collect();
        out.zero = sk.zero.and_then(number);
        for &i in &points {
            let p = &sk.points[i as usize];
            let frame = |f: Option<u32>| f.map(|f| at(EntKind::Frame, f));
            out.points.push(PointE {
                x: number(p.x)?, y: number(p.y)?,
                z: match p.z { Some(z) => Some(number(z)?), None => None },
                plane: frame(p.plane).flatten(), chart: frame(p.chart).flatten(),
            });
        }
        for &i in &lines {
            let l = &sk.lines[i as usize];
            out.lines.push(LineE {
                p1: at(EntKind::Point, l.p1)?, p2: at(EntKind::Point, l.p2)?, class: class(),
            });
        }
        for &i in &circles {
            let c = &sk.circles[i as usize];
            out.circles.push(CircleE {
                center: at(EntKind::Point, c.center)?, radius: number(c.radius)?, class: class(),
                round: round(&c.round)?,
            });
        }
        for &i in &arcs {
            let a = &sk.arcs[i as usize];
            let [center, start, end] = [a.center, a.start, a.end].map(|p| at(EntKind::Point, p));
            out.arcs.push(ArcE {
                center: center?, start: start?, end: end?, radius: number(a.radius)?,
                class: class(), round: round(&a.round)?,
            });
        }
        for &i in &axes {
            let a = &sk.axes[i as usize];
            out.axes.push(AxisE { d: three(a.d)?, a: three(a.a)?, class: class() });
        }
        for &i in &frames {
            // what a frame rides on and what it is held along is stated by rows, not read by one
            out.frames.push(match &sk.frames[i as usize].chart {
                None => FrameE::bare(),
                Some(c) => FrameE::charted(Chart {
                    u: at(EntKind::Axis, c.u)?, v: at(EntKind::Axis, c.v)?, o: three(c.o)?,
                    origin: at(EntKind::Point, c.origin)?,
                    normal: match c.normal { Some(n) => Some(at(EntKind::Axis, n)?), None => None },
                    planar: c.planar, place: Place::Own, square: c.square, along: [None; 2],
                    stands_at: None,
                }),
            });
        }
        for &k in &held.lifts {
            let l = &sk.lifts[k as usize];
            out.lifts.push(LiftE { point: at(EntKind::Point, l.point)?, x: three(l.x)? });
        }
        for d in params.iter().filter_map(|q| self.derived.get(q)) {
            let terms = d.terms.iter().map(|&(b, w)| Some((number(b)?, w)))
                .collect::<Option<Vec<_>>>()?;
            out.rigid.push(Derivation { param: number(d.param)?, terms, plus: d.plus });
        }
        for (&p, ts) in turns.iter().flat_map(|&k| self.orientations[k].1)
            .filter_map(|p| sk.twins.get_key_value(self.twin.get(&p)?))
        {
            let to = |p: usize| at(EntKind::Point, p as u32).map(|p| p as usize);
            let ts = ts.iter().map(|&t| to(t)).collect::<Option<Vec<_>>>()?;
            out.twins.insert(to(p)?, ts);
        }
        let mut keys: Vec<String> = Vec::new();
        for &k in &turns {
            let (key, t) = &self.orientations[k];
            let to = |p: usize| at(EntKind::Point, p as u32).map(|p| p as usize);
            let key_here = crate::decompose::branch_key([to(t[0])?, to(t[1])?, to(t[2])?]);
            out.orientations.insert(key_here.clone(), sk.orientations[key]);
            keys.push(key_here);
        }
        // a choice is steered in the order of the keys, which are read as text
        if !keys.windows(2).all(|w| w[0] < w[1]) {
            return None;
        }
        // its rows, and among them, where it is first said, that an axis's place is read
        let mut kept: BTreeSet<usize> = own.iter().copied().collect();
        kept.extend(axes.iter().filter_map(|k| self.placing.get(k)));
        let mut ids: Vec<u32> = kept.iter().map(|&i| rows[i].id).collect();
        ids.sort_unstable();
        for &i in &kept {
            let c = &rows[i];
            let args: Vec<Arg> = if c.carried {
                let on: Vec<Arg> = c.axes_placed_by()
                    .filter_map(|r| at(EntKind::Axis, r as u32))
                    .map(|r| Arg::Ent(EntRef::axis(r as usize))).collect();
                vec![on[0].clone(), on[on.len() - 1].clone()]
            } else {
                c.args.iter().map(|a| match a {
                    Arg::Ent(e) => map(*e).map(Arg::Ent),
                    Arg::Param(q) => number(*q).map(Arg::Param),
                    other => Some(other.clone()),
                }).collect::<Option<Vec<_>>>()?
            };
            let mut row = Constraint::new(c.kind, args);
            if c.carried {
                row.kind = CKind::AxisCoincident;
                row.carried = true;
            }
            row.id = place(&ids, c.id)? + 1;
            row.claim = c.claim;
            row.initially = c.initially;
            // whose an intrinsic row is, no solve reads
            if c.is_intrinsic() {
                row.origin = Origin::Intrinsic(Owner::Axis(0));
            }
            out.constraints.push(row);
        }
        // and after them that the place of one is read by its copies' alone
        for k in self.read_by_copies(sk, rows, own, &axes) {
            let r = Arg::Ent(EntRef::axis(at(EntKind::Axis, k)? as usize));
            let mut row = Constraint::new(CKind::AxisCoincident, vec![r.clone(), r]);
            row.carried = true;
            row.id = out.constraints.len() as u32 + 1;
            out.constraints.push(row);
        }
        out.next_cid = out.constraints.len() as u32 + 1;
        // the rest of the drawing by how wide it is
        let end = |k: usize, last: bool| -> Option<f64> {
            let outside = |&&(v, p): &&(i64, u32)| {
                !unordered(v).is_nan() && !held.has(EntKind::Point, p)
            };
            let found = if last {
                self.spread[k].iter().rev().find(outside)
            } else {
                self.spread[k].iter().find(outside)
            };
            found.map(|&(v, _)| unordered(v))
        };
        for last in [false, true] {
            if let (Some(x), Some(y)) = (end(0, last), end(1, last)) {
                let n = out.params.len() as u32;
                for value in [x, y] {
                    out.params.push(Param { value, fixed: true, name: String::new(), scale: 1.0 });
                }
                out.points.push(PointE { x: n, y: n + 1, z: None, plane: None, chart: None });
            }
        }
        Some(Excerpt { sk: out, params, points: points.len() })
    }

    /// Those of `axes` whose place no row reads and nothing holds, but that of a copy of it, or
    /// of a copy's copy, is read or held (`Sketch::placed_axes`): in the order of the rows `own`
    /// that say where each stands.
    fn read_by_copies(
        &self, sk: &Sketch, rows: &[Constraint], own: &[usize], axes: &[u32],
    ) -> Vec<u32> {
        if self.copies.is_empty() {
            return Vec::new();
        }
        let read: BTreeSet<u32> =
            own.iter().flat_map(|&i| rows[i].axes_placed_by()).map(|r| r as u32).collect();
        let stands = |k: u32| {
            read.contains(&k) || self.placing.contains_key(&k)
                || sk.axes[k as usize].a.iter().any(|&q| sk.params[q as usize].fixed)
        };
        let by_copy = |k: u32| {
            let mut next = vec![k];
            while let Some(k) = next.pop() {
                let copies = self.copies.get(&k).into_iter().flatten().copied();
                if copies.clone().any(stands) {
                    return true;
                }
                next.extend(copies);
            }
            false
        };
        own.iter().filter(|&&i| rows[i].kind == CKind::AxisFoot)
            .map(|&i| rows[i].args[0].ent().idx)
            .filter(|k| axes.binary_search(k).is_ok() && !stands(*k) && by_copy(*k)).collect()
    }

    /// The numbers `to` written to `sk`, what an excerpt of it came to, with what is worked out
    /// from them.
    pub fn write(&mut self, sk: &mut Sketch, to: &[(u32, f64)]) {
        let mut wrote: Vec<u32> = Vec::new();
        for &(q, v) in to {
            if sk.params[q as usize].value.to_bits() != v.to_bits() {
                self.put(sk, q, v);
                wrote.push(q);
            }
        }
        let mut follow = std::mem::take(&mut self.unsettled);
        follow.extend(wrote.iter().filter_map(|q| self.follows.get(q)).flatten());
        for q in follow {
            let v = worked_out(sk, &self.derived[&q]);
            if sk.params[q as usize].value.to_bits() != v.to_bits() {
                self.put(sk, q, v);
                wrote.push(q);
            }
        }
        if self.gauged {
            sk.retake_round_gauges();
        }
        if !self.orientations.is_empty()
            && wrote.iter().any(|q| self.oriented.contains_key(q) || self.points.contains_key(q))
        {
            self.broken = self.broken_now(sk);
        }
    }

    fn put(&mut self, sk: &mut Sketch, q: u32, v: f64) {
        let was = std::mem::replace(&mut sk.params[q as usize].value, v);
        for &(k, p) in self.points.get(&q).into_iter().flatten() {
            self.spread[k].remove(&(ordered(was), p));
            self.spread[k].insert((ordered(v), p));
        }
    }
}
