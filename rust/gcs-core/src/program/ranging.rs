//! **A bound at every point of a curve, or at some** (#74): `every q in path: q distance(<= 2mm)
//! l`.  The statement binds a point, says what curve it runs along, and bounds it: the point is
//! built where the curve is drawn, its membership gives the curve and states no row, and the bound
//! carries both (`constraints::Ranged`).  The point's numbers are no unknowns of the drawing.

use std::collections::BTreeMap;

use crate::constraints::{Constraint, Ranged};
use super::{Code, Diag};
use crate::ir::{Relation, Statement};
use crate::model::{EntKind, EntRef, Sketch};
use crate::syntax::{Span, StmtId};

use super::elaborate::Elab;
use super::resolve::Resolver;

/// One point a statement binds along a curve: whether every point of it is meant, where its curve
/// is written, and the curve once its membership is read — with the set it is the curve of, as the
/// source calls it, where it was bound in one, and the bounds that set's body puts on the point.
pub(super) struct Bound {
    every: bool,
    at: (Span, StmtId),
    on: Option<EntRef>,
    set: Option<String>,
    cuts: Vec<u32>,
    /// The set says which way its point turns, a cut no row states.
    turns: bool,
}

/// The points bound, by the point.
pub(super) type Ranging = BTreeMap<usize, Bound>;

/// The points the expansion says are bound along drawn curves (`Expansion::ranging`).
pub(super) fn bound(res: &Resolver, ranging: &BTreeMap<String, (bool, Span, StmtId)>) -> Ranging {
    ranging.iter()
        .filter_map(|(key, &(every, span, id))| {
            Some((res.of.get(key)?.i(), Bound { every, at: (span, id), on: None, set: None,
                cuts: Vec::new(), turns: false }))
        })
        .collect()
}

/// Whether `r` says what curve a bound point runs along: read here, and no row.
pub(super) fn member(cx: &mut Elab<'_>, r: &Relation, st: &Statement) -> bool {
    if cx.ranging.is_empty() {
        return false;
    }
    let Some(w) = r.form.written().filter(|w| w.word.text == "coincident") else { return false };
    let [q, on] = &w.ops[..] else { return false };
    let Some(q) = cx.res.entity(&cx.sk, q).filter(|q| q.kind == EntKind::Point) else {
        return false;
    };
    if cx.ranging.get(&q.i()).is_none_or(|b| b.on.is_some()) {
        return false;
    }
    let named = cx.res.entity(&cx.sk, on);
    let why = match named {
        Some(e) if e.kind.runs_along() || super::relations::traced_curve(&cx.sk, e) =>
            crate::solve::ranged::unread(&cx.sk, e),
        Some(e) if e.kind == EntKind::Solid => Some("this is a solid, and one solid within another \
            is asked in a claim, `claim every q in a: q in b`".into()),
        Some(e) => Some(format!("this is {}", super::relations::said_kind(e))),
        // said where the name is read (E101)
        None => {
            cx.ranging.remove(&q.i());
            return false;
        }
    };
    match (named, why) {
        (Some(e), None) => {
            if let Some(b) = cx.ranging.get_mut(&q.i()) {
                b.on = Some(e);
                b.set = r.used.as_ref().map(|u| u.set.clone());
            }
        }
        (_, why) => {
            // the bound it was made for is said with it, once
            cx.ranging.remove(&q.i());
            let m = format!("what holds of every point, or of some, is read along a curve — a \
                line, an arc, a circle, a spline, a curve or a trace: {}", why.unwrap_or_default());
            cx.diags.push(Diag::within(Code::E040, on.span, st.id, m));
        }
    }
    true
}

/// The point bound along a curve that `e` is, where it is one: read in another plane, it is a twin
/// of it (§6.7).
fn bound_at(cx: &Elab<'_>, e: EntRef) -> Option<usize> {
    if e.kind != EntKind::Point || cx.ranging.is_empty() {
        return None;
    }
    cx.sk.twin_group(e.i()).into_iter().find(|p| cx.ranging.contains_key(p))
}

/// Whether a relation over `args` reads a point bound along a curve.
pub(super) fn reads(cx: &Elab<'_>, args: &[crate::constraints::Arg]) -> bool {
    args.iter().any(|a| match a {
        crate::constraints::Arg::Ent(e) => bound_at(cx, *e).is_some(),
        _ => false,
    })
}

/// `c`, where it reads a point bound along a curve, made a bound along it; or why it is none.
pub(super) fn range(cx: &Elab<'_>, c: &mut Constraint) -> Result<(), String> {
    if cx.ranging.is_empty() {
        return Ok(());
    }
    let found = c.entities().into_iter().find_map(|e| bound_at(cx, e));
    let Some(q) = found else { return Ok(()) };
    if c.witness.is_some() {
        return Err("what holds of a curve's points is claimed by itself, `claim every q in path: q \
            distance(<= 2mm) l`, and not in a `claim { … }` block, which draws what it asks of"
            .into());
    }
    if c.bound.is_none() {
        return Err("what holds of a curve's points is a bound, which gives a distance or an angle \
            room — `distance(<= 2mm)`, `distance(>= 2mm)`, `distance(in: (1mm, 2mm))`: an equation \
            at every point of a curve is no statement of a drawing with so many numbers, and one \
            at some point is a point drawn on it, `q in path`".into());
    }
    let b = &cx.ranging[&q];
    // its curve is read with the bound where the bound is stated first (`settle`)
    let on = b.on.unwrap_or(EntRef::point(q));
    c.ranged = Some(Ranged { point: EntRef::point(q), on, every: b.every });
    Ok(())
}

/// Whether `r` is what a set says of a point bound in it — `every q in S: …`, `S`'s body at `q` —
/// and so no use of the set the drawing makes: the row it came to is the curve's cut, read once the
/// curve is known (`settle`).
pub(super) fn membership(cx: &mut Elab<'_>, r: &Relation, id: Option<u32>) -> bool {
    let Some(u) = r.used.as_ref().filter(|_| !cx.ranging.is_empty()) else { return false };
    let Some(q) = cx.res.entity(&cx.sk, &u.point).and_then(|e| bound_at(cx, e)) else {
        return false;
    };
    let turns = cx.came_to;
    if let Some(b) = cx.ranging.get_mut(&q) {
        b.cuts.extend(id);
        b.turns |= matches!(turns, super::set_uses::CameTo::Turn(..));
    }
    true
}

/// Whether a bound says only that a point of the line `on` is between the line's own two ends, as
/// `std.sets.Segment`'s body does of the line it draws: true of every point of the piece drawn,
/// which is what a bound of its points is read along.
fn between_its_ends(sk: &Sketch, c: &Constraint, on: EntRef) -> bool {
    use crate::constraints::{Arg, CKind};
    if on.kind != EntKind::Line || c.kind != CKind::Ordinate || !c.args.contains(&Arg::Ent(on)) {
        return false;
    }
    let Some(from) = c.entities().into_iter().find(|e| e.kind == EntKind::Point) else {
        return false;
    };
    let zero = c.kind.dimension_slot().is_some_and(|i| c.args[i].num() == 0.0);
    let Some(b) = c.bound.as_ref().filter(|b| zero && b.hi.is_none()) else { return false };
    let l = &sk.lines[on.i()];
    let is = |p: u32| sk.twin_group(p as usize).contains(&from.i());
    match b.cmp {
        crate::vocab::Cmp::Ge => is(l.p1),
        crate::vocab::Cmp::Le => is(l.p2),
        crate::vocab::Cmp::In => false,
    }
}

/// Whether what `b` runs along is the whole of a line, no set putting it between the line's two
/// ends.  A set that cuts it elsewhere is said as that.
fn runs_on(sk: &Sketch, b: &Bound, on: EntRef) -> bool {
    use crate::vocab::Cmp;
    let cuts = || sk.constraints.iter().filter(|c| b.cuts.contains(&c.id));
    let at = |cmp: Cmp| cuts().any(|c| c.bound.is_some_and(|b| b.cmp == cmp));
    on.kind == EntKind::Line && !b.turns && cuts().all(|c| between_its_ends(sk, c, on))
        && !(at(Cmp::Ge) && at(Cmp::Le))
}

/// The plane curve `on` is drawn in; `None` for one in space.
fn drawn_in(sk: &Sketch, on: EntRef) -> Option<usize> {
    if on.kind == EntKind::Curve {
        return sk.curve_view(on.i());
    }
    let mut planes = sk.children(on).into_iter().filter(|e| e.kind == EntKind::Point)
        .map(|p| sk.plane_of(p.i()));
    let first = planes.next()?;
    first.filter(|_| planes.all(|p| p == first))
}

/// Once every statement is read: each bound given its curve, and the bound points' numbers held.
/// A point bound in a set runs along the curve the set puts it on, said by the set's name; what
/// else the set says of it is where that curve is cut, which is read of a line at its own ends.
pub(super) fn settle(cx: &mut Elab<'_>) {
    for b in cx.ranging.values() {
        // **a line is the infinite line** (#1922), and no bound holds of all of that
        if let Some(l) = b.on.filter(|&l| runs_on(&cx.sk, b, l)) {
            let name = |p| cx.map.said(EntRef::point(p)).unwrap_or_else(|| "a".into());
            let line = cx.sk.lines[l.i()].clone();
            let (word, said) = (if b.every { "every" } else { "some" },
                                b.set.clone().or_else(|| cx.map.said(l)).unwrap_or_default());
            cx.diags.push(Diag::within(Code::E040, b.at.0, b.at.1, format!(
                "`{said}` is the whole of a line, which runs on both ways, and what holds of its \
                 points is asked of a piece of it: `{word} q in std.sets.Segment({}, {})` is the \
                 piece drawn", name(line.p1 as usize), name(line.p2 as usize))));
        }
        let (Some(on), Some(set)) = (b.on, &b.set) else { continue };
        let cut = b.turns || cx.sk.constraints.iter()
            .any(|c| b.cuts.contains(&c.id) && !between_its_ends(&cx.sk, c, on));
        if cut {
            cx.diags.push(Diag::within(Code::E040, b.at.0, b.at.1, format!(
                "`{set}` is part of a curve, cut where its own bounds say, and what holds of every \
                 point, or of some, is read along the whole of a curve drawn: draw the piece meant \
                 — of a line, `std.sets.Segment(a, b)`")));
        }
        cx.sk.constraints.retain(|c| !b.cuts.contains(&c.id));
        // the line `std.sets.Segment` draws is no name of the source's
        let own = cx.map.name_of(on).is_none_or(|n| n.contains('#')
            || n.strip_prefix(set.as_str()).is_some_and(|rest| rest.starts_with('.')));
        if own {
            cx.map.set_of.insert(on, set.clone());
        }
    }
    for (&q, b) in &cx.ranging {
        for i in cx.sk.own_params(EntRef::point(q)) {
            cx.sk.params[i as usize].fixed = true;
        }
        let stated = |c: &Constraint| c.ranged.is_some_and(|r| r.point == EntRef::point(q));
        // a point of a block is one of the block's plane, and stands on no curve that leaves it
        let flat = cx.sk.plane_of(q);
        let off = b.on.filter(|&on| flat.is_some() && drawn_in(&cx.sk, on) != flat);
        if let (Some(_), Some(p)) = (off, flat) {
            let plane = cx.sk.plane_name(p);
            cx.diags.push(Diag::within(Code::E040, b.at.0, b.at.1, format!(
                "this curve is not drawn in `{plane}`, whose block the statement is written in, so \
                 its points are not the block's: write the statement outside `in {plane} {{ … }}`, \
                 or in the curve's own")));
        }
        match b.on.filter(|_| off.is_none()) {
            Some(on) => {
                for r in cx.sk.constraints.iter_mut().filter(|c| stated(c))
                    .filter_map(|c| c.ranged.as_mut()) {
                    r.on = on;
                }
            }
            None => {
                // one refused in `member` is said there and is here no more: this is no curve, a set
                // whose own statements took the membership
                if off.is_none() {
                    cx.diags.push(Diag::within(Code::E040, b.at.0, b.at.1, "what holds of every \
                        point, or of some, is read along a curve — a line, an arc, a circle, a \
                        spline, a curve or a trace: this is a set, or what is in one".into()));
                }
                cx.sk.constraints.retain(|c| !stated(c));
            }
        }
    }
}
