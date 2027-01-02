//! **Where what a solid is made of stands in the frame of the instance that made it** (#2018).
//!
//! A binding says what a definition makes, and a definition may be met in more ways than one: a
//! point two distances from two others has two places.  Which of them an instance comes to is the
//! solve's to say, and a bound outside the component may say it of one instance alone.  So two
//! solids of one binding are one evaluation only where the numbers each is made of came out the
//! same (`Sketch::stand_alike`): every point, direction, size and ordinate it reaches, read in its
//! own instance's frame.  Of one definition the two walks meet the same things in the same order.

use super::*;
use crate::plane::Basis;
use crate::space::{dot, sub};
use std::collections::BTreeSet;

/// How far apart two instances' numbers may be and be one root's, of the largest coordinate either
/// was worked from.  Instances at one root are the same arithmetic in two frames, and come out
/// within its rounding: 1e-15 over the library's assemblies.  Two taken for different are only
/// built twice, and two taken for one are drawn wrong, so it is no larger than that needs.
const ALIKE: f64 = 1e-9;

/// What a number that cannot be read is written as, which no other is.
const UNREAD: f64 = f64::MAX;

/// What solid `i` is made of, as its instance stands it.
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct Stands {
    /// Coordinates in the instance's frame, and sizes.
    lengths: Vec<f64>,
    /// Components of directions, angles, ratios, and a term's numbers, whatever they measure.
    rest: Vec<f64>,
    /// The largest coordinate in the world any of them was worked from.
    reach: f64,
}

impl Stands {
    fn alike(&self, o: &Stands) -> bool {
        let near = |a: &[f64], b: &[f64], size: f64| a.len() == b.len() && a.iter().zip(b)
            .all(|(&a, &b)| a == b || (a - b).abs() <= ALIKE * size.max(a.abs()).max(b.abs()));
        near(&self.lengths, &o.lengths, self.reach.max(o.reach)) && near(&self.rest, &o.rest, 1.0)
    }
}

struct Walk<'a> {
    sk: &'a Sketch,
    to: Basis,
    seen: BTreeSet<EntRef>,
    out: Stands,
}

impl Walk<'_> {
    fn point(&mut self, p: [f64; 3]) {
        self.out.reach = p.iter().fold(self.out.reach, |m, x| m.max(x.abs()));
        let d = sub(p, self.to.o);
        self.out.lengths.extend([self.to.u, self.to.v, self.to.normal()].map(|a| dot(a, d)));
    }

    fn direction(&mut self, d: [f64; 3]) {
        self.out.rest.extend([self.to.u, self.to.v, self.to.normal()].map(|a| dot(a, d)));
    }

    /// Plane `b` as a set of points: which way it faces and how far out it is.  Its axes and its
    /// origin in it are read by nothing but what is drawn there, which is met where it stands; and
    /// a `ring`'s copies are drawn in the one plane, which does not turn with them.
    fn plane(&mut self, b: &Basis) {
        let n = b.normal();
        self.direction(n);
        self.out.reach = b.o.iter().fold(self.out.reach, |m, x| m.max(x.abs()));
        self.out.lengths.push(dot(n, sub(b.o, self.to.o)));
    }

    fn value(&self, p: u32) -> f64 { self.sk.params[p as usize].value }

    /// Everything entity `e` is made of.
    fn entity(&mut self, e: EntRef) {
        if !self.seen.insert(e) { return }
        let sk = self.sk;
        match e.kind {
            EntKind::Point => self.point(sk.world_point(e.i())),
            EntKind::Axis => {
                let x = &sk.axes[e.i()];
                let (d, a) = (x.d.map(|p| self.value(p)), x.a.map(|p| self.value(p)));
                self.direction(d);
                // its foot nearest the instance's origin: the one it keeps is nearest the world's
                let along = dot(sub(a, self.to.o), d);
                self.point(std::array::from_fn(|k| a[k] - along * d[k]));
            }
            EntKind::Frame => self.plane(&sk.basis(e.i())),
            EntKind::Line | EntKind::Circle | EntKind::Arc | EntKind::Spline => {
                self.out.lengths.extend(sk.own_params(e).iter()
                    .map(|&p| sk.params[p as usize].value));
                self.drawn(sk.children(e));
            }
            EntKind::Curve => {
                let c = &sk.curves[e.i()];
                self.out.rest.extend(c.unknowns.iter()
                    .map(|n| sk.free_vars.get(n).map_or(UNREAD, |&p| sk.params[p as usize].value)));
                self.out.lengths.extend(c.length.map(|p| sk.params[p as usize].value));
                let met = std::cell::RefCell::new(c.args.clone());
                if let Some(t) = &c.trim {
                    let _ = t.remapped(&|x| { met.borrow_mut().push(x); Some(x) });
                }
                self.drawn(met.into_inner());
            }
            EntKind::Face => {
                let f = &sk.faces[e.i()];
                if let Some(p) = f.plane { self.entity(EntRef::frame(p as usize)) }
                for (edges, _) in f.boundaries() {
                    for &x in edges { self.entity(x) }
                }
            }
            EntKind::Motion => self.motion(e.i()),
            EntKind::Solid => self.solid(e.i()),
            // a hidden point a set was asked of stands nowhere
            EntKind::Surface | EntKind::Envelope | EntKind::Meshing | EntKind::Traced => {
                for x in sk.children(e) {
                    if x.kind != EntKind::Point || e.kind == EntKind::Traced { self.entity(x) }
                }
            }
        }
    }

    /// What a curve is drawn through, and which way the planes it is drawn in face.
    fn drawn(&mut self, through: Vec<EntRef>) {
        for x in through {
            self.entity(x);
            if let Some(p) = (x.kind == EntKind::Point).then(|| self.sk.plane_of(x.i())).flatten() {
                if p < self.sk.frames.len() { self.direction(self.sk.basis(p).normal()) }
            }
        }
    }

    fn motion(&mut self, m: usize) {
        let Some(m) = self.sk.motions.get(m) else { return self.out.rest.push(UNREAD) };
        match m.def {
            MotionDef::Rotation { .. } | MotionDef::Turn { .. } => {
                let (ratio, advance) = m.rotation(self.sk).unwrap_or((UNREAD, UNREAD));
                self.out.rest.push(ratio);
                self.out.lengths.push(advance);
            }
            MotionDef::Translation { .. } => {
                self.out.lengths.push(m.advance(self.sk).unwrap_or(UNREAD))
            }
            _ => {}
        }
        let met = std::cell::RefCell::new(Vec::new());
        let _ = m.def.remapped(&|x| { met.borrow_mut().push(x); Some(x) });
        for x in met.into_inner() { self.entity(x) }
    }

    fn terms(&mut self, terms: &[RegionTerm]) {
        for t in terms {
            let read = |n: &TermNumber| n.read(self.sk).unwrap_or(UNREAD);
            let numbers: Vec<f64> = std::iter::once(&t.lo).chain(&t.grow).chain(&t.through)
                .map(read).collect();
            self.out.rest.extend(numbers);
            self.shape(&t.shape);
        }
    }

    fn target(&mut self, t: &Target) {
        match t {
            Target::Set { terms, .. } => self.terms(terms),
            _ => for e in t.entities() { self.entity(e) },
        }
    }

    fn shape(&mut self, s: &RegionShape) {
        match s {
            RegionShape::Measured { of } => for (t, _) in of { self.target(t) },
            RegionShape::Ends { edge: set } | RegionShape::Reach { edge: set }
            | RegionShape::Outside { set } => self.target(set),
            RegionShape::Join { of } => for t in of { self.target(t) },
            RegionShape::Swept { motion, face, .. } => {
                self.entity(EntRef::new(EntKind::Motion, *motion as usize));
                self.entity(EntRef::face(*face as usize));
            }
            _ => for e in s.entities() { self.entity(e) },
        }
    }

    /// Everything solid `i` is made of: its own numbers, and what its definition is written over.
    fn solid(&mut self, i: usize) {
        let Some(s) = self.sk.solids.get(i) else { return self.out.rest.push(UNREAD) };
        match &s.def {
            SolidDef::Region { terms, .. } => return self.terms(terms),
            SolidDef::Given(_, at) => match self.sk.stand_pose(at) {
                Some(b) => {
                    self.direction(b.u);
                    self.direction(b.v);
                    return self.point(b.o);
                }
                None => return self.out.rest.push(UNREAD),
            },
            SolidDef::Placed { at, .. } => self.out.rest.push(at.value),
            SolidDef::Swept { roll: Roll::Stated(r), .. } => self.out.rest.extend(r.radians()),
            SolidDef::Prism { from, to, draft, .. } => {
                self.out.lengths.extend([from.value, to.value]);
                self.out.rest.extend(draft.as_ref().map(|d| d.value));
            }
            SolidDef::Revolve { sweep, .. } => self.out.rest.push(sweep.value),
            SolidDef::Swept { .. } | SolidDef::Mirrored { .. } | SolidDef::Through { .. }
            | SolidDef::Body { .. } | SolidDef::Family { .. } | SolidDef::Empty => {}
        }
        let met = std::cell::RefCell::new(Vec::new());
        let _ = s.def.remapped(&|x| { met.borrow_mut().push(x); Some(x) });
        for x in met.into_inner() { self.entity(x) }
    }
}

impl Sketch {
    /// What solid `i` is made of in the frame of the instance that made it: `None` for a solid no
    /// closed instance made.
    fn stands(&self, i: usize) -> Option<std::rc::Rc<Stands>> {
        self.caches.held.stands(i, || {
            let to = self.binding_pose(i)?;
            let mut w = Walk { sk: self, to, seen: BTreeSet::new(), out: Stands::default() };
            w.entity(EntRef::solid(i));
            Some(std::rc::Rc::new(w.out))
        })
    }

    /// **Whether what solids `i` and `j` are made of stands the same in the frame of each one's
    /// instance** (#2018): the two came to one root of their definition.
    pub(crate) fn stand_alike(&self, i: usize, j: usize) -> bool {
        match (self.stands(i), self.stands(j)) {
            (Some(a), Some(b)) => a.alike(&b),
            _ => false,
        }
    }
}
