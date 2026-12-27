//! **A swept shape's faces, and how far they move** (#1738): `{ p | some t in (a, b): p in tool
//! at(under: m) t }` where every pose of `m` stands in a box of its own, and so does the tool.
//!
//! **The bound.**  Let `f` read how deep a point is in the tool, its boundary moved by no more than
//! `b` (`Body::moves`), and let no pose of the motion move a point it carries by more than `m`.  The
//! sweep is where `g(x) = min f(M(t)⁻¹ x)` over the roll is under nothing, and `g` is nowhere moved by
//! more than `b + m`.  So its boundary goes no farther than `(b + m) / s`, `s` the least slope of `g`
//! thereabouts: the shortest vector among the outward normals the tool touches there with and
//! everything between them (`Body::slope`).  All over a face that is 1, and where faces of one sweep
//! meet it is read off their normals together, however many they are and wherever the edge between
//! them runs to: a face that runs on into the next is no trouble.
//!
//! **A face is one of four**, read by where it stands, for a sweep's faces have no names:
//!
//! * the tool's own face where the roll begins or ends: a copy of it, there (`Copied`);
//! * a face the motion slides along itself, a cap square to the axis it is turned about: a copy where
//!   the roll begins, moved besides by all it is not quite so;
//! * the **envelope** of a face: at `x` where the tool's surface comes nearest, `n · v = 0`;
//! * the **track** of an edge, its normal square to the edge and to the way it goes.
//!
//! **A normal over a box** is read of every pose the tool may touch there at (`Family::bounds`): the
//! stretch of the roll about the drawn contact, out to where on either side no contact is.  The
//! contact goes on without a leap as the numbers and the place do, so it does not pass those.

use crate::fmath::Det;
use super::*;
use crate::motion::{Family, Screw};

/// How many places of the roll a contact is looked for from.
const PLACES: usize = 64;
/// How many times a stretch of the roll about a contact is doubled before it is all of it.
const DOUBLED: usize = 40;
/// Into how many pieces the stretch found is read.
const PIECES: usize = 8;
/// A slope no more than this is a sweep all but folded back on itself, and bounds nothing.
const FOLDED: f64 = 0.1;
/// How many times the shortest vector between a few normals is shortened.
const SHORTENED: usize = 64;

/// The sweep a face is of: the solid, the copy of it, and the most its boundary's own reading `g`
/// is moved.
#[derive(Clone)]
pub(super) struct Of {
    pub solid: usize,
    pub name: String,
    on: Vec<(u32, u64)>,
    pub by: f64,
}

impl Of {
    pub fn same(&self, o: &Of) -> bool {
        self.solid == o.solid && self.on == o.on
    }
}

/// **An envelope or a track**: what of the tool touches there, one face or the two an edge is
/// between, and the motion: how far its axis's place and direction are off, and what it carries.
pub(super) struct Touch {
    tool: Rc<Body>,
    faces: Vec<usize>,
    motion: Family,
    screw: Screw,
    axis: [f64; 2],
    by: f64,
    turn: f64,
    roll: [f64; 2],
    /// How near a place is that is on it, and where the last was touched.
    near: f64,
    last: std::cell::Cell<f64>,
}

/// What a stretch of the roll has there: whether the tool may touch, and the normal if it does.
type Over = (bool, [Iv; 3]);

const ANY: [Iv; 3] = [Iv(None); 3];

impl Touch {
    /// How a place of the tool sees the world go by.
    fn passing<T: Num>(&self, q: [T; 3]) -> [T; 3] {
        let k = near3::<T>(self.screw.axis, self.axis[1]);
        let r = less(q, near3(self.screw.origin, self.axis[0]));
        let rise = -self.screw.advance / std::f64::consts::TAU;
        mixed(cross3(k, r), T::of(-self.screw.ratio), k, T::of(rise))
    }

    /// Place `p` as the tool has it at `t`: how far off what touches, how fast that changes, and
    /// the normal.  None where there is none.
    fn at(&self, p: V, t: f64) -> Option<(f64, f64, V)> {
        let pose = self.motion.at(t).ok()?;
        let q = pose.inverse().point(p);
        let w = self.passing(q);
        let (s, n) = self.tool.sheets[self.faces[0]].read(q);
        let (off, rate, n) = match self.faces[..] {
            [_] => (s, crate::space::dot(n, w), n),
            _ => {
                let (r, m) = self.tool.sheets[self.faces[1]].read(q);
                // from the edge to the place, square to the edge
                let c = crate::space::dot(n, m);
                let square = 1.0 - c * c;
                let (a, b) = ((s - c * r) / square, (r - c * s) / square);
                let d = mixed(n, a, m, b);
                let along = cross3(cross3(n, m), w);
                let long = norm(along);
                (norm(d), crate::space::dot(d, w), along.map(|x| x / long))
            }
        };
        (off.is_finite() && rate.is_finite() && n.iter().all(|x| x.is_finite()))
            .then(|| (off, rate, pose.vector(n)))
    }

    /// Between the places `a` and `b` of the roll, the rates there of two signs: where the distance
    /// of `p` is level, how far it is and the normal.
    fn level(&self, p: V, (mut a, mut x): (f64, f64), (mut b, mut y): (f64, f64))
        -> Option<(f64, f64, V)>
    {
        // the chord's place, the end that stays counting half; the middle where that is slow
        let mut stayed = 0;
        for k in 0..100 {
            if (b - a).abs() <= 4.0 * f64::EPSILON * (1.0 + a.abs().max(b.abs())) {
                break;
            }
            let chord = (a * y - b * x) / (y - x);
            let m = if k % 8 == 7 || !(chord > a && chord < b) { 0.5 * (a + b) } else { chord };
            let rate = self.at(p, m)?.1;
            if rate == 0.0 || m <= a || m >= b {
                (a, b) = (m, m);
                break;
            }
            if rate * x > 0.0 {
                (a, x) = (m, rate);
                y *= if stayed == 1 { 0.5 } else { 1.0 };
                stayed = 1;
            } else {
                (b, y) = (m, rate);
                x *= if stayed == -1 { 0.5 } else { 1.0 };
                stayed = -1;
            }
        }
        let t = if x.abs() < y.abs() { a } else { b };
        self.at(p, t).map(|z| (t, z.0, z.2))
    }

    /// `contact`, looked for first beside the last one asked for, where `p` is on the surface: for the
    /// many places of one face, each beside the one before.
    fn beside_last(&self, p: V) -> Option<(f64, f64, V)> {
        let last = self.last.get();
        let far = (self.roll[1] - self.roll[0]) * 1e-3;
        let found = [far, 16.0 * far].into_iter().find_map(|far| {
            let (a, b) = (last - far, last + far);
            let (x, y) = (self.at(p, a)?.1, self.at(p, b)?.1);
            let turns = if self.faces.len() > 1 { x < 0.0 && y > 0.0 } else { x * y < 0.0 };
            let inside = |t: f64| t >= self.roll[0] - 1e-3 * far && t <= self.roll[1] + 1e-3 * far;
            turns.then(|| self.level(p, (a, x), (b, y))).flatten()
                .filter(|c| c.1.abs() <= self.near && inside(c.0))
        }).or_else(|| self.contact(p, None));
        if let Some(c) = &found {
            self.last.set(c.0);
        }
        found
    }

    /// Where in the roll the tool touches nearest `p`: of the places its distance is level at, the
    /// one it is least at.  A sweep may come by a place more than once, so where the normal of one
    /// pass is asked for, of those no farther off than is said with it, the one nearest that way.
    pub fn contact(&self, p: V, toward: Option<(V, f64)>) -> Option<(f64, f64, V)> {
        let [lo, hi] = self.roll;
        // (a face ends where the roll does, to what the arithmetic leaves)
        let slack = 1e-6 * (hi - lo);
        let (lo, hi) = (lo - slack, hi + slack);
        let place = |k: usize| lo + (hi - lo) * k as f64 / PLACES as f64;
        let read: Vec<_> = (0..=PLACES).map(|k| self.at(p, place(k))).collect();
        let mut best: Option<(f64, f64, V)> = None;
        for k in 0..PLACES {
            let (Some(x), Some(y)) = (read[k], read[k + 1]) else { continue };
            // (a track's distance is least, never most)
            if x.1 * y.1 > 0.0 || self.faces.len() > 1 && x.1 > y.1 {
                continue;
            }
            let Some((t, off, n)) = self.level(p, (place(k), x.1), (place(k + 1), y.1)) else { continue };
            // (how far off, past what is allowed, and then how far it is from going that way)
            let short = |off: f64, n: V| match toward {
                None => [off.abs(), 0.0],
                Some((way, within)) => [(off.abs() - within).max(0.0), -crate::space::dot(n, way).abs()],
            };
            if best.is_none_or(|b| short(off, n) < short(b.1, b.2)) {
                best = Some((t, off, n));
            }
        }
        best
    }

    /// The stretch `t` of the roll, over the box `p`.
    fn over(&self, p: I3, t: [f64; 2]) -> Over {
        let read = || {
            let over = crate::interval::Interval::new(t[0], t[1]).ok()?;
            let pose = self.motion.bounds(over).ok()?;
            let [x, y, z] = p;
            let q = pose.inverse_point([x.0?, y.0?, z.0?]).ok()?;
            let q = q.map(|x| Iv(Some(x)) + Iv::new(-self.by, self.by));
            let w = self.passing(q);
            let nought = |x: Iv| x.0.is_none() || x.lo() <= 0.0 && x.hi() >= 0.0;
            let (s, n) = self.tool.sheets[self.faces[0]].read(q);
            let (meets, n) = match self.faces[..] {
                [_] => (nought(s) && nought(dot3(n, w)), n),
                _ => {
                    let (r, m) = self.tool.sheets[self.faces[1]].read(q);
                    let along = cross3(cross3(n, m), w);
                    let long = root(&along);
                    (nought(s) && nought(r), along.map(|x| x / long))
                }
            };
            let [x, y, z] = n;
            let n = match (x.0, y.0, z.0) {
                (Some(x), Some(y), Some(z)) => pose.vector([x, y, z])
                    .map_or(ANY, |n| n.map(|x| Iv(Some(x)) + Iv::new(-self.turn, self.turn))),
                _ => ANY,
            };
            Some((meets, n))
        };
        read().unwrap_or((true, ANY))
    }

    /// Every normal the tool may touch the box `p` with, on from the one it is drawn touching with
    /// that goes most nearly the way `toward`.
    fn normals(&self, p: I3, toward: Option<V>) -> [Iv; 3] {
        let within = 0.5 * norm(p.map(|x| x.hi() - x.lo())) + self.near;
        let toward = toward.map(|n| (n, within));
        // a place it touches at, in the box: from the middle, to its foot
        let mut foot = p.map(|x| 0.5 * (x.lo() + x.hi()));
        let mut at = None;
        for _ in 0..3 {
            let Some((t, off, n)) = self.contact(foot, toward) else { return ANY };
            at = Some(t);
            if self.faces.len() == 1 {
                foot = std::array::from_fn(|k| foot[k] - off * n[k]);
            }
        }
        let Some(at) = at.filter(|_| p.iter().zip(foot).all(|(x, q)| x.lo() <= q && q <= x.hi())) else {
            return ANY;
        };
        let [lo, hi] = self.roll;
        let at = at.clamp(lo, hi);
        // out to a stretch where it touches nowhere, or the roll's end
        let out = |way: f64, end: f64| {
            let whole = (end - at).abs();
            let mut far = (hi - lo) * 2f64.dpowi(1 - DOUBLED as i32);
            while far < whole {
                let (a, b) = (at + way * far, at + way * (2.0 * far).min(whole));
                if !self.over(p, [a.min(b), a.max(b)]).0 {
                    return a;
                }
                far *= 2.0;
            }
            end
        };
        let (a, b) = (out(-1.0, lo), out(1.0, hi));
        let place = |k: usize| if k == PIECES { b } else { a + (b - a) * k as f64 / PIECES as f64 };
        (0..PIECES).map(|k| self.over(p, [place(k), place(k + 1)])).filter(|x| x.0).map(|x| x.1)
            .reduce(|m, n| std::array::from_fn(|k| m[k].hull(n[k]))).unwrap_or(ANY)
    }

    /// How far `p` stands off it and its normal there, over floats; over intervals its normal alone.
    pub fn read<T: Num>(&self, p: [T; 3]) -> (T, [T; 3]) {
        if let [Some(x), Some(y), Some(z)] = p.map(|x| x.real()) {
            let (off, n) = self.beside_last([x, y, z]).map_or((f64::NAN, [f64::NAN; 3]), |c| (c.1, c.2));
            return (T::of(off), n.map(T::of));
        }
        (T::from_iv(Iv(None)), self.normals(p.map(|x| x.iv()), None).map(T::from_iv))
    }
}

/// `outer` after `inner`.
fn after(outer: Option<&Copied>, inner: &Copied) -> Copied {
    let Some(o) = outer else {
        return Copied { on: inner.on.clone(), ..*inner };
    };
    let cols = [0, 1, 2].map(|k| o.along::<f64>([inner.r[0][k], inner.r[1][k], inner.r[2][k]]));
    Copied {
        on: o.on.iter().chain(&inner.on).copied().collect(),
        r: std::array::from_fn(|i| std::array::from_fn(|k| cols[k][i])),
        t: o.placed(inner.t),
        by: up(o.by + inner.by),
        turn: up(o.turn + inner.turn),
    }
}

/// How far sheet `s` is from being slid along itself by `screw` over `roll`, of what is within
/// `reach`: how far a place of it is moved and its normal turned from where the roll begins, its
/// axis `axis` out by so much.  None where it is not so slid.
fn slid(s: &Sheet, screw: &Screw, axis: [f64; 2], roll: [f64; 2], reach: f64) -> Option<[f64; 2]> {
    let k = screw.axis;
    let run = (screw.advance / std::f64::consts::TAU * (roll[1] - roll[0])).abs();
    let turns = screw.ratio != 0.0;
    let shape = s.shape().or_else(|| match (&s.axis, &s.copy) {
        // a side turned about its own axis is itself, whatever side it is
        (Some(a), None) if run == 0.0 => {
            Some(Shape { a: a.a, d: a.d, turn: a.by[1], r: Some(0.0), by: s.by })
        }
        _ => None,
    })?;
    let lean = norm(cross3(shape.d, k));
    let (tilt, off) = match shape.r {
        None => (if turns { lean } else { 0.0 }, run * crate::space::dot(shape.d, k).abs()),
        Some(_) if turns => {
            let part = sub(shape.a, screw.origin);
            (lean, norm(cross3(part, k)) + run * lean)
        }
        Some(_) => (0.0, run * lean),
    };
    if tilt > FLAT || off > FLAT * reach {
        return None;
    }
    // no more than that by the box either is in
    let either = shape.turn + axis[1];
    let tilt = if turns { 2.0 * (tilt + either) } else { 0.0 };
    Some([up(2.0 * (off + shape.by + axis[0]) + tilt * reach + run * either), up(tilt)])
}

impl Reader<'_, '_> {
    /// **The surface that sweep `p`, placed by `outer`, gives a face** at whose place `x` the
    /// boundary's outward normal is `n`.
    pub(super) fn swept(&mut self, p: usize, outer: Option<Rc<Copied>>, (x, n): (V, V), size: f64,
                        far: &dyn Fn(V) -> f64) -> Result<Sheet, String>
    {
        let SolidDef::Swept { source, motion, .. } = self.sk.solids[p].def else {
            unreachable!("a sweep")
        };
        let family = crate::motion::Family::read(self.sk, motion as usize)?;
        let on_no_joint = || "it is swept on a motion that is no one joint's".to_string();
        let axis = self.joint(motion).map_err(|why| format!("it is swept on {why}"))?.by;
        let screw = family.twist().ok_or_else(on_no_joint)?;
        let roll = crate::solid::roll::interval(self.sk, p)?;
        let tool = self.body(source as usize)?;
        // as the sweep has it, before it is placed
        let home = |x: V| outer.as_ref().map_or(x, |c| c.home(x));
        let (x, n) = (home(x), sub(home(std::array::from_fn(|k| x[k] + n[k])), home(x)));
        let run = (screw.advance / std::f64::consts::TAU).abs() * roll[0].abs().max(roll[1].abs());
        let reach = far(screw.origin) + run;
        let by = up(2.0 * axis[0] + 5.0 * axis[1] * reach);
        let turn = up(5.0 * axis[1]);
        let moved = up(tool.by + by + outer.as_ref().map_or(0.0, |c| c.by));
        let on = outer.as_ref().map_or(Vec::new(), |c| c.on.clone());
        let of = Of { solid: p, name: self.sk.solid_name(p).to_string(), on, by: moved };
        let near = MARGIN * size;
        let faces = 0..tool.sheets.len();
        let along = |m: V| crate::space::dot(m, n).abs() > SMOOTH;

        // the tool's own face, a copy of it where the roll begins or ends
        for f in faces.clone() {
            let s = &tool.sheets[f];
            let slid = slid(s, &screw, axis, roll, reach);
            for (end, &t) in roll.iter().enumerate() {
                let extra = match slid {
                    Some(_) if end > 0 => continue,
                    Some(extra) => extra,
                    None => [0.0; 2],
                };
                let pose = family.at(t)?;
                let q = pose.inverse().point(x);
                let (off, m) = s.read::<f64>(q);
                let there = slid.is_some() || tool.faces.patch_distance(f, q).abs() <= near;
                if !(off.abs() <= near && along(pose.vector(m)) && there) {
                    continue;
                }
                let mut copy = self.copied(&[(motion, t)], far)?.expect("one placement");
                let c = Rc::make_mut(&mut copy);
                (c.by, c.turn) = (up(c.by + extra[0]), up(c.turn + extra[1]));
                let mut copy = after(outer.as_deref(), &copy);
                if let Some(own) = &s.copy {
                    copy = after(Some(&copy), own);
                }
                let own = s.copy.as_ref().map_or(0.0, |c| c.by);
                let by = up(s.by - own + copy.by);
                return Ok(Sheet { copy: Some(Rc::new(copy)), by: by.max(s.by), of: Some(of), ..s.clone() });
            }
        }
        // else what it touches with on the way: a face, or an edge
        let edges = faces.clone().flat_map(|f| (f + 1..tool.sheets.len()).map(move |g| vec![f, g]))
            .filter(|p| !tool.faces.edges_between(&p[..1], &p[1..]).is_empty());
        for on in faces.map(|f| vec![f]).chain(edges) {
            let touch = Touch { tool: tool.clone(), faces: on, motion: family.clone(), screw, axis,
                                by, turn, roll, near, last: std::cell::Cell::new(roll[0]) };
            let Some((t, off, m)) = touch.contact(x, Some((n, near))) else { continue };
            if !(off.abs() <= near && along(m)) {
                continue;
            }
            let q = family.at(t)?.inverse().point(x);
            let there = match touch.faces[..] {
                [f] => tool.faces.patch_distance(f, q).abs(),
                _ => {
                    let es = tool.faces.edges_between(&touch.faces[..1], &touch.faces[1..]);
                    tool.faces.nearest_edge(&es, q).map_or(f64::INFINITY, |e| e.2)
                }
            };
            if !(there <= near) {
                continue;
            }
            let key = Key::Swept { solid: p, by: [touch.faces[0], *touch.faces.last().expect("one")] };
            return Ok(Sheet { key, plane: Plane { at: Basis::page(), o: 0.0, u: 0.0, v: 0.0 }, side: None,
                              axis: None, bound: None, touch: Some(Rc::new(touch)), copy: outer, by: moved,
                              reach, of: Some(of) });
        }
        Err(format!("no face and no edge of `{}` is read to sweep it", self.sk.solid_name(source as usize)))
    }
}

/// Every sweep among the operands of solid `i`, and the placements on the way to it, the outermost
/// first.
pub(super) fn sweeps(sk: &Sketch, i: usize) -> Vec<(usize, Vec<(u32, f64)>)> {
    let s = &sk.solids[i];
    match &s.def {
        SolidDef::Body { .. } => s.operands().into_iter().flat_map(|o| sweeps(sk, o as usize)).collect(),
        SolidDef::Placed { source, motion, at } => {
            let mut all = sweeps(sk, *source as usize);
            all.iter_mut().for_each(|(_, on)| on.insert(0, (*motion, at.value)));
            all
        }
        SolidDef::Swept { .. } => vec![(i, Vec::new())],
        _ => Vec::new(),
    }
}

/// How many of a face's triangles are tried for a place of it.
const TRIED: usize = 16;

/// A place of each face and the outward normal there, well inside it: the foot of the middle of the
/// largest of its triangles that has one on it.
pub(super) fn places(faces: &BodyFaces, size: f64) -> Result<Vec<Option<(V, V)>>, String> {
    let (b, mm, o) = faces.brep();
    let mesh = crate::brep::mesh::mesh(b, size * mm * 1e-3, ANGULAR).map_err(|e| e.to_string())?;
    let mut of: Vec<Vec<(f64, V)>> = vec![Vec::new(); b.faces().len()];
    for (t, &f) in mesh.tris.iter().zip(&mesh.of) {
        let [p, q, r] = [0, 1, 2].map(|k| mesh.pts[t[k] as usize]);
        let middle = std::array::from_fn(|k| (p[k] + q[k] + r[k]) / 3.0 / mm + o[k]);
        of[f as usize].push((norm(cross3(sub(q, p), sub(r, p))), middle));
    }
    Ok(of.into_iter().enumerate().map(|(f, mut of)| {
        of.sort_by(|x, y| y.0.total_cmp(&x.0));
        of.into_iter().take(TRIED).find_map(|(_, p)| {
            let (d, n) = faces.reading(p);
            let foot = std::array::from_fn(|k| p[k] - d * n[k]);
            (faces.patch_distance(f, foot).abs() <= MARGIN * size).then(|| (foot, faces.normal(f, foot)))
        })
    }).collect())
}

impl Body {
    /// **The outward normal of face `f` over the box `p`**: of a sweep's the pass that made the face,
    /// told from any other that comes by there by the way the face is built.
    pub(super) fn outward(&self, f: usize, p: I3) -> Option<I3> {
        let middle = p.map(|x| 0.5 * (x.lo() + x.hi()));
        if !middle.iter().all(|x| x.is_finite()) {
            return None;
        }
        let way = self.faces.normal(f, middle);
        let s = &self.sheets[f];
        let n = match (&s.touch, &s.copy) {
            (None, _) => s.read(p).1,
            (Some(t), None) => t.normals(p, Some(way)),
            (Some(t), Some(c)) => {
                let home = sub(c.home(way), c.home([0.0; 3]));
                c.along(t.normals(c.back(p, c.by), Some(home)))
            }
        };
        let out = crate::space::dot(n.map(|x| 0.5 * (x.lo() + x.hi())), way);
        (out.abs() > 0.5).then(|| if out < 0.0 { n.map(|x| -x) } else { n })
    }

    /// Whether `f` and `g` lie on one surface at the place `at`: a sweep that comes by there twice
    /// may cross itself.
    pub(super) fn one_sheet(&self, f: usize, g: usize, at: V) -> bool {
        self.sheets[f].same(&self.sheets[g]) && (self.sheets[f].touch.is_none()
            || crate::space::dot(self.faces.normal(f, at), self.faces.normal(g, at)) > SMOOTH)
    }

    /// The least cosine between the outward normals of `f` and `g` at any place of the box `p`.
    pub(super) fn beside(&self, [f, g]: [usize; 2], p: I3) -> Option<f64> {
        let c = dot3(self.outward(f, p)?, self.outward(g, p)?);
        c.0.is_some().then(|| c.lo())
    }

    /// The least slope over the box `p` of what a sweep reads, whose faces `on` meet there: how far
    /// every outward normal goes one way, the way of the shortest vector between them.
    pub(super) fn slope(&self, on: &[usize], p: I3) -> Option<f64> {
        let read = on.iter().map(|&f| self.outward(f, p)).collect::<Option<Vec<I3>>>()?;
        let drawn: Vec<V> = read.iter().map(|n| n.map(|x| 0.5 * (x.lo() + x.hi()))).collect();
        // toward whichever is least far that way, by as much as shortens it most
        let mut way = drawn[0];
        for _ in 0..SHORTENED {
            let far = |n: &V| crate::space::dot(*n, way);
            let next = *drawn.iter().min_by(|a, b| far(a).total_cmp(&far(b))).expect("one");
            let step = sub(next, way);
            let square = crate::space::dot(step, step);
            let by = -crate::space::dot(way, step) / square;
            if !(by > 1e-12) {
                break;
            }
            way = std::array::from_fn(|k| way[k] + by.min(1.0) * step[k]);
        }
        let long = norm(way);
        let way = way.map(|x| Iv::point(x / long * (1.0 - 1e-12)));
        let least = read.iter().map(|&n| dot3(way, n)).map(|s| if s.0.is_some() { s.lo() } else { 0.0 })
            .fold(1.0, f64::min);
        (least > FOLDED).then_some(least)
    }

    /// The most the boundary moves about edge `e` between two faces of the one sweep `of`.
    pub(super) fn turning(&self, e: usize, on: [usize; 2], of: &Of, t: [f64; 2], halvings: usize)
        -> Option<f64>
    {
        let slope = self.along(e, t, MARGIN * self.size).and_then(|p| self.slope(&on, p));
        if let Some(s) = slope {
            return Some(up(of.by / s));
        }
        if halvings == 0 {
            return None;
        }
        let m = 0.5 * (t[0] + t[1]);
        let half = |t| self.turning(e, on, of, t, halvings - 1);
        Some(half([t[0], m])?.max(half([m, t[1]])?))
    }
}
