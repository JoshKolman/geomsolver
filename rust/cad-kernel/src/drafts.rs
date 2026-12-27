//! **Drafts: the faces a plane curve's parallels are ruled between** (`Draft`), and what leans off
//! one curve read in one figure. A point near a plane curve `C(t)` stands at one foot `t`, at an
//! ordinate `h` along the plane's normal and a distance `d` along the curve's own, and there a
//! draft is one straight line of `(h, d)`, the same at every `t`. So a draft's offset is a draft
//! (`Draft::offset`); two drafts of one curve meet in a parallel of it (`drafts_meeting`); a line
//! or a circle square to the curve meets one as it does a line of its plane (`in_normal_plane`);
//! and a plane cuts one in a section (`Draft::cut`) or, leaning, in a curve exact over the same
//! parameter (`Slant`). What each needs of the curve — that no section turns back, that it bends
//! one way — is held from its enclosed rates, never sampled.
#[allow(unused_imports)]
use crate::util::fmath::Det;
use crate::KernelError;
use crate::blend::Blend;
use crate::enclose::{add3,c3,cross3,dot3,scale3,sub3,Patch,I3};
use crate::geom::{widen,Box3,Carry,Curve,CurveDefinition,Defined,Frame,Rigid,Surface,EMPTY,V};
use crate::nurbs::BSpline;
use crate::parallel::Foot;
use crate::plane_parallel::{plane_normal,turning,PlaneParallel};
use crate::util::interval::{Iv,Num};
use crate::util::space::{add,cross,dot,norm,scale,sub,unit};
use std::f64::consts::TAU;
use std::sync::Arc;

/// **A draft**: the ruled face between two parallels of one plane curve, each in a plane square
/// to the pull (`build::drafted`'s side of a curve closing with no corner). `base` is the sheet
/// the curve sweeps along the pull, `C(t) + h z`, and each end a section: the curve at an
/// ordinate `h` along `z`, moved `d` along the sheet's normal `n(t) = C' / |C'| × z` in its
/// plane (a `PlaneParallel`). So the face is `C(t) + h(v) z + d(v) n(t)`, `h` and `d` running
/// evenly between its ends' as `v` runs from 0 to 1: its rulings stand square to its sections,
/// and its normal, along `Δh n − Δd z`, is the same all along each — the face is developable.
/// **So the offset of a draft is a draft** (#1097): moved `e` along that normal every section
/// is the curve's parallel still, `e Δh / l` farther and `e Δd / l` back along the pull (`l` the
/// ruling's length) — at the same angle, over the same parameters, nothing fitted — and **a plane
/// square to the pull cuts it in its section there** (`cut`), a curve closing wherever `C` does.
/// What a ball rolled onto a drafted face has its centre on (`Surface::parallel`).
#[derive(Clone,Debug,PartialEq)]
pub(crate) struct Draft {
    /// The sheet the curve sweeps along the pull: a spline's `Surface::Extrusion`.
    pub(crate) base: Surface,
    /// The curve's parameters the face runs over, `u` from 0 to 1.
    pub(crate) t: [f64;2],
    /// Each end's section, at `v = 0` and at `v = 1`: its ordinate along the sheet's `z` and its
    /// move along the sheet's normal.
    pub(crate) ends: [[f64;2];2],
}

/// The sheet a draft's curve sweeps along its pull (a spline's `Surface::Extrusion`): its frame and
/// the curve.
pub(crate) fn sheet(base: &Surface) -> Option<(&Frame,&Arc<BSpline>)> {
    match base { Surface::Extrusion(f,c) => match &**c { Curve::BSpline(b) => Some((f,b)),_ => None },_ => None }
}

/// A curve closing on itself with no corner as a spline read round its domain: an ellipse's
/// rational one (the unit circle's whole turn stretched and placed), or a spline's own.
pub(crate) fn round(c: &Curve) -> Option<BSpline> {
    match c {
        Curve::Ellipse(g,a,b) => { let spline = crate::nurbs::ellipse_arc(g,*a,*b,[0.,TAU]); Some(spline.looped().unwrap_or(spline)) }
        Curve::BSpline(b) => b.looped(),
        _ => None,
    }
}

/// The least a drafted curve's section may be stretched and be taken not to turn back.
const REGULAR: f64 = 1e-6;
/// How many pieces of the curve are read before a section held neither way is refused.
const TURN_PIECES: usize = 1<<14;

/// **Where the curve a sheet sweeps, moved `d` along the sheet's normal over `t`, turns back on
/// itself**: its rate there is the curve's own `1 + d κ` times, `κ = (C' × C'') · z / |C'|³` its
/// curvature about the pull, and the parallel is regular where that is nowhere nothing. **Held,
/// not sampled**: the stretch is enclosed piece by piece from the curve's first and second rates
/// (`turning`), a piece whose least is not clear of nothing halved, until every
/// piece is clear (`Ok(None)`) or a point stands that is not: its parameter and the curve's radius
/// there. A curve neither proved clear nor shown to turn back in `TURN_PIECES` pieces is taken to
/// turn back, at the piece nearest it. `Err` for any other surface, or a curve whose second rate is
/// not enclosed (`turning`: any but a spline or an ellipse).
pub(crate) fn turned_back(base: &Surface,[t0,t1]: [f64;2],d: f64) -> Result<Option<(f64,f64)>,()> {
    let Surface::Extrusion(f,curve) = base else { return Err(()) };
    if d == 0. { return Ok(None) }
    let c = &**curve;
    let kappa = |t: f64| { let (_,d1,d2) = c.d2(t); dot(cross(d1,d2),f.z)/norm(d1).dpowi(3) };
    let one = Iv::point(1.);
    let mut todo = pieces(c,[t0,t1]);
    let mut read = 0;
    while let Some([a,z]) = todo.pop() {
        read += 1;
        let clear = turning(c,[a,z]).ok_or(())?.into_iter().all(|(e,ddc)| {
            let dc = e.d[0];
            let l2 = dc[0].square()+dc[1].square()+dc[2].square();
            let k = dot3(cross3(dc,ddc),c3(f.z))/(l2*Num::sqrt(l2));
            (one+k*Iv::point(d)).lo() > REGULAR
        });
        if clear { continue }
        let m = 0.5*(a+z);
        let k = kappa(m);
        if !(1.+d*k > REGULAR) || !(a < m && m < z) || read >= TURN_PIECES { return Ok(Some((m,1./k.abs()))) }
        todo.push([a,m]);
        todo.push([m,z]);
    }
    Ok(None)
}

/// **A curve read as a section of the drafts of the curve `base` sweeps**: its ordinate along the
/// pull and its move along the sheet's normal — the sheet's own curve lifted along the pull (the
/// same spline, its poles one step along `z` from the sheet's, within the rounding of a rigid
/// move), or the parallel of it so lifted (`PlaneParallel`).
fn section_of(base: &Surface,x: &Curve) -> Option<[f64;2]> {
    let (f,c) = sheet(base)?;
    // how far along the pull a spline stands from the sheet's own, being that curve lifted
    let lift = |x: &BSpline| -> Option<f64> {
        if x.degree != c.degree || x.knots != c.knots || x.weights != c.weights || x.periodic != c.periodic
            || x.poles.len() != c.poles.len() { return None }
        let at = dot(sub(*x.poles.first()?,c.poles[0]),f.z);
        let reach = x.poles.iter().chain(&c.poles).flatten().fold(1.,|m: f64,v| m.max(v.abs()));
        x.poles.iter().zip(&c.poles).all(|(q,p)| norm(sub(*q,add(*p,scale(f.z,at)))) <= 1e-12*reach).then_some(at)
    };
    match x {
        Curve::Defined(d) if let Some(p) = d.of::<PlaneParallel>() => {
            let Curve::BSpline(of) = &p.of else { return None };
            // (along `C' × z`, or against it where the way the plane faces is the other)
            let way = dot(p.w,f.z);
            ((way.abs()-1.).abs() <= 1e-12).then_some(())?;
            Some([lift(of)?,p.d*way.signum()])
        }
        Curve::BSpline(x) => lift(x).map(|at| [at,0.]),
        Curve::Ellipse(..) => lift(&round(x)?).map(|at| [at,0.]),
        _ => None,
    }
}

/// **Where two faces leaning off one curve meet** (`ssi::intersect`): each a draft of it, or a
/// parallel of it swept along the pull. A point near a plane curve stands at one foot `t`, an
/// ordinate `h` along the pull and a distance `d` along the sheet's normal, and in those each face
/// is one straight line of `(h, d)`, the same at every `t`: so two of them meet in the section
/// `(h, d)` where their lines cross, whole — the curve's parallel there, exact — and nowhere where
/// they cross past a draft's ends (an end's own section where they cross within `tol` of it). Held
/// where the foot is the only one: the curve closing on itself and bending one way all round
/// (`bends_one_way`), a point off it nearer than its sharpest bend has one foot (Blaschke's rolling
/// ball), and so has every point outside it. `None` for any other pair, one line lying along the
/// other, or a curve that bends both ways.
pub(crate) fn drafts_meeting(a: &Surface,b: &Surface,tol: f64) -> Option<Vec<Curve>> {
    let blend = |s: &Surface| s.defined::<Blend>().and_then(Draft::of);
    let (one,b) = match blend(a) { Some(x) => (x,b),None => (blend(b)?,a) };
    let (f,c) = sheet(&one.base)?;
    let whole = |t: [f64;2]| c.periodic && t == c.domain();
    // the other's line, and whether it ends
    let (ends,bounded) = match b {
        Surface::Defined(..) => { let x = b.defined::<Blend>()?; if !whole(x.ta) { return None } (Draft::over(&one.base,x)?,true) }
        Surface::Extrusion(g,x) => {
            if norm(cross(g.z,f.z)) > 1e-12*norm(g.z) { return None }
            let [h,d] = section_of(&one.base,x)?;
            ([[h,d],[h+one.ends[1][0]-one.ends[0][0]+1.,d]],false)
        }
        _ => return None,
    };
    if !whole(one.t) || !bends_one_way(&one.base) { return None }
    if [one.ends[0][1],one.ends[1][1],ends[0][1],ends[1][1]].into_iter().any(|d| turned_back(&one.base,one.t,d) != Ok(None)) { return None }
    let ([p,p1],[q,q1]) = (one.ends,ends);
    let (u,w) = ([p1[0]-p[0],p1[1]-p[1]],[q1[0]-q[0],q1[1]-q[1]]);
    let (lu,lw) = (u[0].dhypot(u[1]),w[0].dhypot(w[1]));
    if !(lu > 0. && lw > 0.) { return None }
    let det = u[0]*w[1]-u[1]*w[0];
    let off = [q[0]-p[0],q[1]-p[1]];
    if det.abs() <= crate::util::part::PARALLEL*lu*lw {
        // side by side: clear of one another, or one along the other
        return ((off[0]*u[1]-off[1]*u[0]).abs() > 2.*tol*lu).then(Vec::new)
    }
    let (s,r) = ((off[0]*w[1]-off[1]*w[0])/det,(off[0]*u[1]-off[1]*u[0])/det);
    let past = |x: f64,l: f64| if x < 0. { -x*l } else if x > 1. { (x-1.)*l } else { 0. };
    if past(s,lu) > tol || (bounded && past(r,lw) > tol) { return Some(vec![]) }
    let near = |x: f64,l: f64| if x.abs()*l <= tol { Some(0) } else if (x-1.).abs()*l <= tol { Some(1) } else { None };
    let [h,d] = match (near(s,lu),near(r,lw).filter(|_| bounded)) {
        (Some(k),_) => one.ends[k],
        (None,Some(k)) => ends[k],
        _ => [p[0]+s*u[0],p[1]+s*u[1]],
    };
    one.section(d,h).map(|x| vec![x])
}

/// **Where a line or a circle lying in a plane square to a draft's curve meets the draft**
/// (`query::curve_surface`): every point of such a plane, about where it cuts the curve, has its
/// foot there, so the curve stays at one `t` and in the draft's `(h, d)` is itself, beside the
/// draft's straight line: a line crosses it once, and a circle twice or, within `tol` of it, touches
/// it — as the round about an edge of the draft touches the draft moved. Each root the curve's own
/// parameter in `span`, a touch where it is one. Held, as `drafts_meeting` is, where a foot is the only one.
pub(crate) fn in_normal_plane(curve: &Curve,span: [f64;2],b: &Blend,tol: f64) -> Option<Vec<(f64,bool)>> {
    let one = Draft::of(b)?;
    let (f,c) = sheet(&one.base)?;
    let (o,far) = match *curve {
        Curve::Circle(ref g,r) => (g.o,r.abs()),
        Curve::Line {p,..} => (p,0.),
        _ => return None,
    };
    // the foot, and the way round the curve there: the plane's normal
    let level = |p: V| sub(p,scale(f.z,dot(sub(p,c.poles[0]),f.z)));
    let t = Curve::BSpline(c.clone()).inverse(level(o));
    let (q,dq) = c.d1(t);
    let along = unit(dq);
    let n = cross(along,f.z);
    if dot(sub(o,q),along).abs() > tol { return None }
    let slant = crate::util::part::ALIGNED;
    match *curve {
        Curve::Circle(ref g,_) => if norm(cross(g.z,along)) > slant { return None },
        Curve::Line {d,..} => if dot(d,along).abs() > slant*norm(d) { return None },
        _ => {}
    }
    let [t0,t1] = c.domain();
    if !(c.periodic && one.t == [t0,t1]) || !bends_one_way(&one.base) { return None }
    let read = |p: V| [dot(sub(p,q),f.z),dot(sub(p,q),n)];
    let [p,p1] = one.ends;
    let u = [p1[0]-p[0],p1[1]-p[1]];
    let l = u[0].dhypot(u[1]);
    if !(l > tol) { return None }
    let e = [u[0]/l,u[1]/l];
    let off = |x: [f64;2]| (x[1]-p[1])*e[0]-(x[0]-p[0])*e[1];
    let on = |x: [f64;2]| { let s = (x[0]-p[0])*e[0]+(x[1]-p[1])*e[1]; s >= -tol && s <= l+tol };
    let regular = |d: f64| turned_back(&one.base,one.t,d) == Ok(None);
    if !(regular(p[1]) && regular(p1[1])) { return None }
    let mut out = Vec::new();
    match *curve {
        Curve::Line {p: x,d} => {
            let (x,d) = (read(x),[dot(d,f.z),dot(d,n)]);
            let rate = d[1]*e[0]-d[0]*e[1];
            if rate.abs() <= slant*d[0].dhypot(d[1]) { return None }
            let s = -off(x)/rate;
            let at = [x[0]+s*d[0],x[1]+s*d[1]];
            if on(at) { out.push((s,false)) }
        }
        Curve::Circle(ref g,r) => {
            let x = read(o);
            if !(regular(x[1]-far) && regular(x[1]+far)) { return None }
            // the circle's parameter where it stands `a` along the draft's line from its middle's
            // foot on it
            let h = off(x);
            let angle = |a: f64| {
                let v = [a*e[0]+h*e[1],a*e[1]-h*e[0]];
                let w = add(scale(f.z,v[0]),scale(n,v[1]));
                (dot(w,g.y)*r.signum()).datan2(dot(w,g.x)*r.signum())
            };
            let mut push = |a: f64,touch: bool| {
                let mid = [x[0]+h*e[1],x[1]-h*e[0]];
                if !on([mid[0]+a*e[0],mid[1]+a*e[1]]) { return }
                // every turn of it the span holds, or comes within the tolerance of
                let (at,slack) = (angle(a),2.*tol/far);
                let mut t = at+TAU*((span[0]-slack-at)/TAU).ceil();
                while t <= span[1]+slack { out.push((t,touch)); t += TAU; }
            };
            if h.abs() > far+tol { return Some(vec![]) }
            if h.abs() >= far-tol { push(0.,true) } else {
                let a = (far*far-h*h).sqrt();
                push(a,false);
                push(-a,false);
            }
        }
        _ => {}
    }
    Some(out)
}

/// **A draft and the draft it is moved onto** (`offset::moved_face`): the curves of its own edges
/// carried along its normal, which need no reading on the surface.
pub(crate) struct Moved { from: Draft,to: Draft }

impl Moved {
    pub(crate) fn of(from: &Surface,to: &Surface) -> Option<Moved> {
        let (from,to) = (Draft::of(from.defined::<Blend>()?)?,to.defined::<Blend>()?);
        // (both read off one curve)
        Some(Moved {to:Draft {ends:Draft::over(&from.base,to)?,..from.clone()},from})
    }
    /// The edge `curve` over `t`, standing at `foot`, moved: an end's whole section the moved
    /// draft's there, a ruling the line beside it. `None` for any other.
    pub(crate) fn edge(&self,curve: &Curve,t: [f64;2],foot: &Foot) -> Option<Curve> {
        let Foot::Line {a,b,..} = *foot else { return None };
        if a[1] == b[1] && [a[0],b[0]] == [0.,1.] && t == self.from.t && (a[1] == 0. || a[1] == 1.) {
            let k = a[1] as usize;
            if section_of(&self.from.base,curve)? != self.from.ends[k] { return None }
            let [h,d] = self.to.ends[k];
            return self.to.section(d,h)
        }
        if let (true,Curve::Line {p,d}) = (a[0] == b[0],curve) {
            let (f,c) = sheet(&self.from.base)?;
            let [t0,t1] = self.from.t;
            let n = unit(cross(c.d2(t0+(t1-t0)*a[0]).1,f.z));
            let [dh,dd] = [0,1].map(|i| self.to.ends[0][i]-self.from.ends[0][i]);
            return Some(Curve::Line {p:add(*p,add(scale(f.z,dh),scale(n,dd))),d:*d})
        }
        None
    }
    /// A leaning plane's cut of the draft, moved with it.
    pub(crate) fn cut(&self,curve: &Curve) -> Option<Curve> {
        let cut = curve.defined::<Slant>()?;
        let (f,c) = sheet(&self.from.base)?;
        if cut.of != *c || cut.z != f.z { return None }
        let out = [0,1].map(|i| cut.out[i]+self.to.ends[0][i]-self.from.ends[0][i]);
        Some(Slant {out,..cut.clone()}.made().curve())
    }
}

/// Whether the closed curve a sheet sweeps bends one way about the pull all round, its curvature
/// held clear of nothing (or at nothing within a rounding) piece by piece from its enclosed rates.
fn bends_one_way(base: &Surface) -> bool {
    let Some((f,c)) = sheet(base) else { return false };
    let curve = Curve::BSpline(c.clone());
    let [t0,t1] = c.domain();
    let mut todo = pieces(&curve,[t0,t1]);
    let (mut way,mut read) = (0.,0);
    while let Some([a,z]) = todo.pop() {
        read += 1;
        let Some(rates) = turning(&curve,[a,z]) else { return false };
        for turn in rates.into_iter().map(|(e,ddc)| dot3(cross3(e.d[0],ddc),c3(f.z))) {
            let is = if turn.lo() > 0. { 1. } else if turn.hi() < 0. { -1. } else { 0. };
            if is == 0. {
                let m = 0.5*(a+z);
                if read >= TURN_PIECES || !(a < m && m < z) { return false }
                todo.push([a,m]);
                todo.push([m,z]);
                break
            }
            if way*is < 0. { return false }
            way = is;
        }
    }
    true
}

impl Draft {
    /// **A blend read as a draft**, by what it is made of: carried along a line, each section the
    /// curve of one sheet at an ordinate of its own (`section_of`) — the first that is a parallel
    /// (`PlaneParallel`) giving the curve and the pull it was moved square to — the line along that
    /// pull. `None` for any other blend.
    pub(crate) fn of(b: &Blend) -> Option<Draft> {
        let base = [&b.a,&b.b].into_iter().find_map(|c| {
            let p = c.defined::<PlaneParallel>()?;
            matches!(p.of,Curve::BSpline(_)).then(|| Surface::Extrusion(Frame::about(p.of.point(p.span[0]),p.w),Arc::new(p.of.clone())))
        })?;
        Some(Draft {ends:Draft::over(&base,b)?,base,t:b.ta})
    }
    /// The ends of the blend `b` as a draft of the curve `base` sweeps.
    fn over(base: &Surface,b: &Blend) -> Option<[[f64;2];2]> {
        let Carry::Line {delta} = b.carry else { return None };
        let (f,_) = sheet(base)?;
        if b.ta != b.tb || norm(cross(delta,f.z)) > 1e-12*norm(delta) { return None }
        let (a,z) = (section_of(base,&b.a)?,section_of(base,&b.b)?);
        Some([a,[z[0]+dot(delta,f.z),z[1]]])
    }
    /// The curve moved `d` along the sheet's normal in its plane, at the ordinate `at`: the
    /// curve itself lifted where `d` is nothing, else its exact parallel (`PlaneParallel`), each
    /// point at its own parameter. `None` where the sheet has no offset by `d`.
    pub(crate) fn section(&self,d: f64,at: f64) -> Option<Curve> {
        let (f,c) = sheet(&self.base)?;
        let of = Curve::BSpline(c.clone()).moved(&Rigid {r:Rigid::identity().r,t:scale(f.z,at)});
        if d == 0. { return Some(of) }
        PlaneParallel::new(of,f.z,d,None).map(PlaneParallel::curve)
    }
    /// **The face, as the blend of its end sections** — `(1 − v) A + v B` carried `v` of the way
    /// from one ordinate to the other, `B` the far section placed at the near one's ordinate — its
    /// ruling at `t` the segment joining the two sections' points at `t`.
    pub(crate) fn blend(&self) -> Option<Blend> {
        let (f,c) = sheet(&self.base)?;
        let [[a,da],[b,db]] = self.ends;
        // (round once on a curve closed with no corner: periodic in `u`, a foot found across its
        // seam as anywhere else)
        let closed = c.periodic && (self.t[1]-self.t[0]).abs() == c.width();
        Some(Blend::of(self.section(da,a)?,self.t,self.section(db,a)?,self.t,Carry::Line {delta:scale(f.z,b-a)},closed))
    }
    /// Whether a surface is a draft.
    pub(crate) fn of_surface(s: &Surface) -> bool { s.defined::<Blend>().is_some_and(|b| Draft::of(b).is_some()) }
    /// The face's surface, its frame at the first section.
    pub(crate) fn surface(&self) -> Option<Surface> {
        let (f,_) = sheet(&self.base)?;
        Some(Surface::Defined(Frame {o:add(f.o,scale(f.z,self.ends[0][0])),..*f},crate::geom::DefinedSurface::new(self.blend()?)))
    }
    /// **A closed curve's wall leaned about the plane through `neutral` square to its sweep**
    /// (`draft::drafted`): `wall` a curve closing with no corner swept along its frame's `z`, its
    /// section at a height above the plane its parallel, moved `slope` along the wall's normal for
    /// each unit of it along `z`. It spans the ordinates `reach` as far as its sections turn back
    /// nowhere, and always past `own`, those the face itself spans: each end is brought back
    /// toward its own by halves until its section is held clear. Its normal faces as the wall's
    /// does. Refused for a wall of any other curve, or where a section within `own` turns back.
    pub(crate) fn leaned(wall: &Surface,neutral: V,slope: f64,own: [f64;2],reach: [f64;2]) -> Result<Draft,KernelError> {
        let none = |why: &str| KernelError::failed(format!("the curve its face is swept from {why}"));
        let Surface::Extrusion(f,c) = wall else { return Err(none("is not a curve's sweep along a line")) };
        let c = round(c).ok_or_else(|| none("does not close on itself with no corner"))?;
        let at = |p: V| dot(sub(p,f.o),f.z);
        let level = at(c.poles[0]);
        let flat = c.poles.iter().fold(1f64,|m,p| m.max(norm(sub(*p,f.o))));
        if c.poles.iter().any(|&p| (at(p)-level).abs() > crate::util::part::ALIGNED*flat) { return Err(none("does not lie square to its sweep")) }
        let (t,h0) = (c.domain(),at(neutral));
        // (the sheet's own height is its curve's: its ordinate is read from there)
        let base = Surface::Extrusion(*f,Arc::new(Curve::BSpline(Arc::new(c))));
        let bent = |h: f64| turned_back(&base,t,slope*(h-h0)).map_err(|()| none("has no curvature read"));
        let mut ends = [[0.;2];2];
        for k in 0..2 {
            if let Some((_,r)) = bent(own[k])? {
                return Err(KernelError::failed(format!("the draft moves its curve {} past the centre of its sharpest bend (of radius {r} or less): \
                    its section turns back on itself",(slope*(own[k]-h0)).abs())))
            }
            let mut far = reach[k]-own[k];
            let mut halvings = 0;
            while bent(own[k]+far)?.is_some() {
                far *= 0.5;
                halvings += 1;
                if halvings > 20 { return Err(KernelError::failed("the draft brings its curve to the centre of its sharpest bend at the face's end")) }
            }
            let h = own[k]+far;
            ends[k] = [h-level,slope*(h-h0)];
        }
        let one = Draft {base,t,ends};
        let mid = 0.5*(t[0]+t[1]);
        let turned = || Some(dot(one.surface()?.normal_raw([0.5,0.5]),wall_normal(&one.base,mid)?) < 0.);
        Ok(if turned().ok_or_else(|| none("has no normal"))? { Draft {ends:[one.ends[1],one.ends[0]],..one} } else { one })
    }
    /// **The draft standing `e` off it along its normal** (`S_u × S_v`, along `Δh n − Δd z`),
    /// over the same parameters: each section `e Δh / l` farther along the sheet's normal and
    /// `e Δd / l` back along the pull. `None` where a section of it would pass a centre of the
    /// curve's curvature — there the offset folds, as the parallel does — and for a draft of no
    /// height or one whose own sections do.
    pub(crate) fn offset(&self,e: f64) -> Option<Draft> {
        let [[a,da],[b,db]] = self.ends;
        let (h,k) = (b-a,db-da);
        let l = h.dhypot(k);
        if !(l > 0.) { return None }
        // (a section between two regular ones is regular: `1 + d κ` is linear in `d`)
        let regular = |d: f64| turned_back(&self.base,self.t,d) == Ok(None);
        let (dz,dn) = (-e*k/l,e*h/l);
        [da,db,da+dn,db+dn].into_iter().all(regular).then(|| Draft {ends:[[a+dz,da+dn],[b+dz,db+dn]],..self.clone()})
    }
    /// **Where the plane through `o` square to `n` cuts the face**: for a plane square to the
    /// pull, the section at its ordinate — the curve's parallel there, exact, an end's own section
    /// where the plane holds that end within `tol`, and nowhere (`Some(None)`) where it passes the
    /// face by, beyond either end by more than that. `None` for a plane leaning to the pull, and a
    /// draft of no height.
    pub(crate) fn cut(&self,o: V,n: V,tol: f64) -> Option<Option<Curve>> {
        let (f,_) = sheet(&self.base)?;
        if norm(cross(n,f.z)) > 1e-12*norm(n) { return None }
        let [[a,da],[b,db]] = self.ends;
        let at = dot(sub(o,f.o),f.z);
        if !((b-a).abs() > tol) { return None }
        if (at-a).abs() <= tol { return self.section(da,a).map(Some) }
        if (at-b).abs() <= tol { return self.section(db,b).map(Some) }
        let v = (at-a)/(b-a);
        if !(0.0..=1.0).contains(&v) { return Some(None) }
        self.section(da+v*(db-da),at).map(Some)
    }
    /// **Where the plane through `o` square to `m`, leaning to the pull, cuts the face** (a draft
    /// closing round its curve): each ruling crosses it once, so the cut is one closed curve over
    /// the draft's own parameter (`Slant`), exact, wherever every ruling's crossing is held inside
    /// the face; nowhere (`Some(None)`) where every ruling is held to one side of it. `None` where
    /// a ruling may run along the plane, or the plane leaves the face across an end.
    pub(crate) fn slanted(&self,o: V,m: V) -> Option<Option<Curve>> {
        let (f,c) = sheet(&self.base)?;
        let [[a,da],[b,db]] = self.ends;
        if !(c.periodic && self.t == c.domain()) || a == b { return None }
        let cut = Slant {of:c.clone(),z:f.z,from:self.ends[0],run:[b-a,db-da],out:[0.;2],o,m,speed:0.,size:0.};
        let curve = Curve::BSpline(c.clone());
        let mut todo = pieces(&curve,self.t);
        let (mut side,mut read) = (None,0);
        while let Some([a,z]) = todo.pop() {
            read += 1;
            for x in turning(&curve,[a,z])? {
                let is = cut.held(&x).and_then(|r| r.s.bounds()).and_then(|[lo,hi]|
                    if lo > 0. && hi < 1. { Some(0) } else if hi < 0. { Some(-1) } else if lo > 1. { Some(1) } else { None });
                match is {
                    Some(k) => if *side.get_or_insert(k) != k { return None },
                    None => {
                        let mid = 0.5*(a+z);
                        if read >= TURN_PIECES || !(a < mid && mid < z) { return None }
                        // (a crossing at an end is held on neither side of it, however short the piece)
                        let k = match cut.at(mid).s { s if s <= 0. => -1,s if s >= 1. => 1,_ => 0 };
                        if side.is_some_and(|x| x != k) { return None }
                        todo.extend([[a,mid],[mid,z]]);
                        break
                    }
                }
            }
        }
        Some((side? == 0).then(|| cut.made().curve()))
    }
}

/// The normal of a curve's sweep at the curve's `t`.
fn wall_normal(base: &Surface,t: f64) -> Option<V> { base.normal([t,0.]) }

/// The knot spans of `c` over `t`.
fn pieces(c: &Curve,[t0,t1]: [f64;2]) -> Vec<[f64;2]> {
    let mut cuts = vec![t0];
    cuts.extend(c.breaks([t0,t1]));
    cuts.push(t1);
    cuts.windows(2).map(|w| [w[0],w[1]]).filter(|w| w[1] > w[0]).collect()
}

/// **A leaning plane's cut of a draft, and that cut carried along the draft's normal** (a
/// `geom::CurveDefinition`): over the drafted curve's own parameter `t`, the point of the ruling at
/// `t` on the plane, `C(t) + h z + d n(t)` with `(h, d) = from + s run`, `s = ((o − C) · m − h₀ z·m −
/// d₀ n·m) / (Δh z·m + Δd n·m)`, moved `out` in `(h, d)` — the draft's normal being one all along a
/// ruling, and the same step of `(h, d)` at every one. Its rate is the quotient's; its second rate
/// a central difference of the first, as `PlaneParallel`'s.
#[derive(Clone,Debug,PartialEq)]
pub(crate) struct Slant {
    of: Arc<BSpline>,z: V,from: [f64;2],run: [f64;2],out: [f64;2],o: V,m: V,
    /// Its greatest rate and the diagonal of its box, read as it is made (`made`).
    speed: f64,size: f64,
}

/// A `Slant` at a parameter: its curve's point and rate, the normal and its, and how far along
/// the ruling it stands and how fast that runs.
struct At { c: V,dc: V,n: V,dn: V,s: f64,ds: f64 }
/// The same held over a stretch.
struct Held { n: I3,dn: I3,s: Iv,ds: Iv }

/// How many pieces of its span a `Slant`'s box is read over.
const PIECES: usize = 32;

impl Slant {
    fn made(mut self) -> Slant {
        let [a,z] = self.of.domain();
        self.speed = (0..=2*PIECES).map(|k| norm(self.d1(a+(z-a)*k as f64/(2*PIECES) as f64).1)).fold(0.,f64::max);
        self.size = crate::geom::diagonal(self.bounds([a,z]));
        self
    }
    fn curve(self) -> Curve { Curve::Defined(Defined::new(self)) }
    fn at(&self,t: f64) -> At {
        let (c,dc,ddc) = self.of.d2(t);
        let (k,dk) = (cross(dc,self.z),cross(ddc,self.z));
        let l = norm(k);
        let n = scale(k,1./l);
        let dn = scale(sub(dk,scale(n,dot(n,dk))),1./l);
        let ([h,d],[dh,dd]) = (self.from,self.run);
        let (zm,nm,dnm) = (dot(self.z,self.m),dot(n,self.m),dot(dn,self.m));
        let (num,den) = (dot(sub(self.o,c),self.m)-h*zm-d*nm,dh*zm+dd*nm);
        let s = num/den;
        At {c,dc,n,dn,s,ds:(-dot(dc,self.m)-d*dnm-s*dd*dnm)/den}
    }
    /// The stretch `x` of its curve (`plane_parallel::turning`) read so: `None` where the curve may
    /// stand still or a ruling may run along the plane.
    fn held(&self,(e,ddc): &(Patch<1>,I3)) -> Option<Held> {
        let (n,dn) = plane_normal(self.z,e.d[0],*ddc)?;
        let p = Iv::point;
        let ([h,d],[dh,dd]) = (self.from,self.run);
        let m = c3(self.m);
        let (zm,nm,dnm) = (dot3(c3(self.z),m),dot3(n,m),dot3(dn,m));
        let den = p(dh)*zm+p(dd)*nm;
        if !(den.lo() > 0. || den.hi() < 0.) { return None }
        let s = (dot3(sub3(c3(self.o),e.at),m)-p(h)*zm-p(d)*nm)/den;
        let ds = (p(0.)-dot3(e.d[0],m)-p(d)*dnm-s*p(dd)*dnm)/den;
        Some(Held {n,dn,s,ds})
    }
}

impl CurveDefinition for Slant {
    fn kind(&self) -> &'static str { "slant" }
    fn whose(&self) -> &'static str { "a leaning plane's cut of a drafted face's" }
    fn d2(&self,t: f64) -> (V,V,V) {
        const H: f64 = 1e-5;
        let (x,d) = self.d1(t);
        let [a,z] = self.of.domain();
        let h = H*(z-a);
        (x,d,scale(sub(self.d1(t+h).1,self.d1(t-h).1),0.5/h))
    }
    fn d1(&self,t: f64) -> (V,V) {
        let x = self.at(t);
        let (h,d) = (self.from[0]+x.s*self.run[0]+self.out[0],self.from[1]+x.s*self.run[1]+self.out[1]);
        (add(x.c,add(scale(self.z,h),scale(x.n,d))),
         add(x.dc,add(scale(x.dn,d),scale(add(scale(self.z,self.run[0]),scale(x.n,self.run[1])),x.ds))))
    }
    fn enclose(&self,[a,z]: [f64;2]) -> Patch<1> {
        let none = Patch {at:[Iv::ANY;3],d:[[Iv::ANY;3]],proved:false};
        let Some(read) = turning(&Curve::BSpline(self.of.clone()),[a,z]) else { return none };
        let p = Iv::point;
        read.iter().map(|x| {
            let Some(r) = self.held(x) else { return none };
            let (h,d) = (p(self.from[0]+self.out[0])+r.s*p(self.run[0]),p(self.from[1]+self.out[1])+r.s*p(self.run[1]));
            let way = add3(scale3(c3(self.z),p(self.run[0])),scale3(r.n,p(self.run[1])));
            Patch {at:add3(x.0.at,add3(scale3(c3(self.z),h),scale3(r.n,d))),
                d:[add3(x.0.d[0],add3(scale3(r.dn,d),scale3(way,r.ds)))],proved:x.0.proved}
        }).reduce(Patch::hull).unwrap_or(none)
    }
    fn domain(&self) -> Option<[f64;2]> { Some(self.of.domain()) }
    fn period(&self) -> Option<f64> { Some(self.of.width()) }
    fn breaks(&self,ab: [f64;2]) -> Vec<f64> { Curve::BSpline(self.of.clone()).breaks(ab) }
    fn bounds(&self,[a,z]: [f64;2]) -> Box3 {
        let mut out = EMPTY;
        for k in 0..PIECES {
            let t = [a+(z-a)*k as f64/PIECES as f64,a+(z-a)*(k+1) as f64/PIECES as f64];
            let mut read = |t: [f64;2]| match self.enclose(t).at.map(|x| x.bounds()) {
                [Some(x),Some(y),Some(z)] => { widen(&mut out,([x[0],y[0],z[0]],[x[1],y[1],z[1]])); true }
                _ => false,
            };
            if !read(t) {
                // (a wide piece the enclosure reads nothing over, halved; the whole of space where
                // that reads none either)
                for j in 0..PIECES {
                    let at = |j: usize| t[0]+(t[1]-t[0])*j as f64/PIECES as f64;
                    if !read([at(j),at(j+1)]) { return ([f64::NEG_INFINITY;3],[f64::INFINITY;3]) }
                }
            }
        }
        out
    }
    fn speed(&self) -> f64 { self.speed }
    fn size(&self) -> f64 { self.size }
    /// Newton from the drafted curve's own foot of `p` seen along the pull.
    fn inverse(&self,p: V) -> f64 {
        let level = sub(p,scale(self.z,dot(sub(p,self.of.poles[0]),self.z)));
        crate::geom::newton(&|t| CurveDefinition::d2(self,t),p,Curve::BSpline(self.of.clone()).inverse(level),None)
    }
    /// The plane it lies in, `out` along the draft's normal leaving it.
    fn flat(&self) -> Option<Frame> { (self.out == [0.;2]).then(|| Frame::about(self.point(self.of.domain()[0]),unit(self.m))) }
    fn moved(&self,m: &Rigid) -> Curve {
        let Curve::BSpline(of) = Curve::BSpline(self.of.clone()).moved(m) else { unreachable!("a spline moved is one") };
        Slant {of,z:m.vector(self.z),o:m.point(self.o),m:m.vector(self.m),..*self}.curve()
    }
    /// The curve reflected: `C' × z` turns over under a reflection, so the pull is reflected and
    /// turned about, and every ordinate along it with it.
    fn reflected(&self,m: &Rigid) -> Result<Curve,KernelError> {
        let Curve::BSpline(of) = Curve::BSpline(self.of.clone()).reflected(m)? else { return Err(KernelError::failed("a spline reflected is none")) };
        let over = |[h,d]: [f64;2]| [-h,d];
        Ok(Slant {of,z:scale(m.vector(self.z),-1.),from:over(self.from),run:over(self.run),out:over(self.out),o:m.point(self.o),m:m.vector(self.m),..*self}.curve())
    }
}
