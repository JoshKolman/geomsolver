//! **A curve on a surface carried along the surface's normal, exactly** (a `geom::CurveDefinition`): every
//! point `q(t)` of a curve lying on a surface `base` moved `d` along its unit normal at its foot,
//! `q(t) + d N(u(t), v(t))`, onto `under`, the surface standing `d` off `base` over the same
//! parameters (`Surface::normal_moved`: a cone's, a torus's, a B-spline sheet's offset,
//! `Surface::Offset`) — whose edge moved with its face (`offset::carried_sweep`) is no curve of
//! the kernel's own kinds (a parabola's offset is of degree six and has no rational parameter, an
//! ellipse's on a cone is no conic). A face moved keeps its pcurves and the curve keeps its
//! parameter: `t` here is `t` on the curve it was carried from, and the ruling joining the two at
//! one `t` is the normal there — what a wall the edge sweeps is ruled along (`blend::Blend`). Its
//! point is `q + (P − B)` at the foot `(u, v)` of `q`, `P` the offset's point and `B` the base's,
//! so it stands exactly `d` off `q` along the normal however finely the foot settles; its rate
//! `q' + (P_u − B_u) u' + (P_v − B_v) v'`, `(u', v')` the curve's rate read in the parameters, the
//! offset's partials Weingarten's (`Surface::d1`); its second rate a central difference of the
//! first, as a loft's rail's. The foot and its rate are the face's pcurve's where it has one in
//! closed form (`Foot`, a line or a curve of the parameters), and otherwise `q` inverted onto
//! `base` and its rate solved there.
use crate::KernelError;
#[allow(unused_imports)]
use crate::util::fmath::Det;
use crate::enclose::{add3,c3,dot3,iv,meet3,normal_at,scale3,sub3,Enclosed,Patch,I3};
use crate::geom::{curve_domain,Box3,Curve,CurveDefinition,Defined,Frame,Rigid,Surface,Uv,V};
use crate::blend::Blend;
use crate::drafts::{sheet,Draft};
use crate::util::interval::{Iv,Num};
use std::sync::Arc;
use crate::util::space::{add,norm,scale,sub};

/// Where a curve stands in its surface's parameters as its own parameter runs, as the face it
/// bounds says (`topo::Pcurve`): a line, `a` at `t[0]` and `b` at `t[1]` (read on past them along
/// it), or a curve of the parameters read at the curve's own parameter.
#[derive(Clone,Debug,PartialEq)]
pub enum Foot { Line { t: [f64;2],a: Uv,b: Uv },Curve(Arc<Curve>) }

impl Foot {
    /// The foot at `t` and its rate.
    fn d1(&self,t: f64) -> (Uv,Uv) {
        match *self {
            Foot::Line {t:[t0,t1],a,b} => {
                let rate = [(b[0]-a[0])/(t1-t0),(b[1]-a[1])/(t1-t0)];
                ([a[0]+rate[0]*(t-t0),a[1]+rate[1]*(t-t0)],rate)
            }
            Foot::Curve(ref c) => { let (p,d) = c.d1(t); ([p[0],p[1]],[d[0],d[1]]) }
        }
    }
    /// The foot at `t`.
    fn at(&self,t: f64) -> Uv {
        match *self { Foot::Line {..} => self.d1(t).0,Foot::Curve(ref c) => { let p = c.point(t); [p[0],p[1]] } }
    }
}

/// The curve `of`, on `base`, carried `d` along its normal onto `under`, `base`'s offset over the
/// same parameters; `speed` its greatest, read once; `foot` where `of` stands on `base`, where
/// its face gives it in closed form.
#[derive(Clone,Debug,PartialEq)]
pub struct Parallel { pub of: Curve,pub base: Surface,pub under: Surface,pub d: f64,pub speed: f64,pub foot: Option<Foot> }

impl Parallel {
    /// `of`, lying on `base` at `foot` (where it is known), carried `d` along its normal onto
    /// `under`, which stands `d` off `base` over its own parameters (`Surface::normal_moved`).
    pub(crate) fn new(of: Curve,base: Surface,under: Surface,d: f64,foot: Option<Foot>) -> Parallel {
        let mut p = Parallel {of,base,under,d,speed:0.,foot};
        // sampled along `of`'s domain where it has one, else about the origin
        let [a,z] = crate::geom::curve_domain(&p.of).unwrap_or([-1.,1.]);
        p.speed = (0..=64).map(|k| norm(p.d1(a+(z-a)*k as f64/64.).1)).fold(0.,f64::max);
        p
    }
    /// **The turn its foot is written over**, its start and its length: where the curve closes on
    /// itself and its foot is a line of the parameters over exactly one turn, that line is the
    /// foot round the whole curve — a sheet closed round on itself is not read round by its
    /// parameters (a spline's sheet carries on past its domain by its own polynomials, away from
    /// itself) — so a parameter a turn on is read where it stands on that turn, the same point of
    /// the curve (`turn`, and the enclosure, `parallel::enclosed`). None for a foot over
    /// a stretch of the curve, read on past its ends along its line.
    pub(crate) fn round(&self) -> Option<(f64,f64)> {
        let (Some(Foot::Line {t:[t0,t1],..}),Some(p)) = (&self.foot,self.of.period()) else { return None };
        ((t1-t0).abs() == p).then_some((*t0,p))
    }
    /// `t` on the turn its foot is written over (`round`).
    fn turn(&self,t: f64) -> f64 {
        match self.round() { Some((t0,p)) => t0+(t-t0).rem_euclid(p),None => t }
    }
    /// `C`, `C'`.
    pub(crate) fn d1(&self,t: f64) -> (V,V) {
        let t = self.turn(t);
        let (q,dq) = self.of.d1(t);
        let (uv,rate) = match self.foot { Some(ref f) => { let (uv,r) = f.d1(t); (uv,Some(r)) },None => (self.base.continued_inverse(q),None) };
        let (b,bu,bv) = ground(&self.base).d1(uv);
        let (p,pu,pv) = self.under.d1(uv);
        let [du,dv] = rate.unwrap_or_else(|| crate::geom::solved(bu,bv,dq));
        (add(q,sub(p,b)),add(dq,add(scale(sub(pu,bu),du),scale(sub(pv,bv),dv))))
    }
    /// `C`, `C'`, `C''`: the last a central difference of the first, exact enough for the curvature
    /// a sampler reads (`blend::Iso`'s).
    pub(crate) fn d2(&self,t: f64) -> (V,V,V) {
        const H: f64 = 1e-5;
        let (x,d) = self.d1(t);
        let h = H*(1.+t.abs());
        (x,d,scale(sub(self.d1(t+h).1,self.d1(t-h).1),0.5/h))
    }
    pub(crate) fn point(&self,t: f64) -> V {
        let t = self.turn(t);
        let q = self.of.point(t);
        let uv = match self.foot { Some(ref f) => f.at(t),None => self.base.continued_inverse(q) };
        add(q,sub(self.under.point(uv),ground(&self.base).point(uv)))
    }
    /// Where Newton seeks its point nearest `p` from (`Curve::inverse`): the foot of `p` on `under`
    /// is the foot on `base` of the point `of` is carried from, read on `of`.
    pub(crate) fn seed(&self,p: V) -> f64 { self.of.inverse(self.base.point(self.under.continued_inverse(p))) }
    /// A box about it over `[t0, t1]`, never smaller: `of`'s grown by `|d|`, as far as any point
    /// of it stands from the point it is carried from.
    pub(crate) fn bounds(&self,t: [f64;2]) -> Box3 {
        let (lo,hi) = self.of.bounds(t);
        let r = self.d.abs();
        (lo.map(|x| x-r),hi.map(|x| x+r))
    }
    /// Moved by `m`: its surfaces' parameters, and so its foot, are kept.
    pub(crate) fn moved(&self,m: &Rigid) -> Parallel {
        Parallel {of:self.of.moved(m),base:self.base.moved(m),under:self.under.moved(m),foot:self.foot.clone(),..*self}
    }
    /// Reflected by the improper motion `m`: the normal turns over with it, so the curve is the
    /// reflected one carried `−d` along the reflected base's normal (an offset's `−e`); a
    /// surface reflected may run its parameters the other way, so its foot is searched for.
    pub(crate) fn reflected(&self,m: &Rigid) -> Result<Parallel,KernelError> {
        Ok(Parallel {of:self.of.reflected(m)?,base:self.base.reflected(m)?.0,under:self.under.reflected(m)?.0,d:-self.d,foot:None,
            ..*self})
    }
}

/// **A face's surface as its offset is laid on it**: a sheet's offset is read on the sheet's
/// continuation past its domain (`Surface::Offset`), so there the sheet is too — its offset by
/// nothing — where the sheet itself would be held at its edge and the two part by more than the
/// distance.
pub(crate) fn ground(base: &Surface) -> std::borrow::Cow<'_,Surface> {
    use std::borrow::Cow;
    match base { Surface::BSpline(f,n) => Cow::Owned(Surface::Offset(*f,n.clone(),0.)),s => Cow::Borrowed(s) }
}

impl Parallel {
    /// The curve it is: its definition held (`Curve::Defined`).
    pub fn curve(self) -> Curve { Curve::Defined(Defined::new(self)) }
}

impl CurveDefinition for Parallel {
    fn kind(&self) -> &'static str { "parallel" }
    fn whose(&self) -> &'static str { "a face's moved edge's" }
    fn d2(&self,t: f64) -> (V,V,V) { Parallel::d2(self,t) }
    fn d1(&self,t: f64) -> (V,V) { Parallel::d1(self,t) }
    fn point(&self,t: f64) -> V { Parallel::point(self,t) }
    fn enclose(&self,t: [f64;2]) -> Patch<1> { enclosed(self,t) }
    /// The curve's it is carried from.
    fn domain(&self) -> Option<[f64;2]> { curve_domain(&self.of) }
    /// The curve's it is carried from.
    fn period(&self) -> Option<f64> { self.of.period() }
    /// The curve's it is carried from.
    fn breaks(&self,ab: [f64;2]) -> Vec<f64> { self.of.breaks(ab) }
    /// The curve's it is carried from.
    fn turning(&self) -> f64 { self.of.turning() }
    fn bounds(&self,t: [f64;2]) -> Box3 { Parallel::bounds(self,t) }
    /// Its greatest, read once as it is made.
    fn speed(&self) -> f64 { self.speed }
    /// Newton (`geom::newton`) from the foot of the point it carries (`seed`), held to the domain
    /// of the curve it is carried from where that does not close.
    fn inverse(&self,p: V) -> f64 {
        crate::geom::newton(&|t| Parallel::d2(self,t),p,self.seed(p),if self.of.period().is_some() { None } else { curve_domain(&self.of) })
    }
    fn moved(&self,m: &Rigid) -> Curve { Parallel::moved(self,m).curve() }
    fn reflected(&self,m: &Rigid) -> Result<Curve,KernelError> { Ok(Parallel::reflected(self,m)?.curve()) }
}

/// **A curve carried along its surface's normal** (the module's `Parallel`), `q + d N` and its rate,
/// within `q` grown by `|d|` (which it is never farther from). On a plane, a cylinder, a cone, a
/// sphere or a torus (not a lemon) the unit normal is a closed form of the point itself (`normal_at`:
/// `cos α ρ̂ − sin α z` on a cone, `(q − c)/r` on a torus, `c` the middle circle's point nearest), so
/// `q + d N(q)` and `q' + d N'(q) q'` are enclosed from `q`'s own enclosure, whatever the face's
/// pcurve. On any other kind, `q + (P − B)` at its foot and `q' + (P_u − B_u) u' + (P_v − B_v) v'`
/// where its foot is the face's pcurve (`Foot`), the foot and its rate enclosed from it, and the
/// two surfaces' points and partials over the box of parameters it reaches (onto a sheet's offset,
/// which encloses its point and not its partials, its rate not read). Where its foot is searched
/// for, or a surface encloses nothing, only the grown `q`: its rate not read.
fn enclosed(m: &Parallel,t: [f64;2]) -> Patch<1> {
    let e = m.of.enclose([t]);
    let r = Iv::new(-m.d.abs(),m.d.abs());
    let near = add3(e.at,[r;3]);
    let rough = Patch {at:near,d:[[Iv::ANY;3]],proved:e.proved};
    if !e.bounded() { return rough }
    if let Some((n,dn)) = normal_at(&m.base,e.at,e.d[0]) {
        let d = Iv::point(m.d);
        let (at,rate) = (add3(e.at,scale3(n,d)),add3(e.d[0],scale3(dn,d)));
        let p = Patch {at:meet3(at,near),d:[rate],proved:e.proved};
        if p.bounded() { return p }
    }
    // **on a curve swept along a line or turned about an axis, and on a draft**, the normal is the profile's at the
    // curve's foot on it: read over the profile's parameters the curve's box can reach
    // (`profile_reach`), so the point is held to the curve's own box moved along that normal, not
    // grown by `|d|` every way (a face's moved edge, read against the wall beside it, was never
    // excluded where it stands a whole `d` clear)
    if let (None,Some((n,dn))) = (&m.foot,profile_normal(&m.base,&e).or_else(|| draft_normal(&m.base,&e))) {
        let d = Iv::point(m.d);
        let at = meet3(add3(e.at,scale3(n,d)),near);
        if at.iter().all(|x| x.bounds().is_some()) { return Patch {at,d:[add3(e.d[0],scale3(dn,d))],proved:e.proved} }
    }
    // **a curve closed on itself is read on the turn its foot is written over**
    // (`Parallel::round`): a stretch whole turns on is taken back by them, and one across the
    // turn's end is its two pieces, each on its own side of it
    if let Some((t0,p)) = m.round() {
        let (lo,hi) = (t[0].min(t[1]),t[0].max(t[1]));
        let back = ((lo-t0)/p).floor()*p;
        let end = t0+back+p;
        if hi-lo >= p { return rough }
        if hi > end {
            let piece = |t: [f64;2],back: f64| on_foot(m,&m.of.enclose([t]),t,back);
            return match [piece([lo,end],back),piece([end,hi],back+p)] { [Some(a),Some(b)] => a.hull(b),_ => rough }
        }
        return on_foot(m,&e,[lo,hi],back).unwrap_or(rough)
    }
    on_foot(m,&e,t,0.).unwrap_or(rough)
}

/// **The unit normal of a curve swept along a line, or turned about an axis, along a curve `e` lying
/// on it, and how fast it turns**, held: the profile's own normal `n(u)` in its plane
/// (`plane_parallel::plane_normal`) — the same all along each line, or turned with the curve's
/// direction `ρ̂` off the axis, `n_ρ ρ̂ + n_z z` — at the curve's foot `u` on the profile. The foot
/// runs at `u' = q' · c' / |c'|²`, `q` the curve's shadow in the profile's plane (its point along
/// the sweep, or its distance off the axis and height), which is the profile's. Each run of the
/// profile's reach is read alone and their readings joined: the two ends of a closed profile,
/// about its seam, read as one stretch were its whole turn, its normal every way. `None` for any
/// other surface, where the profile's second rate is not enclosed (`turning`), and where a turned
/// curve's may reach the axis.
fn profile_normal(base: &Surface,e: &Patch<1>) -> Option<(I3,I3)> {
    use crate::enclose::{c3,dot3,frame_dir_local,frame_local,hull3};
    use crate::plane_parallel::{plane_normal,turning};
    let zero = Iv::point(0.);
    // the plane the profile lies in, the curve's shadow in it and that shadow's rate, the normal's
    // sense and, turned, the way off the axis and its rate
    let (c,g,shadow,rate,w,turn) = match base {
        Surface::Extrusion(f,c) => {
            let (l,dl) = (frame_local(f,e.at),frame_dir_local(f,e.d[0]));
            (c,*f,[l[0],l[1]],[dl[0],dl[1]],f.z,None)
        }
        Surface::Revolution(f,c) => {
            let (l,dl) = (frame_local(f,e.at),frame_dir_local(f,e.d[0]));
            let rho = (l[0].square()+l[1].square()).sqrt();
            if !(rho.lo() > 0.) { return None }
            let r = [l[0]/rho,l[1]/rho];
            let along = r[0]*dl[0]+r[1]*dl[1];
            let dr = [(dl[0]-r[0]*along)/rho,(dl[1]-r[1]*along)/rho];
            let out = |v: [Iv;2]| crate::enclose::frame_dir(f,[v[0],v[1],zero]);
            (c,Frame {o:f.o,x:f.x,y:f.z,z:scale(f.y,-1.)},[rho,l[2]],[along,dl[2]],scale(f.y,-1.),Some((out(r),out(dr))))
        }
        _ => return None,
    };
    let runs = profile_reach(c,&g,[shadow[0].bounds()?,shadow[1].bounds()?])?;
    let mut read: Option<(I3,I3)> = None;
    for u in runs { for (pc,ddc) in turning(c,u)? {
        let (n,dn) = plane_normal(w,pc.d[0],ddc)?;
        let dc = frame_dir_local(&g,pc.d[0]);
        let du = (rate[0]*dc[0]+rate[1]*dc[1])/(dc[0].square()+dc[1].square());
        let dn = scale3(dn,du);
        let (n,dn) = match turn {
            None => (n,dn),
            Some((r,dr)) => {
                let (x,y) = (c3(g.x),c3(g.y));
                let (nr,nz,dnr,dnz) = (dot3(n,x),dot3(n,y),dot3(dn,x),dot3(dn,y));
                (add3(scale3(r,nr),scale3(y,nz)),add3(add3(scale3(r,dnr),scale3(dr,nr)),scale3(y,dnz)))
            }
        };
        read = Some(match read { None => (n,dn),Some((a,b)) => (hull3(a,n),hull3(b,dn)) });
    } }
    read
}

/// **The unit normal of a draft along a curve `e` lying on it, and how fast it turns**, held as
/// `profile_normal` holds a swept curve's: `(Δh n(t) − Δd z) / l`, the same all along each ruling,
/// at the ruling the curve's point stands on. Its section there is the draft's curve moved
/// `d(h) = d₀ + (h − h₀) Δd / Δh`, `h` the point's ordinate along the pull: its shadow is looked for
/// along the parallel at the middle of the `d` its box holds, and the ruling runs along the draft
/// at `t' = q' · C_d' / |C_d'|²`, `C_d' = C' + d n'`. `None` for any other surface, and a draft of no height.
fn draft_normal(base: &Surface,e: &Patch<1>) -> Option<(I3,I3)> {
    use crate::enclose::{frame_local,hull3};
    use crate::plane_parallel::{plane_normal,turning,PlaneParallel};
    let one = Draft::of(base.defined::<Blend>()?)?;
    let (f,c) = sheet(&one.base)?;
    let [[h0,d0],[h1,d1]] = one.ends;
    let (dh,dd) = (h1-h0,d1-d0);
    if dh == 0. { return None }
    let l = dh.dhypot(dd);
    let at = frame_local(f,e.at);
    let d = Iv::point(d0)+(at[2]-Iv::point(h0))*(Iv::point(dd)/Iv::point(dh));
    let [lo,hi] = d.bounds()?;
    let curve = Curve::BSpline(c.clone());
    let section = PlaneParallel::read(curve.clone(),f.z,0.5*(lo+hi),one.t).curve();
    let mut read: Option<(I3,I3)> = None;
    for u in profile_reach(&section,f,[at[0].bounds()?,at[1].bounds()?])? { for (pc,ddc) in turning(&curve,u)? {
        let (n,dn) = plane_normal(f.z,pc.d[0],ddc)?;
        let dc = add3(pc.d[0],scale3(dn,d));
        let speed = dc[0].square()+dc[1].square()+dc[2].square();
        if !(speed.lo() > 0.) { return None }
        let du = dot3(e.d[0],dc)/speed;
        let n = sub3(scale3(n,Iv::point(dh/l)),scale3(c3(f.z),Iv::point(dd/l)));
        let dn = scale3(scale3(dn,Iv::point(dh/l)),du);
        read = Some(match read { None => (n,dn),Some((a,b)) => (hull3(a,n),hull3(b,dn)) });
    } }
    read
}

/// **The parameters of `c`, a curve in the plane of `f`'s `x` and `y`, whose points may lie in the
/// box `shadow` there**: `c`'s domain halved, a stretch kept while its
/// enclosure reaches the box, and halved again until its enclosure is no wider than the
/// box (or `PROFILE_HALVINGS` deep); their runs, each touching the next joined, or `None` where
/// `c` has no domain or reaches nothing. So the foot of a curve's small box is held to about as small a stretch, and the
/// normal read over it nearly a point: a moved edge crossing a wall at `5e-4` rad in plan, its
/// normal read over a 4096th of the profile, was never settled there.
fn profile_reach(c: &Curve,f: &Frame,shadow: [[f64;2];2]) -> Option<Vec<[f64;2]>> {
    let [a,b] = curve_domain(c)?;
    // grown by how far the curve may stand off the profile: a point's foot on it is no farther
    // than any of its points, the one under the shadow's middle among them (a curve where two
    // surfaces meet lies on either only to its fit)
    let mid = [0.5*(shadow[0][0]+shadow[0][1]),0.5*(shadow[1][0]+shadow[1][1])];
    let o = add(f.o,add(scale(f.x,mid[0]),scale(f.y,mid[1])));
    let foot = crate::enclose::frame_local(f,c.enclose([{ let u = c.inverse(o).clamp(a,b); [u,u] }]).at);
    let off = (0..2).map(|k| foot[k].bounds().map_or(f64::INFINITY,|[lo,hi]| (lo-mid[k]).abs().max((hi-mid[k]).abs()))).fold(0f64,f64::max);
    let half = (0..2).map(|k| 0.5*(shadow[k][1]-shadow[k][0])).fold(0f64,f64::max);
    let grow = 2.*(off*std::f64::consts::SQRT_2+half*std::f64::consts::SQRT_2);
    if !grow.is_finite() { return None }
    let shadow = shadow.map(|[lo,hi]| [lo-grow,hi+grow]);
    let wide = (shadow[0][1]-shadow[0][0]).max(shadow[1][1]-shadow[1][0]);
    // whether the stretch reaches the shadow, and how wide its enclosure is
    let meets = |t: [f64;2]| -> Option<f64> {
        let p = crate::enclose::frame_local(f,c.enclose([t]).at);
        let mut size = 0f64;
        for k in 0..2 {
            match p[k].bounds() {
                Some([lo,hi]) => { if lo > shadow[k][1] || hi < shadow[k][0] { return None } size = size.max(hi-lo) }
                None => size = f64::INFINITY,
            }
        }
        Some(size)
    };
    let mut stack = vec![([a,b],0)];
    let mut kept: Vec<[f64;2]> = Vec::new();
    while let Some((t,depth)) = stack.pop() {
        let Some(size) = meets(t) else { continue };
        if depth >= PROFILE_HALVINGS || size <= wide { kept.push(t); continue }
        let m = 0.5*(t[0]+t[1]);
        stack.extend([([t[0],m],depth+1),([m,t[1]],depth+1)]);
    }
    kept.sort_by(|x,y| x[0].total_cmp(&y[0]));
    let mut runs: Vec<[f64;2]> = Vec::new();
    for t in kept {
        match runs.last_mut() {
            Some(r) if t[0] <= r[1] => r[1] = r[1].max(t[1]),
            _ => runs.push(t),
        }
    }
    (!runs.is_empty()).then_some(runs)
}

/// The most times `profile_reach` halves a profile's domain: a stretch of a fifty-second
/// power of two, a double's rounding of its parameter.
const PROFILE_HALVINGS: usize = 52;

/// `enclosed` through the curve's foot over `t`, `e` the curve's own enclosure there,
/// read `back` before it (the turns a closed curve's stretch stands past the one its foot is
/// written over): `None` where its foot is searched for or a surface encloses no point.
fn on_foot(m: &Parallel,e: &Patch<1>,t: [f64;2],back: f64) -> Option<Patch<1>> {
    let r = Iv::new(-m.d.abs(),m.d.abs());
    let near = add3(e.at,[r;3]);
    let (uv,rate): ([Iv;2],[Iv;2]) = match m.foot {
        Some(Foot::Line {t:[t0,t1],a,b}) => {
            let k = std::array::from_fn(|i| Iv::point(b[i]-a[i])/(Iv::point(t1)-Iv::point(t0)));
            let s = iv(t)-Iv::point(back)-Iv::point(t0);
            (std::array::from_fn(|i| Iv::point(a[i])+k[i]*s),k)
        }
        Some(Foot::Curve(ref c)) => { let f = c.enclose([t]); ([f.at[0],f.at[1]],[f.d[0][0],f.d[0][1]]) }
        None => return None,
    };
    let (us,vs) = (uv[0].bounds()?,uv[1].bounds()?);
    let (b,p) = (m.base.enclose([us,vs]),m.under.enclose([us,vs]));
    let point = |x: &I3| x.iter().all(|c| c.0.is_some());
    if !(point(&b.at) && point(&p.at)) { return None }
    let at = add3(e.at,sub3(p.at,b.at));
    // (a sheet's offset encloses its point, not its partials: the rate then unread)
    let d = if b.bounded() && p.bounded() {
        add3(e.d[0],add3(scale3(sub3(p.d[0],b.d[0]),rate[0]),scale3(sub3(p.d[1],b.d[1]),rate[1])))
    } else { [Iv::ANY;3] };
    Some(Patch {at:meet3(at,near),d:[d],proved:e.proved && b.proved && p.proved})
}
