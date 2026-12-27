//! **A solid slid with no silhouette within a face** (#993, CADGenBench's thickened plate): a tool
//! under a slide `D`, whatever its surfaces, where every face looks along the slide, against it or
//! square to it all over. Its boundary is the tool's own, taken apart at the edges between and closed
//! again: nothing is intersected, so an edge the tool's file left loose meets nothing new.
//!
//! **What the sweep is.** Write `U` for the faces whose outward normal has `n · D ≥ 0` everywhere
//! (they **lead**), `W` for those with `n · D ≤ 0` (they **trail**) and the rest **along** the slide.
//! Carried over the slide, a leading face covers the points it passes. A point `p` is in the sweep
//! where the tool holds it, or where the segment from `p` back to `p − D` meets the tool, which it
//! then leaves through a leading face last. Take the leading faces carried by `D`, the trailing ones
//! where they are, each face along the slide drawn out along itself, and a wall over each edge
//! between a leading face and a trailing one: a closed boundary, whose winding number about `p` is
//! the tool's (one inside, nothing outside) and one more for each leading face the segment passes. So
//! it is the sweep's boundary exactly where no segment from a leading face, `D` long, comes in
//! through a trailing one: each number is then nought or one, one where the sweep holds `p`.
//!
//! **What is proved, and how.**
//! 1. **Each face's look** (`looks`), over the whole patch: `n · D` enclosed in intervals over a box
//!    of the face's parameters (`enclose`, a net's normal from its rates' hulls), halved until each
//!    piece has a sign. A piece still undecided at the last halving holds a silhouette where it lies
//!    in the face, and the face is **refused by name**. A normal may stand back from square to the
//!    slide by as much as carries the face back within the tolerance over the tool's size, which is
//!    how far a file's round is off its own tangent wall.
//! 2. **The room ahead** (`room`): no trailing face stands ahead of a leading one within the slide,
//!    read on the tool's mesh between every two triangles, one of each, that overlap along the slide,
//!    to the mesh's own measured sag. One that does is refused by name with the place: a slot the
//!    slide closes, a hole across it.
//! 3. The solid built is judged against the sweep's definition (`closed::judge`), as every road is.
//!
//! **The edges.** An edge of a leading face is carried, one of a trailing face stays, and one of both
//! is used where it was and where it goes, its wall between: a plane over a line or a curve in a
//! plane along the slide, a cylinder over a circle square to it, else the curve's image level with
//! the slide extruded along it (`wall`). An edge between two faces along the slide is a line along it
//! (**upright**) or a cut across one wall, which stays. The upright lines that share a corner are one
//! line (`Uprights`), marked where any corner on it stands or goes, and each face along the slide, and
//! each wall, runs from where one of its edges ends to where the next begins by the stretches between
//! the marks: a wall growing taller, a foot carried up with its floor.
//!
//! Not built here: a leading face the slide brings against a trailing one, and a face the silhouette
//! crosses, which a cut along the silhouette would part in two.
use crate::util::fmath::Det;
use super::closed::Unbuilt;
use crate::affine::Affine;
use crate::enclose::{c3,cross3,dot3,normal_at,Enclosed};
use crate::geom::{Curve,Frame,Rigid,Surface,Uv};
use crate::query::{Located,Place};
use crate::tolerant::Tol;
use crate::topo::{Brep,Coedge,Edge,EdgeCurve,EdgeId,Editor,Face,FaceOrigin,Margin,Pcurve,VertexId};
use crate::util::bvh::{Bounds,Bvh};
use crate::util::interval::{Iv,Num};
use crate::util::space::{add,cross,dot,norm,scale,sub,unit};
use crate::{About,KernelError,Witness};
use std::collections::BTreeMap;
use std::sync::Arc;

type V = [f64;3];

/// How many times a box of a face's parameters is halved each way before it is undecided.
const DEEPEST: u32 = 10;
/// How many points a use's pcurve is read at to say which boxes it passes through.
const ALONG: usize = 256;
/// How many points of an edge are read for whether it runs along the slide.
const SITES: usize = 8;
/// How many sags of the tool's mesh a triangle on a curved face is read to stand off it along the
/// slide, which a face leaning to it reads longer than across the face.
const SAGS: f64 = 2.;
/// How many meshes, each a quarter as coarse as the last, the room ahead is read on before a gap that
/// may be within the slide is taken to be.
const FINER: usize = 6;
/// The angle the tool's mesh turns by at most from triangle to triangle.
const TURN: f64 = 0.3;

/// Which way a face looks along the slide, all over.
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub(super) enum Look { Leads,Trails,Along }

/// `msg` of face `f` of the tool at `at`, the road's refusal.
fn refused(f: usize,at: V,msg: String) -> Unbuilt {
    Unbuilt::Failed(KernelError::refused(msg).of(About::Face(f)).at(Witness::Point(at)))
}

/// What a face is called in a refusal.
fn called(tool: &Brep,f: usize) -> String {
    let face = &tool.faces()[f];
    let name = face.name.joined();
    if name.is_empty() { format!("face {f}, on a {} surface,",face.surface.kind()) } else { format!("`{name}`") }
}

/// The cosine of the outward normal of `face` with unit `d` over the box `over` of its parameters.
fn slope(face: &Face,d: V,over: [[f64;2];2]) -> Iv {
    let s = &face.surface;
    let patch = s.enclose(over);
    let n = match normal_at(s,patch.at,c3([0.;3])) {
        Some((n,_)) => dot3(n,c3(d)),
        None => {
            let c = cross3(patch.d[0],patch.d[1]);
            let (along,long) = (dot3(c,c3(d)),dot3(c,c).sqrt());
            if long.lo() > 0. { along/long }
            else if along.lo() >= 0. { Iv::new(0.,1.) }
            else if along.hi() <= 0. { Iv::new(-1.,0.) }
            else { Iv::new(-1.,1.) }
        }
    };
    if face.reversed { Iv::point(0.)-n } else { n }
}

/// The parameters of face `f` its loops reach, held to its surface's own where that ends.
fn reached(tool: &Brep,f: &Face) -> [[f64;2];2] {
    let over = tool.parameters(f,Margin::Step);
    match &f.surface {
        Surface::BSpline(_,n) => {
            let own = n.domain();
            std::array::from_fn(|k| [over[k][0].max(own[k][0]),over[k][1].min(own[k][1])])
        }
        _ => over,
    }
}

/// **How face `k` looks along the unit slide `d`**, proved over the whole of it (the module's 1), a
/// normal back by no more than `slack` read as square; or the refusal where the silhouette crosses it.
fn looks(tool: &Brep,located: &Located,k: usize,d: V,slack: f64) -> Result<Look,Unbuilt> {
    let face = &tool.faces()[k];
    if face.loops.iter().all(|l| l.is_empty()) {
        return Err(refused(k,face.surface.point([0.,0.]),format!("{} closes on itself, and the slide's silhouette crosses it",called(tool,k))))
    }
    // its loops in its parameters, by which a box is told from one past the face
    let border: Vec<Uv> = face.loops.iter().flatten().flat_map(|c| {
        let e = &tool.edges()[c.edge.index()];
        (0..=ALONG).map(move |i| c.pcurve.at(e.t[0]+(e.t[1]-e.t[0])*i as f64/ALONG as f64,e,&face.surface,tool.vertices()))
    }).collect();
    let (mut leads,mut trails) = (None,None);
    let mut open = vec![(reached(tool,face),0u32)];
    while let Some((over,depth)) = open.pop() {
        let n = slope(face,d,over);
        let (ahead,back) = (n.hi() > slack,n.lo() < -slack);
        let middle = [0.5*(over[0][0]+over[0][1]),0.5*(over[1][0]+over[1][1])];
        // (square to the slide all over the box: it says nothing of either)
        if !ahead && !back { continue }
        // (one way all over, which the face is known to look somewhere: it says nothing new)
        if (ahead && !back && leads.is_some()) || (back && !ahead && trails.is_some()) { continue }
        let p = face.surface.point(middle);
        let bordered = || border.iter().any(|q| (0..2).all(|i| q[i] >= over[i][0] && q[i] <= over[i][1]));
        if (ahead && back) && depth < 2*DEEPEST {
            open.extend(halved(over,depth).map(|b| (b,depth+1)));
            continue
        }
        // one way, or as small as a box is read: does the face hold any of it?
        let within = located.face_place(k,p) == Place::In;
        if !within {
            // a box the border passes through is cut again until its middle or its emptiness says
            if bordered() && depth < 2*DEEPEST { open.extend(halved(over,depth).map(|b| (b,depth+1))); }
            continue
        }
        // (at the last halving, the sign is its middle's)
        let at = slope(face,d,middle.map(|x| [x,x]));
        if (ahead && !back) || at.lo() > slack { leads.get_or_insert(p); }
        if (back && !ahead) || at.hi() < -slack { trails.get_or_insert(p); }
        if let (Some(_),Some(at)) = (leads,trails) {
            return Err(refused(k,at,format!("{} looks along the slide in one place and against it in another: its silhouette \
                crosses the face, which would have to be cut along it",called(tool,k))))
        }
    }
    // the border itself, where a silhouette leaving the face within its smallest boxes would cross
    for &q in &border {
        let n = slope(face,d,q.map(|x| [x,x]));
        let p = || face.surface.point(q);
        if n.lo() > slack { leads.get_or_insert_with(p); }
        if n.hi() < -slack { trails.get_or_insert_with(p); }
    }
    match (leads,trails) {
        (Some(_),Some(at)) => Err(refused(k,at,format!("{} looks along the slide in one place and against it in another: its \
            silhouette crosses the face, which would have to be cut along it",called(tool,k)))),
        (Some(_),None) => Ok(Look::Leads),
        (None,Some(_)) => Ok(Look::Trails),
        (None,None) => Ok(Look::Along),
    }
}

/// A box of parameters in two, across the way it was not halved last.
fn halved(over: [[f64;2];2],depth: u32) -> [[[f64;2];2];2] {
    let k = (depth%2) as usize;
    let m = 0.5*(over[k][0]+over[k][1]);
    let (mut a,mut b) = (over,over);
    a[k][1] = m; b[k][0] = m;
    [a,b]
}

/// **No trailing face ahead of a leading one within the slide** (the module's 2): every two triangles
/// of the tool's mesh, one of each, that overlap seen along `d`, the gap between them read over what
/// they share. Each triangle on a curved face stands within the mesh's sag of it and each on a plane
/// on it, so a gap is known to within the two: one surely between nought and the slide refuses, and
/// where one may be the mesh is made finer, `FINER` times over, until it is or is not. Two faces that
/// share a corner meet at no gap there, in either order by their sags: between those only a gap past
/// what their sags explain is one.
fn room(tool: &Brep,look: &[Look],d: V,long: f64,bar: f64,tol: Tol) -> Result<(),Unbuilt> {
    if !look.contains(&Look::Leads) || !look.contains(&Look::Trails) { return Ok(()) }
    let corners: Vec<std::collections::BTreeSet<usize>> = tool.faces().iter()
        .map(|f| f.loops.iter().flatten().flat_map(|c| tool.ends(c)).map(|v| v.index()).collect()).collect();
    let flat: Vec<bool> = tool.faces().iter().map(|f| matches!(f.surface,Surface::Plane(_))).collect();
    let (x,y) = crate::util::space::across(d);
    let mut bar = bar.min(long/16.);
    for round in 0..FINER {
        let mesh = crate::mesh::mesh_faces(tool,bar,TURN,&|f| look[f] != Look::Along)?;
        let pts: Vec<V> = mesh.pts.iter().map(|&p| [dot(p,x),dot(p,y),dot(p,d)]).collect();
        let of = |want: Look| -> Vec<usize> { (0..mesh.tris.len()).filter(|&t| look[mesh.of[t] as usize] == want).collect() };
        let tri = |t: usize| mesh.tris[t].map(|i| pts[i as usize]);
        let (leads,trails) = (of(Look::Leads),of(Look::Trails));
        let bounds = |t: usize| { let c = tri(t); Bounds::<3> {lo:std::array::from_fn(|k| c.iter().map(|p| p[k]).fold(f64::INFINITY,f64::min)),
            hi:std::array::from_fn(|k| c.iter().map(|p| p[k]).fold(f64::NEG_INFINITY,f64::max))} };
        let tree = Bvh::new(trails.iter().map(|&t| bounds(t)));
        let off = |f: usize| if flat[f] { 0. } else { SAGS*mesh.sag };
        // the first pair found a gap surely within the slide between, else the first it may be
        let met = crate::util::par::indices(leads.len(),|i| -> Option<(bool,usize,usize,V)> {
            let (a,f) = (tri(leads[i]),mesh.of[leads[i]] as usize);
            let mut b = bounds(leads[i]);
            let most = 2.*SAGS*mesh.sag+tol.on_curve();
            (b.lo[2],b.hi[2]) = (b.lo[2]-most,b.hi[2]+long+most);
            let mut found: Option<(bool,usize,usize,V)> = None;
            tree.query_box(b,|j| {
                if found.is_some_and(|m| m.0) { return }
                let g = mesh.of[trails[j]] as usize;
                let Some((q,[least,wide])) = ahead(a,tri(trails[j]),tol.length()) else { return };
                let near = off(f)+off(g);
                let sure = wide > near+tol.on_curve() && least < long-near;
                let joined = !corners[f].is_disjoint(&corners[g]);
                let may = wide > if joined { near+tol.on_curve() } else { tol.on_curve()-near } && least < long+near;
                if sure || (may && found.is_none()) {
                    found = Some((sure,f,g,add(add(scale(x,q[0]),scale(y,q[1])),scale(d,q[2]))));
                }
            });
            found
        });
        let first = |sure: bool| met.iter().flatten().find(|m| m.0 || !sure).copied();
        let Some((_,f,g,p)) = first(true).or_else(|| first(false).filter(|_| round+1 == FINER)) else {
            if met.iter().all(|m| m.is_none()) { return Ok(()) }
            bar = 0.25*bar.min(mesh.sag.max(tol.length()));
            continue
        };
        return Err(refused(f,p,format!("the slide brings {} against {}, which stands ahead of it within the slide",called(tool,f),called(tool,g))))
    }
    unreachable!("the last round of the mesh answers")
}

/// How far triangle `b` stands ahead of triangle `a` (third coordinate) over what they share seen along
/// it, least and most, and the place of `a` where it is most; none where the shared piece is no wider
/// than `tol`.
fn ahead(a: [V;3],b: [V;3],tol: f64) -> Option<(V,[f64;2])> {
    let area = |t: &[V]| -> f64 { (1..t.len()-1).map(|i| (t[i][0]-t[0][0])*(t[i+1][1]-t[0][1])-(t[i][1]-t[0][1])*(t[i+1][0]-t[0][0])).sum::<f64>() };
    let round = |t: [V;3]| if area(&t) < 0. { [t[0],t[2],t[1]] } else { t };
    let (a,b) = (round(a),round(b));
    let (whole_a,whole_b) = (area(&a),area(&b));
    if !(whole_a > 0. && whole_b > 0.) { return None }
    // `a` clipped by `b`'s sides, its height carried
    let mut poly: Vec<V> = a.to_vec();
    for i in 0..3 {
        let (p,q) = (b[i],b[(i+1)%3]);
        let side = |r: V| (q[0]-p[0])*(r[1]-p[1])-(q[1]-p[1])*(r[0]-p[0]);
        let mut next = Vec::with_capacity(poly.len()+1);
        for (k,&r) in poly.iter().enumerate() {
            let s = poly[(k+1)%poly.len()];
            let (u,v) = (side(r),side(s));
            if u >= 0. { next.push(r); }
            if (u > 0. && v < 0.) || (u < 0. && v > 0.) { next.push(crate::util::space::lerp(r,s,u/(u-v))); }
        }
        poly = next;
        if poly.len() < 3 { return None }
    }
    let round_it: f64 = (0..poly.len()).map(|k| { let (p,q) = (poly[k],poly[(k+1)%poly.len()]); (p[0]-q[0]).dhypot(p[1]-q[1]) }).sum();
    if area(&poly) <= tol*round_it { return None }
    // `b`'s height at a place, and so the gap at each corner: affine, so its least and greatest are there
    let up = |r: V| {
        let w = |p: V,q: V| (q[0]-p[0])*(r[1]-p[1])-(q[1]-p[1])*(r[0]-p[0]);
        (w(b[1],b[2])*b[0][2]+w(b[2],b[0])*b[1][2]+w(b[0],b[1])*b[2][2])/whole_b
    };
    let gaps: Vec<f64> = poly.iter().map(|&r| up(r)-r[2]).collect();
    let (least,most) = gaps.iter().fold((f64::INFINITY,f64::NEG_INFINITY),|(l,h),&g| (l.min(g),h.max(g)));
    Some((poly[gaps.iter().position(|&g| g == most).unwrap_or(0)],[least,most]))
}

/// Where a corner or an edge of the tool stands in the sweep's boundary: where it was, or carried.
type Carried = bool;

/// How an edge of the tool is used by the sweep's boundary.
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
enum Goes {
    /// Where it was, or carried.
    Whole(Carried),
    /// Where it was by its trailing face and carried by its leading one, a wall between.
    Parted,
    /// A line along the slide between two faces along it.
    Upright,
}

/// **The upright lines of the sweep's boundary**: the tool's corners joined by its upright edges one
/// line each, a corner with none its own, and the heights along the slide its boundary's corners stand
/// at on it, each a vertex; an edge between two marks made where it is first used.
struct Uprights {
    line: Vec<usize>,
    /// A point of each line.
    foot: BTreeMap<usize,V>,
    marks: BTreeMap<usize,Vec<(f64,VertexId)>>,
    edges: BTreeMap<(usize,usize),EdgeId>,
}

impl Uprights {
    /// The stretches of the line of corner `v` from `from` to `to` (each a mark's vertex), each with
    /// whether it is run against its edge.
    fn run(&mut self,out: &mut Editor,v: usize,from: VertexId,to: VertexId,d: V) -> Result<Vec<(EdgeId,bool)>,Unbuilt> {
        let line = self.line[v];
        let marks = &self.marks[&line];
        let at = |x: VertexId| marks.iter().position(|m| m.1 == x)
            .ok_or_else(|| Unbuilt::failed("a corner of the slid solid stands on no upright line"));
        let (a,b) = (at(from)?,at(to)?);
        let foot = self.foot[&line];
        let mut run: Vec<(EdgeId,bool)> = (a.min(b)..a.max(b)).map(|i| {
            let ((h0,v0),(h1,v1)) = (marks[i],marks[i+1]);
            let e = *self.edges.entry((line,i)).or_insert_with(||
                out.edge(EdgeCurve::Curve(Curve::Line {p:foot,d}),[h0,h1],[v0,v1]));
            (e,a > b)
        }).collect();
        if a > b { run.reverse(); }
        Ok(run)
    }
}

/// The parameters face surface `s`, along the unit slide `d`, moves by a unit of it: a plane's, a
/// cylinder's or an extrusion's along it; none for a surface no wall is drawn out on here.
fn rate(s: &Surface,d: V) -> Option<Uv> {
    match s {
        Surface::Plane(f) => Some([dot(f.x,d),dot(f.y,d)]),
        Surface::Cylinder(f,_) | Surface::Extrusion(f,_) => Some([0.,dot(f.z,d).signum()]),
        _ => None,
    }
}

/// A use's pcurve moved by `by` in its face's parameters.
fn shifted(c: &Pcurve,by: Uv) -> Pcurve {
    let on = |a: Uv| [a[0]+by[0],a[1]+by[1]];
    match c {
        Pcurve::Line {a,b} => Pcurve::Line {a:on(*a),b:on(*b)},
        Pcurve::Inverse {a,b} => Pcurve::Inverse {a:on(*a),b:on(*b)},
        Pcurve::Curve(c) => Pcurve::Curve(Arc::new(c.moved(&Rigid {t:[by[0],by[1],0.],..Rigid::identity()}))),
    }
}

/// **The wall over an edge**: the surface its curve sweeps along the unit slide `d`, and the edge's
/// parameters there at its two ends (the wall's `u` at the edge's own parameter's ends), or none for a
/// curve no such surface is written over.
fn wall(edge: &Edge,d: V,tol: Tol) -> Option<(Surface,Option<[f64;2]>)> {
    let EdgeCurve::Curve(c) = &edge.curve else { return None };
    let at = |t: f64| c.point(t);
    let (first,last) = (at(edge.t[0]),at(edge.t[1]));
    let level = |p: V| sub(p,scale(d,dot(sub(p,first),d)));
    // a curve in a plane along the slide: that plane
    let far = (1..=2*SITES).map(|i| at(edge.t[0]+(edge.t[1]-edge.t[0])*i as f64/(2*SITES) as f64)).chain([last])
        .map(|p| sub(level(p),first)).max_by(|a,b| norm(*a).total_cmp(&norm(*b)))?;
    if norm(far) > tol.length() {
        let across = unit(far);
        let n = cross(across,d);
        let flat = match c {
            Curve::Line {..} => true,
            Curve::Circle(f,_) | Curve::Ellipse(f,..) => (dot(f.z,n).abs()-1.).abs() <= 1e-15 || norm(cross(f.z,n)) <= 1e-9,
            Curve::BSpline(b) => b.poles.iter().all(|&p| dot(sub(p,first),n).abs() <= tol.length()),
            _ => false,
        };
        if flat { return Some((Surface::Plane(Frame {o:first,x:across,y:d,z:n}),None)) }
    }
    let over = |c: Curve,[al,be]: [f64;2],o: V| {
        let ends = Some(edge.t.map(|t| al*t+be));
        match c {
            Curve::Circle(f,r) if norm(cross(f.z,d)) <= 1e-9 => (Surface::Cylinder(f,r),ends),
            c => (Surface::Extrusion(Frame::about(o,d),Arc::new(c)),ends),
        }
    };
    // a curve in a plane leaning to the slide: carried along it onto the level plane through its first
    // point, the shear that takes its plane there (`p − d g(p)`, `g` its plane's height over the level)
    let sheared = |m: V| {
        let md = dot(m,d);
        let across = sub(m,scale(d,md));
        let g = scale(across,-1./md);
        let m3: [[f64;3];3] = std::array::from_fn(|i| std::array::from_fn(|j| f64::from(i == j)-d[i]*g[j]));
        Affine::new(m3,scale(d,dot(g,first))).ok()
    };
    match c {
        Curve::Circle(f,_) | Curve::Ellipse(f,..) => {
            let (image,by) = if norm(cross(f.z,d)) <= 1e-12 { (c.clone(),[1.,0.]) } else { c.mapped(&sheared(f.z)?) };
            Some(over(image,by,first))
        }
        Curve::BSpline(b) => {
            let poles = b.poles.iter().map(|&p| level(p)).collect();
            Some(over(Curve::BSpline(Arc::new((**b).clone().with_poles(poles))),[1.,0.],first))
        }
        _ => None,
    }
}

/// **Whether the road is the tool's to ask**: a face on a surface or a sharp edge on a curve no closed
/// form's candidates are drawn from.
pub(super) fn asked(tool: &Brep) -> bool {
    tool.faces().iter().any(|f| !matches!(f.surface,Surface::Plane(_) | Surface::Cylinder(..) | Surface::Cone(..) | Surface::Sphere(..) | Surface::Torus(..)))
}

/// **`tool` carried by the whole of `by`** (the module's): the closed solid it sweeps, or why this road
/// does not build it. Not judged (the caller's).
pub(super) fn lifted(tool: &Brep,by: V,bar: f64,tol: f64) -> Result<Brep,Unbuilt> {
    let long = norm(by);
    let size = tool.size();
    let tol = Tol::new(tol);
    if !(long > tol.on_curve()) { return Err(Unbuilt::Motion) }
    let d = scale(by,1./long);
    // a normal turned back by this carries its face back within the tolerance over the tool's size
    let slack = tol.on_curve()/size.max(long);
    let located = Located::new(tool,tol.length());
    let look = crate::util::par::indices(tool.faces().len(),|k| looks(tool,&located,k,d,slack)).into_iter().collect::<Result<Vec<_>,_>>()?;
    room(tool,&look,d,long,bar,tol)?;
    if crate::debug() {
        let count = |l: Look| look.iter().filter(|&&x| x == l).count();
        eprintln!("lifted: {} faces lead, {} trail, {} along",count(Look::Leads),count(Look::Trails),count(Look::Along));
    }
    built(tool,&look,d,long,tol)
}

/// The sweep's boundary from the tool's, each face's look known (the module's edges).
fn built(tool: &Brep,look: &[Look],d: V,long: f64,tol: Tol) -> Result<Brep,Unbuilt> {
    let by = scale(d,long);
    let rigid = Rigid {t:by,..Rigid::identity()};
    let uses = tool.uses();
    let corners = tool.vertices();
    // how each edge goes, by the looks of its two faces
    let mut goes = Vec::with_capacity(tool.edges().len());
    for (e,edge) in tool.edges().iter().enumerate() {
        let of: Vec<Look> = uses[e].iter().map(|u| look[u.face.index()]).collect();
        let (up,down) = (of.contains(&Look::Leads),of.contains(&Look::Trails));
        goes.push(match (up,down) {
            (true,true) if of.len() == 2 => Goes::Parted,
            (true,true) => return Err(Unbuilt::failed(format!("edge {e} bounds {} faces",of.len()))),
            (up,down) if up || down => Goes::Whole(up),
            _ => {
                let p = edge.point(edge.t[0],corners);
                let upright = !matches!(edge.curve,EdgeCurve::Degenerate) && !edge.closed() && (1..=SITES).all(|i| {
                    let q = sub(edge.point(edge.t[0]+(edge.t[1]-edge.t[0])*i as f64/SITES as f64,corners),p);
                    norm(sub(q,scale(d,dot(q,d)))) <= tol.max(edge.tol()).on_curve()
                });
                if upright { Goes::Upright } else { Goes::Whole(false) }
            }
        });
    }
    // the corners an upright edge joins, on one line
    let mut line: Vec<usize> = (0..corners.len()).collect();
    fn root(line: &mut [usize],mut v: usize) -> usize { while line[v] != v { line[v] = line[line[v]]; v = line[v]; } v }
    for (e,edge) in tool.edges().iter().enumerate() {
        if goes[e] != Goes::Upright { continue }
        let (a,b) = (root(&mut line,edge.v[0].index()),root(&mut line,edge.v[1].index()));
        line[a.max(b)] = a.min(b);
    }
    let line: Vec<usize> = (0..corners.len()).map(|v| root(&mut line,v)).collect();
    // every corner the boundary keeps, where it was or carried, each a mark on its line
    let mut out = Brep::editor();
    let mut kept: BTreeMap<(usize,Carried),VertexId> = BTreeMap::new();
    let mut up = Uprights {foot:line.iter().map(|&l| (l,corners[l].p)).collect(),line,marks:BTreeMap::new(),edges:BTreeMap::new()};
    for (e,edge) in tool.edges().iter().enumerate() {
        let carried: &[bool] = match goes[e] { Goes::Whole(c) => &[c],Goes::Parted => &[false,true],Goes::Upright => &[] };
        for &c in carried {
            for v in edge.v {
                let v = v.index();
                if kept.contains_key(&(v,c)) { continue }
                let line = up.line[v];
                let h = dot(sub(corners[v].p,up.foot[&line]),d)+if c { long } else { 0. };
                let marks = up.marks.entry(line).or_default();
                // (two corners of the line at one height are one: a step as tall as the slide)
                let id = match marks.iter().find(|m| (m.0-h).abs() <= tol.on_curve()) {
                    Some(&(_,id)) => id,
                    None => {
                        let id = out.copy_vertex(&corners[v]);
                        if c { out.move_vertex(id,add(corners[v].p,by)); }
                        marks.push((h,id));
                        id
                    }
                };
                kept.insert((v,c),id);
            }
        }
    }
    for marks in up.marks.values_mut() { marks.sort_by(|a,b| a.0.total_cmp(&b.0)); }
    // the edges, where they were and carried
    let mut drawn: BTreeMap<(usize,Carried),EdgeId> = BTreeMap::new();
    for (e,edge) in tool.edges().iter().enumerate() {
        let carried: &[bool] = match goes[e] { Goes::Whole(c) => &[c],Goes::Parted => &[false,true],Goes::Upright => &[] };
        for &c in carried {
            let id = out.copy_edge(edge,edge.v.map(|v| kept[&(v.index(),c)]));
            if let (true,EdgeCurve::Curve(curve)) = (c,&edge.curve) { out.set_edge_curve(id,EdgeCurve::Curve(curve.moved(&rigid))); }
            drawn.insert((e,c),id);
        }
    }
    for (k,face) in tool.faces().iter().enumerate() {
        let carried = look[k] == Look::Leads;
        if look[k] != Look::Along {
            let loops = face.loops.iter().map(|l| l.iter().map(|c| Coedge {edge:drawn[&(c.edge.index(),carried)],..c.clone()}).collect()).collect();
            out.face(Face {surface:if carried { face.surface.moved(&rigid) } else { face.surface.clone() },reversed:face.reversed,loops,name:face.name.clone()});
            continue
        }
        let step = rate(&face.surface,d).ok_or_else(|| refused(k,first_of(tool,face),format!("{} runs along the slide on a {} \
            surface, which is not drawn out along it here",called(tool,k),face.surface.kind())))?;
        let loops = face.loops.iter().map(|l| drawn_out(tool,face,l,(k,step,d,long),&goes,&kept,&drawn,&mut up,&mut out))
            .collect::<Result<Vec<_>,_>>()?;
        out.face(Face {surface:face.surface.clone(),reversed:face.reversed,loops,name:face.name.clone()});
    }
    // a wall over each edge between a leading face and a trailing one
    for (e,edge) in tool.edges().iter().enumerate() {
        if goes[e] != Goes::Parted { continue }
        let leads = uses[e].iter().find(|u| look[u.face.index()] == Look::Leads).expect("a parted edge has a leading face");
        let owner = &tool.faces()[leads.face.index()];
        // the leading face's use of the edge runs with its material on the left; the wall below it
        // runs the edge where it was the same way, and back along it where it goes
        let against = owner.loops[leads.lp][leads.at].reversed;
        let middle = edge.point(0.5*(edge.t[0]+edge.t[1]),corners);
        let (surface,spans) = wall(edge,d,tol).ok_or_else(|| refused(leads.face.index(),middle,format!("{} leaves a wall over an edge on a \
            {} curve, which is not drawn out along the slide here",called(tool,leads.face.index()),edge.curve.kind())))?;
        let uv = |p: V,u: Option<f64>| -> Uv {
            let q = surface.inverse(p);
            // (a wall's `u` is its edge's own parameter, a closed edge's two ends a period apart)
            u.map_or(q,|u| [u,q[1]])
        };
        let ends = edge.t.map(|t| edge.point(t,corners));
        let feet = [uv(ends[0],spans.map(|s| s[0])),uv(ends[1],spans.map(|s| s[1]))];
        let rise = rate(&surface,d).expect("a wall runs along the slide");
        let high = |a: Uv,h: f64| [a[0]+rise[0]*h,a[1]+rise[1]*h];
        let low = Coedge {edge:drawn[&(e,false)],reversed:against,pcurve:Pcurve::Inverse {a:feet[0],b:feet[1]}};
        let top = Coedge {edge:drawn[&(e,true)],reversed:!against,pcurve:Pcurve::Inverse {a:high(feet[0],long),b:high(feet[1],long)}};
        // from the end of the low use up, and down to its start again
        let (from,to) = if against { (1,0) } else { (0,1) };
        let mut side = |end: usize,rising: bool| -> Result<Vec<Coedge>,Unbuilt> {
            let v = edge.v[end].index();
            let (a,b) = (kept[&(v,false)],kept[&(v,true)]);
            let foot = up.foot[&up.line[v]];
            let base = dot(sub(corners[v].p,foot),d);
            let run = if rising { up.run(&mut out,v,a,b,d)? } else { up.run(&mut out,v,b,a,d)? };
            Ok(run.into_iter().map(|(id,reversed)| {
                let [h0,h1] = out.edges()[id.index()].t;
                Coedge {edge:id,reversed,pcurve:Pcurve::Line {a:high(feet[end],h0-base),b:high(feet[end],h1-base)}}
            }).collect())
        };
        let mut walk = vec![low];
        walk.extend(side(to,true)?);
        walk.push(top);
        walk.extend(side(from,false)?);
        let EdgeCurve::Curve(curve) = &edge.curve else { return Err(Unbuilt::failed("a degenerate edge between a leading face and a trailing one")) };
        let along = curve.tangent(0.5*(edge.t[0]+edge.t[1]));
        let outward = cross(if against { scale(along,-1.) } else { along },d);
        let reversed = surface.normal_raw(surface.inverse(middle));
        out.face(Face {reversed:dot(reversed,outward) < 0.,surface,loops:vec![walk],name:FaceOrigin::face("slid")});
    }
    out.check_topology()?;
    out.compacted();
    out.measure_tolerances();
    Ok(crate::query::certify_shells(out.finish_checked(tol.length())?))
}

/// A point of a face: its first corner.
fn first_of(tool: &Brep,face: &Face) -> V {
    face.loops.iter().flatten().next().map_or([0.;3],|c| tool.vertices()[tool.ends(c)[0].index()].p)
}

/// **A loop of a face along the slide, drawn out**: its uses but the upright ones, each where its edge
/// goes, and between two of them the stretches of the upright line from where the one ends to where the
/// next begins.
#[allow(clippy::too_many_arguments)]
fn drawn_out(tool: &Brep,face: &Face,l: &[Coedge],(k,step,d,long): (usize,Uv,V,f64),goes: &[Goes],kept: &BTreeMap<(usize,Carried),VertexId>,
    drawn: &BTreeMap<(usize,Carried),EdgeId>,up: &mut Uprights,out: &mut Editor) -> Result<Vec<Coedge>,Unbuilt> {
    let stands: Vec<(&Coedge,bool)> = l.iter().filter_map(|c| match goes[c.edge.index()] { Goes::Whole(carried) => Some((c,carried)),_ => None }).collect();
    if stands.is_empty() {
        return Err(refused(k,first_of(tool,face),format!("{} has a loop of edges along the slide alone",called(tool,k))))
    }
    let on = |a: Uv,h: f64| [a[0]+step[0]*h,a[1]+step[1]*h];
    let mut walk = Vec::with_capacity(l.len()+2);
    for (i,&(c,carried)) in stands.iter().enumerate() {
        let lift = if carried { long } else { 0. };
        walk.push(Coedge {edge:drawn[&(c.edge.index(),carried)],reversed:c.reversed,pcurve:shifted(&c.pcurve,on([0.,0.],lift))});
        let (next,then) = stands[(i+1)%stands.len()];
        let (v,w) = (tool.ends(c)[1].index(),tool.ends(next)[0].index());
        let (a,b) = (kept[&(v,carried)],kept[&(w,then)]);
        if a == b { continue }
        if up.line[v] != up.line[w] { return Err(Unbuilt::failed(format!("face {k}'s loop leaves an upright line where it does not end"))) }
        // the face's parameters along the line, from where the use before it ends
        let start = tool.uv_ends(face,c)[1];
        let base = dot(sub(tool.vertices()[v].p,up.foot[&up.line[v]]),d);
        for (id,reversed) in up.run(out,v,a,b,d)? {
            let [h0,h1] = out.edges()[id.index()].t;
            walk.push(Coedge {edge:id,reversed,pcurve:Pcurve::Line {a:on(start,h0-base),b:on(start,h1-base)}});
        }
    }
    Ok(walk)
}
