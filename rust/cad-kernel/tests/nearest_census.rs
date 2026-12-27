//! **Every kind of surface whose foot is promised to be the nearest is read there** (#699): one or two
//! of each kind, at points on it, beside it, about it and far off, held to a scan of the whole surface.
//! The census of every solid the suite builds, which this is a small fixed part of, took twelve
//! minutes; the bar is its own.
//!
//! A kind added to `Surface` is placed in `promised` or the suite does not build, and a kind promised
//! has a surface here or the test fails.
use crate::affine_feet::{over,Scan};
use cad_kernel::geom::{DefinedSurface,Frame,Surface,V};
use cad_kernel::util::rng::Rng;
use cad_kernel::util::space::{add,cross,distance,norm,scale};
use std::collections::BTreeMap;
use std::f64::consts::{FRAC_PI_2,TAU};
use std::sync::Arc;

/// What a foot may be farther than the nearest, of the surface's size.
const BAR: f64 = 1e-9;

/// How many points of each group a surface is read at.
const POINTS: usize = 10;

/// The kinds of surface whose foot is the nearest there is (`Surface::inverse`), by name; none for a
/// kind that promises a foot of the normal alone: a sheet's offset, a pipe about a curve, and what a
/// feature defines where it does not say so (a face family's wall).
fn promised(s: &Surface) -> Option<&'static str> {
    match s {
        Surface::Plane(..) => Some("plane"),
        Surface::Cylinder(..) => Some("cylinder"),
        Surface::Cone(..) => Some("cone"),
        Surface::Sphere(..) => Some("sphere"),
        Surface::Torus(..) => Some("torus"),
        Surface::Extrusion(..) => Some("extrusion"),
        Surface::Revolution(..) => Some("revolution"),
        Surface::BSpline(..) => Some("sheet"),
        Surface::Affine(..) => Some("image"),
        Surface::Defined(_,d) => ["blend","rounded polyhedron contact","swept edge"].into_iter().find(|k| *k == d.kind()),
        Surface::Offset(..) | Surface::Tube(..) => None,
    }
}
const KINDS: [&str;12] = ["blend","cone","cylinder","extrusion","image","plane","revolution","rounded polyhedron contact",
    "sheet","sphere","swept edge","torus"];

/// The surfaces read, each with the box of parameters it is read over and how many steps a scan of it
/// takes along each.
fn surfaces() -> Vec<(String,Surface,[[f64;2];2],[usize;2])> {
    let mut all = Vec::new();
    let shear = crate::affine::maps().swap_remove(0).1;
    for (name,b) in crate::affine::solids() {
        let l = b.size();
        for f in b.faces() {
            let s = &f.surface;
            let bx = match s {
                Surface::Plane(_) => [[-l,l];2],
                Surface::Cylinder(..) => [[0.,TAU],[-l,l]],
                Surface::Sphere(..) => [[0.,TAU],[-FRAC_PI_2,FRAC_PI_2]],
                _ => over(s,l),
            };
            // (one plane is as good as another)
            if matches!(s,Surface::Plane(_)) && name != "box" || all.iter().any(|x: &(String,Surface,_,_)| x.0 == format!("{name}, {}",s.kind())) { continue }
            all.push((format!("{name}, {}",s.kind()),s.clone(),bx,[48,32]));
            all.push((format!("{name}, {}, sheared",s.kind()),s.mapped(&shear).0,bx,[48,32]));
        }
    }
    let world = Frame::about([0.;3],[0.,0.,1.]);
    for (name,rational,shut) in [("a crumpled sheet",false,false),("a rational sheet",true,false),("a sheet shut to a point",true,true)] {
        all.push((name.into(),Surface::BSpline(world,Arc::new(crate::net_inverse::crumpled(3,2.,rational,shut))),[[0.,1.];2],[60,40]));
    }
    for (name,b,m) in crate::blend_feet::patches() {
        all.push((name.into(),Surface::Defined(world,DefinedSurface::new(b)),[[0.,1.];2],[40,m]));
    }
    for (name,patches) in crate::contact_feet::patches() {
        let mid = patches.len()/2;
        let d = patches[mid].clone();
        let bx = d.domain();
        all.push((name.into(),Surface::Defined(world,d),bx,[24,24]));
    }
    all
}

#[test]
fn every_kind_promised_the_nearest_point_is_read_there() {
    let mut read: BTreeMap<&str,usize> = BTreeMap::new();
    let mut wrong = Vec::new();
    for (name,s,bx,n) in surfaces() {
        // (a similar image is of the kind it maps, and a plane's image a plane)
        let kind = promised(&s).unwrap_or_else(|| panic!("{name}: a {} is not promised",s.kind()));
        let point = |uv: [f64;2]| s.point(uv);
        let scan = Scan::new(bx,n,&point);
        let mut rng = Rng::new(699);
        let some: Vec<V> = (0..200).map(|_| point(bx.map(|[a,b]| rng.uniform(a,b)))).collect();
        let (lo,hi) = some.iter().fold(([f64::INFINITY;3],[f64::NEG_INFINITY;3]),|(lo,hi),x| (std::array::from_fn(|k| lo[k].min(x[k])),std::array::from_fn(|k| hi[k].max(x[k]))));
        let l = distance(lo,hi);
        for group in ["on","beside","about","far"] {
            for _ in 0..POINTS {
                let uv = bx.map(|[a,b]| rng.uniform(a,b));
                let (x,du,dv) = s.d1(uv);
                let off = l*10f64.powf(rng.uniform(-4.,-1.))*rng.uniform(-1.,1.).signum();
                let w = if group == "about" { 0.75 } else { 10. };
                let p: V = match group {
                    "on" => x,
                    "beside" => { let n = cross(du,dv); add(x,scale(n,off/norm(n))) }
                    _ => std::array::from_fn(|k| 0.5*(lo[k]+hi[k])+w*l*rng.uniform(-1.,1.)),
                };
                let at = distance(s.point(s.inverse(p)),p);
                let least = if group == "on" { 0. } else { scan.nearest(p) };
                *read.entry(kind).or_insert(0) += 1;
                // (nearer than the scan is no fault: a ruling runs on past the box it is scanned over)
                if !(at <= least+BAR*l) { wrong.push(format!("{name}, {group}: {p:?} stands {least:e} off and is read {at:e}, {:.1e} of its size",(at-least)/l)) }
            }
        }
    }
    assert!(wrong.is_empty(),"{} feet wrong of {read:?}\n{}",wrong.len(),wrong.join("\n"));
    assert_eq!(read.keys().copied().collect::<Vec<_>>(),KINDS,"a kind promised is not read, or one read is not listed");
}

/// The least distance from `p` to `at` over `[a, b]`: of `n` even places and a golden section's search
/// about each nearer than those beside it. No more than the true least by its own rounding.
fn scanned(at: &dyn Fn(f64) -> V,[a,b]: [f64;2],p: V,n: usize) -> (f64,f64) {
    let d = |t: f64| { let d = distance(at(t),p); if d.is_finite() { d } else { f64::MAX } };
    let t = |k: usize| a+(b-a)*k as f64/n as f64;
    let read: Vec<f64> = (0..=n).map(|k| d(t(k))).collect();
    let mut best = (f64::MAX,a);
    for k in 0..=n {
        if read[k] < best.0 { best = (read[k],t(k)) }
        if (k > 0 && read[k-1] < read[k]) || (k < n && read[k+1] < read[k]) { continue }
        let (mut lo,mut hi) = (t(k.saturating_sub(1)),t((k+1).min(n)));
        for _ in 0..60 {
            let (x,y) = (hi-0.618*(hi-lo),lo+0.618*(hi-lo));
            if d(x) < d(y) { hi = y } else { lo = x }
        }
        let m = 0.5*(lo+hi);
        if d(m) < best.0 { best = (d(m),m) }
    }
    best
}

/// **A plane's cut of a thread gives the nearest point of its edge, and of the whole cut** (#699): the
/// hobbing worm's flanks cut off by its end planes, read at points about them and at one beside the
/// worm, whose foot on the whole cut Newton's method had put on another turn, 23.8 off, and so on
/// the edge at its end, 12.17 off: the edge passes it at 9.64. The depth read there was a point's
/// 10.8 inside a tool it stands outside.
#[test]
fn a_threads_cut_edge_is_read_at_its_nearest_point() {
    use cad_kernel::{geom::Curve,query::Located,topo::EdgeCurve};
    let worm = crate::swept_generated::worm_thread([0.,30.,10.],0.,52.);
    let located = Located::new(&worm,1e-7);
    let mut rng = Rng::new(699);
    let (mut read,mut wrong) = (0,Vec::new());
    for (i,e) in worm.edges().iter().enumerate() {
        let EdgeCurve::Curve(c) = &e.curve else { continue };
        if !matches!(c,Curve::Defined(d) if d.kind() == "sheet cut") { continue }
        let size = distance(c.point(e.t[0]),c.point(e.t[1])).max(1.);
        let mut points = vec![[-6.848724782222867,23.899896236268503,-4.657252309246722]];
        for k in 0..60 {
            let on = c.point(rng.uniform(e.t[0],e.t[1]));
            let off = size*[0.,0.03,0.3,3.][k%4];
            points.push(add(on,[0;3].map(|_| off*rng.uniform(-1.,1.))));
        }
        for p in points {
            let at = |t: f64| c.point(t);
            for (what,d,[a,b]) in [("the edge",located.nearest(i as u32,p).1,e.t),("the cut",distance(c.point(c.inverse(p)),p),[0.,1.])] {
                let least = scanned(&at,[a,b],p,2000).0;
                read += 1;
                if d > least+BAR*size { wrong.push((i,what,p,d,least)) }
            }
        }
    }
    assert!(read >= 400,"feet read: {read}");
    assert!(wrong.is_empty(),"{} of {read} (edge, of what, point, distance given, nearest): {:?}",wrong.len(),&wrong[..wrong.len().min(6)]);
}
