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
