//! **A swept section's foot is the nearest point there is** (#699, `blend::Blend::inverse`,
//! `nearest`): of a coil of several turns, one whose section runs nearly along its own screw, a
//! section twisted into another, and one carried straight, for points of the patch, beside it and far off,
//! held to a scan of the whole patch each place of which nearly as near is gone down from.
use cad_kernel::blend::Blend;
use cad_kernel::geom::{Carry,Curve,DefinedSurface,Frame,Surface,V};
use cad_kernel::nurbs::interpolate;
use cad_kernel::util::rng::Rng;
use cad_kernel::util::space::{distance,norm,sub};
use std::sync::Arc;

/// What a foot may be off, of the patch's size.
const OFF: f64 = 1e-9;

/// A spline through a wave of `n` places from `a` to `b`, swelling `h` to either side along `side`.
fn wave(a: V,b: V,side: V,h: f64) -> Curve {
    let n = 9;
    let t: Vec<f64> = (0..n).map(|i| i as f64/(n-1) as f64).collect();
    let pts: Vec<V> = t.iter().map(|&t| std::array::from_fn(|k| a[k]+(b[k]-a[k])*t+side[k]*h*(9.*t).sin())).collect();
    Curve::BSpline(Arc::new(interpolate(&pts,&t,3).expect("a spline")))
}

/// The patches: each with how many steps of its `v` a scan is to take.
fn patches() -> Vec<(&'static str,Blend,usize)> {
    let whole = [0.,1.];
    let screw = |angle: f64,advance: f64| Carry::Screw {center:[0.;3],axis:[0.,0.,1.],angle,advance};
    let coil = wave([4.,0.,0.],[5.5,0.,0.6],[-0.3,0.,1.],0.15);
    // (a section seven degrees off the way its screw carries it at the radius 4)
    let along = wave([4.,0.,0.],[4.02,0.4,0.39],[1.,0.,0.],0.05);
    let (from,to) = (wave([-1.,0.,0.],[1.,0.2,0.],[0.,1.,0.],0.3),wave([-1.,0.,0.],[1.,0.,0.],[0.,0.,1.],0.4));
    vec![
        ("a coil",Blend::of(coil.clone(),whole,coil,whole,screw(19.,9.),false),400),
        ("a section along its screw",Blend::of(along.clone(),whole,along,whole,screw(9.,30.),false),400),
        ("one section into another",Blend::of(from.clone(),whole,to.clone(),whole,screw(2.,1.),false),60),
        ("carried straight",Blend::of(from,whole,to,whole,Carry::Line {delta:[0.5,1.,2.]},false),40),
    ]
}

/// The least distance from `p` to the patch, by a scan of it gone down from by a compass's search at
/// the nearest places that stand apart.
fn scanned(b: &Blend,grid: &[([f64;2],V)],step: [f64;2],p: V) -> f64 {
    const WAYS: [[f64;2];8] = [[1.,0.],[-1.,0.],[0.,1.],[0.,-1.],[1.,1.],[-1.,-1.],[1.,-1.],[-1.,1.]];
    let mut near: Vec<(f64,[f64;2])> = grid.iter().map(|x| (distance(x.1,p),x.0)).collect();
    near.sort_by(|a,b| a.0.total_cmp(&b.0));
    let mut seeds: Vec<[f64;2]> = Vec::new();
    for (_,x) in near {
        if seeds.len() == 4 { break }
        if seeds.iter().all(|y| (0..2).any(|k| (x[k]-y[k]).abs() > 4.*step[k])) { seeds.push(x) }
    }
    seeds.into_iter().map(|mut x| {
        let (mut d,mut h) = (distance(b.d1(x).0,p),step);
        for _ in 0..40 {
            for _ in 0..60 {
                let mut to = (d,x);
                for w in WAYS {
                    let y = [0,1].map(|k| (x[k]+w[k]*h[k]).clamp(0.,1.));
                    let e = distance(b.d1(y).0,p);
                    if e < to.0 { to = (e,y) }
                }
                if !(to.0 < d) { break }
                (d,x) = to;
            }
            h = h.map(|x| 0.5*x);
        }
        d
    }).fold(f64::INFINITY,f64::min)
}

/// No foot is farther than the scan's nearest, whatever was asked before it, and a point of the patch
/// is its own.
#[test]
fn a_swept_sections_foot_is_its_nearest_point() {
    for (name,b,m) in patches() {
        let n = 40;
        let step = [1./n as f64,1./m as f64];
        let grid: Vec<([f64;2],V)> = (0..=n).flat_map(|i| (0..=m).map(move |j| [i as f64/n as f64,j as f64/m as f64])).map(|uv| (uv,b.d1(uv).0)).collect();
        let (lo,hi) = grid.iter().fold(([f64::INFINITY;3],[f64::NEG_INFINITY;3]),|(lo,hi),x| (std::array::from_fn(|k| x.1[k].min(lo[k])),std::array::from_fn(|k| x.1[k].max(hi[k]))));
        let size = norm(sub(hi,lo));
        let s = Surface::Defined(Frame::about([0.;3],[0.,0.,1.]),DefinedSurface::new(b.clone()));
        let mut rng = Rng::new(699);
        for i in 0..60 {
            let uv = [rng.uniform(0.,1.),rng.uniform(0.,1.)];
            let on = b.d1(uv).0;
            assert!(distance(b.d1(s.inverse(on)).0,on) <= OFF*size,"{name}: its own point {on:?}");
            // beside it by a millionth to a tenth of its size, and in a box twice its own
            let r = size*[1e-6,1e-4,1e-2,1e-1][i%4];
            let p: V = if i%2 == 0 { std::array::from_fn(|k| on[k]+r*rng.uniform(-1.,1.)) }
                else { std::array::from_fn(|k| lo[k]+(hi[k]-lo[k])*rng.uniform(-0.5,1.5)) };
            let (d,least) = (distance(b.d1(s.inverse(p)).0,p),scanned(&b,&grid,step,p));
            assert!(d <= least+OFF*size,"{name}: {p:?} stands {least} off and is read {d}");
        }
    }
}

/// **A point between two parts of a patch a thousandth to a millionth of its size apart is read on the
/// nearer**, from a hint on the other: a section doubled back beside itself, carried straight and
/// screwed. A settled foot near its point taken for the nearest, unproved, gives the other arm.
#[test]
fn a_point_between_two_near_arms_is_read_on_the_nearer() {
    for gap in [1e-3,1e-4,1e-5,2e-6] {
        // out along `y = 0`, round a bend, and back along `y = gap`
        let n = 24;
        let t: Vec<f64> = (0..=n).map(|i| i as f64/n as f64).collect();
        let pts: Vec<V> = t.iter().map(|&t| {
            let a = std::f64::consts::PI*t;
            [2.+a.sin(),0.5*gap*(1.-a.cos()),0.]
        }).collect();
        let c = Curve::BSpline(Arc::new(interpolate(&pts,&t,3).expect("a spline")));
        for carry in [Carry::Line {delta:[0.,0.,1.]},Carry::Screw {center:[0.;3],axis:[0.,0.,1.],angle:0.7,advance:1.}] {
            let b = Blend::of(c.clone(),[0.,1.],c.clone(),[0.,1.],carry,false);
            let s = Surface::Defined(Frame::about([0.;3],[0.,0.,1.]),DefinedSurface::new(b.clone()));
            for (u,other) in [(0.2,0.8),(0.8,0.2),(0.3,0.7),(0.1,0.9)] {
                let (x,y) = (b.d1([u,0.4]).0,b.d1([other,0.4]).0);
                // a quarter of the way to the other arm
                let p: V = std::array::from_fn(|k| x[k]+0.25*(y[k]-x[k]));
                let foot = s.inverse(p);
                assert!((foot[0] < 0.5) == (u < 0.5),"{gap}: a point by {u} read at {foot:?}");
                assert!(distance(b.d1(foot).0,p) <= distance(x,p)+1e-10,"{gap}: {foot:?}");
            }
        }
    }
}

/// **The walls of a bar turned seven quarters are read at their nearest points**: a square of 20 screwed
/// over a height of 40, by points about it. Each level of a wall is a line of 20, a point's distance from it
/// in closed form, so the least is a search in the height alone. (A third of the points nearest a
/// wall were read on another of its turns, up to 5.1 too far.)
#[test]
fn a_bar_turned_seven_quarters_is_read_at_its_walls_nearest_points() {
    const LEVELS: usize = 1600;
    let turn = 3.5*std::f64::consts::PI;
    let bar = cad_kernel::build::screwed(&cad_kernel::build::square([0.;3],[0.,0.,1.],10.),[0.;3],[0.,0.,1.],turn,40.).unwrap();
    let walls: Vec<&Surface> = bar.faces().iter().map(|f| &f.surface).filter(|s| s.kind() == "blend").collect();
    assert_eq!(walls.len(),4);
    let mut rng = Rng::new(630);
    let mut points: Vec<V> = (0..200).map(|_| [rng.uniform(-16.,16.),rng.uniform(-16.,16.),rng.uniform(-4.,44.)]).collect();
    // on a wall, and a ten-millionth, a hundred-thousandth and a hundredth off one: read up to 7.6e-3 too far
    let beside = [([9.098994075982558,-10.604888089919033,16.82116754399999],0.),([9.098994041193016,-10.604888086834583,16.821167637702573],1e-7),
        ([0.29105568968426265,12.265044802674867,37.6658570102529],1e-5),([-9.644736192055085,5.959818594047995,5.4977574781122645],1e-2)];
    points.extend(beside.map(|x| x.0));
    for i in 0..200 {
        let on = walls[i%4].point([rng.uniform(0.,1.),rng.uniform(0.,1.)]);
        let h = [0.,1e-9,1e-7,1e-5,1e-3,1e-2][i%6];
        points.push(std::array::from_fn(|k| on[k]+h*rng.uniform(-1.,1.)));
    }
    let mut nearest = vec![f64::INFINITY;points.len()];
    for s in walls {
        // the wall's section where it starts, a line across the bar 10 off its axis
        let (a,b) = (s.point([0.,0.]),s.point([1.,0.]));
        assert!((distance(a,b)-20.).abs() < 1e-9 && a[2].abs() < 1e-9 && b[2].abs() < 1e-9);
        let along = [(b[0]-a[0])/20.,(b[1]-a[1])/20.];
        let off = |p: V,t: f64| -> f64 {
            // `p` in the section's own frame at the level `t`
            let (sin,cos) = (turn*t).sin_cos();
            let d = [cos*p[0]+sin*p[1]-a[0],cos*p[1]-sin*p[0]-a[1]];
            let x = (d[0]*along[0]+d[1]*along[1]).clamp(0.,20.);
            norm([d[0]-x*along[0],d[1]-x*along[1],p[2]-40.*t])
        };
        for (i,(&p,nearest)) in points.iter().zip(&mut nearest).enumerate() {
            let at: Vec<f64> = (0..=LEVELS).map(|k| off(p,k as f64/LEVELS as f64)).collect();
            let least = (0..=LEVELS).filter(|&k| (k == 0 || at[k] <= at[k-1]) && (k == LEVELS || at[k] <= at[k+1])).map(|k| {
                let (mut lo,mut hi) = (k.saturating_sub(1) as f64/LEVELS as f64,(k+1).min(LEVELS) as f64/LEVELS as f64);
                for _ in 0..60 {
                    let (x,y) = (lo+(hi-lo)/3.,hi-(hi-lo)/3.);
                    if off(p,x) <= off(p,y) { hi = y } else { lo = x }
                }
                off(p,0.5*(lo+hi)).min(at[k])
            }).fold(f64::INFINITY,f64::min);
            *nearest = nearest.min(least);
            // (a point far off asked before it, so nothing kept from the last is near)
            if i >= 200 { s.inverse([90.,-70.,130.]); }
            let d = distance(s.point(s.inverse(p)),p);
            assert!((d-least).abs() <= 1e-8,"{p:?} stands {least} off a wall and is read {d}");
        }
    }
    for ((p,off),nearest) in beside.iter().zip(&nearest[200..]) {
        assert!((nearest-off).abs() <= 1e-2*off+1e-9,"{p:?} stands {nearest} off the bar's walls");
    }
}
