//! **What is asked at even steps along a curve is asked at its own marks too** (#993,
//! contract/geometry.md): a curve that stands on another, or on a surface, at every step read, and
//! leaves it between them, lies on neither.
use super::side_by_side::{body,V};
use cad_kernel::boolean::{boolean,Op};
use cad_kernel::build::{prism,Profile,ProfileEdge};
use cad_kernel::geom::{tolerance,Curve,Frame,Surface};
use cad_kernel::query::Meets;
use cad_kernel::nurbs::{interpolate,interpolate_net,Parametrization};
use cad_kernel::props::volume;
use cad_kernel::trochoid::{Term,Trochoid};
use std::f64::consts::PI;
use std::sync::Arc;

/// **A meeting that waves across an edge does not run along it** (`boolean`'s `run_along`): a block
/// 8 long under a wall of whole waves about its edge, on the edge at every sixteenth of the way
/// where there are eight of them, or sixteen.
#[test]
fn a_wall_waving_across_an_edge_crosses_it() {
    for waves in [7,8,16] {
        // y = 0.2 sin ωx, two turns in the plane
        let w = 2.*PI*waves as f64/8.;
        let turn = |a: f64,w: f64| Term {a:[a,0.],b:[0.;2],w};
        let wave = Trochoid::of(Frame::WORLD,vec![Term {a:[0.;2],b:[1.,0.],w:0.},turn(0.1,w),turn(-0.1,-w)],[0.,8.],[0.;2]).curve();
        let line = |a: V,b: V| ProfileEdge::Line {a,b};
        let p = Profile {origin:[0.;3],normal:[0.,0.,1.],names:vec![],loops:vec![vec![ProfileEdge::Exact(wave),
            line([8.,0.,0.],[8.,3.,0.]),line([8.,3.,0.],[0.,3.,0.]),line([0.,3.,0.],[0.;3])]]};
        let b = prism(&p,0.,2.).unwrap();
        let a = cad_kernel::block([-1.,-3.,-1.],[9.,0.,1.]).unwrap();
        let tol = tolerance(b.size());
        // (the waves' halves under the edge, 1 high)
        let shared = 1.6/PI;
        for (op,want) in [(Op::Common,shared),(Op::Cut,60.-shared),(Op::Union,60.+48.-shared)] {
            let c = boolean(&a,&b,op,tol).unwrap_or_else(|e| panic!("{waves} waves, {op:?}: {e}"));
            c.check(tol).unwrap();
            assert!((volume(&c)-want).abs() < 1e-6,"{waves} waves, {op:?}: {} for {want}",volume(&c));
        }
    }
}

/// **An edge that waves about a meeting does not run along it** (`run_along`, and `on_known`'s
/// `lies_along`, asked of the edge as of the meeting): a plate whose rim waves about a circle, on
/// it at every sixteenth of a turn, bored to that circle.
#[test]
fn a_rim_waving_about_a_bore_crosses_it() {
    for waves in [7,8,16,32] {
        let n = 32*waves;
        let ts: Vec<f64> = (0..=n).map(|i| i as f64/n as f64).collect();
        // the half of it over y = 0, closed by its chord
        let at = |t: f64| { let a = PI*t; let r = 1.+0.05*(2.*waves as f64*a).sin(); [r*a.cos(),r*a.sin(),0.] };
        let rim = interpolate(&ts.iter().map(|&t| at(t)).collect::<Vec<_>>(),&ts,3).unwrap();
        let p = Profile {origin:[0.;3],normal:[0.,0.,1.],names:vec![],loops:vec![vec![ProfileEdge::Spline(Arc::new(rim)),
            ProfileEdge::Line {a:[-1.,0.,0.],b:[1.,0.,0.]}]]};
        let b = prism(&p,0.,1.).unwrap();
        let half = Profile {origin:[0.;3],normal:[0.,0.,1.],names:vec![],loops:vec![vec![ProfileEdge::Arc {frame:Frame::WORLD,r:1.,span:Some([0.,PI])},
            ProfileEdge::Line {a:[-1.,0.,0.],b:[1.,0.,0.]}]]};
        let a = prism(&half,0.5,2.).unwrap();
        let tol = tolerance(a.size());
        // (½ high: half the integral of the lesser radius squared, the wave under 1 over half of each)
        let shared = 0.25*(PI-2.*0.05+0.25*PI*0.05*0.05);
        for (op,want) in [(Op::Common,shared),(Op::Cut,volume(&a)-shared)] {
            let c = boolean(&a,&b,op,tol).unwrap_or_else(|e| panic!("{waves} waves, {op:?}: {e}"));
            c.check(tol).unwrap();
            assert!((volume(&c)-want).abs() < 1e-5,"{waves} waves, {op:?}: {} for {want}",volume(&c));
        }
    }
}

/// A curve crossing the line `y = 0` at `x` 0 and 1 and standing 0.01 off it between, but for a dip to `dip`
/// at every one of `dips` parts of the way.
fn dipping(dips: usize,dip: f64) -> Curve {
    // (half waves about the ends, their squares between, each a slope of none where they join)
    let (high,quarter) = (0.01,0.5/dips as f64);
    let y = |x: f64| {
        let s = (PI*dips as f64*x.min(1.-x)).sin();
        if x < quarter || x > 1.-quarter { high*s } else { dip+(high-dip)*s*s }
    };
    let n = 220*dips;
    let ts: Vec<f64> = (0..=n).map(|i| i as f64/n as f64).collect();
    let at = |t: f64| { let x = 1.1*t-0.05; [x,y(x),0.] };
    Curve::BSpline(Arc::new(interpolate(&ts.iter().map(|&t| at(t)).collect::<Vec<_>>(),&ts,3).unwrap()))
}

/// Where `c` crosses that line, by `query::crossings_in`.
fn crossed(c: &Curve) -> Vec<f64> {
    let line = Curve::Line {p:[-1.,0.,0.],d:[1.,0.,0.]};
    let found = cad_kernel::query::crossings_in(&Surface::Plane(Frame::WORLD),&line,[0.,3.],c,[0.,1.],1e-7).unwrap().unwrap();
    found.iter().map(|q| q.1[0]).collect()
}

/// **And of a plane** (`query`'s `settled`): a dip within the tolerance at each quarter between them.
#[test]
fn a_curve_dipping_to_a_plane_between_two_crossings_crosses_it_twice() {
    for dips in [3,4,8] {
        let c = dipping(dips,5e-8);
        let Meets::At(at) = cad_kernel::query::curve_surface(&c,[0.,1.],&Surface::Plane(Frame::about([0.;3],[0.,1.,0.])),1e-7)
            else { panic!("{dips} dips: refused, or along") };
        let x: Vec<f64> = at.iter().filter(|r| !r.1).map(|r| c.point(r.0)[0]).collect();
        assert!(x.len() == 2 && x[0].abs() < 1e-6 && (x[1]-1.).abs() < 1e-6,"{dips} dips: crossed at {x:?} of {at:?}");
    }
}

/// **Two crossings with dips between them are two** (`query`'s `tangential`): a curve crossing a
/// line at 0 and at 1 and standing 0.01 off it between, but for a dip to within the tolerance at
/// every eighth.
#[test]
fn a_curve_dipping_to_a_line_between_two_crossings_crosses_it_twice() {
    for (dips,dip) in [(7,5e-7),(8,5e-7),(16,5e-7)] {
        let x = crossed(&dipping(dips,dip));
        assert!(x.len() == 2 && x[0].abs() < 1e-6 && (x[1]-1.).abs() < 1e-6,"{dips} dips: crossed at {x:?}");
    }
}

/// **A sheet's side that ripples across a face is not a line of their meeting** (`meeting`'s
/// `box_sides_on`): a block whose top ripples about one height by less than a march can follow, its
/// front side on that height at every thirty-second, cut there.
#[test]
fn a_side_rippling_across_a_plane_does_not_lie_in_it() {
    for waves in [31,32] {
        let high = 6e-4/waves as f64;
        let z = |x: f64,y: f64| 1.+high*(PI*waves as f64*x).sin()*(1.-y)+high*y*(y-0.5);
        let n = 16*waves;
        let net: Vec<V> = (0..=n).flat_map(|i| (0..=8).map(move |j| { let (x,y) = (i as f64/n as f64,j as f64/8.); [x,y,z(x,y)] })).collect();
        let top = Surface::BSpline(Frame::about([0.;3],[0.,0.,1.]),Arc::new(interpolate_net(&net,n+1,9,Parametrization::Even).unwrap()));
        let along = |m: usize,at: &dyn Fn(f64) -> V| {
            let ts: Vec<f64> = (0..=m).map(|i| i as f64/m as f64).collect();
            Curve::BSpline(Arc::new(interpolate(&ts.iter().map(|&t| at(t)).collect::<Vec<_>>(),&ts,3).unwrap()))
        };
        let c = |u: f64,v: f64| top.point([u,v]);
        let points = [[0.;3],[1.,0.,0.],[1.,1.,0.],[0.,1.,0.],c(0.,0.),c(1.,0.),c(1.,1.),c(0.,1.)];
        let loops: [(&str,&[(usize,usize)]);6] = [("foot",&[(3,0),(2,0),(1,0),(0,0)]),("top",&[(4,0),(5,0),(6,0),(7,0)]),
            ("front",&[(0,0),(1,0),(5,0),(4,0)]),("right",&[(1,0),(2,0),(6,0),(5,0)]),
            ("back",&[(2,0),(3,0),(7,0),(6,0)]),("left",&[(3,0),(0,0),(4,0),(7,0)])];
        let curves = [((4,5,0),along(n,&|u| c(u,0.))),((7,6,0),along(n,&|u| c(u,1.))),((4,7,0),along(16,&|v| c(0.,v))),((5,6,0),along(16,&|v| c(1.,v)))];
        let b = body(&points,&loops,&curves,&[("top",top.clone())]);
        let tol = tolerance(b.size());
        b.check(tol).unwrap();
        let tool = cad_kernel::block([-1.,-1.,1.],[2.,2.,2.]).unwrap();
        // (what stands over the height, by a sum over a fine grid)
        let (m,k) = (100*waves,400);
        let over: f64 = (0..m).flat_map(|i| (0..k).map(move |j| (z((i as f64+0.5)/m as f64,(j as f64+0.5)/k as f64)-1.).max(0.))).sum::<f64>()/(m*k) as f64;
        for (op,want) in [(Op::Common,over),(Op::Cut,volume(&b)-over)] {
            let c = boolean(&b,&tool,op,tol).unwrap_or_else(|e| panic!("{waves} ripples, {op:?}: {e}"));
            c.check(tol).unwrap();
            assert!((volume(&c)-want).abs() < 1e-3*over,"{waves} ripples, {op:?}: {} for {want}, {over} over",volume(&c));
        }
    }
}
