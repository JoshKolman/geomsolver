//! **A solid whose section turns sharply is measured right** (#931): a face of it is gathered along one
//! parameter and read round its boundary along the other, and along a section that turns nearly all at
//! once a set rule reads whatever its nodes straddle as if nothing stood there. A prism over a conic of
//! weight 1,000 was measured 30% off, and passed `check`.
use cad_kernel::build::{prism,revolve,Profile,ProfileEdge};
use cad_kernel::geom::{Surface,V};
use cad_kernel::nurbs::BSpline;
use cad_kernel::props::{area,volume};
use std::f64::consts::TAU;
use std::sync::Arc;

use crate::common::rounds::{composite,gauss_legendre};

/// The conic from `(5, 0)` by `(15, 0)` to `(15, 10)`, its middle pole's weight `w`: the sharper the
/// heavier, its two straight runs each within `1/w` of an end of its span.
fn poles() -> Vec<V> { vec![[5.,0.,0.],[15.,0.,0.],[15.,10.,0.]] }

fn section(w: f64) -> Profile {
    let conic = BSpline::of(2,vec![0.,0.,0.,1.,1.,1.],poles(),Some(vec![1.,w,1.]),false);
    let [a,_,b] = poles()[..] else { unreachable!() };
    Profile {names:vec![],origin:[0.;3],normal:[0.,0.,1.],loops:vec![vec![ProfileEdge::Spline(Arc::new(conic)),ProfileEdge::Line {a:b,b:a}]]}
}

/// The section's area, its curve's length, and its area's moment about the y axis, from the conic's own
/// formula: by Gauss on stretches halving toward the ends of its span, where it runs.
fn measured(w: f64) -> [f64;3] {
    let p = poles();
    let at = |t: f64| -> ([f64;2],[f64;2]) {
        let (b,d) = ([(1.-t)*(1.-t),2.*w*t*(1.-t),t*t],[-2.*(1.-t),2.*w*(1.-2.*t),2.*t]);
        let (q,dq): (f64,f64) = (b.iter().sum(),d.iter().sum());
        let of = |c: [f64;3],k: usize| (0..3).map(|i| c[i]*p[i][k]).sum::<f64>();
        let x = [of(b,0)/q,of(b,1)/q];
        (x,[(of(d,0)-x[0]*dq)/q,(of(d,1)-x[1]*dq)/q])
    };
    let rule = gauss_legendre(16);
    let over = |g: &dyn Fn(f64) -> f64| -> f64 { (0..40).map(|k| {
        let (far,near) = (0.5*0.5f64.powi(k),if k == 39 { 0. } else { 0.5*0.5f64.powi(k+1) });
        composite(&rule,near,far,2,g)+composite(&rule,1.-far,1.-near,2,g)
    }).sum() };
    // (∮ x dy and ∮ x² / 2 dy, the chord back from (15, 10) to (5, 0) along x = 5 + y)
    [over(&|t| { let (x,d) = at(t); x[0]*d[1] })-100.,over(&|t| { let d = at(t).1; d[0].hypot(d[1]) }),
        over(&|t| { let (x,d) = at(t); 0.5*x[0]*x[0]*d[1] })-(15f64.powi(3)-125.)/6.]
}

const WEIGHTS: [f64;6] = [0.707,5.,30.,100.,1000.,1e4];

/// **A prism's side is measured whatever its section and height**, volume and area.
#[test]
fn a_prism_over_a_sharp_conic_is_measured_right() {
    for w in WEIGHTS { for h in [0.5,20.,300.] {
        let s = prism(&section(w),0.,h).unwrap();
        let [a,l,_] = measured(w);
        let side = s.faces().iter().find(|f| matches!(f.surface,Surface::Extrusion(..))).unwrap();
        for (what,got,want) in [("volume",volume(&s),a*h),("side",area(&s,side),l*h)] {
            assert!((got-want).abs() <= 1e-9*want,"weight {w}, {h} tall: {what} {got} against {want}");
        }
    } }
}

/// **A ring's too, whole or a slice**: where its section spans less than its turn, no closed form
/// gathers it, and it is cut where the section runs (`props::unseen`, `props::sharp_cuts`). At a weight of
/// 1e4 a rule and its extension both read the section as standing still, and agree: 63% off.
#[test]
fn a_ring_of_a_sharp_conic_is_measured_right() {
    for w in WEIGHTS { for turn in [0.02,2.,TAU] {
        let s = revolve(&section(w),[0.;3],[0.,1.,0.],turn).unwrap();
        let (got,want) = (volume(&s),measured(w)[2]*turn);
        assert!((got-want).abs() <= 1e-9*want,"weight {w}, turned {turn}: {got} against {want}");
    } }
}
