//! **A body on fitted faces slid with no silhouette within a face** (#993, docs/contract/generating.md,
//! `swept::lifted`): its leading faces carried, its trailing ones left, walls between.
//!
//! Held apart from the kernel: what a slide `D` adds to a body is `D · ∫ n dA` over its leading faces
//! wherever none runs into a trailing one. For a box under a sheet `z = f(x, y)` that is read off the
//! sheet's own polynomials: `D_z` times its foot's area, and `D_x`, `D_y` times the areas of the walls
//! the slide leaves behind (the sheet's own share of the walls ahead cancels all but those). The
//! areas are Simpson's rule over a cubic, which is exact.
use cad_kernel::boolean::{boolean,combined,Op};
use cad_kernel::build::{block,cone};
use cad_kernel::geom::{tolerance,Curve,Rigid,Surface};
use cad_kernel::nurbs::Net;
use cad_kernel::props::volume;
use cad_kernel::swept::closed::Unbuilt;
use cad_kernel::swept::door::whole;
use cad_kernel::topo::{Brep,EdgeCurve,EdgeId};
use crate::swept_closed::{agrees,slide};

type V = [f64;3];

/// A bicubic sheet over x in [−10, 50] and y in [−10, 40], `x` and `y` linear in its parameters, its
/// heights about `z`, its slopes a tenth or so.
fn sheet(z: f64) -> Net {
    let h = |i: usize,j: usize| z+[0.,1.5,-1.,0.5][i]+[0.,-1.,1.5,0.][j]+0.2*(i*j) as f64;
    let poles = (0..4).map(|i| (0..4).map(|j| [-10.+20.*i as f64,-10.+50./3.*j as f64,h(i,j)]).collect()).collect();
    let k = vec![0.,0.,0.,0.,1.,1.,1.,1.];
    Net::of(3,3,k.clone(),k,poles,None)
}

/// The box 40 × 30 under the sheet, its foot at nought.
fn bent() -> Brep { below(&block([0.;3],[40.,30.,30.]).unwrap(),sheet(20.)) }

/// What of `b` lies under `net`.
fn below(b: &Brep,net: Net) -> Brep {
    let cells = cad_kernel::split(b,&cad_kernel::sheet(net).unwrap(),tolerance(b.size())).unwrap();
    cells.into_iter().min_by(|a,b| a.bounds().0[2].total_cmp(&b.bounds().0[2])).unwrap()
}

/// The area under the sheet along `x = 0` (`way` 0) or `y = 0` (1), over the box: Simpson's on a cubic.
fn behind(net: &Net,way: usize) -> f64 {
    let f = |t: f64| if way == 0 { net.point(10./60.,(10.+30.*t)/50.)[2] } else { net.point((10.+40.*t)/60.,10./50.)[2] };
    [30.,40.][way]*(f(0.)+4.*f(0.5)+f(1.))/6.
}

fn slid(b: &Brep,d: V) -> Result<Brep,Unbuilt> { whole(b,&slide(d),[0.,1.],tolerance(b.size())) }

fn faces_on_nets(b: &Brep) -> usize { b.faces().iter().filter(|f| matches!(f.surface,Surface::BSpline(..))).count() }

#[test]
fn a_box_under_a_bent_sheet_rises_by_its_foot() {
    let b = bent();
    let out = slid(&b,[0.,0.,2.5]).unwrap();
    assert_eq!((out.faces().len(),faces_on_nets(&out)),(6,1));
    out.check(tolerance(b.size())).unwrap();
    let gained = volume(&out)-volume(&b);
    assert!((gained-3000.).abs() < 1e-7,"{gained}");
}

#[test]
fn a_slide_at_a_lean_leaves_walls_over_curved_edges() {
    let b = bent();
    let net = sheet(20.);
    for d in [[1.5,1.,6.],[0.,1.,6.],[1.5,0.,6.],[-1e-3,0.,2.]] {
        let out = slid(&b,d).unwrap_or_else(|e| panic!("{d:?}: {e:?}"));
        out.check(tolerance(b.size())).unwrap();
        let [x,y] = [0,1].map(|way| behind(&net,way));
        // (slid the other way along x, the wall left behind is the far one, its share the sheet's)
        let far = { let f = |t: f64| net.point(50./60.,(10.+30.*t)/50.)[2]; 30.*(f(0.)+4.*f(0.5)+f(1.))/6. };
        let due = d[2]*1200.+if d[0] < 0. { -d[0]*far } else { d[0]*x }+d[1]*y;
        let gained = volume(&out)-volume(&b);
        assert!((gained-due).abs() < 1e-6,"{d:?}: {gained}, not {due}");
        agrees(&out,&b,&slide(d));
    }
}

/// A hole and a boss up through the sheet: walls along the slide growing at their tops, the hole's rim
/// where the sheet cuts it. The boss's top goes up with the sheet and its foot with it.
#[test]
fn a_hole_and_a_boss_go_up_with_the_sheet() {
    let b = bent();
    let tol = tolerance(b.size());
    let up = [0.,0.,1.];
    let drilled = boolean(&b,&cone([10.,10.,-1.],up,3.,3.,40.).unwrap(),Op::Cut,tol).unwrap();
    let body = combined(&drilled,&cone([28.,16.,5.],up,4.,4.,20.).unwrap(),Op::Union,tol).unwrap();
    let out = slid(&body,[0.,0.,2.5]).unwrap();
    assert_eq!(out.faces().len(),body.faces().len());
    let gained = volume(&out)-volume(&body);
    let due = 2.5*(1200.-9.*std::f64::consts::PI);
    assert!((gained-due).abs() < 1e-6,"{gained}, not {due}");
}

#[test]
fn a_sheet_the_silhouette_crosses_is_refused_by_name() {
    let mut b = bent();
    b.rename_faces(|_,n| *n = "crown".into());
    // (its slope along x runs from a rise to a fall, past a tenth each way: a slide along it leads on one side)
    let Err(e) = slid(&b,[10.,0.,0.05]) else { panic!("built") };
    let said = format!("{e:?}");
    assert!(said.contains("silhouette") && said.contains("`crown`"),"{said}");
}

/// The sheet's normal just turns: a slide climbing a hundredth faster than the sheet's steepest rise
/// along it leads all over, and one a hundredth slower does not. The rise is read off the sheet's
/// points alone, on a grid of the box.
#[test]
fn a_slide_just_over_the_steepest_rise_is_built_and_one_just_under_refused() {
    let b = bent();
    let net = sheet(20.);
    let z = |x: f64,y: f64| net.point((x+10.)/60.,(y+10.)/50.)[2];
    let rise = (0..=400).flat_map(|i| (0..=300).map(move |j| (0.1*i as f64,0.1*j as f64)))
        .map(|(x,y)| (z(x+1e-4,y)-z(x-1e-4,y))/2e-4).fold(f64::MIN,f64::max);
    assert!(rise > 0.01,"{rise}");
    let out = slid(&b,[2.,0.,2.02*rise]).unwrap();
    let due = 2.02*rise*1200.+2.*behind(&net,0);
    assert!((volume(&out)-volume(&b)-due).abs() < 1e-6,"{}, not {due}",volume(&out)-volume(&b));
    let Err(e) = slid(&b,[2.,0.,1.98*rise]) else { panic!("built") };
    assert!(format!("{e:?}").contains("silhouette"),"{e:?}");
}

#[test]
fn a_slot_the_slide_closes_is_refused_and_a_lower_slide_is_built() {
    let b = bent();
    // a slot in from one side, its floor at 8 and its roof at 9
    let slot = block([-1.,-1.,8.],[20.,31.,9.]).unwrap();
    let body = boolean(&b,&slot,Op::Cut,tolerance(b.size())).unwrap();
    let out = slid(&body,[0.,0.,0.75]).unwrap();
    let gained = volume(&out)-volume(&body);
    assert!((gained-0.75*(1200.+600.)).abs() < 1e-6,"{gained}");
    let Err(e) = slid(&body,[0.,0.,2.5]) else { panic!("built") };
    assert!(format!("{e:?}").contains("stands ahead of it"),"{e:?}");
}

/// An edge of the sheet standing off both its faces by tens of tolerances, as a file's may.
#[test]
fn an_edge_left_loose_goes_with_its_faces() {
    let b = bent();
    let tol = tolerance(b.size());
    let on = |i: usize| b.edge_uses(EdgeId::new(i)).iter().any(|u| matches!(b.faces()[u.face.index()].surface,Surface::BSpline(..)));
    let mut ed = b.clone().edit();
    for i in (0..b.edges().len()).filter(|&i| on(i)) {
        let EdgeCurve::Curve(c) = &b.edges()[i].curve else { continue };
        let off: Curve = c.moved(&Rigid {t:[20.*tol,-15.*tol,25.*tol],..Rigid::identity()});
        ed.set_edge_curve(EdgeId::new(i),EdgeCurve::Curve(off));
    }
    ed.measure_tolerances();
    let loose = ed.finish();
    for d in [[0.,0.,2.5],[1.5,1.,6.]] {
        let (out,exact) = (slid(&loose,d).unwrap_or_else(|e| panic!("{d:?}: {e:?}")),slid(&b,d).unwrap());
        assert_eq!(out.faces().len(),exact.faces().len());
        // (an edge a gap off its faces moves the volume by the gap over the faces' area at most)
        assert!((volume(&out)-volume(&exact)).abs() < 100.*tol*b.size()*b.size(),"{d:?}: {} against {}",volume(&out),volume(&exact));
    }
}
