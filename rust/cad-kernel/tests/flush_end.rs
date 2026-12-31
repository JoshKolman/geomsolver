//! **A foot whose rib ends all but flush with the barrel it stands on** (#1886): the ball rolled on
//! past the rib's end never clears it, going round over the rib's end and back through it, so no
//! section cuts the run off there. The refusal is the end face's, and how far it stands off the
//! barrel; a rib whose end stands clear of the barrel, or is buried in it, is rounded.
use cad_kernel::boolean::{combined,Op};
use cad_kernel::build::{prism,Profile,ProfileEdge};
use cad_kernel::fillet::{roll,PAST_END};
use cad_kernel::geom::{tolerance,Frame,V};
use cad_kernel::topo::Brep;
use cad_kernel::{About,KernelError};

/// A barrel of radius 40 along x, and on it a rib 8 thick, its top from (40, 80) down to `end`, its
/// top's two edges rounded by `rim`.
fn body(end: [f64;2],rim: f64) -> Brep {
    let circle = ProfileEdge::Arc {frame:Frame::new([0.;3],[1.,0.,0.],[0.,0.,-1.]),r:40.,span:None};
    let mut nose = prism(&Profile {origin:[0.;3],normal:[1.,0.,0.],loops:vec![vec![circle]],names:vec![]},0.,140.).unwrap();
    nose.rename_faces(|i,n| *n = format!("nose {i} {n}").into());
    let p = [[40.,0.,0.],[end[0],0.,0.],[end[0],0.,end[1]],[40.,0.,80.]];
    let sides = (0..4).map(|i| ProfileEdge::Line {a:p[i],b:p[(i+1)%4]}).collect();
    let mut rib = prism(&Profile {origin:[0.;3],normal:[0.,-1.,0.],loops:vec![sides],
        names:vec![["foot","end","top","back"].map(String::from).to_vec()]},-4.,4.).unwrap();
    rib.rename_faces(|_,n| *n = format!("rib {n}").into());
    if rim > 0. {
        for y in [-4.,4.] {
            let round = roll(&rib,[0.5*(40.+end[0]),y,0.5*(80.+end[1])],rim,tolerance(rib.size())).unwrap();
            let mut p = round.piece; p.rename_faces(|_,n| *n = format!("rim {y} {n}").into());
            rib = combined(&rib,&p,Op::Cut,0.).unwrap();
        }
    }
    combined(&nose,&rib,Op::Union,0.).unwrap()
}

/// The ball of 2 rolled along the edge of `b` between the barrel and the face `on`, where it is
/// nearest the rib's end.
fn foot(b: &Brep,on: &str) -> Result<(),KernelError> {
    let at: V = b.edges().iter().enumerate().filter(|(i,_)| {
        let of = |s: &str| b.faces().iter().any(|f| f.name.to_string().starts_with(s)
            && f.loops.iter().flatten().any(|c| c.edge.index() == *i));
        of("nose") && of(on)
    }).map(|(_,e)| e.point(0.5*(e.t[0]+e.t[1]),b.vertices())).max_by(|p,q| p[0].total_cmp(&q[0])).unwrap();
    roll(b,at,2.,tolerance(b.size())).map(|_| ())
}

/// The rib's end flush on the barrel: each of the crease's runs, either side, is refused by the end,
/// whose highest edge is the top's, `40 − √(40² − y²)` off the barrel out to its rounds and a hair past.
#[test]
fn a_foot_ending_on_a_flush_face_is_refused_by_that_face() {
    let b = body([100.,40.],2.);
    for on in ["rim -4 round","rim 4 round","rib near","rib far"] {
        let e = foot(&b,on).unwrap_err();
        assert!(e.msg.contains("cannot roll on past where `rib end` cuts its run off"),"{on}: {e}");
        assert!(e.msg.contains("stands no more than 0.05"),"{on}: {e}");
        assert!(!e.msg.contains("section"),"{on}: {e}");
        let [About::Face(f)] = e.about[..] else { panic!("{on}: about {:?}",e.about) };
        assert_eq!(b.faces()[f].name.to_string(),"rib end","{on}");
        assert_eq!(e.phase,Some(PAST_END),"{on}");
    }
}

/// The top's rounds all but meeting (3.9 of its half width of 4), what is left of the end is a hair of a
/// face, and the crease comes to it along it: refused by that face too.
#[test]
fn a_foot_coming_along_a_flush_end_is_refused_by_that_face() {
    let e = foot(&body([100.,40.],3.9),"rim -4 round").unwrap_err();
    assert!(e.msg.contains("its crease comes there along `rib end`"),"{e}");
    assert_eq!(e.phase,Some(PAST_END));
}

/// The end standing 2 proud of the barrel, or 10 inside it, the slope all but kept: rolled.
#[test]
fn a_foot_whose_ribs_end_stands_clear_or_is_buried_is_rolled() {
    for end in [[97.,42.],[115.,30.]] {
        let b = body(end,2.);
        for on in ["rim -4 round","rim 4 round","rib near","rib far"] {
            foot(&b,on).unwrap_or_else(|e| panic!("{end:?} {on}: {e}"));
        }
    }
}
