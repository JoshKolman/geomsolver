//! **A ball along a path of pieces** (#880 K1, `canal::tube`'s `Spine::Chain`,
//! `build::canal_along`): slides, turns and screws one after another, each heading off as the last
//! arrives, sweep a tube whose walls are exactly the pieces' own — a cylinder along a slide, a torus
//! along a turn, a screwed sheet along a helix — sewn in the circles they share. Each is held to
//! the tube's measures (Weyl: `π r² L` and `2π r L`, `L` the path's length from its closed form,
//! with a ball's at its two ends, none where the path closes on itself), to its faces' kinds and to the STEP file it is read back from.
use cad_kernel::canal::{self,Row,Why};
use cad_kernel::props::volume;
use cad_kernel::recipe::{self,Node,Spine};
use cad_kernel::topo::Brep;
use cad_kernel::trajectory::{Piece,Pose,Screw,Trajectory};
use std::f64::consts::{PI,TAU};

const STILL: Pose = Pose {r:[[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]],p:[0.;3]};

/// The slide by `by`.
fn slide(by: [f64;3]) -> Screw {
    use cad_kernel::util::space::{norm,unit};
    Screw {origin:[0.;3],axis:unit(by),ratio:0.,advance:TAU*norm(by)}
}

/// The turn by `angle` about the line through `origin` along `axis`, risen `rise` along it.
fn turn(origin: [f64;3],axis: [f64;3],angle: f64,rise: f64) -> Screw {
    Screw {origin,axis,ratio:angle,advance:TAU*rise}
}

/// The path that runs `screws` one after another, each over one of its number.
fn chain(screws: &[Screw]) -> Trajectory {
    let mut stands = STILL;
    let pieces = screws.iter().enumerate().map(|(k,s)| {
        let k = k as f64;
        let at = stands.then(s.pose(-k));
        stands = at.then(s.pose(k+1.));
        Piece {over:[k,k+1.],path:Trajectory::Placed {twist:*s,at}}
    }).collect();
    Trajectory::pieces(pieces,1e-9,100.).unwrap()
}

/// The tube of the ball of radius `r` about `c` along `path` over `roll`, its walls exact, held to
/// the measures of a tube `length` long and read back from its STEP file.
fn held(path: &Trajectory,c: [f64;3],r: f64,roll: [f64;2],length: f64) -> Brep {
    let tube = canal::tube(path,c,r,"wall",roll).unwrap().unwrap();
    assert!(matches!(tube.spine,Spine::Chain(_)),"fitted: {:?}",tube.spine);
    let node = Node::Canal {centre:tube.centre,radius:r,spine:tube.spine,face:"wall".into()};
    let b = recipe::node(&node,&Default::default()).unwrap();
    b.check(1e-8).unwrap();
    let (v,a) = (PI*r*r*length+4./3.*PI*r*r*r,TAU*r*length+4.*PI*r*r);
    let (got_v,got_a) = (volume(&b),crate::brep::total_area(&b));
    assert!((got_v-v).abs() <= 1e-9*v,"the volume {got_v}, a tube's {v}");
    assert!((got_a-a).abs() <= 1e-9*a,"the area {got_a}, a tube's {a}");
    let text = cad_kernel::step::write(&b,"tube",1e-6,cad_kernel::step::Fit::Exact).unwrap();
    let back = cad_kernel::step_read::read(&text).unwrap();
    let read: f64 = back.iter().map(|s| volume(&s.brep)).sum();
    // (a screwed wall is written as a spline fitted within the micrometre's thousandth asked)
    let fit = if kinds(&b).contains_key("blend") { 1e-6*a } else { 0. };
    assert!((read-v).abs() <= 1e-9*v+fit,"read back {read}, a tube's {v}");
    b
}

/// How many of `b`'s faces are of each kind, by name.
fn kinds(b: &Brep) -> std::collections::BTreeMap<&'static str,usize> {
    let mut n = std::collections::BTreeMap::new();
    for f in b.faces() { *n.entry(f.surface.kind()).or_insert(0) += 1; }
    n
}

/// A line, a quarter turn and a line, then a quarter turn out of their plane and a line up.
fn road() -> Vec<Screw> {
    vec![slide([20.,0.,0.]),turn([20.,15.,0.],[0.,0.,1.],PI/2.,0.),slide([0.,10.,0.]),
        turn([35.,25.,8.],[1.,0.,0.],PI/2.,0.),slide([0.,0.,12.])]
}

/// **A line, a bend and a line, and a bend out of their plane, are cylinders and tori**: over the
/// whole path, and from partway along one piece to partway along another.
#[test]
fn a_ball_along_lines_and_bends_sweeps_cylinders_and_tori() {
    let path = chain(&road());
    let b = held(&path,[0.;3],3.,[0.,5.],20.+7.5*PI+10.+4.*PI+12.);
    assert_eq!(kinds(&b),[("cylinder",3),("sphere",2),("torus",2)].into(),"over the whole path");
    let b = held(&path,[0.;3],3.,[0.4,3.5],12.+7.5*PI+10.+2.*PI);
    assert_eq!(kinds(&b),[("cylinder",2),("sphere",2),("torus",2)].into(),"over part of it");
}

/// **A screw among the pieces**: a line that runs onto a helix of radius 10 rising 6 in a turn and a
/// half and off it along its tangent, its middle wall the helix's own sheet.
#[test]
fn a_ball_along_a_line_a_helix_and_a_line_is_one_tube() {
    let (radius,angle,rise) = (10.,3.*PI,9.);
    let rate = |a: f64| [-radius*angle*a.sin()/10.,radius*angle*a.cos()/10.,rise/10.];
    let on = [radius,0.,0.];
    let (first,last) = (rate(0.),rate(angle));
    let path = chain(&[slide(first),turn([0.;3],[0.,0.,1.],angle,rise),slide(last)]);
    let start = [on[0]-first[0],on[1]-first[1],on[2]-first[2]];
    let run = (radius*angle).hypot(rise);
    let b = held(&path,start,1.,[0.,3.],1.2*run);
    let kinds = kinds(&b);
    assert_eq!((kinds["cylinder"],kinds["sphere"],b.faces().len()),(2,2,5),"{kinds:?}");
}

/// **What a chain's tube cannot be is refused by its row**, as a fitted tube is: a bend tighter than
/// the ball, read in closed form (a hairpin of radius 4 run three times as slowly as the line into
/// it takes a ball of 3: read off sampled speeds it was refused, at the jump), and a path that comes back within the ball's diameter of itself. And where two pieces
/// meet at an angle the tube is no chain of walls.
#[test]
fn a_chain_that_folds_returns_or_turns_a_corner_is_no_chain_of_walls() {
    let row = |screws: &[Screw],r: f64| match canal::tube(&chain(screws),[0.;3],r,"wall",[0.,screws.len() as f64]) {
        Err(Why::Refused(refusal)) => refusal.row,
        other => panic!("{other:?}"),
    };
    assert_eq!(row(&road(),9.),Row::Curvature,"the second bend turns on 8");
    let hairpin = [slide([40.,0.,0.]),turn([40.,4.,0.],[0.,0.,1.],PI,0.),slide([-40.,0.,0.])];
    held(&chain(&hairpin),[0.;3],3.,[0.,3.],80.+4.*PI);
    let closing = [slide([40.,0.,0.]),turn([40.,4.,0.],[0.,0.,1.],PI*1.2,0.),slide([-60.*(PI*0.2).cos(),-60.*(PI*0.2).sin(),0.])];
    assert_eq!(row(&closing,3.),Row::Return,"the last line crosses the first");
    let corner = chain(&[slide([20.,0.,0.]),slide([0.,20.,0.])]);
    match canal::tube(&corner,[0.;3],3.,"wall",[0.,2.]) {
        Ok(Some(tube)) => panic!("a corner built as {:?}",tube.spine),
        Ok(None) => panic!("a corner said to be a screw"),
        Err(_) => {}
    }
}

/// The recipe's solid of the ball of radius `r` about `c` along `path` over `roll`.
fn built(path: &Trajectory,c: [f64;3],r: f64,roll: [f64;2]) -> Brep {
    let tube = canal::tube(path,c,r,"wall",roll).unwrap().unwrap();
    let b = recipe::node(&Node::Canal {centre:tube.centre,radius:r,spine:tube.spine,face:"wall".into()},&Default::default()).unwrap();
    b.check(1e-8).unwrap();
    b
}

/// **A path that ends where it set out, heading as it set out, is swept as a ring** (#1752): two
/// lines and two half turns round a stadium, begun at a corner of it or halfway along a line, are
/// two cylinders and two tori with no ball at either end, `π r² L` and `2π r L`, and read back so
/// from STEP. Its end short of its start, it is refused as before, and so is a loop that comes back to
/// its start at a corner.
#[test]
fn a_ball_round_a_closed_path_is_a_ring() {
    let half = |x: f64,y: f64| turn([x,y,0.],[0.,0.,1.],PI,0.);
    let stadium = |r: f64| [slide([20.,0.,0.]),half(20.,r),slide([-20.,0.,0.]),half(0.,r)];
    let split = [slide([10.,0.,0.]),half(20.,8.),slide([-20.,0.,0.]),half(0.,8.),slide([10.,0.,0.])];
    for (path,c,toruses,cylinders) in [(chain(&stadium(8.)),[0.;3],2,2),(chain(&split),[10.,0.,0.],2,3)] {
        let b = built(&path,c,3.,[0.,cylinders as f64+2.]);
        assert_eq!(kinds(&b).get("sphere"),None,"no ends: {:?}",kinds(&b));
        assert_eq!((kinds(&b)["torus"],kinds(&b)["cylinder"]),(toruses,cylinders));
        let l = 40.+16.*PI;
        assert!((volume(&b)-9.*PI*l).abs() <= 1e-9*9.*PI*l,"{}",volume(&b));
        assert!((crate::brep::total_area(&b)-6.*PI*l).abs() <= 1e-9*6.*PI*l);
        let text = cad_kernel::step::write(&b,"ring",1e-6,cad_kernel::step::Fit::Exact).unwrap();
        let back = cad_kernel::step_read::read(&text).unwrap();
        assert_eq!(back.len(),1);
        assert!((volume(&back[0].brep)-9.*PI*l).abs() <= 1e-9*9.*PI*l);
    }
    let row = |screws: &[Screw],r: f64,to: f64| match canal::tube(&chain(screws),[0.;3],r,"wall",[0.,to]) {
        Err(Why::Refused(refusal)) => refusal.row,
        other => panic!("{other:?}"),
    };
    assert_eq!(row(&stadium(8.),3.,3.95),Row::Return,"its end 1.3 short of its start");
    // out along x, three quarters round about (20, 20) and back down y: home, but square to how it left
    let drop = [slide([20.,0.,0.]),turn([20.,20.,0.],[0.,0.,1.],1.5*PI,0.),slide([0.,-20.,0.])];
    assert_eq!(row(&drop,3.,3.),Row::Return,"back at a corner");
}

/// The slide along the curve `0` gives with its rate, no closed form's.
struct Along(fn(f64) -> [[f64;3];2]);

impl std::fmt::Debug for Along {
    fn fmt(&self,f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result { f.write_str("Along") }
}

impl cad_kernel::trajectory::Path for Along {
    fn at(&self,s: f64) -> Result<cad_kernel::trajectory::Motion,cad_kernel::KernelError> {
        let [p,d] = self.0(s);
        Ok(cad_kernel::trajectory::Motion::translation(p,d).unwrap())
    }
}

/// **A curve no closed form carries that comes back to its start is a ring too** (#1752): an ellipse,
/// its length integrated apart. Two turns of it are refused, and so is a loop that comes back to its
/// start at a corner, a lemniscate's half.
#[test]
fn a_ball_round_an_ellipse_is_a_ring() {
    let ellipse = Trajectory::General(std::sync::Arc::new(Along(|s| [[20.*(s.cos()-1.),12.*s.sin(),0.],[-20.*s.sin(),12.*s.cos(),0.]])));
    let b = built(&ellipse,[20.,0.,0.],3.,[0.,TAU]);
    assert_eq!(kinds(&b).get("sphere"),None,"no ends: {:?}",kinds(&b));
    // (a periodic integrand, summed at even steps)
    let l = (0..512).map(|i| { let s = TAU*i as f64/512.; (20.*s.sin()).hypot(12.*s.cos()) }).sum::<f64>()*TAU/512.;
    assert!((volume(&b)-9.*PI*l).abs() <= 1e-9*9.*PI*l,"{} of {}",volume(&b),9.*PI*l);
    // its wall turns on the ball's radius: read off its corners, which are one point on a ring, it
    // turned on nothing, and whatever cut it was traced at the finest step there is
    for f in b.faces() { assert!((f.surface.feature_within([-20.,-12.,-3.],[20.,12.,3.])-3.).abs() < 1e-9,"{}",f.surface.kind()) }
    let returns = |path: &Trajectory,c,to: f64| match canal::tube(path,c,3.,"wall",[0.,to]) {
        Err(Why::Refused(refusal)) => refusal.row == Row::Return,
        other => panic!("{other:?}"),
    };
    assert!(returns(&ellipse,[20.,0.,0.],2.*TAU),"round twice");
    let corner = Trajectory::General(std::sync::Arc::new(Along(|s| [[30.*s.sin(),15.*(2.*s).sin(),0.],[30.*s.cos(),30.*(2.*s).cos(),0.]])));
    assert!(returns(&corner,[0.;3],PI),"back at a corner");
}
