//! **A ball-end mill's moves cut one after another** (#931): where one slide ends and the next begins
//! the ball of the one touches the half cylinder of the other all round a circle, the two of one
//! radius, and the solid left between them is cut again on the pass beside.
use cad_kernel::build::{prism,revolve,Profile,ProfileEdge};
use cad_kernel::geom::{tolerance,Frame,V};
use cad_kernel::props::volume;
use cad_kernel::sweeps::cut_from;
use cad_kernel::topo::Brep;
use cad_kernel::trajectory::{Piece,Pose,Screw,Trajectory};
use cad_kernel::util::space::{norm,sub};
use std::f64::consts::{FRAC_PI_2,PI,TAU};

use crate::common::rounds::{composite,gauss_legendre};

/// The stock, 100 by 80 by 20, its top at nought.
fn stock() -> Brep {
    let q: [V;4] = [[0.,0.,-20.],[100.,0.,-20.],[100.,80.,-20.],[0.,80.,-20.]];
    let edges = (0..4).map(|k| ProfileEdge::Line {a:q[k],b:q[(k+1)%4]}).collect();
    prism(&Profile {names:vec![],origin:q[0],normal:[0.,0.,1.],loops:vec![edges]},0.,20.).unwrap()
}

/// A ball-end mill of radius 3, 30 long, its tip at `tip`.
fn mill(tip: V) -> Brep {
    let at = |x: f64,z: f64| [tip[0]+x,tip[1],tip[2]+z];
    let line = |a,b| ProfileEdge::Line {a,b};
    let edges = vec![ProfileEdge::Arc {frame:Frame::new(at(0.,3.),[0.,-1.,0.],[1.,0.,0.]),r:3.,span:Some([-FRAC_PI_2,0.])},
        line(at(3.,3.),at(3.,30.)),line(at(3.,30.),at(0.,30.)),line(at(0.,30.),at(0.,0.))];
    revolve(&Profile {origin:tip,normal:[0.,1.,0.],loops:vec![edges],names:vec![]},tip,[0.,0.,1.],TAU).unwrap()
}

/// `blank` cut by the mill run through `tips`, its moves one path.
fn run(blank: &Brep,tips: &[V],tol: f64) -> Brep { path_cut(blank,&mill(tips[0]),tips,tol) }

/// `blank` cut by `tool`, standing at the first of `tips`, run through them all, its moves one path.
fn path_cut(blank: &Brep,tool: &Brep,tips: &[V],tol: f64) -> Brep {
    let (mut pose,mut roll,mut pieces) = (Pose {r:[[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]],p:[0.;3]},0.,vec![]);
    for w in tips.windows(2) {
        let d = sub(w[1],w[0]);
        let l = norm(d);
        let twist = Screw {origin:[0.;3],axis:d.map(|x| x/l),ratio:0.,advance:TAU};
        pieces.push(Piece {over:[roll,roll+l],path:Trajectory::Placed {twist,at:pose.then(twist.pose(-roll))}});
        (roll,pose) = (roll+l,pose.then(twist.pose(l)));
    }
    let path = Trajectory::pieces(pieces,1e-9,100.).unwrap();
    cut_from(blank,tool,&path,[0.,roll],0.03,tol).unwrap_or_else(|e| panic!("{tips:?}: {e:?}"))
}

/// **Two passes of two slides each, move by move, are the part the one path leaves.** The path is
/// built a pass at a time (`swept::raster`), its slides sewn and never met in a Boolean; here each
/// move is cut from what the one before left. Along the second pass's joint the ball of the earlier
/// cut and the next slide's half cylinder leave an edge side by side, less than the tolerance apart
/// and no way apart, and were taken in the wrong order round it.
#[test]
fn two_passes_cut_move_by_move_are_the_path_cut_at_once() {
    let z = |x: f64,y: f64| -5.+4.*(PI*x/50.).sin()*(PI*y/40.).sin();
    let at = |x: f64,y: f64| [x,y,z(x,y)];
    let tips = [[75.,8.,5.],at(75.,8.),at(80.,8.),at(85.,8.),at(85.,10.),at(80.,10.),at(75.,10.),[75.,10.,5.]];
    let blank = stock();
    let tol = tolerance(blank.size());
    let whole = run(&blank,&tips,tol);
    let mut left = blank;
    for w in tips.windows(2) { left = run(&left,w,tol); }
    left.check(tol).unwrap();
    let (v,want) = (volume(&left),volume(&whole));
    assert!((v-want).abs() <= 1e-9*want,"{v} move by move, {want} at once");
}

/// **And so where a pass crosses the last one's within the tolerance of the circle two of its own
/// moves touch along** (#931). The ball a move ends in and the next one's half cylinder touch in a
/// circle; the ball the pass beside left crosses both a hair from it, less than the tolerance apart,
/// and the two crossings are one edge, on the one surface and 2e-7 off the other. The two leave it
/// 6e-6 of a radian apart by that offset alone, and in the wrong order: refused, "two of its cells
/// joined round an edge" (moves 141, 143 and 153 of a raster of nine passes), and the two passes as
/// one path with them.
#[test]
fn a_pass_crossing_the_last_beside_a_joint_is_cut_move_by_move() {
    let z = |x: f64,y: f64| -5.+4.*(PI*x/50.).sin()*(PI*y/40.).sin();
    for (x,y) in [([65.,70.,75.],10.),([75.,80.,85.],10.),([80.,75.,70.],12.)] {
        let at = |x: f64,y: f64| [x,y,z(x,y)];
        let mut tips = vec![[x[2],y,5.]];
        tips.extend([2,1,0].map(|k| at(x[k],y)));
        tips.extend([0,1,2].map(|k| at(x[k],y+2.)));
        tips.push([x[2],y+2.,5.]);
        let blank = stock();
        let tol = tolerance(blank.size());
        let whole = run(&blank,&tips,tol);
        let mut left = blank;
        for w in tips.windows(2) { left = run(&left,w,tol); }
        left.check(tol).unwrap();
        let (v,want) = (volume(&left),volume(&whole));
        assert!((v-want).abs() <= 1e-9*want,"{x:?}, {y}: {v} move by move, {want} at once");
    }
}

/// **And where a slide crosses the last one's wall a micrometre from its corner in the stock's top**
/// (#711). Two slides of one pass, their half cylinders of one radius a degree apart, cross in an
/// ellipse through the joint; where the tool stands less than its radius deep, that ellipse passes
/// the top 1e-3 from where the first slide's wall leaves the ball there, and that corner stands
/// 7e-7 off the second. The corner was taken for the crossing, the ellipse passed it by and ran on
/// past the top, and the wall it should have parted kept a slit: refused (moves 187, 194, 279 and
/// 286 of the raster of 944, and their like in its other half).
#[test]
fn a_slide_crossing_the_last_ones_wall_beside_its_corner_is_cut() {
    let z = |x: f64,y: f64| -5.+4.*(PI*x/50.).sin()*(PI*y/40.).sin();
    for (from,y) in [(1,16.),(8,16.),(1,24.)] {
        let at = |k: usize| { let x = 100.*k as f64/22.; [x,y,z(x,y)] };
        let mut tips: Vec<V> = (from..from+3).map(at).collect();
        tips.insert(0,[tips[0][0],y,5.]);
        tips.push([tips[3][0],y,5.]);
        let blank = stock();
        let tol = tolerance(blank.size());
        let whole = run(&blank,&tips,tol);
        let mut left = blank;
        for w in tips.windows(2) { left = run(&left,w,tol); }
        left.check(tol).unwrap();
        let (v,want) = (volume(&left),volume(&whole));
        assert!((v-want).abs() <= 1e-9*want,"{from}, {y}: {v} move by move, {want} at once");
    }
}

/// **A flat end mill plunged and fed down a ramp, and up the next, cuts what it passes over**
/// (#931): the ramp's end wall is the oblique cylinder the mill's rim makes, and it meets the plunge's
/// round one in the rim and an ellipse. Searched for, that ellipse was never found at a ramp of 1°
/// (refused, "asked 4000000 cells without settling", and as one path no answer in ten minutes) and
/// took half a minute at 5°. At a tenth of a degree the wall is 6 across and 0.01 thick, and the ellipse
/// was read inside the first ramp's end by the rim nearest it, on the wall's other leaf: refused move by
/// move ("pieces do not close") up to 0.12°. Held to the closed form: the mill of radius `r`, `d` deep, down a slope
/// `k` over `l` and up again, takes `d (4 r l + π r²) + k (2 r l² + π r² l)`.
#[test]
fn an_end_mill_fed_down_a_ramp_and_up_again_cuts_what_it_passes_over() {
    let (r,d,l) = (3.,4.,20.);
    let flat = |tip: V| {
        let at = |x: f64,z: f64| [tip[0]+x,tip[1],tip[2]+z];
        let q = [at(0.,0.),at(r,0.),at(r,30.),at(0.,30.)];
        let edges = (0..4).map(|k| ProfileEdge::Line {a:q[k],b:q[(k+1)%4]}).collect();
        revolve(&Profile {origin:tip,normal:[0.,1.,0.],loops:vec![edges],names:vec![]},tip,[0.,0.,1.],TAU).unwrap()
    };
    let blank = stock();
    let tol = tolerance(blank.size());
    for deg in [5_f64,1.,0.1,0.01] {
        let k = deg.to_radians().tan();
        let tips = [[20.,20.,5.],[20.,20.,-d],[20.+l,20.,-d-k*l],[20.+2.*l,20.,-d],[20.+2.*l,20.,5.]];
        let want = 160000.-d*(4.*r*l+PI*r*r)-k*(2.*r*l*l+PI*r*r*l);
        let whole = path_cut(&blank,&flat(tips[0]),&tips,tol);
        whole.check(tol).unwrap();
        let v = volume(&whole);
        assert!((v-want).abs() <= 1e-9*want,"{deg}° at once: {v} against {want}");
        let mut left = blank.clone();
        for w in tips.windows(2) { left = path_cut(&left,&flat(w[0]),w,tol); }
        left.check(tol).unwrap();
        let v = volume(&left);
        assert!((v-want).abs() <= 1e-9*want,"{deg}° move by move: {v} against {want}");
    }
}

/// **Two slides of a ball-end mill turning a tenth of a degree or less, cut one after another, are the
/// path cut at once** (#931). Their half cylinders, of one radius with axes crossing at the corner,
/// meet in two ellipses; the crossing was read with ten digits lost to the lean, the axes stood apart
/// by more than so shallow a lean allows, and the pair was traced, along a meeting nothing marches:
/// refused at 0.12° and under ("pieces do not close", and at 0.02° a wrong solid caught). At 0.03° the
/// line the second wall leaves its tool's by stands 4e-7 off the first wall and is laid on it, three
/// tolerances off, and the edge says so.
#[test]
fn a_ball_mill_turning_a_tenth_of_a_degree_is_cut_move_by_move() {
    let blank = stock();
    let tol = tolerance(blank.size());
    for deg in [0.12_f64,0.1,0.03,0.02] {
        let (s,c) = deg.to_radians().sin_cos();
        let tips = [[20.,20.,5.],[20.,20.,-4.],[40.,20.,-4.],[40.+15.*c,20.+15.*s,-4.]];
        let whole = run(&blank,&tips,tol);
        let mut left = blank.clone();
        for w in tips.windows(2) { left = run(&left,w,tol); }
        left.check(tol).unwrap();
        let (v,want) = (volume(&left),volume(&whole));
        assert!((v-want).abs() <= 1e-9*want,"{deg}°: {v} move by move, {want} at once");
    }
}

/// The mill of radius 3 whose rim is a round of `c` (nought a flat end's, 3 a ball's), its tip at `tip`.
fn cornered(tip: V,c: f64) -> Brep {
    let at = |x: f64,z: f64| [tip[0]+x,tip[1],tip[2]+z];
    let line = |a,b| ProfileEdge::Line {a,b};
    let mut edges = vec![];
    if c < 3. { edges.push(line(at(0.,0.),at(3.-c,0.))) }
    if c > 0. { edges.push(ProfileEdge::Arc {frame:Frame::new(at(3.-c,c),[0.,-1.,0.],[1.,0.,0.]),r:c,span:Some([-FRAC_PI_2,0.])}) }
    edges.extend([line(at(3.,c),at(3.,30.)),line(at(3.,30.),at(0.,30.)),line(at(0.,30.),at(0.,0.))]);
    revolve(&Profile {origin:tip,normal:[0.,1.,0.],loops:vec![edges],names:vec![]},tip,[0.,0.,1.],TAU).unwrap()
}

/// What that mill takes plunged 4 deep, down a slope `k` over 20 and up again over 20 more, turned by
/// `turn` in plan between, from its path alone: the depth at each point of the plan is the most, over
/// where the mill has stood, of how deep its tip was less how high its end stands there. The path is its
/// own mirror image in the corner's bisector, and on the first leg's side of that the first leg cuts the
/// deeper (each point of the second stands as deep as its image, and farther): twice the first leg's,
/// integrated up to the bisector, `x < 20 − y tan(turn / 2)`.
fn ramped(c: f64,k: f64,turn: f64) -> f64 {
    let end = |q: f64| { let e = q-(3.-c); if e > 0. { c-(c*c-e*e).max(0.).sqrt() } else { 0. } };
    let depth = |x: f64,y: f64| -> f64 {
        // (the depth cut from each place along the leg is concave in it: one greatest, by thirds)
        let reach = (9.-y*y).max(0.).sqrt();
        let (mut a,mut b) = ((x-reach).max(0.),(x+reach).min(20.));
        if a > b { return 0. }
        let at = |u: f64| 4.+k*u-end((x-u).hypot(y).min(3.));
        for _ in 0..80 { let (m,n) = (a+(b-a)/3.,b-(b-a)/3.); if at(m) < at(n) { a = m } else { b = n } }
        at(a).max(at(b))
    };
    let rule = gauss_legendre(12);
    let (flat,met,lean) = ((1.-c/3.).asin(),(0.5*turn).cos().asin(),(0.5*turn).tan());
    // (across by the sine of an angle, split where the flat of the end meets its round and where the
    // bisector leaves the slot; along by the same round either end)
    let mut across = vec![-FRAC_PI_2,-met,-flat,0.,flat,FRAC_PI_2];
    across.sort_by(f64::total_cmp);
    let mut sum = 0.;
    for f in across.windows(2) { sum += composite(&rule,f[0],f[1],8,&|f: f64| {
        let (y,w) = (3.*f.sin(),3.*f.cos());
        let kink = if y.abs() < 3.-c && w > 0. { (((3.-c)*(3.-c)-y*y).sqrt()/w).min(1.).asin() } else { 0. };
        let round = |to: f64,at: &dyn Fn(f64) -> f64| composite(&rule,0.,kink.min(to),6,at)+composite(&rule,kink.min(to),to,6,at);
        let mut line = round(FRAC_PI_2,&|s| w*s.cos()*depth(-w*s.sin(),y));
        let past = -y*lean;
        line += composite(&rule,0.,17.,6,&|x| depth(x,y));
        line += composite(&rule,17.,20.+past.min(0.),12,&|x| depth(x,y));
        if past > 0. { line += round(if past < w { (past/w).asin() } else { FRAC_PI_2 },&|s| w*s.cos()*depth(20.+w*s.sin(),y)) }
        w*line
    }) }
    2.*sum
}

/// The mill of rim `c` run down a ramp of `deg` and up another, turned by `turn` in plan, its moves one after another: whether it was cut,
/// and then to the volume its path takes, sound; else refused, and not by a panic.
fn ramp_cut_right(c: f64,deg: f64,turn: f64) -> bool {
    let blank = stock();
    let tol = tolerance(blank.size());
    let k = deg.to_radians().tan();
    let tips = [[20.,20.,5.],[20.,20.,-4.],[40.,20.,-4.-20.*k],[40.+20.*turn.cos(),20.+20.*turn.sin(),-4.]];
    let mut left = blank;
    for w in tips.windows(2) {
        let d = sub(w[1],w[0]);
        let l = norm(d);
        let path = Trajectory::Placed {twist:Screw {origin:[0.;3],axis:d.map(|x| x/l),ratio:0.,advance:TAU},
            at:Pose {r:[[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]],p:[0.;3]}};
        match cut_from(&left,&cornered(w[0],c),&path,[0.,l],0.03,tol) { Ok(b) => left = b,Err(_) => return false }
    }
    left.check(tol).unwrap_or_else(|e| panic!("corner {c}, {deg}°, turned {turn}: {e}"));
    let (v,want) = (160000.-volume(&left),ramped(c,k,turn));
    assert!((v-want).abs() <= 1e-4,"corner {c}, {deg}°, turned {turn}: {v} cut away against {want}");
    true
}

/// **A bull-nose mill's shallow ramp is measured right** (#931): its side is extruded along the contact
/// of the mill's round with the slope, a curve that turns all but a corner where it leaves the flat of the
/// end, and `volume` gathered the face along it by a rule that stepped over the turn: 0.02 off at 2°, 1.3
/// at 0.5° and 26 at 0.1°, of 1,100, the solid itself right.
#[test]
fn a_bull_nose_mills_shallow_ramp_is_measured_right() { for deg in [5.,2.,0.5] { assert!(ramp_cut_right(1.,deg,0.),"{deg}°") } }

/// **And round a corner in plan**, by all three mills.
#[test]
fn a_ramp_turning_a_corner_in_plan_is_cut_right() {
    for turn in [0.6,FRAC_PI_2] { for c in [0.,1.,3.] { assert!(ramp_cut_right(c,5.,turn),"corner {c}, turned {turn}") } }
}

/// **A ramp of any slope is cut right or refused by name** (#931), by a flat end mill, a bull-nose of
/// corner radius 1 and a ball: at 0.001° the bull-nose's panicked, a vertex laid at 1e17 where the
/// plunge's side touches the ramp's wall. The flat mill's and the
/// ball's are cut at every slope.
#[test]
#[cfg_attr(not(feature = "slow"),ignore = "slow tier, about 25 min: ramps down to 0.0003 degrees by three mills")]
fn a_ramp_of_any_slope_is_cut_right_or_refused_by_name() {
    for deg in [0.2,0.1,0.03,0.01,0.003,0.001,0.0003] {
        for c in [0.,1.,3.] { assert!(ramp_cut_right(c,deg,0.) || c == 1.,"corner {c}, a ramp of {deg}° refused") }
    }
}
