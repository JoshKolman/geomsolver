//! **A surface a few tolerances through a plane** (#711) leaves it in a ring far smaller than anything
//! else of either solid, and three readings of that ring were wrong: how far in from it its faces are
//! read (`complex::room`), where a ball's seam crosses it (`query::curve_curve`), and which way round it
//! runs (`topo::green_area`). Each refused the Boolean ("two of its cells joined round an edge").
//!
//! A ring's inner side so far through leaves no small ring but a saddle, its meeting's branches crossing
//! at one point, and an edge past that point is read there (`boolean::at_a_saddle`).
use cad_kernel::boolean::{combined,Op};
use cad_kernel::build::{block,cone,sphere,torus};
use cad_kernel::geom::{tolerance,Rigid};
use cad_kernel::props::volume;
use cad_kernel::topo::Brep;

/// The cube of side 10 with `other`, both turned: the union, the common and the cut, each checked, and
/// what lies in both `shared` to `near`.
fn poked(what: &str,other: &Brep,shared: f64,near: f64) {
    let cube = block([-5.;3],[5.;3]).unwrap();
    for turn in [Rigid::turn([0.;3],[0.,0.,1.],0.),Rigid::turn([0.;3],[0.3,-0.5,0.81],1.1),Rigid::turn([1.,0.,2.],[-0.7,0.2,0.4],2.6)] {
        let (a,b) = (cube.moved(&turn),other.moved(&turn));
        for (op,want) in [(Op::Union,1000.+volume(&b)-shared),(Op::Cut,1000.-shared),(Op::Common,shared)] {
            let r = match combined(&a,&b,op,0.) { Ok(r) => r,Err(e) => panic!("{what}, {op:?}: {e}") };
            let v = volume(&r);
            assert!((v-want).abs() <= near,"{what}, {op:?}: {v} against {want}");
        }
    }
}

/// A ball in a cube, 2 to 100 tolerances through its six faces: the ball less six caps, each
/// `π d² (r − d/3)`.
#[test]
fn a_ball_a_few_tolerances_through_a_cubes_faces_is_cut() {
    for k in [2.,3.,5.,8.,12.,20.,100.] {
        let d = k*tolerance(300f64.sqrt());
        let ball = sphere([0.;3],[0.,0.,1.],5.+d).unwrap();
        let cap = std::f64::consts::PI*d*d*(5.+d-d/3.);
        poked(&format!("{k} tolerances through"),&ball,volume(&ball)-6.*cap,1e-9);
    }
}

/// A cone's tip in a cube's top, 2 to 100 tolerances deep: the tip alone is shared, `π d³ / 12` of a cone
/// half as wide as it is deep, nothing beside the cube's rounding.
///
/// **Not yet**: 8 and 12, turned, are refused ("a cone's pieces do not close"): the tip is near enough the
/// plane to touch it (`Tol::on_curve`) and too far from the ring to be a point of it.
#[test]
fn a_cones_tip_a_few_tolerances_through_a_face_is_cut() {
    for k in [2.,3.,5.,20.,50.,100.] {
        let d = k*tolerance(300f64.sqrt());
        let tip = cone([1.,0.5,11.-d],[0.,0.,-1.],3.,0.,6.).unwrap();
        poked(&format!("a tip {k} tolerances through"),&tip,std::f64::consts::PI*d*d*d/12.,1e-9);
    }
}

/// What a ring of radius 7 and `r` about its middle circle, centred `z` up the axis of the cube of side
/// 10, shares with it: the square's part of each annulus the ring's heights leave, summed.
fn ring_in_cube(r: f64,z: f64) -> f64 {
    // the disc of radius `p` in the square of half side 5
    let within = |p: f64| if p <= 5. { std::f64::consts::PI*p*p } else if p*p >= 50. { 100. } else {
        let a = (5./p).acos();
        std::f64::consts::PI*p*p-4.*(p*p*a-5.*(p*p-25.).sqrt())
    };
    const N: usize = 400_000;
    let step = std::f64::consts::PI/N as f64;
    (0..N).map(|k| {
        let (h,w) = { let (s,c) = ((k as f64+0.5)*step-0.5*std::f64::consts::PI).sin_cos(); (r*s,r*c) };
        if (z+h).abs() > 5. { 0. } else { (within(7.+w)-within(7.-w))*w*step }
    }).sum()
}

/// A ring round a cube, its inner side 2 to 100 tolerances through the four walls at their middles, and
/// through the four edges of the cube's top.
///
/// **Not yet**: through the edges at 12, refused ("two of its cells joined round an edge").
#[test]
fn a_rings_inner_side_a_few_tolerances_through_a_cubes_walls_is_cut() {
    for (z,ks) in [(0.,&[2.,3.,5.,8.,12.,20.,100.][..]),(5.,&[2.,3.,5.,8.,20.,100.])] {
        for &k in ks {
            let r = 2.+k*tolerance(664f64.sqrt());
            let ring = torus([0.,0.,z],[0.,0.,1.],7.,r).unwrap();
            poked(&format!("a ring {z} up, {k} tolerances through"),&ring,ring_in_cube(r,z),1e-6);
        }
    }
}
