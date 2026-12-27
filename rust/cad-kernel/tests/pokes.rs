//! **A surface a few tolerances through a plane** (#711) leaves it in a ring far smaller than anything
//! else of either solid, and three readings of that ring were wrong: how far in from it its faces are
//! read (`complex::room`), where a ball's seam crosses it (`query::curve_curve`), and which way round it
//! runs (`topo::green_area`). Each refused the Boolean ("two of its cells joined round an edge").
use cad_kernel::boolean::{combined,Op};
use cad_kernel::build::{block,cone,sphere};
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
