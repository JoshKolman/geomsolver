//! **A cut through a seam a file left loose** (#993, contract/booleans.md): a body mirrored in the cut has
//! its own edges there, on the plane and off the faces either side of them. The line the cut meets those
//! faces in was laid beside the edge, and every such cut refused (CADGenBench 209).
use super::side_by_side::{body,bowed,V};
use cad_kernel::block;
use cad_kernel::boolean::{boolean,Op};
use cad_kernel::geom::{tolerance,Curve};
use cad_kernel::props::volume;
use cad_kernel::topo::Brep;

/// The prism 10 long over the section `ring`, its edge along each corner `loose` says bowed by that at
/// its middle, and the ends' rims stopping `short` of the ridge's
/// ends, corner 4.
fn prism(ring: &[[f64;2]],loose: &[(usize,V)],short: f64) -> Brep {
    let n = ring.len();
    let points: Vec<V> = [0.,10.].iter().flat_map(|&z| ring.iter().map(move |p| [p[0],p[1],z])).collect();
    let mut loops: Vec<(String,Vec<(usize,usize)>)> = (0..n).map(|i| {
        let j = (i+1)%n;
        (format!("wall {i}"),vec![(i,0),(j,0),(j+n,0),(i+n,0)])
    }).collect();
    loops.push(("near".into(),(0..n).rev().map(|i| (i,0)).collect()));
    loops.push(("far".into(),(0..n).map(|i| (i+n,0)).collect()));
    let named: Vec<(&str,&[(usize,usize)])> = loops.iter().map(|l| (l.0.as_str(),&l.1[..])).collect();
    let mut curves: Vec<((usize,usize,usize),Curve)> = loose.iter().map(|&(i,by)| ((i,i+n,0),bowed(points[i],points[i+n],by))).collect();
    if short > 0. { for (a,z) in [(3,4),(4,5),(n+3,n+4),(n+4,n+5)] {
        let mut ends = [points[a],points[z]];
        for (p,i) in ends.iter_mut().zip([a,z]) { if i%n == 4 { p[1] -= short } }
        curves.push(((a,z,0),bowed(ends[0],ends[1],[0.;3])));
    } }
    body(&points,&named,&curves,&[])
}

/// A block 10 across under a roof `rise` high, mirrored in `x = 0`, where its ridge lies, bowed by `by`.
fn mirrored(rise: f64,by: V,short: f64) -> Brep {
    prism(&[[-5.,0.],[0.,0.],[5.,0.],[5.,4.],[0.,4.+rise],[-5.,4.]],&[(4,by)],short)
}

/// `b`'s part within the block from `lo`, and the rest: each sound, and the two adding up to `b`; or how
/// the cut is refused.
fn halves(what: &str,b: &Brep,lo: V,hi: V) -> Result<[f64;2],String> {
    let tol = tolerance(b.size());
    let mut v = [0.;2];
    for (k,op) in [Op::Common,Op::Cut].into_iter().enumerate() {
        let c = boolean(b,&block(lo,hi).unwrap(),op,tol).map_err(|e| e.to_string())?;
        c.check(tol).unwrap_or_else(|e| panic!("{what} from {lo:?}, {op:?}: {e}"));
        v[k] = volume(&c);
    }
    assert!((v[0]+v[1]-volume(b)).abs() < 10.*tol,"{what} from {lo:?}: {v:?} of {}",volume(b));
    Ok(v)
}

/// The bodies cut: each by its name, the seam in the plane of the cut.
fn seams() -> Vec<(&'static str,Brep)> {
    let up = [0.,0.01,0.];
    vec![("standing out",mirrored(1.,up,0.)),("standing in",mirrored(1.,[0.,-0.01,0.],0.)),
        ("along a flat",mirrored(0.,up,0.)),("its rims short of it",mirrored(1.,up,5e-3)),
        ("a flat's, its rims short of it",mirrored(0.,up,5e-3))]
}

#[test]
fn a_body_is_cut_through_a_loose_seam_in_the_plane_of_the_cut() {
    for (what,b) in seams() {
        let tol = tolerance(b.size());
        let [half,rest] = halves(what,&b,[0.,-9.,-9.],[20.,20.,20.]).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert!((half-rest).abs() < 10.*tol,"{what}: {half} and {rest}");
    }
}

#[test]
fn a_cut_beside_a_loose_seam_is_right_or_refused() {
    // twenty-one heights a hundredth either side of the seam
    let wavering = [("bowed aside",mirrored(1.,[0.004,0.01,0.],0.)),("bowed aside alone",mirrored(1.,[0.004,0.,0.],0.))];
    let mut refused = 0;
    for (what,b) in seams().into_iter().chain(wavering) {
        // (a slice `h` thick is that times the section through the seam, less the roof's slope over it)
        let (section,slope) = if what.contains("flat") { (40.,0.) } else { (50.,2.) };
        for k in -10..=10 {
            let h = 1e-3*k as f64;
            match halves(what,&b,[h,-9.,-9.],[20.,20.,20.]) {
                Ok([half,_]) => {
                    let whole = 0.5*volume(&b)-h*section+0.5*slope*h*h.abs();
                    assert!((half-whole).abs() < 1e-3,"{what} at {h}: {half}, not {whole}");
                }
                Err(_) => refused += 1,
            }
        }
    }
    // (of 147; those refused are within a few thousandths of a seam standing in, or bowed across the cut)
    assert!(refused <= 10,"{refused} refused");
}

#[test]
fn two_loose_seams_side_by_side_are_not_both_the_cuts_line() {
    // a step up the plane of the cut, the edges along its foot and its head nearer each other than
    // either was left off the roof beside it
    for (step,bow) in [(1e-2,2e-2),(1e-2,-2e-2),(1e-3,1e-2),(1e-2,5e-3)] {
        let up = [0.,bow,0.];
        let b = prism(&[[-5.,0.],[0.,0.],[5.,0.],[5.,4.],[0.,5.],[0.,5.+step],[-5.,4.]],&[(4,up),(5,up)],0.);
        for (lo,hi,k) in [([0.,-9.,-9.],[20.,20.,20.],0),([-20.,-9.,-9.],[0.,20.,20.],1)] {
            let v = halves("a step",&b,lo,hi).unwrap_or_else(|e| panic!("{step} high, {bow} off: {e}"));
            let (low,high) = (v[k],v[1-k]);
            assert!((low-225.).abs() < 1e-3 && (high-225.-25.*step).abs() < 1e-3,"{step} high, {bow} off: {low} and {high}");
        }
    }
}
