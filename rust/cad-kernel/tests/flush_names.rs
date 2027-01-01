//! **A face on the boundary of two operands answers to both names** (#1930): which of two flush faces is
//! kept is the order the operands come in, and what a body's face is called is not. Each name is held to
//! the area its operand leaves on the result, in closed form and in every order.
use cad_kernel::boolean::{combined,combined_written,Op};
use cad_kernel::build::{prism,Profile,ProfileEdge};
use cad_kernel::geom::{Frame,V};
use cad_kernel::props::{area,volume};
use cad_kernel::topo::{Brep,FaceOrigin};
use std::collections::{BTreeMap,BTreeSet};
use std::f64::consts::PI;

const Z: V = [0.,0.,1.];

/// The faces of a solid called `key`, each by its own name in it.
fn under(key: &str,mut b: Brep) -> Brep {
    b.rename_faces(|_,n| *n = FaceOrigin::under(key,n.face.clone()));
    b
}
/// A box named `key`: its sides `w`, `s`, `e`, `n`, and its ends `far` (the lower) and `near`.
fn block(key: &str,lo: V,hi: V) -> Brep {
    let c = [[lo[0],hi[1],0.],[lo[0],lo[1],0.],[hi[0],lo[1],0.],[hi[0],hi[1],0.]];
    let sides = (0..4).map(|i| ProfileEdge::Line {a:c[i],b:c[(i+1)%4]}).collect();
    let names = vec![["w","s","e","n"].map(String::from).to_vec()];
    under(key,prism(&Profile {names,origin:[0.;3],normal:Z,loops:vec![sides]},lo[2],hi[2]).unwrap())
}
/// A rod named `key` about the `z` axis: its wall `wall`.
fn rod(key: &str,r: f64,z: [f64;2]) -> Brep {
    let rim = ProfileEdge::Arc {frame:Frame::new([0.;3],Z,[1.,0.,0.]),r,span:None};
    under(key,prism(&Profile {names:vec![vec!["wall".into()]],origin:[0.;3],normal:Z,loops:vec![vec![rim]]},z[0],z[1]).unwrap())
}

/// Every order of `n` things.
fn orders(n: usize) -> Vec<Vec<usize>> {
    if n == 0 { return vec![vec![]] }
    orders(n-1).into_iter().flat_map(|o| (0..n).map(move |k| { let mut o = o.clone(); o.insert(k,n-1); o })).collect()
}
/// `of` combined one after another as a body's statement is (`combined_written`).
fn written(of: &[&Brep],op: Op) -> Brep {
    let mut all = of[0].clone();
    for b in &of[1..] { all = combined_written(&all,None,b,op,0.).unwrap().0; }
    all.check(1e-9).unwrap();
    all
}
/// Every name `f` answers to.
fn names(b: &Brep,f: usize) -> BTreeSet<String> {
    let n = &b.faces()[f].name;
    std::iter::once(n).chain(n.others()).map(|n| n.joined()).collect()
}
/// The area of the faces that answer to each name.
fn areas(b: &Brep) -> BTreeMap<String,f64> {
    let mut by = BTreeMap::new();
    for (k,f) in b.faces().iter().enumerate() { for n in names(b,k) { *by.entry(n).or_insert(0.) += area(b,f); } }
    by
}
fn close(a: f64,b: f64,what: &str) { assert!((a-b).abs() <= 1e-9*b.abs().max(1.),"{what}: {a} against {b}"); }
/// Each name's area as `want` has it, and no other name.
fn held(b: &Brep,want: &[(&str,f64)],what: &str) {
    let got = areas(b);
    assert_eq!(got.keys().map(String::as_str).collect::<Vec<_>>(),want.iter().map(|w| w.0).collect::<Vec<_>>(),"{what}");
    for (n,a) in want { close(got[*n],*a,&format!("{what}: {n}")); }
}

/// **Two boxes of one section, kept in common**: each side is a face of both, and the body the six faces
/// it has.
#[test]
fn the_sides_two_members_share_are_faces_of_both() {
    let (a,b) = (block("a",[0.,0.,0.],[4.,6.,5.]),block("b",[0.,0.,-2.],[4.,6.,3.]));
    for of in [[&a,&b],[&b,&a]] {
        let c = written(&of,Op::Common);
        assert_eq!(c.faces().len(),6);
        close(volume(&c),4.*6.*3.,"volume");
        held(&c,&[("a.e",18.),("a.far",24.),("a.n",12.),("a.s",12.),("a.w",18.),
                  ("b.e",18.),("b.n",12.),("b.near",24.),("b.s",12.),("b.w",18.)],"in common");
    }
}

/// **Faces flush over a part of each**: the part is a face of both, and the rest of each face its own, so
/// a name covers what its operand leaves and no more, whichever came first. And a face within another's
/// (a boss standing on the plane its plate does) parts that one the same.
#[test]
fn a_face_flush_over_a_part_is_parted_there() {
    let (a,b) = (block("a",[0.,0.,0.],[4.,6.,5.]),block("b",[0.,0.,-2.],[4.,6.,3.]));
    for of in [[&a,&b],[&b,&a]] {
        let c = written(&of,Op::Union);
        close(volume(&c),4.*6.*7.,"volume");
        held(&c,&[("a.e",30.),("a.n",20.),("a.near",24.),("a.s",20.),("a.w",30.),
                  ("b.e",30.),("b.far",24.),("b.n",20.),("b.s",20.),("b.w",30.)],"joined");
        // each side in three: one's, both's and the other's
        assert_eq!(c.faces().len(),4*3+2);
    }
    let (plate,boss) = (block("plate",[-5.,-5.,0.],[5.,5.,2.]),rod("boss",2.,[0.,6.]));
    for of in [[&plate,&boss],[&boss,&plate]] {
        let c = written(&of,Op::Union);
        close(volume(&c),200.+16.*PI,"volume");
        held(&c,&[("boss.far",4.*PI),("boss.near",4.*PI),("boss.wall",16.*PI),("plate.e",20.),("plate.far",100.),
                  ("plate.n",20.),("plate.near",100.-4.*PI),("plate.s",20.),("plate.w",20.)],"a boss");
    }
}

/// **Three members flush together**, in each of their six orders.
#[test]
fn three_members_flush_are_three_names() {
    let of = [block("a",[0.,0.,0.],[4.,6.,5.]),block("b",[0.,0.,-2.],[4.,6.,3.]),block("c",[0.,-1.,-3.],[4.,8.,4.])];
    for o in orders(3) {
        let c = written(&o.iter().map(|&k| &of[k]).collect::<Vec<_>>(),Op::Common);
        close(volume(&c),72.,"volume");
        for f in 0..c.faces().len() {
            let n = names(&c,f);
            if n.contains("a.e") { assert_eq!(n,["a.e","b.e","c.e"].map(String::from).into(),"{o:?}"); }
        }
        held(&c,&[("a.e",18.),("a.far",24.),("a.n",12.),("a.s",12.),("a.w",18.),("b.e",18.),("b.n",12.),
                  ("b.near",24.),("b.s",12.),("b.w",18.),("c.e",18.),("c.w",18.)],&format!("{o:?}"));
    }
}

/// **A curved face as a flat one**: two rods on one axis, of one radius.
#[test]
fn rods_on_one_axis_share_their_wall() {
    let (a,b) = (rod("a",2.,[0.,5.]),rod("b",2.,[-2.,3.]));
    for of in [[&a,&b],[&b,&a]] {
        let c = written(&of,Op::Common);
        close(volume(&c),12.*PI,"volume");
        held(&c,&[("a.far",4.*PI),("a.wall",12.*PI),("b.near",4.*PI),("b.wall",12.*PI)],"in common");
        let c = written(&of,Op::Union);
        close(volume(&c),28.*PI,"volume");
        held(&c,&[("a.near",4.*PI),("a.wall",20.*PI),("b.far",4.*PI),("b.wall",20.*PI)],"joined");
    }
}

/// **Faces flush and turned to one another**: two boxes back to back leave no face where they meet, and a
/// box cut by one it only touches keeps its face, which both bound. Two cuts whose walls are one plane
/// leave one wall, of both.
#[test]
fn faces_turned_to_one_another_are_none_or_both_s() {
    let (a,b) = (block("a",[0.,0.,0.],[4.,6.,5.]),block("b",[4.,0.,0.],[7.,6.,5.]));
    for of in [[&a,&b],[&b,&a]] {
        let c = written(&of,Op::Union);
        close(volume(&c),7.*30.,"volume");
        let by = areas(&c);
        assert!(!by.contains_key("a.e") && !by.contains_key("b.w"),"{by:?}");
    }
    let c = written(&[&a,&b],Op::Cut);
    close(volume(&c),120.,"volume");
    held(&c,&[("a.e",30.),("a.far",24.),("a.n",20.),("a.near",24.),("a.s",20.),("a.w",30.),("b.w",30.)],"touched");
    // two slots up from below, over one another along `x` and not along `z`
    let (p,q) = (block("p",[1.,-1.,-1.],[3.,7.,2.]),block("q",[1.,-1.,-1.],[2.,7.,4.]));
    for of in [[&a,&p,&q],[&a,&q,&p]] {
        let c = written(&of,Op::Cut);
        close(volume(&c),120.-6.*(4.+2.),"volume");
        let by = areas(&c);
        close(by["p.w"],12.,"p.w");
        close(by["q.w"],24.,"q.w");
    }
}

/// **What no statement writes gives no name**: a round's fill laid on a face leaves it as it was
/// (`combined`), each face under its own name alone: four sides in the plate's two stretches and the
/// other's one, the rims between them edges of `b`'s and of `a`'s own, and the two ends.
#[test]
fn what_a_round_makes_names_no_face_it_is_laid_on() {
    let (a,b) = (block("a",[0.,0.,0.],[4.,6.,5.]),block("b",[0.,0.,-2.],[4.,6.,3.]));
    let c = combined(&a,&b,Op::Union,0.).unwrap();
    assert!(c.faces().iter().all(|f| f.name.others().is_empty()));
    assert_eq!(c.faces().len(),4*3+2);
}

/// A face keeps every name through a renaming, a move and a file.
#[test]
fn every_name_is_carried() {
    let (a,b) = (block("a",[0.,0.,0.],[4.,6.,5.]),block("b",[0.,0.,-2.],[4.,6.,3.]));
    let c = written(&[&a,&b],Op::Common);
    let read = cad_kernel::swept::dump::read(&cad_kernel::swept::dump::write(&c).unwrap()).unwrap();
    for f in 0..6 { assert_eq!(names(&read,f),names(&c,f)); }
    let mut moved = c.moved(&cad_kernel::geom::Rigid {t:[1.,2.,3.],..cad_kernel::geom::Rigid::identity()});
    moved.rename_faces(|_,n| n.place_under(format!("in.{}",n.solid)));
    for f in 0..6 { assert_eq!(names(&moved,f),names(&c,f).iter().map(|n| format!("in.{n}")).collect()); }
    // names made one are held once
    moved.rename_faces(|_,n| *n = FaceOrigin::face("one"));
    assert!(moved.faces().iter().all(|f| f.name == "one" && f.name.others().is_empty()));
}
