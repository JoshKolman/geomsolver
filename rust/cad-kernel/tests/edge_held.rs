//! **A fillet held by the edge its face ends at** (#1931): the foot of a wall lower than the ball
//! touches it.  The ball rolls on the floor and against the wall's top edge, its centre `R` from both —
//! for a straight edge along the floor a cylinder about a line, for a rim about an axis a torus, and a
//! canal where the edge comes up or goes across a barrel — and nothing of the fill stands past that edge.
use cad_kernel::boolean::{combined,Op};
use cad_kernel::build::{block,disc,prism,revolve,Profile,ProfileEdge};
use cad_kernel::fillet::roll;
use cad_kernel::geom::{tolerance,Frame,Surface,V};
use cad_kernel::props::{area,volume};
use cad_kernel::topo::Brep;
use std::f64::consts::TAU;
use crate::common::rounds::{composite,gauss_legendre};

/// The ball.
const R: f64 = 1.;

fn named(mut b: Brep) -> Brep {
    b.rename_faces(|i,n| *n = format!("face {i}").into());
    b
}

/// The prism on the polygon `at` of the plane `y = y0`, its `(x, z)`, over `long` of `y`.
fn bar(at: &[[f64;2]],y0: f64,long: f64) -> Brep {
    let n = at.len();
    let p = |i: usize| [at[i%n][0],y0,at[i%n][1]];
    let edges = (0..n).map(|i| ProfileEdge::Line {a:p(i),b:p(i+1)}).collect();
    prism(&Profile {origin:p(0),normal:[0.,1.,0.],loops:vec![edges],names:vec![]},0.,long).unwrap()
}

/// How far out the centre stands of a ball on the floor, held by an edge `h` up.
fn out(h: f64) -> f64 { (R*R-(R-h).powi(2)).sqrt() }

/// What lies under a ball on the floor whose centre is `d` out, from the wall to its touch: the
/// section of a fill held by an edge `h < R` up, `d = out(h)`.
fn under(d: f64) -> f64 { R*d-0.5*(d*(R*R-d*d).sqrt()+R*R*(d/R).asin()) }

/// The area of `b`'s faces on the plane through `o` looking against `n`, above `z`: a back bared in
/// the air past the wall.
fn bare_back(b: &Brep,o: V,n: V) -> f64 {
    let dot = |a: V,b: V| (0..3).map(|k| a[k]*b[k]).sum::<f64>();
    b.faces().iter().filter(|f| f.surface.kind() == "plane" && f.surface.implicit(o).abs() < 1e-6
        && dot(f.outward_gradient(o),n) < 0. && dot(f.outward_gradient(o),n).abs() > 1.-1e-9).map(|f| area(b,f)).sum()
}

/// `body` filled at `at`, checked, with no back bared on the wall's plane: the filled body, the piece. The
/// edge that holds the ball is one edge of the filled body wherever it does, cut nowhere along: no more
/// edges than the two had.
fn filled(body: &Brep,at: V,wall: Option<(V,V)>) -> (Brep,cad_kernel::fillet::Rolled) {
    let tol = tolerance(body.size());
    let round = roll(body,at,R,tol).unwrap();
    assert!(round.concave);
    let after = combined(body,&round.piece,Op::Union,0.).unwrap();
    after.check(10.*tol).unwrap();
    assert!(after.edges().len() <= body.edges().len()+round.piece.edges().len(),"{} edges",after.edges().len());
    if let Some((o,n)) = wall { assert_eq!(bare_back(&after,o,n),0.); }
    (after,round)
}

/// **A straight wall lower than the ball's touch**, `h` high over the floor from end to end: the fill
/// is the prism under the cylinder about the line `R` up and `out(h)` off the wall, its volume the
/// section's times the length, from a sliver of a wall to one a hair under the touch.
#[test]
fn a_ball_rolls_along_the_top_edge_of_a_wall_lower_than_it_touches() {
    for h in [0.05,0.3,0.5,0.9,0.999] {
        let floor = block([-4.,0.,-2.],[6.,8.,0.]).unwrap();
        let body = named(combined(&floor,&block([-4.,0.,-1.],[0.,8.,h]).unwrap(),Op::Union,0.).unwrap());
        let (after,round) = filled(&body,[0.,4.,0.],Some(([0.,0.,0.],[1.,0.,0.])));
        let want = 8.*under(out(h));
        let got = volume(&after)-volume(&body);
        assert!((got-want).abs() < 1e-11*volume(&body),"{h}: {got}, {want}");
        let round_face = round.piece.faces().iter().find_map(|f| match &f.surface { Surface::Cylinder(f,r) => Some((f.o,*r)),_ => None });
        let (o,r) = round_face.expect("the ball's cylinder");
        assert!((r-R).abs() < 1e-12 && (o[0]-out(h)).abs() < 1e-12 && (o[2]-R).abs() < 1e-12,"{h}: {o:?} {r}");
    }
}

/// **A rim lower than the ball's touch, all the way round**: a boss `h` high on a plate, filled to its
/// rim by a torus, and a pocket's floor round a ring's inner rim; each its section turned (Pappus, the
/// section's first moment integrated).
#[test]
fn a_ball_rolls_round_the_rim_of_a_boss_lower_than_it_touches() {
    let rule = gauss_legendre(24);
    for h in [0.2,0.5,0.95] {
        let plate = block([-9.,-9.,-2.],[9.,9.,0.]).unwrap();
        let boss = prism(&disc([0.,0.,-1.],[0.,0.,1.],3.),0.,1.+h).unwrap();
        let body = named(combined(&plate,&boss,Op::Union,0.).unwrap());
        let d = out(h);
        // (`x = d sin²`-free: the arc leaves the floor tangent, no root at either end of `x`)
        let turned = |sign: f64,rho: f64| TAU*composite(&rule,0.,d,8,&|x: f64| (rho+sign*x)*(R-(R*R-(x-d).powi(2)).sqrt()));
        let (after,round) = filled(&body,[3.,0.,0.],None);
        let (got,want) = (volume(&after)-volume(&body),turned(1.,3.));
        assert!((got-want).abs() < 1e-10*volume(&body),"{h}: {got}, {want}");
        assert!(round.piece.faces().iter().any(|f| matches!(f.surface,Surface::Torus(_,big,r) if (big-3.-d).abs() < 1e-12 && (r-R).abs() < 1e-12)),"{h}");
        let ring = combined(&prism(&disc([0.,0.,-1.],[0.,0.,1.],7.),0.,1.+h).unwrap(),
            &prism(&disc([0.,0.,-2.],[0.,0.,1.],5.),0.,4.).unwrap(),Op::Cut,0.).unwrap();
        let body = named(combined(&plate,&ring,Op::Union,0.).unwrap());
        let (after,_) = filled(&body,[5.,0.,0.],None);
        let (got,want) = (volume(&after)-volume(&body),turned(-1.,5.));
        assert!((got-want).abs() < 1e-10*volume(&body),"inside {h}: {got}, {want}");
    }
}

/// What lies under the balls rolled along a wall whose top is `top(y)` up, over `y` in `[0, long]`:
/// each ball on the floor, its centre `depth(y)` out, run on past the ends, and under their envelope —
/// at each `(x, y)` the least height of any ball there.
fn under_envelope(depth: &dyn Fn(f64) -> f64,far: f64,y: [f64;2],breaks: &[f64]) -> f64 {
    let rule = gauss_legendre(12);
    // the lowest point of any ball over (x, y): a scan, then golden sections about it
    let low = |x: f64,y: f64| -> f64 {
        let f = |t: f64| { let h = R*R-(x-depth(t)).powi(2)-(y-t).powi(2); if h > 0. { R-h.sqrt() } else { R } };
        const N: usize = 80;
        let at = |i: usize| y-R+2.*R*i as f64/N as f64;
        let i = (0..=N).min_by(|&a,&b| f(at(a)).total_cmp(&f(at(b)))).unwrap();
        let (mut lo,mut hi) = (at(i.saturating_sub(1)),at((i+1).min(N)));
        let g = (5f64.sqrt()-1.)/2.;
        for _ in 0..70 { let (a,b) = (hi-g*(hi-lo),lo+g*(hi-lo)); if f(a) < f(b) { hi = b } else { lo = a } }
        f(0.5*(lo+hi)).min(f(at(i)))
    };
    // where the floor is left: the centre's farthest out there, `low` nought past it
    // (read in the root of `x`: on the wall itself the ball leaves it upright)
    let row = |y: f64| composite(&rule,0.,far.min(depth(y)).sqrt(),6,&|s| 2.*s*low(s*s,y));
    let mut ys = vec![y[0]];
    ys.extend(breaks);
    ys.push(y[1]);
    ys.windows(2).map(|w| composite(&rule,w[0],w[1],8,&row)).sum()
}

/// **A wall whose top comes up past the touch**: held by the sloping edge where that is lower than the
/// ball touches the wall and by the wall beyond, to an end where it is low and one where it is high;
/// one whose top is low from end to end; and one low in its middle alone.  The edge leans, so the ball
/// touches it at the foot of its centre there: its centre `d` out stands `√(R² − e²)` off the wall's
/// plane, `e` the centre's distance from the edge in it.
#[test]
fn a_ball_rolls_from_the_wall_onto_its_edge_where_the_wall_comes_down() {
    let long = 10.;
    let build = |tops: &[[f64;2]]| {
        let floor = block([-4.,0.,-2.],[6.,long,0.]).unwrap();
        let mut at = vec![[0.,-1.],[long,-1.]];
        at.extend(tops.iter().rev());
        let p = |[y,z]: [f64;2]| [-4.,y,z];
        let n = at.len();
        let edges = (0..n).map(|i| ProfileEdge::Line {a:p(at[i]),b:p(at[(i+1)%n])}).collect();
        let wall = prism(&Profile {origin:p(at[0]),normal:[1.,0.,0.],loops:vec![edges],names:vec![]},0.,4.).unwrap();
        named(combined(&floor,&wall,Op::Union,0.).unwrap())
    };
    // (the centre against the line `z = h0 + m y`, or against the wall where its foot there is below it)
    let against = |h0: f64,m: f64| move |y: f64| {
        let e = (h0+m*y-R)/(1.+m*m).sqrt();
        if e >= 0. { R } else { (R*R-e*e).max(0.).sqrt() }
    };
    for (h0,h1) in [(0.5,3.),(0.3,0.8)] {
        let m = (h1-h0)/long;
        let body = build(&[[0.,h0],[long,h1]]);
        let (after,_) = filled(&body,[0.,5.,0.],Some(([0.,0.,0.],[1.,0.,0.])));
        let meets = (R-h0)/m;
        let breaks: Vec<f64> = [meets].into_iter().filter(|&y| y < long).collect();
        let want = under_envelope(&against(h0,m),R,[0.,long],&breaks);
        let got = volume(&after)-volume(&body);
        assert!((got-want).abs() < 1e-5,"{h0} to {h1}: {got}, {want}");
    }
    // low in its middle alone: a wall 3 high scooped out by a cylinder of 6 down to 0.4, the ball held
    // by the scoop's edge where its centre, at the height 1, stands over the scoop by `e`
    let wall = build(&[[0.,3.],[long,3.]]);
    let scoop = prism(&disc([0.,5.,6.4],[1.,0.,0.],6.),-5.,1.).unwrap();
    let body = named(combined(&wall,&scoop,Op::Cut,0.).unwrap());
    let scooped = |y: f64| {
        let e = 6.-(y-5.).hypot(6.4-R);
        if e <= 0. { R } else { (R*R-e*e).max(0.).sqrt() }
    };
    let (after,_) = filled(&body,[0.,5.,0.],Some(([0.,0.,0.],[1.,0.,0.])));
    let w = (36.-5.4f64.powi(2)).sqrt();
    let want = under_envelope(&scooped,R,[0.,long],&[5.-w,5.,5.+w]);
    let got = volume(&after)-volume(&body);
    assert!((got-want).abs() < 1e-5,"scooped: {got}, {want}");
}

/// **An end across a barrel** (#1931): a bar 8 wide whose end stands over a barrel of 40, its top edge
/// 0.5 over the barrel's middle and 0.7 over it at the corners. A ball of 2 touches the barrel and that
/// edge all along: its centre `(d, y, 40.5 + e)`, `y² + (40.5 + e)² = 42²` and `d² + e² = 4`.
#[test]
fn a_ball_rolls_along_an_edge_across_a_barrel() {
    let r = 2.;
    let barrel = prism(&disc([0.,0.,0.],[1.,0.,0.],40.),0.,40.).unwrap();
    let wall = block([2.,-4.,20.],[20.,4.,40.5]).unwrap();
    let body = named(combined(&barrel,&wall,Op::Union,0.).unwrap());
    let tol = tolerance(body.size());
    let round = roll(&body,[20.,0.,40.],r,tol).unwrap();
    let [a,z] = round.spine.domain();
    for i in 0..=400 {
        let p = round.spine.point(a+(z-a)*i as f64/400.);
        let (to_edge,to_barrel) = ((p[0]-20.).hypot(p[2]-40.5),p[1].hypot(p[2])-40.);
        assert!((to_edge-r).abs() < 1e-7 && (to_barrel-r).abs() < 1e-7,"{p:?}: {to_edge} {to_barrel}");
    }
    let after = combined(&body,&round.piece,Op::Union,0.).unwrap();
    after.check(10.*tol).unwrap();
    assert_eq!(bare_back(&after,[20.,0.,40.5],[1.,0.,0.]),0.);
    // the fill between the planes `y = ±4`: over each point of the barrel's developed strip, out
    // along `x`, what lies under the balls — read down its rows of `x` at each `(y, z)`
    let rule = gauss_legendre(16);
    let centre = |y: f64| { let h = (42f64.powi(2)-y*y).sqrt(); let e = h-40.5; ((r*r-e*e).sqrt(),h) };
    // how far out the fill reaches at (y, z): to the nearest ball's near side
    let near = |y: f64,z: f64| -> f64 {
        let f = |t: f64| { let (d,h) = centre(t); let s = r*r-(y-t).powi(2)-(z-h).powi(2); if s > 0. { d-s.sqrt() } else { d-s } };
        const N: usize = 80;
        let at = |i: usize| y-r+2.*r*i as f64/N as f64;
        let i = (0..=N).min_by(|&a,&b| f(at(a)).total_cmp(&f(at(b)))).unwrap();
        let (mut lo,mut hi) = (at(i.saturating_sub(1)),at((i+1).min(N)));
        let g = (5f64.sqrt()-1.)/2.;
        for _ in 0..70 { let (a,b) = (hi-g*(hi-lo),lo+g*(hi-lo)); if f(a) < f(b) { hi = b } else { lo = a } }
        f(0.5*(lo+hi)).min(f(at(i)))
    };
    // (`z = foot + s²`: the fill leaves the barrel tangent, a square root in `z`)
    let row = |y: f64| { let foot = (1600.-y*y).sqrt();
        composite(&rule,0.,(40.5-foot).sqrt(),6,&|s: f64| 2.*s*near(y,foot+s*s).clamp(0.,2.*r)) };
    let want = composite(&rule,-4.,4.,8,&row);
    let got = volume(&after)-volume(&body);
    assert!((got-want).abs() < 1e-5,"{got}, {want}");
}

/// **Round a corner the edge comes down about** (#1931, the issue's rib): a bar 8 wide standing on a
/// cone coming down from 30 to 20 over 40, its top's edges rounded by 2, its end 2.5 over the cone in the
/// middle and 0.86 at its corners, filled by a ball of 2. In the middle the ball touches the end; nearer
/// the corners it is held by the quarter circles the top's rounds leave, and it swings off the end round
/// them, its centre past the corner while it still touches the edge, until its touch on the cone is back
/// at the end's plane. Each ball's centre is found here from its distance to the end's outline,
/// and the fill is what no such ball reaches, integrated down rows square to the end.
#[test]
fn a_ball_swings_round_the_corner_its_edge_comes_down_about() {
    let (r,end) = (2.,90.);
    let at = [[60.,0.],[100.,0.],[100.,20.],[60.,30.]];
    let p = |[x,z]: [f64;2]| [x,0.,z];
    let edges = (0..4).map(|i| ProfileEdge::Line {a:p(at[i]),b:p(at[(i+1)%4])}).collect();
    let cone = revolve(&Profile {origin:p(at[0]),normal:[0.,-1.,0.],loops:vec![edges],names:vec![]},[0.;3],[1.,0.,0.],TAU).unwrap();
    let mut wall = named(block([70.,-4.,10.],[end,4.,25.]).unwrap());
    for y in [-4.,4.] {
        let cut = roll(&wall,[80.,y,25.],r,tolerance(wall.size())).unwrap();
        wall = named(combined(&wall,&cut.piece,Op::Cut,0.).unwrap());
    }
    let body = named(combined(&cone,&wall,Op::Union,0.).unwrap());
    let tol = tolerance(body.size());
    let round = roll(&body,[end,0.,22.5],r,tol).unwrap();
    // the cone at `x`, its slope's unit normal, and how far from the axis a ball on it stands at `x`
    let on = |x: f64| 20.+(100.-x)/4.;
    let steep = 17f64.sqrt()/4.;
    let off = |c: V| c[1].hypot(c[2])-on(c[0])-r*steep;
    // the balls: at each angle about the cone's axis, out from the end as far as one on the cone stands
    // the radius from the end's outline, or from its plane
    let outline = |y: f64,z: f64| {
        let (a,b) = (y.abs()-2.,z-23.);
        if a > 0. && b > 0. { (a.hypot(b)-2.).max(0.) } else { (a-2.).max(b-2.).max(0.) }
    };
    let mut balls: Vec<V> = Vec::new();
    for i in -12000..=12000 {
        let a = 0.3*i as f64/12000.;
        let at = |x: f64| { let h = on(x)+r*steep; [x,h*a.sin(),h*a.cos()] };
        let short = |x: f64| { let c = at(x); (x-end).hypot(outline(c[1],c[2])) < r };
        if !short(end) { continue }
        let (mut lo,mut hi) = (end,end+r);
        for _ in 0..60 { let m = 0.5*(lo+hi); if short(m) { lo = m } else { hi = m } }
        // (to where its touch on the cone comes back to the end)
        if hi-r*0.25/steep >= end { balls.push(at(hi)) }
    }
    // the spine runs through them
    let [a,z] = round.spine.domain();
    for i in 0..=300 {
        let p = round.spine.point(a+(z-a)*i as f64/300.);
        let near = balls.iter().map(|c| (0..3).map(|k| (c[k]-p[k]).powi(2)).sum::<f64>().sqrt()).fold(f64::MAX,f64::min);
        assert!(near < 0.01 && off(p).abs() < 1e-7,"{p:?}: {near} {}",off(p));
    }
    let after = combined(&body,&round.piece,Op::Union,0.).unwrap();
    after.check(10.*tol).unwrap();
    assert!(after.edges().len() <= body.edges().len()+round.piece.edges().len(),"{} edges",after.edges().len());
    // the ways from each ball to its touches, on the end's outline and on the cone
    let touches = |c: V| {
        let (a,b) = (c[1].abs()-2.,c[2]-23.);
        let (y,z) = if a > 0. && b > 0. && a.hypot(b) > 2. { (2.+2.*a/a.hypot(b),23.+2.*b/a.hypot(b)) } else { (c[1].abs().min(4.),c[2].min(25.)) };
        let h = c[1].hypot(c[2]);
        [[end-c[0],y*c[1].signum()-c[1],z-c[2]],[0.25,c[1]/h,c[2]/h].map(|n| -r*n/steep)]
    };
    let dot = |a: V,b: V| (0..3).map(|k| a[k]*b[k]).sum::<f64>();
    // along the row at `(y, z)` from the end or the cone out to the first ball, where that is met
    // between its two touches
    let row = |y: f64,z: f64| {
        let first = balls.iter().filter_map(|c| {
            let s = r*r-(y-c[1]).powi(2)-(z-c[2]).powi(2);
            (s > 0.).then(|| (c[0]-s.sqrt(),c))
        }).min_by(|a,b| a.0.total_cmp(&b.0));
        let from = end.max(100.-4.*(y.hypot(z)-20.));
        first.filter(|&(x,c)| {
            let (w,[e,t]) = ([x-c[0],y-c[1],z-c[2]],touches(*c));
            let (ee,tt,et,we,wt) = (dot(e,e),dot(t,t),dot(e,t),dot(w,e),dot(w,t));
            we*tt-wt*et >= -1e-6 && wt*ee-we*et >= -1e-6
        }).map_or(0.,|(x,_)| (x-from).max(0.))
    };
    let rule = gauss_legendre(6);
    let column = |y: f64| {
        let [low,foot] = [22.1f64,22.5].map(|h| (h*h-y*y).sqrt());
        composite(&rule,low,foot,4,&|z| row(y,z))+composite(&rule,0.,1.6,6,&|s: f64| 2.*s*row(y,foot+s*s))
    };
    let want = composite(&rule,-4.,4.,8,&column);
    let (got,added) = (volume(&round.piece),volume(&after)-volume(&body));
    assert!((got-want).abs() < 1e-4 && (added-want).abs() < 1e-3,"{got}, {added}, {want}");
    // nothing stands past the end but the ball's own sliver beside each corner, where it swings round and
    // touches the edge short of it: 0.05 wide
    let bared = bare_back(&after,[end,0.,24.],[1.,0.,0.]);
    assert!(bared < 0.05,"{bared}");
}

/// A convex edge's round is as it was: a ball inside the material whose wall ends all along under its
/// touch is refused by that wall.
#[test]
fn a_convex_edge_under_a_wall_too_low_all_along_is_refused_still() {
    let body = named(bar(&[[-4.,0.],[0.,0.],[0.,0.5],[3.,0.5],[3.,4.],[-4.,4.]],0.,8.));
    let Err(why) = roll(&body,[0.,4.,0.],R,tolerance(body.size())) else { panic!("rolled") };
    assert!(why.to_string().contains("can hold"),"{why}");
}

/// **A hole's mouth in a wall holds the ball by the rim under it alone**: its middle over the ball's
/// touch, the ball rests on the rim below, the wall whole between that and the floor; its middle under the
/// touch, the rim over the mouth is the nearer, and a fill held by it would hang across the mouth: refused.
#[test]
fn a_ball_rests_on_the_rim_under_a_holes_mouth_and_not_over_it() {
    let wall = combined(&block([0.,-5.,-2.],[20.,5.,0.]).unwrap(),&block([0.,0.,-1.],[20.,5.,5.]).unwrap(),Op::Union,0.).unwrap();
    let holed = |z: f64| {
        let rim = ProfileEdge::Arc {frame:Frame::new([10.,-1.,z],[0.,1.,0.],[1.,0.,0.]),r:0.5,span:None};
        let bore = prism(&Profile {origin:[10.,-1.,z],normal:[0.,1.,0.],loops:vec![vec![rim]],names:vec![]},0.,7.).unwrap();
        named(combined(&wall,&bore,Op::Cut,0.).unwrap())
    };
    let body = holed(1.2);
    let (after,_) = filled(&body,[10.,0.,0.],Some(([10.,0.,1.],[0.,-1.,0.])));
    // (the centre over `x` is off the mouth's edge by the way from its foot there, `0.2` under the middle)
    let depth = |x: f64| { let over = (0.5-(x-10.).hypot(0.2)).max(0.); (R*R-over*over).sqrt() };
    let want = under_envelope(&depth,R,[0.,20.],&[10.-0.21f64.sqrt(),10.,10.+0.21f64.sqrt()]);
    let got = volume(&after)-volume(&body);
    assert!((got-want).abs() < 1e-4,"{got}, {want}");
    let why = roll(&holed(0.8),[10.,0.,0.],R,tolerance(body.size())).err().expect("a fill across a hole's mouth").msg;
    assert!(why.contains("larger than `face"),"{why}");
}

/// **The fill under a hole's mouth is meshed facing out**, whatever the bar: the ball swings fast about the
/// rim's lowest point as its touch nears the mouth's middle, and the facets there are thin in space where they
/// are not in the canal's parameters.
#[test]
fn a_fill_held_by_a_holes_rim_is_meshed_facing_out() {
    let rib = combined(&block([0.,-20.,-5.],[60.,20.,0.]).unwrap(),&block([10.,-4.,0.],[50.,4.,5.]).unwrap(),Op::Union,0.).unwrap();
    let bore = prism(&disc([20.,-10.,1.],[0.,1.,0.],0.5),0.,20.).unwrap();
    let body = named(combined(&rib,&bore,Op::Cut,0.).unwrap());
    for (r,y) in [(0.8,4.),(0.95,-4.),(0.95,4.)] {
        let round = roll(&body,[30.,y,0.],r,tolerance(body.size())).unwrap();
        let after = combined(&body,&round.piece,Op::Union,0.).unwrap();
        for bar in [1e-2,9.996e-3,9.99e-3,9e-3,8e-3,5e-3] {
            let m = cad_kernel::mesh::mesh(&after,bar,0.2).unwrap();
            assert_eq!(m.turned,0,"a ball of {r} at y = {y}, meshed to {bar}");
            assert!(m.sag <= bar,"{} past {bar}",m.sag);
        }
    }
}

/// A foot cut in three by two slots, each run ending on a slot's round end and the slot's straight side
/// past it: the ball is cut off by both, as it was, and by the round end alone would roll on for ever, no
/// section of it within the slot.  What is built is sound.
#[test]
fn a_run_ending_on_a_slots_round_end_is_cut_off_by_its_sides() {
    let join = |a: Brep,b: Brep,op: Op| combined(&a,&b,op,0.).unwrap();
    let mut body = join(block([0.,-20.,0.],[6.,20.,60.]).unwrap(),block([5.,-20.,0.],[28.,20.,6.]).unwrap(),Op::Union);
    for y in [-12.,12.] {
        body = join(body,block([7.5,y-1.7,-1.],[22.,y+1.7,7.]).unwrap(),Op::Cut);
        for x in [7.5,22.] { body = join(body,prism(&disc([x,y,0.],[0.,0.,1.],1.7),-1.,7.).unwrap(),Op::Cut); }
    }
    let body = named(body);
    for r in [1.8,2.,3.] {
        for y in [0.,18.] {
            let round = roll(&body,[6.,y,6.],r,tolerance(body.size()));
            if let Ok(x) = round { combined(&body,&x.piece,Op::Union,0.).unwrap().check(1e-5).unwrap(); }
        }
    }
}

/// **An eye across a bar, flush with its sides**: its four roots rounded one after another, each run's end
/// faces of one plane, the bar's side and the eye's ends over and under it, as the union leaves them.  The
/// eye's lower rim lies in that plane, its circle coming round to the run over the bar, and holds no ball.
/// Each fill is the bar's width times its section: what the ball of 3 about `(15, 8)` leaves between the eye, 14
/// round, and the bar's top at 5, a quadrilateral less a sector of each.
#[test]
fn a_run_ends_on_every_piece_of_a_flush_side() {
    let (eye,half,top,r) = (14_f64,8.,5.,3.);
    let x = (eye*eye-top*top).sqrt();
    let mut body = combined(&block([-40.,-half,-top],[40.,half,top]).unwrap(),
        &prism(&disc([0.,-half,0.],[0.,1.,0.],eye),0.,2.*half).unwrap(),Op::Union,0.).unwrap();
    let plain = volume(&body);
    for at in [[x,0.,top],[-x,0.,top],[x,0.,-top],[-x,0.,-top]] {
        body = named(body);
        let tol = tolerance(body.size());
        let round = roll(&body,at,r,tol).unwrap();
        assert!(round.concave);
        body = combined(&body,&round.piece,Op::Union,0.).unwrap();
        body.check(10.*tol).unwrap();
    }
    // the ball's centre, and the section's corners: the root, the touch on the bar, the two centres
    let c = [((eye+r).powi(2)-(top+r).powi(2)).sqrt(),top+r];
    let corners = [[x,top],[c[0],top],c,[0.,0.]];
    let quad = 0.5*(0..4).map(|i| { let (p,q) = (corners[i],corners[(i+1)%4]); p[0]*q[1]-q[0]*p[1] }).sum::<f64>();
    let section = quad-0.5*r*r*(c[1]/(eye+r)).acos()-0.5*eye*eye*(c[1].atan2(c[0])-top.atan2(x));
    let want = 4.*section*2.*half;
    assert!((volume(&body)-plain-want).abs() < 1e-9*plain,"{} against {want}",volume(&body)-plain);
}
