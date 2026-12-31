use gcs_core::{
    fmath::Det,
    model::SolidDef,
    plane::Basis,
    program,
    renderer::{end_to_end, Renderer, Stroke, View},
    solid::{ApproximationPolicy, PageFrame},
    solve,
};

fn document() -> program::Elaborated {
    let source = include_str!("fixtures/solid_issue51/view_layout_0.sv");
    let (p, errors) = crate::common::parse(source);
    assert!(errors.is_empty());
    let mut e = program::elaborate(&p);
    assert!(e.ok());
    assert!(solve::solve(&mut e.sketch, Default::default()).success);
    crate::common::pictures::view(&mut e, "result", "front");
    e
}
fn frame(basis: Basis) -> PageFrame {
    PageFrame::new(basis)
}
fn close(actual: [f64; 4], expected: [f64; 4]) {
    for (a, b) in actual.into_iter().zip(expected) {
        assert!((a - b).abs() < 1e-8, "{actual:?} != {expected:?}");
    }
}

#[test]
fn one_prepared_solid_supplies_multiple_views() {
    let e = document();
    let i = e.map.ent_named("result").unwrap().i();
    let solid = e.sketch.evaluated_solid(i, ApproximationPolicy::Report).unwrap();
    drop(e); // the renderer only needs the evaluated snapshot
    let renderer = Renderer::prepare(&solid);
    let side = Basis { u: [0.0, 1.0, 0.0], v: [0.0, 0.0, 1.0], o: [0.0; 3] };
    for (frame, expected) in [
        (frame(Basis::page()), [0.0, 0.0, 10.0, 10.0]),
        (frame(side), [0.0, 0.0, 1.0, 10.0]),
    ] {
        close(renderer.bounds(frame).unwrap(), expected);
        let drawing = renderer.project(View { frame, section: None });
        close(drawing.bounds.unwrap(), expected);
        assert_eq!(drawing.strokes.len(), 4);
        assert!(drawing.strokes.iter().all(|s| !s.hidden && !s.silhouette));
        assert!(drawing.strokes.iter().all(|s| s.path.starts_with("result.")));
    }
}

#[test]
fn sections_keep_source_paths_and_report_empty_drawings_without_bounds() {
    let e = document();
    let i = e.map.ent_named("result").unwrap().i();
    let solid = e.sketch.evaluated_solid(i, ApproximationPolicy::Report).unwrap();
    let renderer = Renderer::prepare(&solid);
    let frame = frame(Basis::page());
    let section = |y| Some(Basis { o: [0.0, y, 0.0], ..Basis::page() });
    let middle = renderer.project(View { frame, section: section(0.5) });
    close(middle.bounds.unwrap(), [0.0, 0.0, 10.0, 10.0]);
    assert_eq!(middle.strokes.len(), 4);
    assert!(middle.strokes.iter().all(|s| !s.hidden && !s.path.is_empty()));
    let outside = renderer.project(View { frame, section: section(2.0) });
    assert!(outside.strokes.is_empty());
    assert!(outside.bounds.is_none());
    // Conservative bounds still cover the uncut solid; they never run section visibility.
    close(renderer.bounds(frame).unwrap(), [0.0, 0.0, 10.0, 10.0]);
}

#[test]
fn editing_a_document_cannot_change_a_prepared_renderers_snapshot() {
    let mut e = document();
    let i = e.map.ent_named("result").unwrap().i();
    let solid = e.sketch.evaluated_solid(i, ApproximationPolicy::Report).unwrap();
    let renderer = Renderer::prepare(&solid);
    let view = View {
        frame: frame(Basis { u: [0.0, 1.0, 0.0], v: [0.0, 0.0, 1.0], o: [0.0; 3] }),
        section: None,
    };
    let before = renderer.project(view);
    let SolidDef::Prism { from, .. } = &mut e.sketch.solids[i].def else { panic!("prism") };
    from.value = -3.0;
    let changed = e.sketch.evaluated_solid(i, ApproximationPolicy::Report).unwrap();
    let after = Renderer::prepare(&changed).project(view);
    close(before.bounds.unwrap(), [0.0, 0.0, 1.0, 10.0]);
    close(after.bounds.unwrap(), [0.0, 0.0, 3.0, 10.0]);
    assert_eq!(renderer.project(view), before);
}

// Independent exhaustive visibility reference: a spatial index may reject impossible hits,
// but every material interval and section limit must retain the original answer.
fn exhaustive_visibility(solid: &gcs_core::solid::EvaluatedSolid, m: [f64; 3], eye: [f64; 3], limit: Option<f64>) -> bool {
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let cross = |a: [f64; 3], b: [f64; 3]| [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]];
    let eps = solid.epsilon();
    let bounds = solid.bounds();
    if bounds.is_empty() { return false; }
    let far = (0..3).map(|k| eye[k] * (if eye[k] >= 0.0 { bounds.hi[k] } else { bounds.lo[k] } - m[k])).sum::<f64>();
    let end = limit.unwrap_or(far + eps).min(far + eps);
    if end <= eps { return false; }
    let at = |t| std::array::from_fn(|k| m[k] + t * eye[k]);
    let mut cuts = vec![eps, end];
    for face in solid.boundary() {
        let den = dot(face.n, eye);
        if den.abs() <= 1e-12 { continue; }
        let t = dot(face.n, std::array::from_fn(|k| face.pts[0][k] - m[k])) / den;
        if t <= eps || t >= end { continue; }
        let x: [f64; 3] = at(t);
        if face.pts.iter().enumerate().all(|(i, a)| {
            let b = face.pts[(i + 1) % face.pts.len()];
            let edge = std::array::from_fn(|k| b[k] - a[k]);
            dot(face.n, cross(edge, std::array::from_fn(|k| x[k] - a[k]))) >= -eps * dot(edge, edge).sqrt()
        }) { cuts.push(t); }
    }
    cuts.sort_by(f64::total_cmp);
    cuts.windows(2).any(|w| w[1] - w[0] > eps * 1e-3
        && solid.contains(gcs_core::solid::LocalPoint(at((w[0] + w[1]) * 0.5))))
}

#[test]
fn spatial_visibility_matches_exhaustive_rays_near_faces_and_section_limits() {
    use gcs_core::solid::LocalPoint;
    let mut throttle = gcs_core::examples::vtwin_throttle();
    assert!(solve::solve(&mut throttle, Default::default()).success);
    for sk in [throttle, document().sketch] {
        let ids: std::collections::BTreeSet<_> = sk.derived.iter().map(|d| d.solid as usize).collect();
        for i in ids {
            let solid = sk.evaluated_solid(i, ApproximationPolicy::View { unit: 0.4 }).unwrap();
            let renderer = Renderer::prepare(&solid);
            let eps = solid.epsilon();
            let mut origins = Vec::new();
            for face in solid.boundary().iter().step_by((solid.boundary().len() / 24).max(1)) {
                for p in [face.centroid(), face.pts[0]] {
                    for offset in [-eps, 0.0, eps] {
                        origins.push(std::array::from_fn(|k| p[k] + offset * face.n[k]));
                    }
                }
            }
            let b = solid.bounds();
            for i in 0..32 {
                origins.push(std::array::from_fn(|k| b.lo[k] + (b.hi[k] - b.lo[k])
                    * (1.2 * (i as f64 * [0.618, 0.414, 0.732][k]).fract() - 0.1)));
            }
            for p in origins {
                for eye in [[1.0,0.0,0.0], [-1.0,0.0,0.0], [0.0,1.0,0.0], [0.0,-1.0,0.0],
                            [0.0,0.0,1.0], [0.0,0.0,-1.0], [0.6,0.8,0.0], [1.0,1e-12,0.0]] {
                    for limit in [None, Some(2.0 * eps), Some(1.0)] {
                        assert_eq!(renderer.occludes(LocalPoint(p), eye, limit),
                            exhaustive_visibility(&solid, p, eye, limit), "{p:?}, {eye:?}, {limit:?}");
                    }
                }
            }
        }
    }
}

#[test]
fn spatial_queries_skip_most_unrelated_geometry_in_the_throttle() {
    let mut sk = gcs_core::examples::vtwin_throttle();
    assert!(solve::solve(&mut sk, Default::default()).success);
    // Presentation is supplied by the caller, independently of the example model.
    let body = sk.solids.iter().position(|s| s.name.ends_with(".body")).unwrap();
    sk.derived.push(gcs_core::model::DerivedE { solid: body as u32, plane: None,
        at: None, dims: false, name: "front".into(), class: Default::default() });
    let (drawing, stats) = gcs_core::renderer::layout_with_stats(&sk, 0.15);
    assert!(!drawing.is_empty());
    assert!(stats.visibility_rays > 0);
    assert!(stats.boundary_candidates < stats.boundary_exhaustive / 2, "{stats:?}");
    assert!(stats.crossing_candidates < stats.crossing_exhaustive / 2, "{stats:?}");
}

/// **The edges a view draws** (`EvaluatedSolid::drawn_edges`, the one rule a drawing's views and
/// `solventc --png` both draw by): a can seen side on keeps every corner — its two rims — and of
/// its round side only the two silhouettes, traced where the surface turns from the eye; none of
/// the mesh's seams.
#[test]
fn a_view_draws_every_corner_and_only_the_silhouettes_of_a_round_face() {
    let e = crate::common::linked::solved("\
unit mm
use std
use std.solids
in std.top {
  hub := point
  fix((0mm, 0mm)) hub
  rim := radius(8mm) circle(center: hub)
  can := solid(std.solids.Prism(face(rim), from: 0mm, to: 20mm))
}
");
    let i = e.map.ent_named("can").unwrap().i();
    let solid = e.sketch.evaluated_solid(i, ApproximationPolicy::Mesh).unwrap();
    // looking along +y, from the front
    let drawn = solid.drawn_edges(solid.vector_to_local([0.0, -1.0, 0.0]), &[]);
    let corners = solid.edges().iter().filter(|e| !e.smooth).count();
    assert!(corners > 0);
    assert_eq!(drawn.iter().filter(|e| !e.smooth).count(), corners, "every corner is drawn");
    let x = |p: [f64; 3]| solid.to_world(gcs_core::solid::LocalPoint(p)).0[0];
    let sides: Vec<f64> = drawn.iter().filter(|e| e.smooth).flat_map(|e| [x(e.a), x(e.b)]).collect();
    assert!(!sides.is_empty() && sides.iter().all(|x| (x.abs() - 8.0).abs() < 1e-6),
            "only the silhouettes at x = ±8: {sides:?}");
    assert!(sides.iter().any(|&x| x > 0.0) && sides.iter().any(|&x| x < 0.0), "one on each side");
}

/// The rule `renderer::end_to_end` holds, said the plain way: each stroke tried against every line
/// already out in turn, and carried on by the first of its kind that runs on into it.
fn first_that_matches(strokes: Vec<Stroke>, tol: f64) -> Vec<Stroke> {
    let near = |p: (f64, f64), q: (f64, f64)| (p.0 - q.0).dhypot(p.1 - q.1) <= tol;
    let along = |s: &Stroke| {
        let (a, b) = (s.pts[0], s.pts[s.pts.len() - 1]);
        let d = (b.0 - a.0, b.1 - a.1);
        let n = d.0.dhypot(d.1).max(1e-300);
        (d, n)
    };
    let mut out: Vec<Stroke> = Vec::new();
    for mut s in strokes {
        let (sa, sb) = (s.pts[0], s.pts[s.pts.len() - 1]);
        let found = out.iter_mut().find(|t| {
            let ((d1, n1), (d2, n2)) = (along(t), along(&s));
            (t.hidden, t.silhouette, t.part, &t.path) == (s.hidden, s.silhouette, s.part, &s.path)
                && (near(t.pts[t.pts.len() - 1], sa) || near(t.pts[0], sb))
                && ((d1.0 * d2.1 - d1.1 * d2.0) / (n1 * n2)).abs() < 1e-6
        });
        let Some(t) = found else { out.push(s); continue };
        if near(t.pts[t.pts.len() - 1], sa) {
            t.pts.pop();
            t.pts.extend(s.pts);
        } else {
            s.pts.pop();
            t.pts.splice(0..0, s.pts);
        }
    }
    out
}

fn stroke(a: (f64, f64), b: (f64, f64)) -> Stroke {
    Stroke { pts: vec![a, b], hidden: false, silhouette: false, path: "body.wall".into(), part: 0 }
}

/// Joined through the index and by the plain rule: the same lines, point for point, in one order.
fn joined(strokes: Vec<Stroke>, tol: f64) -> (Vec<Stroke>, usize) {
    let (lines, tried) = end_to_end(strokes.clone(), tol);
    assert_eq!(lines, first_that_matches(strokes, tol));
    (lines, tried)
}

#[test]
fn strokes_join_the_first_line_that_runs_on_into_them() {
    let tol = 1e-3;
    // pieces of one line out of order: the middle one last carries on the first line out alone
    let at = |x: f64| (x, 0.5 * x);
    let piece = |a: f64, b: f64| stroke(at(a), at(b));
    assert_eq!(joined(vec![piece(0.0, 1.0), piece(2.0, 3.0), piece(1.0, 2.0)], tol).0.len(), 2);
    assert_eq!(joined(vec![piece(2.0, 3.0), piece(1.0, 2.0), piece(0.0, 1.0)], tol).0.len(), 1);
    // three at a point: two lines end where the third begins, and the first out has it
    let three = vec![stroke((-1.0, 0.0), (0.0, 0.0)), stroke((-2.0, 0.0), (0.0, 0.0)),
                     stroke((0.0, 0.0), (1.0, 0.0))];
    let (lines, _) = joined(three, tol);
    assert_eq!(lines.iter().map(|l| l.pts[l.pts.len() - 1].0).collect::<Vec<_>>(), [1.0, 0.0]);
    // each kind apart
    for change in [|s: &mut Stroke| s.hidden = true, |s: &mut Stroke| s.silhouette = true,
                   |s: &mut Stroke| s.part = 1, |s: &mut Stroke| s.path = "body.roof".into()] {
        let mut next = piece(1.0, 2.0);
        change(&mut next);
        assert_eq!(joined(vec![piece(0.0, 1.0), next], tol).0.len(), 2);
    }
    // two ends as near as a tolerance are one point wherever they fall, along x and along y, and
    // two further apart are not
    for i in -4000..4000 {
        let x = i as f64 * 0.0103 * tol;
        for (gap, lines) in [(0.999, 1), (-0.999, 1), (1.001, 2), (-1.001, 2)] {
            let y = x + gap * tol;
            assert_eq!(joined(vec![stroke((-1.0, 0.0), (x, 0.0)), stroke((y, 0.0), (1.0, 0.0))], tol)
                .0.len(), lines, "{x} {gap}");
            assert_eq!(joined(vec![stroke((0.0, x), (0.0, 1.0)), stroke((0.0, -1.0), (0.0, y))], tol)
                .0.len(), lines, "{x} {gap}");
        }
    }
}

/// Short strokes thrown between the points of a small lattice, each end off its point by about a
/// tolerance: many meet at each, many run on, and which line has each is the order's to say.
#[test]
fn strokes_thrown_together_join_as_the_plain_rule_joins_them() {
    let mut rng = gcs_core::rng::Rng::new(1889);
    let mut carried = 0;
    for round in 0..200 {
        let tol = [1e-7, 1e-3, 0.02][round % 3];
        let strokes: Vec<Stroke> = (0..150).map(|_| {
            let a = (rng.int(7) as f64 - 3.0, rng.int(3) as f64 - 1.0);
            let d = rng.choice(&[(1.0, 0.0), (-1.0, 0.0), (2.0, 0.0), (0.0, 1.0), (1.0, 1.0)]);
            // along the stroke, so that it is as straight as before
            let mut off = |p: (f64, f64)| {
                let k = tol * rng.choice(&[0.0, 0.0, 0.5, -0.5, 0.999, -0.999, 1.001]);
                (p.0 + k * d.0, p.1 + k * d.1)
            };
            let (a, b) = (off(a), off((a.0 + d.0, a.1 + d.1)));
            let mut s = stroke(a, b);
            s.hidden = rng.int(4) == 0;
            s.part = rng.int(2);
            s
        }).collect();
        let n = strokes.len();
        carried += n - joined(strokes, tol).0.len();
    }
    assert!(carried > 200 * 30, "{carried}");
}

/// **A drawing's strokes are joined in about as many tries as there are strokes** (#1889): a plate
/// of holes, each an edge of many short pieces, and a page of them of one kind.
#[test]
fn joining_strokes_takes_tries_in_proportion_to_them() {
    let drawn = |holes: usize| {
        let source = format!("unit mm\nuse std\nuse std.solids (cut)\nin std.top {{\n\
            loop := step(u: {}mm, v: 0mm) (r := line) -> step(v: 40mm) (b := line) ->\n\
              step(u: 0mm) (l := line) -> step(v: 0mm) (f := line) -> close\n\
            c := point\n std.top.origin distance(10mm, along: u) c\n\
            std.top.origin distance(20mm, along: v) c\n k := circle(center: c)\n radius(6mm) k\n}}\n\
            plate := solid(std.solids.Prism(face(loop), from: 0mm, to: 10mm))\n\
            construction drill := solid(std.solids.Prism(face(k), from: -1mm, to: 11mm))\n\
            repeat {holes} as i {{\n construction hole := drill at(along: std.x) 20mm * i\n\
            hole cut plate\n}}\n", 20 * holes);
        let (p, errors) = crate::common::parse(&source);
        assert!(errors.is_empty(), "{errors:?}");
        let mut e = program::elaborate(&p);
        assert!(solve::solve(&mut e.sketch, Default::default()).success);
        let i = e.map.ent_named("plate").unwrap().i();
        let solid = e.sketch.evaluated_solid(i, ApproximationPolicy::View { unit: 0.2 }).unwrap();
        let renderer = Renderer::prepare(&solid);
        let r = 0.5f64.sqrt();
        let lines = renderer.project(View {
            frame: frame(Basis { u: [r, r, 0.0], v: [-0.5 * r, 0.5 * r, 0.75f64.sqrt()], o: [0.0; 3] }),
            section: None,
        }).strokes.len();
        (lines, renderer.stats())
    };
    for holes in [4, 16] {
        let (lines, stats) = drawn(holes);
        assert!(lines > 40 * holes, "{lines}");
        assert!(stats.join_candidates > 0 && stats.join_candidates < 2 * lines,
                "{holes} holes: {lines} lines, {stats:?}");
    }

    // a page of rings, one kind, none of whose pieces runs on into the next
    let rings = |n: usize| (0..n).flat_map(|ring| (0..24).map(move |k| {
        let at = |k: usize| {
            let a = k as f64 * std::f64::consts::TAU / 24.0;
            (3.0 * (ring % 50) as f64 + a.dcos(), 3.0 * (ring / 50) as f64 + a.dsin())
        };
        stroke(at(k), at((k + 1) % 24))
    })).collect::<Vec<_>>();
    for n in [100, 1000] {
        let (lines, tried) = end_to_end(rings(n), 1e-6);
        assert_eq!(lines.len(), 24 * n);
        assert!(tried <= 2 * lines.len(), "{n} rings: {tried} tries");
    }
}
