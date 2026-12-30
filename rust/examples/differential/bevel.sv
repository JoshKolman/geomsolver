// A straight bevel gear, cut the way it is made: its blank less the tooth spaces a crown gear's
// straight-sided tooth leaves as the two roll together.  Every flank, root and tip lies on a line
// through the pitch cones' common apex, so the teeth taper, in depth and in thickness, toward it.
// The crown's tooth is flat-sided; the member's curved flank (an octoid) is what the roll leaves,
// and no profile is written down.  Two members cut by the one crown are conjugate.
//
// A gear is drawn about its own apex, `std.origin`, its axis `std.z` running from the apex out
// through its back, given only numbers: closed, so a differential's two spiders are one solid
// placed twice, and its side gears likewise.  At roll 0 a tooth space stands toward `std.x`.
unit mm
use std
use std.sets
use std.solids
use std.solids (cut)
use std.motion (turns)
use std.place (coords)

// A pair's proportions: `m` the module at the heel, `alpha` the pressure angle, `face` the face
// width; the working depth's half `ha` and the root's `hf`, in modules, and `backlash`, the normal
// play between the two members' teeth at the heel, less toward the toe as the teeth taper.
interface BevelSet { m: Length, alpha: Angle, face: Length, ha: Scalar, hf: Scalar,
  backlash: Length }

// The teeth and the cone they stand on.  `N` teeth meshing with `mate`; `x` the profile shift, in
// modules: the smaller member's teeth made taller and thicker (`x` positive) and the larger's as
// much shorter and thinner, so a spider of ten teeth is cut without undercut.
component Straight(blank: solid, N: Int, mate: Int, x: Scalar, g: BevelSet) {
  gamma := atan(N / mate)
  A := g.m * sqrt(N^2 + mate^2) / 2
  // the crown's tooth at the heel: half its width on the pitch plane, its tip past the member's
  // root, its base past the member's tip
  half := g.m * (pi / 4 - x * tan(g.alpha)) + g.backlash / (4 * cos(g.alpha))
  tip := (g.hf - x) * g.m
  base := (g.ha + x + 0.5) * g.m

  // the pitch line, in the section through the axis, and the crown's axis square to it
  in std.front {
    P := point hint((A * N / mate, A))
    pitch_line := line(std.origin, P)
    length(A) pitch_line
    axial := point
    std.origin distance(10mm, along: v) axial
    std.origin distance(0mm, along: u) axial
    construction ax := line(std.origin, axial)
    pitch_line angle(gamma) ax
    C := point hint((A, -A))
    construction crown_ax := line(std.origin, C)
    length(10mm) crown_ax
    crown_ax angle(90deg) pitch_line
  }

  // the tooth: straight from a section well past the heel to one well short of the toe, each the
  // heel's scaled as it stands from the apex.  Its two ends stand clear of the shell about the apex
  // the whole blank lies in, bore and hub too, so only what passes through the apex cuts it: the
  // kernel reads the sweep there exactly, and fast
  heel := Section(pitch_line, crown_ax, at: 1.4 * A, half: half, tip: tip, base: base,
    lean: g.alpha, A: A)
  toe := Section(pitch_line, crown_ax, at: 0.4 * A, half: half, tip: tip, base: base,
    lean: g.alpha, A: A)
  // (a join reads a face by its own name, not through an instance's, so each is named here)
  heel_f := face(heel.a, heel.b, heel.c, heel.d, -> close)
  toe_f := face(toe.a, toe.b, toe.c, toe.d, -> close)
  construction tooth := solid({ p | some q in heel_f, r in toe_f: p in std.sets.Segment(q, r) })

  turn := frame
  turn turns(1) ax
  crown := frame
  crown turns(-sin(gamma)) crown_ax
  construction space := solid({ p | some t: p in tooth at(under: crown, seen_from: turn) t })
  body := solid(blank)
  repeat N as i {
    construction indexed := space at(under: turn) i * 360deg / N
    indexed cut body
  }
}

// The crown tooth's section square to the pitch line, `at` along it from the apex: a trapezoid
// whose sides lean `lean`, `half` its half width on the pitch plane at the heel.
component Section(g: line, crown: line, at: Length, half: Length, tip: Length, base: Length,
                  lean: Angle, A: Length) {
  k := at / A
  n := plane(u: hint(dir: crown), v: hint(dir: std.y))
  n.u parallel(sense: same) crown
  n.v parallel(sense: same) std.y
  n.origin coincident g
  g.p1 distance(at, along: g) n.origin
  in n {
    a := point
    b := point
    c := point
    d := point
    a coords(du: -k * tip, dv: -k * (half - tip * tan(lean))) n
    b coords(du: k * base, dv: -k * (half + base * tan(lean))) n
    c coords(du: k * base, dv: k * (half + base * tan(lean))) n
    d coords(du: -k * tip, dv: k * (half - tip * tan(lean))) n
  }
}

// The outline of a blank in the section through its axis, from its toe's corner on the tip cone
// round the heel: `tt` and `th` the tip's ends, on one line with the apex; `hb` down the back cone
// `drop` from the pitch line, and `tb` as far down the toe as `rise`.
component Flank(P: point, A: Length, face: Length, tall: Length, drop: Length, rise: Length) {
  axes := std.Turned(std.origin, P)
  th := point hint(at: axes.axes, (A, -tall))
  th distance(A, along: u) axes.axes
  th distance(-tall, along: v) axes.axes
  hb := point hint(at: axes.axes, (A, drop))
  hb distance(A, along: u) axes.axes
  hb distance(drop, along: v) axes.axes
  tt := point hint(at: axes.axes, (A - face, -tall))
  tt distance(A - face, along: u) axes.axes
  tt distance(-tall * (A - face) / A, along: v) axes.axes
  tb := point hint(at: axes.axes, (A - face, rise))
  tb distance(A - face, along: u) axes.axes
  tb distance(rise, along: v) axes.axes
}

// A spider: its blank bored for the cross pin, its back a sphere about the apex, which seats in
// the case and centres it there.
component Spider(N: Int, mate: Int, x: Scalar, g: BevelSet, back: Length, bore: Length) {
  A := g.m * sqrt(N^2 + mate^2) / 2
  in std.front {
    P := point hint((A * N / mate, A))
    pitch := line(std.origin, P)
    length(A) pitch
    up := point
    std.origin distance(10mm, along: v) up
    std.origin distance(0mm, along: u) up
    construction ax := line(std.origin, up)
    pitch angle(atan(N / mate)) ax
    s := Flank(P, A: A, face: g.face, tall: (g.ha + x) * g.m, drop: sqrt(back^2 - A^2),
      rise: (g.hf - x + 0.4) * g.m)
    // the toe's front, square to the bore, and the spherical back
    f := point hint((bore / 2, A * 0.6))
    e := point hint((bore / 2, back))
    f distance(0mm, along: v) s.tb
    std.origin distance(bore / 2, along: u) f
    std.origin distance(bore / 2, along: u) e
    std.origin distance(>= 0mm, along: v) e
    tip := line(s.tt, s.th)
    heel := line(s.th, s.hb)
    seat := arc(center: std.origin, start: s.hb, end: e)
    bored := line(e, f)
    front := line(f, s.tb)
    toe := line(s.tb, s.tt)
  }
  construction blank := solid(std.solids.Revolution(face(tip, heel, seat, bored, front, toe),
    about: ax))
  gear := Straight(blank, N: N, mate: mate, x: x, g: g)
}

// A side gear: from its front, `front` from the apex, to a flat thrust face at `back`, and a hub
// `hub` across running on to `end`, bored `bore`; its spline is broached after.
component Side(N: Int, mate: Int, x: Scalar, g: BevelSet, front: Length, back: Length,
               hub: Length, end: Length, bore: Length) {
  A := g.m * sqrt(N^2 + mate^2) / 2
  in std.front {
    P := point hint((A * N / mate, A))
    pitch := line(std.origin, P)
    length(A) pitch
    up := point
    std.origin distance(10mm, along: v) up
    std.origin distance(0mm, along: u) up
    construction ax := line(std.origin, up)
    pitch angle(atan(N / mate)) ax
    s := Flank(P, A: A, face: g.face, tall: (g.ha + x) * g.m, drop: (g.hf - x + 0.8) * g.m,
      rise: (g.hf - x) * g.m)
    // from the heel straight back to the thrust face, in to the hub, along it, and home up the bore
    r1 := point
    r2 := point
    r3 := point
    r4 := point
    r5 := point
    std.origin distance(back, along: v) r1
    s.hb distance(0mm, along: u) r1
    std.origin distance(back, along: v) r2
    std.origin distance(hub / 2, along: u) r2
    std.origin distance(end, along: v) r3
    std.origin distance(hub / 2, along: u) r3
    std.origin distance(end, along: v) r4
    std.origin distance(bore / 2, along: u) r4
    std.origin distance(front, along: v) r5
    std.origin distance(bore / 2, along: u) r5
    outline := face(s.tt, s.th, s.hb, r1, r2, r3, r4, r5, s.tb, -> close)
  }
  construction blank := solid(std.solids.Revolution(outline, about: ax))
  gear := Straight(blank, N: N, mate: mate, x: x, g: g)
}

preview {
  set := {m: 5mm, alpha: 25deg, face: 15mm, ha: 0.8, hf: 1, backlash: 0.15mm}
  spider := Spider(N: 10, mate: 16, x: 0.25, g: set, back: 48mm, bore: 19.1mm)
}
