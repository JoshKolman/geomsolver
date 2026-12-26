unit mm
use std
use std.solids
use std.sheet

steel := {t: 2mm, k: 0.44}
in std.top {
  p1 := fix((-30, -20)) point
  p2 := fix((30, -20)) point
  p3 := fix((30, 20)) point
  p4 := fix((-30, 20)) point
  front := line(p1, p2)
  right := line(p2, p3)
  back := line(p3, p4)
  left := line(p4, p1)
  a := fix((0, -20)) point
  b := fix((0, 20)) point
  mid := fix((0, 0)) point
  fold := line(a, b)
}
blank := solid(std.solids.Prism(face(front, right, back, left), from: -steel.t, to: 0mm))
one := std.sheet.Bend(blank, fold, front, back, angle: 90deg, r: 3mm, of: steel)
g := std.sheet.Gusset(one.body, one, at: mid, depth: 8mm, width: 8mm, punch: 1mm, die: 1mm, of: steel)
