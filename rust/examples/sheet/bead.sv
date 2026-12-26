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
in std.top {
  ra := fix((-15, -8)) point
  rb := fix((15, 8)) point
  rib := line(ra, rb)
}
up := std.sheet.Bead(blank, rib, depth: 2mm, punch: 2mm, die: 2mm, of: steel)
dn := std.sheet.Bead(blank, rib, depth: 2mm, punch: 2mm, die: 2mm, of: steel, down: 1)
flat := std.sheet.Bead(blank, rib, depth: 2mm, punch: 2mm, die: 2mm, of: steel, bent: 0)
