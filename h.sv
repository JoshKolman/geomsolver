unit mm
use std
R := 50mm
in std.front {
  a := point
  b := point
 fix((-20000mm, 0mm)) a
 fix((40000mm, 1mm)) b
  ray := curve(a, b)
}
ray minimizes integral(2 / (1 + (p.x^2 + p.y^2) / R^2) over p)
