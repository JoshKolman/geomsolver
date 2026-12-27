unit mm
use std
R := 50mm
in std.front {
  a := point
  b := point
 fix((0mm, 0mm)) a
 fix((0mm, 40mm)) b
  ray := curve(a, b)
}
ray minimizes integral(1 + kappa^2 * R^2 over (p, t, kappa))
