unit mm
use std
R := 50mm
a := point
b := point
fix((0mm, 0mm, 0mm)) a
fix((0mm, 0mm, 50mm)) b
ray := curve(a, b)
ray minimizes integral(1 + p.z / R over p)
