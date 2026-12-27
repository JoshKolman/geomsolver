//! **A traced curve over a stretch of its parameter, enclosed** (§9.7, #1669): a box that holds the
//! block's pose at every place of the stretch, and one that holds how fast it moves, rounding
//! included — what lets a claim over a curve's points be proved and not sampled (`solve::proved`).
//!
//! **The test** is Krawczyk's (`diagnose::certified`), with the parameter an interval.  About the
//! middle `m` of the stretch the pose is `q₀ + q₁(u − m) + e`: `q₀` where the march has it, `q₁`
//! how fast it moves there, both floats and neither trusted, and `e` in a box `R`.  With `Y` near
//! the inverse of the block's Jacobian, `K = −Y r(q₀ + q₁(u − m), u) + (I − Y J) R` holds every
//! solution's `e`, and where it lies inside `R` there is one at each `u` and only one.  What is
//! left over from the straight line is second order in the stretch, so halving it takes three
//! quarters off the box.
//!
//! A trace in its plane (`locus`) and one in space (`traced`) are read so alike: rows of static
//! kernels over one table, `[parameter, geometry, values] ++ pose ++ tapes`.
//!
//! **Which branch** is the march's: the box is about its pose at the middle, and one stretch is
//! joined to the last (`Block::follows`) only where the pose at the place they meet, enclosed by
//! itself, lies where each has one alone.

use super::{between, reads, rows, Ranged};
use crate::interval::{Interval, Iv};
use crate::kernels::Kernel;
use crate::tape;

/// Boxes tried over one stretch, each twice the last or more, before it is given up.
const TRIES: usize = 6;

/// A traced block's equations: `rows` over the table `[outer] ++ pose ++ tapes`, each with the
/// columns it reads and its constants, the traced point's first number `traced` of the pose's.
pub(crate) struct Equations<'a> {
    pub outer: Vec<f64>,
    pub n_q: usize,
    pub traced: usize,
    pub tapes: Vec<&'a [f64]>,
    pub rows: Vec<(Kernel, Vec<usize>, &'a [f64])>,
}

/// Where the pose stands at a place, on the branch the curve is drawn on; the pose at a place beside
/// it is given where one is known, to start from.
pub(crate) type Marched<'a> = Box<dyn FnMut(f64, Option<&[f64]>) -> Option<Vec<f64>> + 'a>;

/// A block read over stretches of its parameter, the first number of its table.
pub(crate) struct Block<'a> {
    e: Equations<'a>,
    marched: Marched<'a>,
}

/// One stretch, enclosed: about `mid`, the pose `q + slope·(u − mid) + off`.
#[derive(Clone, Debug)]
pub(crate) struct Cell {
    from: f64,
    to: f64,
    mid: f64,
    q: Vec<f64>,
    slope: Vec<f64>,
    /// where `off` is proved to lie, and the box it was sought in: the pose is alone in that one
    off: Vec<Iv>,
    alone: Vec<f64>,
    /// how fast the pose moves, less `slope`
    rate: Vec<Iv>,
    traced: usize,
}

impl Cell {
    /// The pose's number `i` where the parameter is in `u`.
    fn at(&self, i: usize, u: Iv) -> Iv {
        Iv::point(self.q[i]) + Iv::point(self.slope[i]) * (u - Iv::point(self.mid)) + self.off[i]
    }

    /// The traced point over the stretch, with its derivative by the parameter.
    pub(crate) fn point<const N: usize>(&self) -> [Ranged; N] {
        let u = between(self.from, self.to);
        std::array::from_fn(|k| {
            let i = self.traced + k;
            Ranged { v: self.at(i, u), d: Iv::point(self.slope[i]) + self.rate[i] }
        })
    }

    /// The traced point at the stretch's middle.
    pub(crate) fn middle<const N: usize>(&self) -> [Iv; N] {
        std::array::from_fn(|k| self.at(self.traced + k, Iv::point(self.mid)))
    }

    /// Whether the pose `p`, at the place it was enclosed at, is this stretch's own: it lies where
    /// this one has a pose alone.
    fn owns(&self, p: &Cell) -> bool {
        let u = Iv::point(p.mid);
        (0..self.q.len()).all(|i| {
            let about = Iv::point(self.q[i])
                + Iv::point(self.slope[i]) * (u - Iv::point(self.mid));
            let off = p.at(i, u) - about;
            off.lo() > -self.alone[i] && off.hi() < self.alone[i]
        })
    }
}

/// The most size `a` holds.
fn most(a: Iv) -> f64 {
    a.hi().max(-a.lo())
}

impl<'a> Block<'a> {
    /// The block over its equations, or which of them is not read in intervals.
    pub(crate) fn new(e: Equations<'a>, marched: Marched<'a>) -> Result<Block<'a>, String> {
        if let Some((kn, ..)) = e.rows.iter().find(|r| !reads(&r.0)) {
            let name = crate::vocab::public_words(kn.name);
            return Err(format!("`{name}`, which it is traced by, is not read in intervals"));
        }
        if e.rows.iter().map(|r| r.0.n_res).sum::<usize>() != e.n_q {
            return Err("its equations are not as many as its numbers".into());
        }
        Ok(Block { e, marched })
    }

    /// Its rows where its table stands at `x`.
    fn rows(&self, x: &[Ranged]) -> Option<Vec<Ranged>> {
        let mut out = Vec::with_capacity(self.e.n_q);
        for (kn, cols, k) in &self.e.rows {
            let at: Vec<Ranged> = cols.iter().map(|&c| x[c]).collect();
            out.extend(rows(kn, &at, k)?);
        }
        Some(out)
    }

    /// Its whole table over `u`: the outer numbers, the pose `q`, and its tapes' values, each with
    /// its derivative where the parameter runs and the pose with it.
    fn table(&self, u: Ranged, q: Vec<Ranged>) -> Option<Vec<Ranged>> {
        let mut x: Vec<Ranged> = std::iter::once(u)
            .chain(self.e.outer[1..].iter().map(|&v| Ranged::held(Iv::point(v)))).collect();
        let boxes: Vec<Interval> = x.iter().map(|x| x.v.0).collect::<Option<_>>()?;
        x.extend(q);
        for t in &self.e.tapes {
            let [v, d] = tape::eval_interval(t, &boxes, 0).ok()?;
            // of a parameter held it moves by nothing
            x.push(Ranged { v: Iv(Some(v)), d: Iv(Some(d)) * u.d });
        }
        Some(x)
    }

    /// The rows' derivatives by the pose, where the table stands at `x`: `n_q × n_q`.
    fn by_pose(&self, x: &[Ranged]) -> Option<Vec<Iv>> {
        let (q0, n) = (self.e.outer.len(), self.e.n_q);
        let mut j = vec![Iv::point(0.0); n * n];
        let mut row = 0;
        for (kn, cols, consts) in &self.e.rows {
            let mut at: Vec<Ranged> = cols.iter().map(|&c| Ranged::held(x[c].v)).collect();
            for (k, &c) in cols.iter().enumerate() {
                let Some(col) = c.checked_sub(q0).filter(|&c| c < n) else { continue };
                at[k] = Ranged::along(at[k].v);
                for (t, out) in rows(kn, &at, consts)?.into_iter().enumerate() {
                    let e = &mut j[(row + t) * n + col];
                    *e = *e + out.d;
                }
                at[k] = Ranged::held(at[k].v);
            }
            row += kn.n_res;
        }
        Some(j)
    }

    /// The stretch from `from` to `to`, enclosed, after `last` where one is known; `None` where no
    /// box closes on it.
    pub(crate) fn over(&mut self, from: f64, to: f64, last: Option<&Cell>) -> Option<Cell> {
        let n = self.e.n_q;
        let mid = if from == to { from } else { 0.5 * (from + to) };
        let near: Option<Vec<f64>> = last.map(|c| {
            c.q.iter().zip(&c.slope).map(|(q, s)| q + s * (mid - c.mid)).collect()
        });
        let q = (self.marched)(mid, near.as_deref())?;
        let still = |q: &[f64]| q.iter().map(|&v| Ranged::held(Iv::point(v))).collect::<Vec<_>>();
        // the inverse at the middle, and how fast the pose moves there
        let x = self.table(Ranged::along(Iv::point(mid)), still(&q))?;
        let j: Vec<f64> = self.by_pose(&x)?.into_iter().map(middle).collect();
        let y = crate::diagnose::inverse(j, n)?;
        let moved: Vec<f64> = self.rows(&x)?.iter().map(|r| middle(r.d)).collect();
        let slope: Vec<f64> = (0..n)
            .map(|i| -(0..n).map(|l| y[i * n + l] * moved[l]).sum::<f64>()).collect();
        let back = |f: &[Iv]| -> Vec<Iv> {
            (0..n).map(|i| -(0..n).fold(Iv::point(0.0), |s, l| s + f[l].times(y[i * n + l])))
                .collect()
        };
        // what the line leaves over, by the mean value from the middle
        let (u, du) = (between(from, to), between(from - mid, to - mid));
        // the ends less the middle, as they round: outward of both
        let du = Iv::new(du.lo().next_down(), du.hi().next_up());
        let line = |off: &[Iv]| -> Vec<Ranged> {
            (0..n).map(|i| Ranged {
                v: Iv::point(q[i]) + Iv::point(slope[i]) * du + off[i],
                d: Iv::point(slope[i]),
            }).collect()
        };
        let there = self.rows(&self.table(Ranged::held(Iv::point(mid)), still(&q))?)?;
        let along = self.rows(&self.table(Ranged::along(u), line(&vec![Iv::point(0.0); n]))?)?;
        let left: Vec<Iv> = there.iter().zip(&along).map(|(r, a)| r.v + a.d * du).collect();
        let step = back(&left);
        let size = q.iter().fold(1.0f64, |m, v| m.max(v.abs()));
        let mut reach: Vec<f64> =
            step.iter().map(|&s| 2.0 * most(s) + 8.0 * f64::EPSILON * size).collect();
        for _ in 0..TRIES {
            let sought: Vec<Iv> = reach.iter().map(|&r| between(-r, r)).collect();
            let x = self.table(Ranged::along(u), line(&sought))?;
            let j = self.by_pose(&x)?;
            // `I − Y J`
            let e: Vec<Iv> = (0..n * n).map(|at| {
                let (i, c) = (at / n, at % n);
                let one = Iv::point(if i == c { 1.0 } else { 0.0 });
                (0..n).fold(one, |s, l| s - j[l * n + c].times(y[i * n + l]))
            }).collect();
            let off: Vec<Iv> = (0..n)
                .map(|i| (0..n).fold(step[i], |s, c| s + e[i * n + c] * sought[c])).collect();
            if off.iter().any(|a| a.bounds().is_none()) {
                return None;
            }
            if off.iter().zip(&reach).all(|(a, &r)| a.lo() > -r && a.hi() < r) {
                let rate = self.rate(&x, &back, &e, &reach)?;
                return Some(Cell { from, to, mid, q, slope, off, alone: reach, rate,
                                   traced: self.e.traced });
            }
            reach.iter_mut().zip(&off).for_each(|(r, &a)| *r = (2.0 * *r).max(2.0 * most(a)));
        }
        None
    }

    /// Whether `next` goes on from `last`, on one branch: the pose where they meet, enclosed there
    /// alone, is a pose of both, and each has one there.
    pub(crate) fn follows(&mut self, last: &Cell, next: &Cell) -> bool {
        last.to == next.from
            && self.over(next.from, next.from, Some(last))
                .is_some_and(|p| last.owns(&p) && next.owns(&p))
    }

    /// How fast the pose moves over the stretch, less the line's own: `J q' = −r_u`, so with `e'`
    /// what is left of it, `e' = −Y (r_u + J q₁) + (I − Y J) e'`, and in the measure `reach` is the
    /// unit of, `I − Y J` is less than one (the box closed), which bounds it.
    fn rate(&self, x: &[Ranged], back: &dyn Fn(&[Iv]) -> Vec<Iv>, e: &[Iv], reach: &[f64])
        -> Option<Vec<Iv>> {
        let n = reach.len();
        let left: Vec<Iv> = self.rows(x)?.iter().map(|r| r.d).collect();
        let step = back(&left);
        let shrinks = (0..n).map(|i| {
            (0..n).fold(Iv::point(0.0), |s, c| {
                s + Iv::point(most(e[i * n + c])) * Iv::point(reach[c]) / Iv::point(reach[i])
            }).hi()
        }).fold(0.0, f64::max);
        let far = step.iter().zip(reach)
            .map(|(&s, &r)| (Iv::point(most(s)) / Iv::point(r)).hi()).fold(0.0, f64::max);
        if !(shrinks < 1.0) {
            return None;
        }
        let most = (Iv::point(far) / (Iv::point(1.0) - Iv::point(shrinks))).hi();
        most.is_finite().then(|| reach.iter()
            .map(|&r| { let r = (Iv::point(r) * Iv::point(most)).hi(); between(-r, r) })
            .collect())
    }
}

fn middle(a: Iv) -> f64 {
    0.5 * (a.lo() + a.hi())
}
