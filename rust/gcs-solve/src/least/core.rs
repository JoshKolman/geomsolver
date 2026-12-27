//! **`L` lowered over what its bounds depend on alone** (#1783).
//!
//! What stands on the figure `L` is read of moves with it and cannot move `L`: a machine built on a
//! pair of gears says nothing of the pair.  Each row of the drawing is given an unknown of its own (a
//! matching), and what a bound reading `L` depends on is what is reached from the unknowns it reads
//! by the rows they belong to.  Every row left over has its own unknown outside that core, so it can
//! be met wherever the core stands, and takes no freedom from it.
//!
//! So the core is lowered as a drawing of its own, the rest is solved once from where it was with the
//! core held, and the whole is read again.  A bound broken there joins what the core answers to, and
//! it is lowered again.  **What the structure says is not trusted where the numbers do not**: a
//! rest that is not met, an orientation turned or a bound that reads otherwise in the whole, and `L`
//! is lowered over everything (`lower_all`).

use super::*;

/// How many times bounds the rest breaks are taken into the core.
const WIDENED: usize = 8;

/// The columns a bound or a row of `c` reads.
fn columns(sk: &Sketch, sys: &System, c: &Constraint) -> Vec<usize> {
    c.params(sk).into_iter().chain(c.free.map(|f| f.param))
        .flat_map(|p| sys.columns_of(p as usize)).map(|x| x.0).collect()
}

/// Each column's own row, the unknowns no row has left among `prefer`
/// where they can be; `None` where a row has none.
fn matching(adj: &[Vec<usize>], n: usize, prefer: &[usize]) -> Option<Vec<Option<usize>>> {
    let mut of_col: Vec<Option<usize>> = vec![None; n];
    let mut own = vec![false; adj.len()];
    let mut late = vec![false; n];
    prefer.iter().for_each(|&c| late[c] = true);
    // the columns not preferred first: one a row has once is a row's from there on
    for all in [false, true] {
        for r in 0..adj.len() {
            if own[r] {
                continue;
            }
            // breadth first along the rows that would have to give theirs up
            let mut from: Vec<Option<usize>> = vec![None; n];
            let mut next = std::collections::VecDeque::from([r]);
            let mut end = None;
            'seek: while let Some(at) = next.pop_front() {
                for &c in &adj[at] {
                    if from[c].is_some() || (late[c] && !all) {
                        continue;
                    }
                    from[c] = Some(at);
                    match of_col[c] {
                        None => {
                            end = Some(c);
                            break 'seek;
                        }
                        Some(q) => next.push_back(q),
                    }
                }
            }
            let Some(mut c) = end else {
                if all { return None } else { continue }
            };
            own[r] = true;
            loop {
                let q = from[c].expect("a column reached");
                let had = (0..n).find(|&k| k != c && of_col[k] == Some(q));
                of_col[c] = Some(q);
                match had {
                    Some(k) if q != r => { of_col[k] = None; c = k; }
                    _ => break,
                }
            }
        }
    }
    Some(of_col)
}

/// The columns what reads `seeds` depends on, by the rows they are the own of.
fn closed(adj: &[Vec<usize>], of_col: &[Option<usize>], seeds: &[usize]) -> Vec<bool> {
    let mut on = vec![false; of_col.len()];
    let mut left = seeds.to_vec();
    while let Some(c) = left.pop() {
        if !std::mem::replace(&mut on[c], true) {
            left.extend(of_col[c].iter().flat_map(|&r| &adj[r]));
        }
    }
    on
}

/// How many columns are fastened to `seeds`, whichever way what stands on them runs.
fn fastened(adj: &[Vec<usize>], n: usize, seeds: &[usize]) -> usize {
    let mut on = vec![false; n];
    for &c in seeds {
        if !on[c] {
            part_of(adj, n, c).1.into_iter().for_each(|k| on[k] = true);
        }
    }
    on.iter().filter(|x| **x).count()
}

/// The unknown `p`'s column `at` and those of the bounds that read it.
fn seeded(sk: &Sketch, of: &[Vec<usize>], p: u32, at: usize) -> Vec<usize> {
    let mut seeds = vec![at];
    for (c, of) in sk.constraints.iter().zip(of) {
        if c.bound.is_some() && !c.claim && c.free.is_some_and(|f| f.param == p) {
            seeds.extend(of);
        }
    }
    seeds
}

/// How many unknowns the widest core of the drawing's leasts has, and how many the widest of what
/// they are fastened to: as many where a row has no unknown of its own.
pub(super) fn widest(sk: &Sketch) -> (usize, usize) {
    let sys = System::new(sk);
    let (adj, _) = sys.structure();
    let of: Vec<Vec<usize>> = sk.constraints.iter().map(|c| columns(sk, &sys, c)).collect();
    let mut most = (0, 0);
    for (p, _) in stated(sk).into_iter().filter_map(|id| named(sk, id)) {
        let Ok(at) = usize::try_from(sys.col_of[p as usize]) else { continue };
        let seeds = seeded(sk, &of, p, at);
        let whole = fastened(&adj, sys.n_free, &seeds);
        let core = matching(&adj, sys.n_free, &seeds).map_or(whole, |m| {
            closed(&adj, &m, &seeds).iter().filter(|x| **x).count()
        });
        most = (most.0.max(core), most.1.max(whole));
    }
    most
}

/// `L` lowered over its core, the rest of the drawing solved once after; `None`, the drawing as it
/// was, where the core is no smaller than what `L` is fastened to, or does not answer for the whole.
pub(super) fn lower(sk: &mut Sketch, cid: u32, late: &[usize]) -> Option<Settled> {
    sk.leasts.retain(|s| s.cid != cid);
    let (p, _) = named(sk, cid)?;
    if sk.params[p as usize].fixed
        || sk.constraints.iter().any(|c| !c.claim && (c.ranged.is_some() || c.over.is_some())) {
        return None;
    }
    let sys = System::new(sk);
    let at = usize::try_from(sys.col_of[p as usize]).ok()?;
    let (adj, _) = sys.structure();
    let of: Vec<Vec<usize>> = sk.constraints.iter().map(|c| columns(sk, &sys, c)).collect();
    let mut seeds = seeded(sk, &of, p, at);
    let turned = orientations_hold(sk);
    for _ in 0..WIDENED {
        let on = closed(&adj, &matching(&adj, sys.n_free, &seeds)?, &seeds);
        let size = on.iter().filter(|x| **x).count();
        // no smaller than all that is fastened to what it reads: that is what `lower_all` reads
        if size >= fastened(&adj, sys.n_free, &seeds) {
            return None;
        }
        let mut core = alone(sk, &sys, &on, &of, cid);
        let kept: Vec<usize> = late.iter()
            .filter_map(|&c| core.constraints.iter().position(|k| k.id == sk.constraints[c].id))
            .collect();
        let read = System::new(&core);
        let inside = adj.iter().filter(|r| r.iter().all(|&c| on[c])).count();
        if read.n_free != size || read.structure().0.len() != inside {
            return None;
        }
        let s = lower_all(&mut core, cid, kept);
        if !s.verdict.met() {
            return None;
        }
        let mut there = sk.clone();
        put(&mut there, &core);
        if !rest(&mut there, &sys, &on) {
            return None;
        }
        let tol = bound_tol(sk);
        let stands = upright(sk, &mut there) && (!turned || orientations_hold(&there));
        let same = |&id: &u32| {
            let of = |sk: &Sketch| sk.constraint(id).and_then(|c| c.reading(sk));
            of(&core).zip(of(&there)).is_some_and(|(a, b)| (a - b).abs() <= tol)
        };
        if !stands || !s.held_by.iter().all(same) {
            return None;
        }
        match broken(&there, &passed(&[], late)) {
            None => {
                put(sk, &there);
                return Some(Settled { at: sk.get_x(), ..s });
            }
            Some(h) if of[h.c].iter().any(|&c| !on[c]) => seeds.extend(&of[h.c]),
            Some(_) => return None,
        }
    }
    None
}

/// The rows of the drawing solved from where it stands, its columns `on` held: a step's solve
/// (`BACK`), and where the core went too far for one, a document's.  Whether they are met.
fn rest(sk: &mut Sketch, sys: &System, on: &[bool]) -> bool {
    let mut rows = sk.clone();
    rows.constraints.retain(|c| c.bound.is_none() && c.kind != CKind::Least);
    for (c, _) in on.iter().enumerate().filter(|x| *x.1) {
        rows.params[sys.free[c] as usize].fixed = true;
    }
    let from = rows.get_x();
    if !back(&mut System::new(&rows), &mut rows) {
        rows.set_x(&from);
        crate::expr::sync_free(&mut rows);
        let opts = SolveOpts { tol: BACK.tol, acceptance_tol: BACK.acceptance_tol,
                               ..SolveOpts::default() };
        if !System::new(&rows).solve(&mut rows, opts).success {
            return false;
        }
    }
    put(sk, &rows);
    true
}

/// The drawing of the columns `on` alone: the statements that read no other, the rest held where it
/// stands.
fn alone(sk: &Sketch, sys: &System, on: &[bool], of: &[Vec<usize>], cid: u32) -> Sketch {
    let mut out = sk.clone();
    let mut inside = of.iter().map(|of| of.iter().all(|&c| on[c]));
    out.constraints.retain(|c| inside.next().unwrap_or(false) || c.id == cid);
    out.orientations.retain(|key, _| {
        crate::decompose::branch_key_points(key).is_none_or(|ps| ps.iter().all(|&q| {
            let q = &sk.points[q];
            [Some(q.x), Some(q.y), q.z].into_iter().flatten()
                .flat_map(|p| sys.columns_of(p as usize)).all(|(c, _)| on[c])
        }))
    });
    for (c, _) in on.iter().enumerate().filter(|x| !*x.1) {
        out.params[sys.free[c] as usize].fixed = true;
    }
    out
}
