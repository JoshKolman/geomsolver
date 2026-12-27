//! **A line held at one point, said where a reader can mend it** (#1800): by its two ends, once,
//! however many statements ask which way it runs — and, where only a library's own statements do,
//! at the line the document drew rather than in the library.

use super::entities::Deferred;
use super::resolve::Resolver;
use super::rings::called;
use super::{Code, Diag, Elab, SourceMap};
use crate::constraints::{held_at_one, no_run_text};
use crate::model::{EntKind, EntRef, Sketch};
use crate::modules::written_at;
use crate::syntax::{DirRef, Program, Ref, Span, StmtId};

/// What is said of line `l`, held with both its ends at one place: at `asked`, the statement that
/// reads its direction, or, where that is a module's and `l` the document's, where `l` is drawn.
pub(super) fn said(
    sk: &Sketch,
    map: &SourceMap,
    doc: &Program,
    l: EntRef,
    asked: (Span, Option<StmtId>),
) -> Diag {
    let ends = [sk.lines[l.i()].p1, sk.lines[l.i()].p2].map(|p| EntRef::point(p as usize));
    let known = ends.iter().all(|&p| map.name_of(p).is_some());
    let [a, b] = ends.map(|p| called(map, p));
    let line = match (map.name_of(l), known) {
        (Some(_), _) => called(map, l),
        (None, true) => format!("the line from {a} to {b}"),
        (None, false) => called(map, l),
    };
    let mut message = no_run_text(&line);
    if known {
        message += &format!(": {a} and {b} stand at one point");
    }
    let drawn = map.site_of(l).filter(|s| written_at(doc, s.span).is_none());
    let (span, stmt) = match drawn {
        Some(s) if written_at(doc, asked.0).is_some() => {
            message += ", so nothing can be placed along it";
            (s.span, Some(s.stmt))
        }
        _ => asked,
    };
    Diag::new(Code::E061, span, stmt, message)
}

/// `d`, unless its fault is said at its place already.
pub(super) fn once(diags: &mut Vec<Diag>, d: Diag) {
    if !diags.iter().any(|x| (x.code, x.span, &x.message) == (d.code, d.span, &d.message)) {
        diags.push(d);
    }
}

/// **A direction that points nowhere for want of the line it was stepped along**: a line from a
/// point to one seeded a step `along:` a line held at one point has no length either, and what is
/// wrong is the line stepped along.  Each such refusal in `said` is that line's instead, once.
pub(super) fn behind(cx: &Elab<'_>, deferred: &[Deferred], diags: &mut Vec<Diag>) {
    if diags.is_empty() {
        return;
    }
    let was = std::mem::take(diags);
    for d in was {
        let line = deferred.iter().find_map(|x| match x {
            Deferred::Dir { dir, span, stmt, .. } if (*span, Some(*stmt)) == (d.span, d.stmt) => {
                stepped_along(cx, deferred, dir)
            }
            _ => None,
        });
        match line {
            Some(l) => once(diags, said(&cx.sk, &cx.map, cx.doc, l, (d.span, d.stmt))),
            None => diags.push(d),
        }
    }
}

/// The line held at one point that a line `dir` reads was stepped along.
fn stepped_along(cx: &Elab<'_>, deferred: &[Deferred], dir: &DirRef) -> Option<EntRef> {
    let (sk, res) = (&cx.sk, &cx.res);
    [Some(&dir.what), dir.about.as_ref()].into_iter().flatten().find_map(|r| {
        let l = line(sk, res, r)?;
        let ends = [sk.lines[l.i()].p1, sk.lines[l.i()].p2].map(|p| p as usize);
        deferred.iter().find_map(|x| match x {
            Deferred::At { point, at, .. } if ends.contains(point) => {
                line(sk, res, at.along.as_ref()?).filter(|&g| held_at_one(sk, g))
            }
            _ => None,
        })
    })
}

fn line(sk: &Sketch, res: &Resolver, r: &Ref) -> Option<EntRef> {
    let root = *res.of.get(&r.root.text)?;
    super::resolve::follow(sk, root, &r.path).ok().filter(|e| e.kind == EntKind::Line)
}
