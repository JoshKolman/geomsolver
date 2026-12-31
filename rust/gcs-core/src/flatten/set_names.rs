//! **What a set's body names that nothing is** (#1908): `t := { p | p in nob }`, `nob` nothing.  A
//! set is a predicate, its body applied at each use (`sets`), so a name in one nothing uses was
//! read nowhere and said nowhere.  Each set written is read once every name is known, used or not:
//! a name that is nothing is E101 where it is written, and what a use makes of the statement naming
//! it is quiet, as what reads any other name already said to be nothing is (`SetState::said`).
//!
//! What is read is what the body says to `resolve`: a set of a component's body with its formals
//! bound, once for each instance, and never the names the set binds or declares itself, which are
//! made at a use.  A set in a component no document makes is not read, as nothing of it is.

use super::resolve::{rewrite_decl, rewrite_relation, Aliases};
use super::sets::Site;
use super::{Scope, Walk};
use crate::program::Code;
use crate::syntax::{InstVal, OpArg, Ref, RelationForm, Seg, Span, Stmt, StmtKind, Ty};
use std::cell::RefCell;
use std::collections::{BTreeMap, BTreeSet};

/// The names a set's body declares or binds, wherever in it.
fn own(body: &[Stmt], out: &mut BTreeSet<String>) {
    for st in body {
        out.extend(st.kind.bound_name().map(|n| n.text.clone()));
        match &st.kind {
            StmtKind::Block(b) => {
                out.extend(b.binder.iter().map(|n| n.text.clone()));
                out.extend(b.over.iter().flat_map(|o| o.walks()).map(|(n, _)| n.text.clone()));
                out.extend(b.items.iter().map(|i| i.var.text.clone()));
                own(&b.body, out);
            }
            StmtKind::Set(s) => {
                out.insert(s.lit.bound.text.clone());
                own(&s.lit.body, out);
            }
            StmtKind::Relation(r) => {
                let binders = r.form.written().into_iter().flat_map(|w| w.binders());
                out.extend(binders.map(|(n, _)| n.text.clone()));
                let args = r.form.written().into_iter().flat_map(|w| &w.args);
                out.extend(args.filter_map(|a| match a {
                    OpArg::Over { key, .. } | OpArg::Within { key, .. }
                    | OpArg::Slot { key, .. } => Some(key.text.clone()),
                    _ => None,
                }));
            }
            _ => {}
        }
    }
}

impl Walk<'_> {
    /// Each name the body of a set reads that is nothing, said once (E101), and where
    /// (`SetState::said`): but one read through a name in `failed`, said already.
    pub(super) fn set_names(&mut self, alias: &BTreeMap<String, String>,
                            failed: &BTreeSet<String>) {
        // (a trace's sets are its component's, read where that is called)
        if self.sym.is_some() || self.sets.made.is_empty() {
            return;
        }
        // reading a datum here is no use of it: a frame's own are made only where one is
        let read = self.standard.read.borrow().clone();
        let mut found: Vec<(Span, Code, String)> = Vec::new();
        for site in self.sets.made.values().filter(|s| self.written_set(s)) {
            let sc = Scope { access: self.private_names.clone(),
                             typed: std::rc::Rc::new(self.typed.clone()), ..site.scope().clone() };
            let mut names = BTreeSet::from([site.lit().bound.text.clone()]);
            own(&site.lit().body, &mut names);
            let says = Says { walk: self, sc: &sc, own: &names, alias, failed,
                              found: RefCell::default() };
            says.body(&site.lit().body);
            found.extend(says.found.into_inner());
        }
        *self.standard.read.borrow_mut() = read;
        found.sort_by_key(|(span, ..)| (span.lo, span.hi));
        // (a number's text is no reference's, and quiets nothing)
        for (span, code, why) in found {
            self.sets.said.insert(span);
            self.once(code, span, why);
        }
    }

    /// Whether the set at `site` is one an author wrote: not a face's of a solid (`faces`), nor the
    /// library's.
    fn written_set(&self, site: &Site) -> bool {
        let span = site.lit().span;
        let library = self.prog.source_at(span.lo as usize).0
            .is_some_and(|k| crate::modules::is_std(&self.prog.modules[k].name));
        !site.scope().edges() && span.lo < span.hi && !library
    }
}

/// One set's body read (`Walk::set_names`).
struct Says<'s, 'w, 'a> {
    walk: &'w Walk<'a>,
    sc: &'s Scope,
    /// See `own`.
    own: &'s BTreeSet<String>,
    alias: &'s dyn Aliases,
    failed: &'s BTreeSet<String>,
    found: RefCell<Vec<(Span, Code, String)>>,
}

impl Says<'_, '_, '_> {
    fn body(&self, body: &[Stmt]) {
        for st in body {
            self.statement(&st.kind);
        }
    }

    fn statement(&self, k: &StmtKind) {
        let look = self.walk.look(self.alias);
        let fix = |r: &mut Ref, _: &mut Vec<(Code, Span, String)>| self.name(r);
        match k {
            // (a word nothing defines is said where a use states it)
            StmtKind::Relation(rel) => {
                let mut rel = rel.clone();
                if let RelationForm::Written(w) = &mut rel.form {
                    for a in &w.args {
                        match a {
                            OpArg::Dim(t, at) => self.number(t, *at),
                            OpArg::Bound { hi: Some((t, at)), .. } => self.number(t, *at),
                            OpArg::Within { lo, hi, .. } => {
                                self.number(&lo.0, lo.1);
                                hi.iter().for_each(|(t, at)| self.number(t, *at));
                            }
                            OpArg::Over { ends: Some(ends), .. } => {
                                ends.iter().for_each(|(t, at)| self.number(t, *at));
                            }
                            // the frame a sweep is under (a direction misspelt is told what
                            // `along:` takes, where it is read)
                            OpArg::Named(n, crate::syntax::Arg::Ref(r)) if n.text == "under" => {
                                self.name(r);
                            }
                            _ => {}
                        }
                    }
                    w.args.retain(|a| !matches!(a, OpArg::Some { .. }));
                }
                rewrite_relation(&mut rel, self.sc, look, &mut Vec::new(), &fix);
            }
            StmtKind::Decl(d) => {
                rewrite_decl(&mut d.clone(), self.sc, look, &mut Vec::new(), &fix);
            }
            StmtKind::Measured(m) => m.refs().into_iter().for_each(|r| self.name(r)),
            StmtKind::Chain(c) => c.links.iter().for_each(|r| self.name(r)),
            StmtKind::Set(s) => self.body(&s.lit.body),
            StmtKind::Faces(s) => self.name(&s.of),
            StmtKind::Block(b) => {
                b.over.iter().flat_map(|o| o.walks()).for_each(|(_, r)| self.name(r));
                b.about.iter().for_each(|r| self.name(r));
                self.body(&b.body);
            }
            StmtKind::Instance(i) => self.call(i),
            _ => {}
        }
    }

    /// A call in the body, `p in Ball(o, 5mm)`: the component, and what is given for a formal that
    /// takes what is drawn.
    fn call(&self, inst: &crate::syntax::Instance) {
        let prog = self.walk.prog;
        let comp = match prog.resolve_component(&inst.component.text, self.sc.module) {
            Ok(k) => &prog.components[k],
            Err(m) => {
                self.found.borrow_mut().push((inst.component.span, Code::E103, m));
                return;
            }
        };
        let mut placed = comp.formals.iter();
        for a in &inst.args {
            let formal = match &a.label {
                Some(l) => comp.formals.iter().find(|f| f.name.text == l.text),
                None => placed.next(),
            };
            let drawn = formal.is_some_and(|f| matches!(f.ty, Ty::Ent(_) | Ty::Set | Ty::Path));
            if let InstVal::Ref(r) = &a.value {
                if drawn {
                    self.name(r);
                }
            }
        }
    }

    /// Each bare name the number `text`, written at `at`, reads that nothing declares: said once,
    /// and not where a use was refused for it already.
    fn number(&self, text: &str, at: Span) {
        let Ok(p) = crate::expr::parse_in(text, self.walk.units) else { return };
        let vals = super::table::Vals::over(self.sc.vals.clone());
        for n in p.body.deps() {
            let why = super::values::undefined(&n);
            if !self.own.contains(&n) && self.walk.undeclared(&n, &vals, self.sc)
                && !self.walk.names.contains(&n) && !self.walk.unknowns.contains_key(&n)
                && !self.walk.values.contains_key(&n)
                && !self.failed.iter().any(|f| f.rsplit('.').next() == Some(n.as_str()))
                && !self.walk.diagnostics.iter().any(|d| d.message.ends_with(&why)) {
                self.found.borrow_mut().push((at, Code::E101, format!("`{text}`: {why}")));
            }
        }
    }

    /// What is wrong with `r`, where it names nothing.
    fn name(&self, r: &Ref) {
        let (walk, sc) = (self.walk, self.sc);
        // the body's own, a number, or an index only a use works out
        let indexed = r.path.iter().any(|s| matches!(s, Seg::Index(t)
            if super::values::value_dim(t, &*sc.vals, walk.units).is_err()));
        if self.own.contains(&r.root.text) || crate::syntax::hidden(&r.root.text) || indexed
            || sc.vals.contains_key(&crate::syntax::ref_text(r)) {
            return;
        }
        let look = walk.look(self.alias);
        let why = match look.find(r, sc) {
            Some((abs, mut rest)) => {
                // (what a sign turns is judged where a use states it, #1897)
                rest.retain(|s| s != crate::syntax::OPPOSITE);
                walk.past_face_set(&abs, &rest)
                    .or_else(|| walk.no_part(&abs, &rest, self.alias).then(|| look.missing(r, sc)))
            }
            None => Some(look.missing(r, sc)),
        };
        if let Some((code, why)) = why.filter(|_| !look.through_said(r, sc, self.failed)) {
            self.found.borrow_mut().push((r.span, code, why));
        }
    }
}
