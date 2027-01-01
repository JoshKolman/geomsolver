//! **A closed curve given to a `face` formal is, to a solid, the face it bounds** ([0.412]):
//! `Through(bore)`, `bore` a circle, builds what `Through(face(bore))` does.  Which name is a curve
//! is known once the walk is done, wherever the curve is drawn, so the face is made here: one
//! hidden `face(bore)` a curve (`keys::bounded`), however many sets are given it, and the side it
//! sweeps is the curve's, `plate.hole.bore`.
//!
//! The formal stays bound to the curve, whose own members a family may read (`f.center`) and whose
//! points a drawn point may be held to.  Only a solid asks what is inside it, and only a solid's
//! uses are read so: the sweep a family says, which has its section from a `face` formal and from
//! nowhere else (`said::Reader`), and the terms a region solid's point is given.
//!
//! A curve that comes round is a circle, or a curve of the drawing's; one of those with two ends
//! bounds no face, which its face says.  A chain that closes is a face already.
use super::{apply::local, keys, Scope, Walk};
use crate::model::EntKind;
use crate::syntax::{Chained, Decl, DeclName, Kid, Name, Ref, Span, Stmt, StmtKind, Sweep};
use std::collections::BTreeMap;

/// What a statement reads that may be a section: a sweep's, a relation's operands, what a
/// measurement is of.
fn read(k: &StmtKind) -> Vec<&Ref> {
    match k {
        StmtKind::Decl(d) => d.children.first().into_iter().flatten().filter_map(Kid::as_ref).collect(),
        StmtKind::Relation(r) => r.form.written().map_or_else(Vec::new, |w| w.ops.iter().collect()),
        StmtKind::Measured(m) => m.lhs.measures().into_iter().chain(m.rhs.measures())
            .flat_map(|x| x.refs()).collect(),
        _ => Vec::new(),
    }
}

/// `read`'s, to be written.
fn read_mut(k: &mut StmtKind) -> Vec<&mut Ref> {
    match k {
        StmtKind::Decl(d) => d.children.first_mut().into_iter().flatten().filter_map(|c| match c {
            Kid::Ref(r) => Some(r),
            _ => None,
        }).collect(),
        StmtKind::Relation(r) => r.form.written_mut().map_or_else(Vec::new, |w| w.ops.iter_mut().collect()),
        StmtKind::Measured(m) => m.lhs.measures_mut().into_iter().chain(m.rhs.measures_mut())
            .flat_map(|x| x.refs_mut()).collect(),
        _ => Vec::new(),
    }
}

impl Walk<'_> {
    /// Each sweep a family says over a curve, and each term of a region solid's over one, read
    /// over the curve's face.  `standing`, the aliases as they are, where a caller has them.
    pub(super) fn bounded_faces(&mut self, standing: Option<&BTreeMap<String, String>>) {
        if self.faced.is_empty() {
            return;
        }
        let curves: BTreeMap<&str, usize> = self.out.iter().enumerate()
            .filter_map(|(i, (st, _, _))| match &st.kind {
                StmtKind::Decl(d) if matches!(d.kind, EntKind::Circle | EntKind::Curve) =>
                    Some((d.name.key().text.as_str(), i)),
                _ => None,
            }).collect();
        if curves.is_empty() {
            return;
        }
        let lazy = super::resolve::Lazy::new(self);
        let alias: &dyn super::resolve::Aliases = match standing { Some(t) => t, None => &lazy };
        let curve = |r: &Ref, sc: &Scope| {
            let (abs, _) = self.look(alias).raw(r, sc).filter(|(_, rest)| rest.is_empty())?;
            curves.get(abs.as_str()).map(|&at| (abs, at))
        };
        // each to be read over a face: the statement, its `k`th reference, and the curve
        let mut found: Vec<(usize, usize, (String, usize))> = Vec::new();
        for (i, (st, _, sc)) in self.out.iter().enumerate() {
            let swept = matches!(&st.kind, StmtKind::Decl(d) if matches!(d.sweep,
                Some(Sweep::Prism { .. } | Sweep::Through | Sweep::Revolve { .. })));
            let mut term = None;
            for (k, r) in read(&st.kind).into_iter().enumerate() {
                if !swept && !self.face_formal(r, sc) {
                    continue;
                }
                // what is inside a curve is its face's to say, of a drawn point too, which is then
                // refused as it is of the face written out: read over the curve, it would be on it
                let side = || matches!(&st.kind, StmtKind::Relation(r)
                    if r.form.written().is_some_and(|w| w.side().is_some()));
                if !swept && !*term.get_or_insert_with(|| side() || self.in_solid(st, sc, alias)) {
                    break;
                }
                found.extend(curve(r, sc).map(|c| (i, k, c)));
            }
        }
        drop(lazy);
        for (i, k, (abs, at)) in found {
            let face = self.bounded(&abs, at);
            if let Some(r) = read_mut(&mut self.out[i].0.kind).into_iter().nth(k) {
                *r = local(face.clone(), r.span);
            }
            self.named_from(i, &face);
        }
    }

    /// Whether `r`, written in `sc`, is a `face` formal itself.
    pub(super) fn face_formal(&self, r: &Ref, sc: &Scope) -> bool {
        // (one is held under its instance's name and its own, so by its own first)
        let named = || r.root.text.rsplit('.').next().is_some_and(|n| self.faced_names.contains(n));
        r.path.is_empty() && named() && sc.prefixes.iter()
            .map(|p| format!("{p}{}", r.root.text))
            .find(|k| self.faced.contains(k) || self.names.contains(k))
            .is_some_and(|k| self.faced.contains(&k))
    }

    /// The face the curve `abs`, declared at `at`, bounds, made where it is not yet: its name.
    fn bounded(&mut self, abs: &str, at: usize) -> String {
        let key = keys::bounded(abs);
        if self.names.insert(key.clone()) {
            let (st, path, scope) = &self.out[at];
            let nowhere = Span::at(st.span.lo as usize);
            let name = Name { text: key.clone(), span: nowhere };
            let mut d = Decl::point(DeclName::Key(name), [0.0; 2], None);
            d.kind = EntKind::Face;
            (d.seed, d.seed_text) = (Vec::new(), Vec::new());
            d.children = vec![vec![Kid::Ref(local(abs, nowhere))]];
            let made = Stmt { id: st.id, kind: StmtKind::Decl(d), span: st.span, chained: Chained::No };
            let scope = Scope { prefixes: vec![String::new()], closed: false, ..scope.clone() };
            let one = (made, path.clone(), scope);
            self.out.push(one);
        }
        key
    }

    /// `key`, a name made here, read by it where statement `i` stands, which a word's body, closed,
    /// names nothing of the document from.
    pub(super) fn named_from(&mut self, i: usize, key: &str) {
        let (st, _, sc) = &self.out[i];
        let there = format!("{}{key}", sc.prefix());
        if there != key {
            let made = local(key, st.span);
            self.aliases.push((there, made, Scope::absolute()));
        }
    }
}
