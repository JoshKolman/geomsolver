//! **What a relation states, whatever it relates** (#1970): a relation with an operand that names
//! nothing is not stated, and its number is held to its word all the same.

use super::*;
use crate::constraints::{infix_op, prefix_op, Fixity};
use crate::model::EntKind;
use crate::syntax::{OpArg, Written};
use crate::units::Dim;

impl Walk<'_> {
    /// What the relation `w`, whose operands are not known, states that is not what its word takes
    /// whatever it relates, and where it is written.  Of its numbers reading no name: what an
    /// unknown is, is its declaration's.
    pub(super) fn misstated(&self, w: &Written) -> Vec<(Span, String)> {
        let Some((wants, slot)) = states(w) else { return Vec::new() };
        w.args.iter().filter_map(|a| match a {
            OpArg::Dim(t, at) | OpArg::Bound { hi: Some((t, at)), .. } => Some((t, *at)),
            _ => None,
        }).filter_map(|(text, at)| {
            let a = expr::eval(&expr::parse_in(text, self.units).ok()?.body, &BTreeMap::new());
            let why = a.ok().filter(|a| a.free.is_none())?.dim.require(wants, slot).err()?;
            Some((at, format!("`{}`: {why}", expr::unhomed(text))))
        }).collect()
    }
}

/// What the number a relation states is, and what it is called, where every meaning its word has
/// over operands of any kind states the same: `distance` a length, whatever it is from.
pub(super) fn states(w: &Written) -> Option<(Dim, &'static str)> {
    use std::sync::OnceLock;
    static TABLE: OnceLock<Vec<(&'static str, bool, (Dim, &'static str))>> = OnceLock::new();
    let table = TABLE.get_or_init(|| {
        let mut out = Vec::new();
        for &word in crate::constraints::OPERATORS.iter() {
            let kinds = EntKind::ALL.iter();
            let between = || kinds.clone().flat_map(|&a| EntKind::ALL.iter()
                .filter_map(move |&b| infix_op(word, a, b, &|_| None)));
            let before = || kinds.clone().filter_map(|&a| prefix_op(word, a));
            let one = |found: &mut dyn Iterator<Item = crate::constraints::CKind>| {
                let mut slots = found.filter_map(|k| k.dimension_slot().map(|i| k.spec()[i]));
                let (name, first) = slots.next()?;
                slots.all(|(_, k)| k.dim() == first.dim()).then_some((first.dim(), name))
            };
            out.extend(one(&mut between()).map(|d| (word, true, d)));
            out.extend(one(&mut before()).map(|d| (word, false, d)));
        }
        out
    });
    // (a selector may make another relation of it)
    let plain = w.rates.is_empty() && !w.args.iter().any(|a| match a {
        OpArg::Named(n, _) => n.text != "along",
        OpArg::Ent(_) | OpArg::Over { .. } | OpArg::Within { .. } | OpArg::Some { .. }
        | OpArg::Through(_) => true,
        _ => false,
    });
    let infix = w.fixity == Fixity::Infix;
    table.iter().find(|(word, i, _)| plain && *word == w.word.text && *i == infix)
        .map(|(.., d)| *d)
}
