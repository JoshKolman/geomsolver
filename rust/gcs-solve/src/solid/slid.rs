//! **A body no field reads, slid along a line, built exactly** (#993): a sweep whose tool has a face
//! on a surface with no nearest foot in closed form (a file's fitted surface) is no material field
//! (`field::document`), so nothing that reads a sweep by its field reads it. Under a slide it is
//! static material, as a ball's tube is (`canal`): its tool's own boundary carried by the kernel
//! (`brep::swept::lifted`), which proves how each face looks along the slide and judges what it
//! builds against the sweep's definition. What the kernel refuses is refused in its words.
use crate::brep::recipe;
use crate::model::{Sketch, SolidDef};
use crate::motion::Family;
use crate::vocab::{face_quoted, num};
use std::sync::Arc;

/// Sweep `swept` built as its tool slid (millimetres, the world's origin), where its motion is a slide
/// and its tool holds a face the field does not read; why not where the kernel refuses it; `None` for
/// any other sweep. Remembered against `solid::reads` (`Caches::slid`).
pub fn built(sk: &Sketch, swept: usize) -> Option<Result<Arc<crate::brep::topo::Brep>, String>> {
    if !matches!(sk.solids.get(swept)?.def, SolidDef::Swept { .. }) || !super::EVALUATES {
        return None;
    }
    sk.caches.slid.get_or(swept, super::MemoKey::of(sk, swept), || read(sk, swept))
}

/// Whether sweep `i` is built as its tool slid: static material, no continuous sweep another class or
/// the field answers.
pub fn is_slid(sk: &Sketch, i: usize) -> bool {
    matches!(built(sk, i), Some(Ok(_)))
}

fn read(sk: &Sketch, swept: usize) -> Option<Result<Arc<crate::brep::topo::Brep>, String>> {
    let SolidDef::Swept { motion, source, .. } = &sk.solids[swept].def else { return None };
    let family = Family::read(sk, *motion as usize).ok()?;
    let (path, roll) = family.swept_over(super::roll::interval(sk, swept).ok()?).ok()?;
    let (path, roll) = path.unpaced(roll).ok()?;
    if !path.screw().is_some_and(|s| s.is_slide()) || super::cad::contains_sweep(sk, *source as usize) {
        return None;
    }
    let tool = super::cad::tool_brep(sk, swept).ok()?;
    // a drawn solid's field is its construction's, whatever surfaces its faces are on: only the field
    // says what it does not read
    if tool.faces().iter().all(|f| f.surface.nearest_foot())
        || super::MaterialField::read(sk, swept, super::cad::AXIS_TOLERANCE).is_ok() {
        return None;
    }
    let path = path.scaled(super::cad::millimetres(sk));
    let tol = crate::brep::geom::tolerance(tool.size());
    Some(crate::brep::swept::door::whole(&tool, &path, roll, tol).map(Arc::new).map_err(|e| match e {
        crate::brep::Unbuilt::Failed(e) => said(&e, super::cad::millimetres(sk)),
        e => format!("the slide is not built: {e:?}"),
    }))
}

/// The kernel's refusal in the drawing's words: each face it names as a reader is told it
/// (`face_quoted`: a file's face has no name to write, so the place says which), and the place, in
/// the drawing's units (`mm` a unit).
fn said(e: &crate::brep::KernelError, mm: f64) -> String {
    let words: String = e.msg.split('`').enumerate()
        .map(|(i, w)| if i % 2 == 1 { face_quoted(w) } else { w.to_string() }).collect();
    match &e.witness {
        Some(crate::brep::Witness::Point(p)) => format!("{words}, at ({})", p.map(|x| num((x / mm * 1e3).round() / 1e3)).join(", ")),
        _ => words,
    }
}

/// The recipe's node of `slid`, written by `w`: a finished solid.
pub(crate) fn node(slid: Arc<crate::brep::topo::Brep>, w: &recipe::Writer) -> recipe::Node {
    let mut given = recipe::Given::of(slid);
    if let Some(a) = w.about {
        given.by.t = a.map(|x| -x);
    }
    recipe::Node::Given(given)
}
