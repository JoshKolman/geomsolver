//! The car's rear differential (`differential/`): a hypoid final drive, straight bevel spiders and
//! side gears, tapered roller bearings, and the castings, shafts, seals and fasteners about them,
//! 81 bodies in one document.  What is held here is that every turned, cast and bolted part is
//! built exactly, that the whole solves to DOF 0, and, in the slow tier, that every clearance it
//! claims holds and that the differential's gears roll through a pitch without closing their
//! backlash.
use gcs_core::diagnose::{diagnose, judge_solids, DiagnoseOptions};
use gcs_core::program::Elaborated;
use std::path::PathBuf;

fn dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../examples/differential")
}

/// `text` elaborated with its modules read as solventc reads them from the document's directory,
/// and solved.
fn read(text: &str) -> Elaborated {
    fixtures::elaborate(text, &mut |m| fixtures::module_beside(&dir(), "differential/read.sv", m))
}

fn document(name: &str) -> String { std::fs::read_to_string(dir().join(name)).unwrap() }

/// Every solid claim `text` makes, `n` of them, holds.
fn every_claim_holds(text: &str, n: usize) {
    let e = read(text);
    assert!(e.diags.is_empty(), "{:#?}", e.diags);
    let verdicts = judge_solids(&e.sketch);
    assert_eq!(verdicts.len(), n, "the document's claims");
    for v in &verdicts {
        assert_eq!(v.holds(), Some(true), "{}", gcs_core::report::solid_claim_text(v));
    }
}

/// **Every part the assembly makes of its own but its toothed ones is built exactly**: the
/// castings, the case, the shafts with their splines and thread, the bearings and the hardware.
#[test]
fn every_turned_cast_and_bolted_part_is_exact() {
    let e = read("unit mm\nuse std\nuse parts\nuse case\nuse housing\nuse tapered\n\
        carrier := case.Case()\nhoused := housing.Housing()\ncap := housing.Cap(s: 1)\n\
        plate := housing.Cover()\nshank := parts.PinionShaft()\nnut := parts.PinionNut()\n\
        spacer := parts.Spacer()\nyoke := parts.Companion()\nstub := parts.StubShaft()\n\
        dish := parts.DishWasher()\npin := parts.CrossPin()\n\
        bolt := parts.Bolt(d: 10mm, af: 15mm, head: 6mm, L: 20mm)\n\
        head := tapered.Tapered(tapered.m802048)\n");
    assert!(e.diags.is_empty(), "{:#?}", e.diags);
    for name in ["carrier.body", "housed.body", "cap.body", "plate.body", "shank.body", "nut.body",
                 "spacer.body", "yoke.body", "stub.body", "dish.body", "pin.body", "bolt.body",
                 "head.cup", "head.cone", "head.cage", "head.rollers"] {
        let i = fixtures::solid(&e, name);
        assert!(e.sketch.exact_solid(i).is_ok(), "{name}: {:?}", e.sketch.exact_solid(i).err());
    }
}

/// **The whole stands where its numbers put it**: every part placed, nothing left free.
#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow tier, half a minute: 328 instances placed")]
fn the_assembly_solves_with_nothing_left_free() {
    let e = read(&document("differential.sv"));
    assert!(e.diags.is_empty(), "{:#?}", e.diags);
    let mut sk = e.sketch.clone();
    let d = diagnose(&mut sk, DiagnoseOptions { solid_claims: false, ..Default::default() });
    assert_eq!(d.dof, 0);
}

/// **What turns clears what stands still**, by the document's own claims.
#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow tier, minutes: 19 clearances of whole castings")]
fn every_clearance_the_assembly_claims_holds() {
    every_claim_holds(&document("differential.sv"), 19);
}

/// **A spider and a side gear roll through a pitch at their ratio, never closing their backlash.**
#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow tier, minutes: two generated gears at 37 poses")]
fn the_differential_gears_roll_clear() {
    every_claim_holds(&document("mesh.sv"), 1);
}
