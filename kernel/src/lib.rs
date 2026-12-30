//! bzk, prototype 1: polyhedral solids, booleans by per-face 2D overlays against the other solid's
//! cross-sections, B-rep assembly by welding. Deliberately simple; measured, then replaced where
//! it falls short (see results.md).

pub mod brep;
pub mod budget;
pub mod bvh;
pub mod cbrep;
pub mod fxhash;
pub mod gbool;
mod gbool_memory;
pub mod gfamily;
pub mod gmass;
pub mod gcontact;
pub mod gdraw;
pub mod gextent;
pub mod gmirror;
pub mod gunify;
pub mod gfree;
pub mod gedit;
pub mod gfits;
mod gextend;
mod gcavity;
mod gfill;
mod gnarrow;
mod gunround;
mod gapart;
pub mod gfillet;
mod gfillet_cut;
mod gfillet_chain;
mod gfillet_sweep;
mod gfillet_through;
mod grim;
mod gruled;
pub mod gsheet;
pub mod gshell;
mod gshell_again;
mod gshell_check;
mod gshell_clear;
mod gshell_corner;
mod gshell_free;
mod gshell_halves;
mod gshell_hollow;
mod gshell_joins;
mod gshell_level;
mod gshell_meet;
mod gshell_mouth;
mod gshell_profile;
mod gshell_ribbon;
mod gshell_sheet;
mod gshell_split;
mod gshell_turned;
mod gseam;
mod gsmooth;
mod gtouch;
mod gtrue;
mod gpole;
pub mod gsplit;
mod gsplit_zero;
pub mod gxsect;
pub mod gbrep;
pub mod gcanon;
pub mod gcheck;
pub mod gcreate;
pub mod gplane;
pub mod gprim;
pub mod geom;
pub mod geom2;
pub mod lathe;
pub mod poly;
pub mod prism;
mod convert;
pub mod iges;
pub mod step;
pub mod stepin;
pub mod stepout;
pub mod tess;

pub use poly::{Face, Solid};

// WebAssembly: talc instead of the default dlmalloc (MIT, single-threaded heap).
#[cfg(all(not(target_feature = "atomics"), target_family = "wasm"))]
#[global_allocator]
static TALC: talc::cell::TalcSyncCell<heap::Steps, talc::wasm::WasmBinning> = heap::new();
#[cfg(all(not(target_feature = "atomics"), target_family = "wasm"))]
mod heap;
