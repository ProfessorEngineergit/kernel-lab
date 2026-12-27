//! The WebAssembly heap: talc, taking memory from the host in steps that grow with it.
//!
//! talc's own source asks for just the pages an allocation needs. Each request costs the host
//! more the larger the memory is, so copying a body of hundreds of megabytes took many seconds.

use core::alloc::Layout;
use core::arch::wasm32::{memory_grow, memory_size};
use talc::{base::Talc, base::binning::Binning, cell::TalcSyncCell, source::Source, wasm::WasmBinning};

const PAGE: usize = 65_536;

#[derive(Debug)]
pub struct Steps;

// SAFETY: neither allocates nor uses containers that do.
unsafe impl Source for Steps {
    fn acquire<B: Binning>(talc: &mut Talc<Self, B>, layout: Layout) -> Result<(), ()> {
        // Room for the alignment and talc's own bookkeeping.
        let need = (layout.size().checked_add(layout.align()).ok_or(())? / PAGE).checked_add(2).ok_or(())?;
        // An eighth more each time, from 1 MB to 64 MB; near the limit only what is needed.
        let step = (memory_size(0) / 8).clamp(16, 1024);
        for pages in [need.max(step), need] {
            let before = memory_grow(0, pages);
            if before != usize::MAX {
                // SAFETY: these pages are new, so nothing else uses them. The last page of the
                // address space is kept out, as its end is not an address.
                let size = (pages * PAGE).min(usize::MAX - before * PAGE - PAGE);
                return unsafe { talc.claim((before * PAGE) as *mut u8, size) }.map(|_| ()).ok_or(());
            }
        }
        Err(())
    }
}

pub const fn new() -> TalcSyncCell<Steps, WasmBinning> {
    TalcSyncCell::new_wasm(Steps)
}
