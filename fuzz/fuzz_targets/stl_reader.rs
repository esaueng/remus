// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! STL parsing, then the `import_mesh` step every STL import ends in.

#![no_main]

use libfuzzer_sys::fuzz_target;

mod common;

fuzz_target!(|data: &[u8]| {
    if let Ok(mesh) = remus_io::stl::read_stl_with_limits(data, common::limits()) {
        common::import_meshes(&[mesh]);
    }
});
