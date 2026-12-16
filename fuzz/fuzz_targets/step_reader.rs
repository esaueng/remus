// Modified for Remus by Esau Engineering. See NOTICE for attribution.
#![no_main]

use libfuzzer_sys::fuzz_target;
use remus_topology::Topology;

mod common;

fuzz_target!(|data: &[u8]| {
    if let Ok(input) = std::str::from_utf8(data) {
        let mut topo = Topology::new();
        let _ = remus_io::step::read_step_with_limits(input, &mut topo, common::limits());
    }
});
