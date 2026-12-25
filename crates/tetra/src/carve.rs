//! Keep the tets on the material side of the recovered surface.

use crate::error::TetraError;
use crate::mesh::{Mesh, NONE, code_tet};
use crate::recover::Part;

/// `a` is a rotation of `b` (same three vertices, same turn).
pub fn same_turn(a: [u32; 3], b: [u32; 3]) -> bool {
    a == b || a == [b[1], b[2], b[0]] || a == [b[2], b[0], b[1]]
}

/// Remove every tet outside the surface and turn the marks of the remaining
/// open faces from part ids into input triangle ids. `outer` is the first of
/// the four corners of the outer tet.
///
/// # Errors
///
/// A shell that faces the wrong way.
pub fn carve(mesh: &mut Mesh, parts: &[Part], outer: u32) -> Result<(), TetraError> {
    let mut region = vec![NONE; mesh.slots()];
    let mut inside: Vec<Option<bool>> = Vec::new();
    let mut stack = Vec::new();
    for start in 0..mesh.slots() as u32 {
        if !mesh.alive(start) || region[start as usize] != NONE {
            continue;
        }
        let id = inside.len() as u32;
        let mut side: Option<bool> = None;
        region[start as usize] = id;
        stack.push(start);
        while let Some(t) = stack.pop() {
            if mesh.tet(t).iter().any(|&v| v >= outer && v < outer + 4) {
                side = side.or(Some(false));
            }
            for f in 0..4 {
                let m = mesh.mark(t, f);
                if m == NONE {
                    let c = mesh.adj(t, f);
                    if c != NONE && region[code_tet(c) as usize] == NONE {
                        region[code_tet(c) as usize] = id;
                        stack.push(code_tet(c));
                    }
                    continue;
                }
                // The face turns counter-clockwise seen from the tet, the
                // part seen from outside the material.
                let part = parts[m as usize];
                let material = !same_turn(mesh.face(t, f), part.v);
                if side.is_some_and(|s| s != material) {
                    return Err(TetraError::WrongOrientation {
                        triangle: part.orig,
                    });
                }
                side = Some(material);
            }
        }
        inside.push(side);
    }
    let out: Vec<u32> = mesh
        .live_tets()
        .filter(|&t| inside[region[t as usize] as usize] != Some(true))
        .collect();
    if out.len() == mesh.len() {
        return Err(TetraError::WrongOrientation { triangle: 0 });
    }
    mesh.discard(&out);
    for t in 0..mesh.slots() as u32 {
        if mesh.alive(t) {
            for f in 0..4 {
                let m = mesh.mark(t, f);
                if m != NONE {
                    mesh.set_mark(t, f, parts[m as usize].orig);
                }
            }
        }
    }
    Ok(())
}
