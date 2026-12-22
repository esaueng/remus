//! Expand face-local indices without changing source winding.
use std::collections::{HashMap, HashSet};

use remus_math::vec::Point3;

use super::{
    Boundary, Entities, ImportLimits, Result, Triangle, attrs, ensure_limit, entity, fields, inner,
    invalid, reference, representation::Part, slots, unsupported,
};

fn number(s: &str) -> Result<usize> {
    if !s.bytes().all(|b| b.is_ascii_digit()) {
        return Err(invalid("expected unsigned integer"));
    }
    s.parse().map_err(|_| invalid("expected unsigned integer"))
}

fn triple(raw: &str) -> Result<[f64; 3]> {
    let mut values = [0.; 3];
    for (v, s) in values.iter_mut().zip(fields::<3>(inner(raw)?)?) {
        *v = s
            .parse::<f64>()
            .ok()
            .filter(|n| n.is_finite())
            .ok_or_else(|| invalid("expected finite number"))?;
        if *v == 0.
            && s.split(['e', 'E'])
                .next()
                .is_some_and(|m| m.bytes().any(|c| matches!(c, b'1'..=b'9')))
        {
            return Err(unsupported("numeric underflow"));
        }
    }
    Ok(values)
}

#[derive(Default)]
struct Coordinates {
    lists: HashMap<u64, Vec<usize>>,
    positions: HashMap<[u64; 3], usize>,
    points: Vec<Point3>,
    rows: usize,
}

impl Coordinates {
    fn load(&mut self, map: &Entities<'_>, id: u64, scale: f64, limit: usize) -> Result<&[usize]> {
        if let std::collections::hash_map::Entry::Vacant(entry) = self.lists.entry(id) {
            let e = entity(map, id)?;
            if !e.type_str().eq_ignore_ascii_case("COORDINATES_LIST") {
                return Err(invalid("expected coordinates list"));
            }
            let [_, count, group] = fields(attrs(e))?;
            let count = number(count)?;
            ensure_limit("coordinate rows", self.rows.saturating_add(count), limit)?;
            let mut list = Vec::new();
            let mut used = HashSet::new();
            for row in slots(inner(group)?) {
                if list.len() >= count {
                    return Err(invalid("excess coordinates"));
                }
                let raw = triple(row)?;
                let p = raw.map(|x| x * scale);
                // Keep robust orientation products inside the normal range.
                if raw.iter().zip(p).any(|(&x, y)| x != 0. && y == 0.)
                    || p.iter()
                        .any(|x| !x.is_finite() || x.abs() > 1e50 || (*x != 0. && x.abs() < 1e-50))
                {
                    return Err(unsupported("coordinate range"));
                }
                // Lists may share exact positions. Never weld within a list
                // or use a tolerance to join two distinct source locations.
                let key = raw.map(|x| if x == 0. { 0 } else { x.to_bits() });
                let index = *self.positions.entry(key).or_insert_with(|| {
                    self.points.push(Point3::new(p[0], p[1], p[2]));
                    self.points.len() - 1
                });
                if !used.insert(index) {
                    return Err(unsupported("duplicate coordinate in list"));
                }
                list.push(index);
            }
            if list.len() != count || count == 0 {
                return Err(invalid("wrong coordinate count"));
            }
            self.rows += count;
            entry.insert(list);
        }
        self.lists
            .get(&id)
            .map(Vec::as_slice)
            .ok_or_else(|| invalid("coordinate list"))
    }
}

fn lookup(indices: &[usize], s: &str) -> Result<usize> {
    let index = number(s)?
        .checked_sub(1)
        .ok_or_else(|| invalid("zero index"))?;
    indices
        .get(index)
        .copied()
        .ok_or_else(|| invalid("index out of range"))
}

fn normals(raw: &str, pn: usize, limit: usize) -> Result<()> {
    let mut count = 0;
    for row in slots(inner(raw)?) {
        count += 1;
        ensure_limit("normals", count, limit)?;
        let [x, y, z] = triple(row)?;
        let length = x.hypot(y).hypot(z);
        if !length.is_finite() || length == 0. {
            return Err(invalid("invalid normal"));
        }
    }
    // Normals are shading data. Orientation comes only from the indices.
    if count != 0 && count != 1 && count != pn {
        return Err(invalid("normal count"));
    }
    Ok(())
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Mode {
    Triangles,
    Strip,
    Fan,
}

struct Expansion {
    triangles: Vec<Triangle>,
    entries: usize,
    limit: usize,
}

impl Expansion {
    fn group(
        &mut self,
        group: &str,
        mode: Mode,
        indices: &[usize],
        source: u64,
        surface: Option<u64>,
    ) -> Result<()> {
        for row in slots(inner(group)?) {
            let mut members = slots(inner(row)?);
            let first = lookup(indices, members.next().unwrap_or_default())?;
            let mut left = first;
            let mut right = lookup(indices, members.next().unwrap_or_default())?;
            let mut size = 0;
            for item in members {
                self.entries += 1;
                ensure_limit("source triangle entries", self.entries, self.limit)?;
                let next = lookup(indices, item)?;
                let mut vertices = [left, right, next];
                if mode == Mode::Strip && size % 2 == 1 {
                    vertices.swap(0, 1);
                }
                if left == right || left == next || right == next {
                    if mode != Mode::Strip {
                        return Err(invalid("repeated triangle index"));
                    }
                } else {
                    ensure_limit("source triangles", self.triangles.len() + 1, self.limit / 9)?;
                    self.triangles.push(Triangle {
                        vertices,
                        source,
                        surface,
                    });
                }
                // Strip connectors spend a parity step even when degenerate.
                if mode != Mode::Fan {
                    left = right;
                }
                right = next;
                size += 1;
            }
            if size == 0 || (mode == Mode::Triangles && size != 1) {
                return Err(invalid("triangle row length"));
            }
        }
        Ok(())
    }

    fn face(
        &mut self,
        map: &Entities<'_>,
        coords: &mut Coordinates,
        source: u64,
        scale: f64,
    ) -> Result<()> {
        let e = entity(map, source)?;
        let complex = e
            .type_str()
            .eq_ignore_ascii_case("COMPLEX_TRIANGULATED_FACE");
        let [_, list, pn, normal, link, lut, rows, fans] = if complex {
            fields(attrs(e))?
        } else {
            let [name, l, p, n, s, i, t] = fields(attrs(e))?;
            [name, l, p, n, s, i, t, "()"]
        };
        let points = coords.load(map, reference(list)?, scale, self.limit)?;
        let pn = number(pn)?;
        normals(normal, pn, self.limit)?;
        let surface = if link == "$" {
            None
        } else {
            let id = reference(link)?;
            if !matches!(
                entity(map, id)?.type_str().to_ascii_uppercase().as_str(),
                "PLANE"
                    | "CYLINDRICAL_SURFACE"
                    | "CONICAL_SURFACE"
                    | "SPHERICAL_SURFACE"
                    | "TOROIDAL_SURFACE"
                    | "B_SPLINE_SURFACE_WITH_KNOTS"
            ) {
                return Err(unsupported("face geometry link"));
            }
            Some(id)
        };
        let mut remap = Vec::new();
        for item in slots(inner(lut)?) {
            ensure_limit("point indices", remap.len() + 1, self.limit)?;
            remap.push(lookup(points, item)?);
        }
        let indices = if remap.is_empty() { points } else { &remap };
        if !(pn == indices.len() || (pn == 0 && remap.is_empty() && inner(normal)?.is_empty())) {
            return Err(invalid("point index count"));
        }
        let before = self.triangles.len();
        self.group(
            rows,
            if complex {
                Mode::Strip
            } else {
                Mode::Triangles
            },
            indices,
            source,
            surface,
        )?;
        self.group(fans, Mode::Fan, indices, source, surface)?;
        if self.triangles.len() == before {
            return Err(invalid("empty face"));
        }
        Ok(())
    }
}

pub(super) fn read(map: &Entities<'_>, part: &Part, limits: ImportLimits) -> Result<Boundary> {
    let mut coords = Coordinates::default();
    let mut expansion = Expansion {
        triangles: Vec::new(),
        entries: 0,
        limit: limits.max_model_entities,
    };
    for &id in &part.faces {
        expansion.face(map, &mut coords, id, part.scale)?;
    }
    let triangles = expansion.triangles;
    let points = coords.points;
    crate::validate_indexed_mesh_sizes(points.len() * 3, triangles.len() * 3, limits)?;
    Ok(Boundary {
        points,
        repeated_strip_entries: expansion.entries - triangles.len(),
        triangles,
    })
}
