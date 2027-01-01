//! Account for product geometry before looking at any coordinates.
use std::collections::{HashMap, HashSet};

use super::super::{balanced_group_after, si_prefix_factor};
use super::{
    Entities, ImportLimits, Result, StepEntity, Wording, attrs, ensure_limit, entity, fields,
    inner, invalid, reference, slots, unsupported, visit_step_statements,
};

pub(super) struct Part {
    pub representation: u64,
    pub body: u64,
    pub faces: Vec<u64>,
    pub scale: f64,
}

// The general reader intentionally stops after the first DATA section and
// ignores non-entity statements. Neither is safe for a completeness claim.
pub(super) fn check_sections(
    input: &str,
    limits: ImportLimits,
    wording: Wording,
    count: usize,
) -> Result<()> {
    let mut data = false;
    let mut found = false;
    let mut records = 0;
    visit_step_statements(input, limits, wording, |statement, _| {
        let s = statement.trim();
        if s.eq_ignore_ascii_case("DATA") {
            if found {
                return Err(unsupported("multiple DATA sections"));
            }
            found = true;
            data = true;
        } else if s.eq_ignore_ascii_case("ENDSEC") {
            data = false;
        } else if data {
            let (id, rest) = s.split_once('=').ok_or_else(|| invalid("invalid record"))?;
            reference(id.trim())?;
            let (_, group) = rest
                .split_once('(')
                .ok_or_else(|| invalid("missing attributes"))?;
            let mut depth = 1usize;
            let mut quoted = false;
            for b in group.bytes() {
                if depth == 0 {
                    return Err(invalid("trailing entity data"));
                }
                match b {
                    b'\'' => quoted = !quoted,
                    b'(' if !quoted => depth += 1,
                    b')' if !quoted => depth -= 1,
                    _ => {}
                }
            }
            if quoted || depth != 0 {
                return Err(invalid("unbalanced entity"));
            }
            records += 1;
        } else if s.starts_with('#') || s.get(..4).is_some_and(|p| p.eq_ignore_ascii_case("DATA")) {
            return Err(unsupported("unindexed section"));
        }
        Ok(true)
    })?;
    if records != count {
        return Err(invalid("incomplete entity index"));
    }
    Ok(())
}

fn refs(list: &str, limits: ImportLimits) -> Result<Vec<u64>> {
    let mut result = Vec::new();
    let mut seen = HashSet::new();
    for member in slots(inner(list)?) {
        ensure_limit(
            "source references",
            result.len() + 1,
            limits.max_model_entities,
        )?;
        let id = reference(member)?;
        if !seen.insert(id) {
            return Err(invalid("duplicate reference"));
        }
        result.push(id);
    }
    if result.is_empty() {
        return Err(invalid("empty reference list"));
    }
    Ok(result)
}

fn components(mut rest: &str) -> Result<HashMap<String, &str>> {
    let mut parts = HashMap::new();
    while !rest.is_empty() {
        let (name, tail) = rest
            .split_once('(')
            .ok_or_else(|| invalid("complex instance"))?;
        let name = name.trim().to_ascii_uppercase();
        let group = balanced_group_after(&rest[rest.len() - tail.len() - 1..], "")
            .ok_or_else(|| invalid("complex component"))?;
        if parts.len() >= 12 || parts.insert(name, group.trim()).is_some() {
            return Err(unsupported("ambiguous complex instance"));
        }
        rest = tail[group.len() + 1..].trim_start();
    }
    Ok(parts)
}

fn length(map: &Entities<'_>, context: u64, limits: ImportLimits) -> Result<f64> {
    let ctx = entity(map, context)?;
    let c = components(attrs(ctx))?;
    if !ctx.is_complex()
        || c.get("GEOMETRIC_REPRESENTATION_CONTEXT") != Some(&"3")
        || !c.contains_key("REPRESENTATION_CONTEXT")
    {
        return Err(unsupported("expected a 3D representation context"));
    }
    let mut scale = None;
    for id in refs(
        c.get("GLOBAL_UNIT_ASSIGNED_CONTEXT")
            .ok_or_else(|| invalid("missing unit assignment"))?,
        limits,
    )? {
        let unit = entity(map, id)?;
        if !unit.is_complex() {
            return Err(unsupported("unit declaration"));
        }
        let parts = components(attrs(unit))?;
        if !parts.contains_key("LENGTH_UNIT") {
            if parts.contains_key("PLANE_ANGLE_UNIT") || parts.contains_key("SOLID_ANGLE_UNIT") {
                continue;
            }
            return Err(unsupported("unknown assigned unit"));
        }
        if scale.is_some()
            || parts.len() != 3
            || parts.get("LENGTH_UNIT") != Some(&"")
            || parts.get("NAMED_UNIT") != Some(&"*")
        {
            return Err(unsupported("ambiguous or non-SI length"));
        }
        let [prefix, base] = fields(
            parts
                .get("SI_UNIT")
                .ok_or_else(|| unsupported("non-SI length"))?,
        )?;
        if !base.eq_ignore_ascii_case(".METRE.") || prefix.is_empty() || prefix == "*" {
            return Err(unsupported("expected SI metre"));
        }
        scale = si_prefix_factor(&prefix.to_ascii_uppercase()).map(|f| 1000.0 * f);
        if scale.is_none() {
            return Err(unsupported("SI prefix"));
        }
    }
    scale.ok_or_else(|| invalid("no length unit in shape context"))
}

fn kind(e: &StepEntity<'_>) -> String {
    e.type_str().to_ascii_uppercase()
}

// Closed vocabulary: in particular no other boundary, CSG, placed shape,
// assembly, transformation relationship or unknown body carrier may pass.
fn auxiliary(name: &str) -> bool {
    matches!(
        name,
        "APPLICATION_CONTEXT"
            | "APPLICATION_PROTOCOL_DEFINITION"
            | "PRODUCT_CATEGORY"
            | "PRODUCT_CATEGORY_RELATIONSHIP"
            | "PRODUCT_RELATED_PRODUCT_CATEGORY"
            | "SHAPE_ASPECT"
            | "ID_ATTRIBUTE"
            | "PROPERTY_DEFINITION"
            | "PROPERTY_DEFINITION_REPRESENTATION"
            | "GENERAL_PROPERTY"
            | "GENERAL_PROPERTY_ASSOCIATION"
            | "GEOMETRIC_ITEM_SPECIFIC_USAGE"
            | "INTEGER_REPRESENTATION_ITEM"
            | "MEASURE_REPRESENTATION_ITEM"
            | "DESCRIPTIVE_REPRESENTATION_ITEM"
            | "DIMENSIONAL_EXPONENTS"
            | "UNCERTAINTY_MEASURE_WITH_UNIT"
            | "PLANE_ANGLE_MEASURE_WITH_UNIT"
            | "DERIVED_UNIT"
            | "DERIVED_UNIT_ELEMENT"
            | "CARTESIAN_POINT"
            | "DIRECTION"
            | "AXIS2_PLACEMENT_3D"
            | "PLANE"
            | "CYLINDRICAL_SURFACE"
            | "CONICAL_SURFACE"
            | "SPHERICAL_SURFACE"
            | "TOROIDAL_SURFACE"
            | "B_SPLINE_SURFACE_WITH_KNOTS"
            | "COORDINATES_LIST"
            | "ANNOTATION_PLANE"
            | "COLOUR"
            | "COLOUR_RGB"
            | "CURVE_STYLE"
            | "DRAUGHTING_MODEL_ITEM_ASSOCIATION"
            | "DRAUGHTING_PRE_DEFINED_COLOUR"
            | "DRAUGHTING_PRE_DEFINED_CURVE_FONT"
            | "FILL_AREA_STYLE"
            | "FILL_AREA_STYLE_COLOUR"
            | "PLANAR_BOX"
            | "STYLE_ASSIGNMENT"
            | "STYLED_ITEM"
            | "PRESENTATION_STYLE_ASSIGNMENT"
            | "SURFACE_SIDE_STYLE"
            | "SURFACE_STYLE_FILL_AREA"
            | "SURFACE_STYLE_RENDERING_WITH_PROPERTIES"
            | "SURFACE_STYLE_TRANSPARENT"
            | "SURFACE_STYLE_USAGE"
            | "CAMERA_MODEL_D3"
            | "VIEW_VOLUME"
            | "CHARACTERIZED_ITEM_WITHIN_REPRESENTATION"
            | "MECHANICAL_DESIGN_AND_DRAUGHTING_RELATIONSHIP"
            | "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION"
    )
}

#[derive(Default)]
struct Index {
    root: Option<u64>,
    bodies: HashSet<u64>,
    faces: HashSet<u64>,
    extras: HashSet<u64>,
    annotations: Vec<u64>,
    drawing_items: HashSet<u64>,
    mapped: HashSet<u64>,
    shapes: Vec<u64>,
    supplemental: HashSet<u64>,
    product_records: HashMap<String, u64>,
}

fn drawing(index: &mut Index, s: &str, limits: ImportLimits) -> Result<()> {
    let [_, items, _] = fields(s)?;
    index.drawing_items.extend(refs(items, limits)?);
    Ok(())
}

fn index_entities(map: &Entities<'_>, limits: ImportLimits) -> Result<Index> {
    let mut index = Index::default();
    for (&id, e) in map {
        let name = kind(e);
        let a = attrs(e);
        match name.as_str() {
            "" => {
                let parts = components(a)?;
                for key in parts.keys() {
                    if !matches!(
                        key.as_str(),
                        "LENGTH_UNIT"
                            | "NAMED_UNIT"
                            | "SI_UNIT"
                            | "SOLID_ANGLE_UNIT"
                            | "PLANE_ANGLE_UNIT"
                            | "CONVERSION_BASED_UNIT"
                            | "GEOMETRIC_REPRESENTATION_CONTEXT"
                            | "GLOBAL_UNIT_ASSIGNED_CONTEXT"
                            | "GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT"
                            | "REPRESENTATION_CONTEXT"
                            | "CHARACTERIZED_OBJECT"
                            | "CHARACTERIZED_REPRESENTATION"
                            | "DRAUGHTING_MODEL"
                            | "REPRESENTATION"
                    ) {
                        return Err(unsupported("complex representation or body"));
                    }
                }
                if let Some(rep) = parts.get("REPRESENTATION") {
                    if !parts.contains_key("DRAUGHTING_MODEL") {
                        return Err(unsupported("complex representation"));
                    }
                    drawing(&mut index, rep, limits)?;
                }
            }
            "PRODUCT"
            | "PRODUCT_DEFINITION"
            | "PRODUCT_DEFINITION_SHAPE"
            | "PRODUCT_CONTEXT"
            | "PRODUCT_DEFINITION_CONTEXT"
            | "PRODUCT_DEFINITION_FORMATION"
            | "PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE" => {
                // Both formation subtypes occupy the same place in the chain.
                let role = name.trim_end_matches("_WITH_SPECIFIED_SOURCE");
                if index.product_records.insert(role.to_owned(), id).is_some() {
                    return Err(unsupported("multiple product records for one role"));
                }
            }
            "TESSELLATED_SHAPE_REPRESENTATION" => {
                if index.root.replace(id).is_some() {
                    return Err(unsupported("multiple tessellated representations"));
                }
            }
            "TESSELLATED_SOLID" | "TESSELLATED_SHELL" => {
                index.bodies.insert(id);
            }
            "TRIANGULATED_FACE" | "COMPLEX_TRIANGULATED_FACE" => {
                index.faces.insert(id);
            }
            "TRIANGULATED_SURFACE_SET"
            | "COMPLEX_TRIANGULATED_SURFACE_SET"
            | "TESSELLATED_CURVE_SET"
            | "TESSELLATED_GEOMETRIC_SET" => {
                index.extras.insert(id);
            }
            "TESSELLATED_ANNOTATION_OCCURRENCE" => {
                let [_, _, item] = fields(a)?;
                index.annotations.push(reference(item)?);
            }
            "SHAPE_REPRESENTATION" => index.shapes.push(id),
            "DRAUGHTING_MODEL" => drawing(&mut index, a, limits)?,
            "MAPPED_ITEM" => {
                index.mapped.insert(id);
            }
            "REPRESENTATION_MAP" => {}
            "REPRESENTATION" => {
                let [_, items, _] = fields(a)?;
                for item in refs(items, limits)? {
                    if !matches!(
                        kind(entity(map, item)?).as_str(),
                        "CARTESIAN_POINT"
                            | "INTEGER_REPRESENTATION_ITEM"
                            | "MEASURE_REPRESENTATION_ITEM"
                            | "DESCRIPTIVE_REPRESENTATION_ITEM"
                    ) {
                        return Err(unsupported("additional representation"));
                    }
                }
            }
            "CONSTRUCTIVE_GEOMETRY_REPRESENTATION" => {
                let [_, items, _] = fields(a)?;
                for item in refs(items, limits)? {
                    match kind(entity(map, item)?).as_str() {
                        "AXIS2_PLACEMENT_3D" => {}
                        "TESSELLATED_SHELL" => {
                            index.supplemental.insert(item);
                        }
                        _ => return Err(unsupported("supplemental geometry")),
                    }
                }
            }
            "CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP"
            | "SHAPE_REPRESENTATION_RELATIONSHIP"
            | "SHAPE_DEFINITION_REPRESENTATION" => {}
            n if auxiliary(n) => {}
            _ => return Err(unsupported(&format!("unhandled entity #{id}"))),
        }
    }
    Ok(index)
}

fn annotation_sets(map: &Entities<'_>, index: &mut Index, limits: ImportLimits) -> Result<()> {
    let mut visited = HashSet::new();
    while let Some(id) = index.annotations.pop() {
        if !visited.insert(id) {
            continue;
        }
        if !index.extras.remove(&id) {
            return Err(unsupported("ambiguous annotation geometry"));
        }
        let e = entity(map, id)?;
        if kind(e) == "TESSELLATED_GEOMETRIC_SET" {
            let [_, items] = fields(attrs(e))?;
            index.annotations.extend(refs(items, limits)?);
        }
    }
    if !index.extras.is_empty() {
        return Err(unsupported("unowned tessellation"));
    }
    Ok(())
}

// The presence of any product record commits the file to a complete,
// unique chain. Each hop must reach the record indexed for that role.
fn product_shape(map: &Entities<'_>, index: &Index) -> Result<Option<u64>> {
    let records = &index.product_records;
    if records.is_empty() {
        return Ok(None);
    }
    let &shape = records
        .get("PRODUCT_DEFINITION_SHAPE")
        .ok_or_else(|| unsupported("missing product shape"))?;
    let resolve = |slot: &str, role: &str| {
        let id = reference(slot)?;
        if records.get(role) != Some(&id) {
            return Err(unsupported("unresolved product ownership"));
        }
        entity(map, id)
    };
    let [_, _, definition] = fields(attrs(entity(map, shape)?))?;
    let [_, _, formation, context] = fields(attrs(resolve(definition, "PRODUCT_DEFINITION")?))?;
    let formation = resolve(formation, "PRODUCT_DEFINITION_FORMATION")?;
    let product = if formation
        .type_str()
        .eq_ignore_ascii_case("PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE")
    {
        fields::<4>(attrs(formation))?[2]
    } else {
        fields::<3>(attrs(formation))?[2]
    };
    let [_, _, _, contexts] = fields(attrs(resolve(product, "PRODUCT")?))?;
    let [product_context] = fields(inner(contexts)?)?;
    for (slot, role) in [
        (context, "PRODUCT_DEFINITION_CONTEXT"),
        (product_context, "PRODUCT_CONTEXT"),
    ] {
        let [_, application, _] = fields(attrs(resolve(slot, role)?))?;
        if kind(entity(map, reference(application)?)?) != "APPLICATION_CONTEXT" {
            return Err(unsupported("product application context"));
        }
    }
    Ok(Some(shape))
}

// A shape-aspect property may refer to an auxiliary shell also listed as
// constructive geometry. A product shape or an occurrence may not use it.
fn check_shapes(
    map: &Entities<'_>,
    index: &Index,
    part: &Part,
    ctx: u64,
    limits: ImportLimits,
) -> Result<()> {
    let owner_shape = product_shape(map, index)?;
    if owner_shape.is_none() && !index.shapes.is_empty() {
        return Err(unsupported("additional shapes without a product"));
    }
    let mut frames = HashSet::new();
    let mut aliases = HashSet::new();
    for &id in &index.shapes {
        let [_, items, context] = fields(attrs(entity(map, id)?))?;
        if reference(context)? != ctx {
            return Err(unsupported("multiple shape contexts"));
        }
        let items = refs(items, limits)?;
        if items.len() == 1 && (items[0] == part.body || index.supplemental.contains(&items[0])) {
            aliases.insert(id);
        } else if items.iter().all(|i| {
            map.get(i)
                .is_some_and(|e| e.type_str().eq_ignore_ascii_case("AXIS2_PLACEMENT_3D"))
        }) {
            frames.insert(id);
        } else {
            return Err(unsupported("additional shape geometry"));
        }
    }
    let mut product = None;
    let mut properties = HashSet::new();

    let mut linked = HashSet::new();
    let mut constructive = HashSet::new();
    for e in map.values() {
        match kind(e).as_str() {
            "SHAPE_ASPECT" => {
                let [_, _, shape, _] = fields(attrs(e))?;
                if Some(reference(shape)?) != owner_shape {
                    return Err(unsupported("unrelated shape aspect"));
                }
            }
            "PRODUCT_RELATED_PRODUCT_CATEGORY" => {
                let [_, _, members] = fields(attrs(e))?;
                let [member] = fields(inner(members)?)?;
                if index.product_records.get("PRODUCT") != Some(&reference(member)?) {
                    return Err(unsupported("unrelated product category"));
                }
            }
            "SHAPE_DEFINITION_REPRESENTATION" => {
                let [definition, rep] = fields(attrs(e))?;
                let id = reference(rep)?;
                let owner = reference(definition)?;
                if Some(owner) == owner_shape {
                    if product.replace(id).is_some() {
                        return Err(unsupported("multiple product shapes"));
                    }
                } else {
                    if !aliases.contains(&id) || owner_shape.is_none() {
                        return Err(unsupported("unresolved shape definition"));
                    }
                    // Check shared properties once. The scan checks every
                    // aspect against the unique product shape separately.
                    if properties.insert(owner) {
                        let property = entity(map, owner)?;
                        if kind(property) != "PROPERTY_DEFINITION" {
                            return Err(unsupported("shape alias owner"));
                        }
                        let [_, _, aspect] = fields(attrs(property))?;
                        if kind(entity(map, reference(aspect)?)?) != "SHAPE_ASPECT" {
                            return Err(unsupported("shape alias aspect"));
                        }
                    }
                }
            }
            "SHAPE_REPRESENTATION_RELATIONSHIP" => {
                let [_, _, a, b] = fields(attrs(e))?;
                let (a, b) = (reference(a)?, reference(b)?);
                let other = if a == part.representation {
                    b
                } else if b == part.representation {
                    a
                } else {
                    return Err(unsupported("unrelated shape relationship"));
                };
                if !frames.contains(&other) {
                    return Err(unsupported("additional shape relationship"));
                }
                linked.insert(other);
            }
            "CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP" => {
                let [_, _, frame, rep] = fields(attrs(e))?;
                constructive.insert((reference(frame)?, reference(rep)?));
            }
            "MAPPED_ITEM" => {
                let [_, map_id, placement] = fields(attrs(e))?;
                let mapping = entity(map, reference(map_id)?)?;
                if kind(mapping) != "REPRESENTATION_MAP"
                    || kind(entity(map, reference(placement)?)?) != "AXIS2_PLACEMENT_3D"
                {
                    return Err(unsupported("drawing occurrence"));
                }
            }
            "REPRESENTATION_MAP" => {
                let [_, rep] = fields(attrs(e))?;
                if !frames.contains(&reference(rep)?) {
                    return Err(unsupported("mapped body"));
                }
            }
            _ => {}
        }
    }
    if (owner_shape.is_some() && product.is_none())
        || product.is_some_and(|p| p != part.representation && !linked.contains(&p))
        || !index.mapped.is_subset(&index.drawing_items)
    {
        return Err(unsupported("unresolved product or occurrence"));
    }
    for (&id, e) in map {
        if kind(e) == "CONSTRUCTIVE_GEOMETRY_REPRESENTATION"
            && !product.is_some_and(|p| constructive.contains(&(p, id)))
        {
            return Err(unsupported("unrelated supplemental representation"));
        }
    }
    Ok(())
}

fn body_faces(e: &StepEntity<'_>, limits: ImportLimits) -> Result<Vec<u64>> {
    let [_, items, link] = fields(attrs(e))?;
    if link != "$" {
        return Err(unsupported("linked boundary"));
    }
    refs(items, limits)
}

pub(super) fn select(map: &Entities<'_>, limits: ImportLimits) -> Result<Part> {
    let mut index = index_entities(map, limits)?;
    annotation_sets(map, &mut index, limits)?;
    let representation = index
        .root
        .ok_or_else(|| unsupported("missing tessellated shape representation"))?;
    let [_, items, context] = fields(attrs(entity(map, representation)?))?;
    let ctx = reference(context)?;
    let [body] = fields(inner(items)?)?;
    let body = reference(body)?;
    if !index.bodies.remove(&body) || index.bodies != index.supplemental {
        return Err(unsupported("multiple or ambiguous bodies"));
    }
    let part = Part {
        representation,
        body,
        faces: body_faces(entity(map, body)?, limits)?,
        scale: length(map, ctx, limits)?,
    };
    check_shapes(map, &index, &part, ctx, limits)?;
    for face in &part.faces {
        if !index.faces.remove(face) {
            return Err(unsupported("expected triangulated face"));
        }
    }
    for id in index.supplemental {
        for face in body_faces(entity(map, id)?, limits)? {
            if !index.faces.remove(&face) {
                return Err(unsupported("shared or unknown supplemental face"));
            }
        }
    }
    if !index.faces.is_empty() {
        return Err(unsupported("unowned face"));
    }
    Ok(part)
}
