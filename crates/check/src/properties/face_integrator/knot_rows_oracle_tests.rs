//! Verbatim pre-change knot-aligned loop, used as a bit-identity oracle.
#![allow(
    clippy::unwrap_used,
    clippy::cast_precision_loss,
    clippy::too_many_lines
)]
use super::*;

#[test]
fn ruled_planar_patch_has_closed_form_volume_and_flux() {
    let ys = [0.0, 0.2, 0.55, 0.8, 1.0];
    let points = [0.0, 0.5, 1.0]
        .into_iter()
        .map(|x| ys.into_iter().map(|y| Point3::new(x, y, 2.0)).collect())
        .collect();
    let weights = [1.0, 0.7, 1.0]
        .into_iter()
        .map(|u| {
            [0.7, 1.2, 0.8, 1.1, 1.0]
                .into_iter()
                .map(|v| u * v)
                .collect()
        })
        .collect();
    let surface = NurbsSurface::new(
        2,
        1,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![0.0, 0.0, 0.2, 0.55, 0.8, 1.0, 1.0],
        points,
        weights,
    )
    .unwrap();
    for sign in [-1.0, 1.0] {
        let flux = Cell::new(None);
        let result = integrate_knot_aligned::<_, false>(
            &surface,
            (0.0, 1.0),
            (0.0, 1.0),
            IntegrationRule {
                order: 8,
                adaptive: None,
                knots: None,
                reference: Point3::new(1000.0, -300.0, 1.0),
                moments: MomentRequest::VolumeAreaAndFlux,
                ruled_guard: true,
                flux: Some(&flux),
                cone_apex: None,
                boundary: None,
            },
            sign,
            &UvTrim::new(None, &[], &[], true),
            PatchScale { u: 0.125, v: 0.025 },
            (surface.knots_u(), surface.knots_v()),
        )
        .unwrap()
        .unwrap();
        assert!((result.volume - sign / 3.0).abs() < 2e-12);
        assert!((flux.get().unwrap() - Vec3::new(0.0, 0.0, sign)).length() < 2e-12);
        assert!((result.area - 1.0).abs() < 2e-12);
    }
}

#[test]
fn discontinuous_linear_spans_decline_the_generator_certificate() {
    let surface =
        super::nurbs_rows_oracle_tests::surface(2, 1, &[0.3], &[0.2, 0.55, 0.55, 0.8], true);
    let mut topo = Topology::new();
    let wire = remus_topology::builder::make_polygon_wire(
        &mut topo,
        &[
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ],
        1e-7,
    )
    .unwrap();
    let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(surface)));
    assert!(
        integrate_ruled_guard_volume_about(&topo, face, 5, Point3::new(0.0, 0.0, 0.0))
            .unwrap()
            .is_none()
    );
}

#[test]
fn ruled_generators_agree_with_independent_tensor_quadrature() {
    use super::nurbs_rows_oracle_tests::{surface, trims};
    for rational in [false, true] {
        for u_knots in [&[][..], &[0.3, 0.7][..]] {
            let s = surface(2, 1, u_knots, &[0.2, 0.55, 0.8], rational);
            let scale = PatchScale {
                u: knot_axis_patch_scale(s.knots_u(), s.domain_u()),
                v: knot_axis_patch_scale(s.knots_v(), s.domain_v()),
            };
            for (label, uv) in trims().into_iter().filter(|(_, uv)| !uv.u_periodic) {
                for order in [3, 5, 8] {
                    let old_flux = Cell::new(None);
                    let new_flux = Cell::new(None);
                    let rule = IntegrationRule {
                        order,
                        adaptive: None,
                        knots: Some((s.knots_u(), s.knots_v())),
                        reference: Point3::new(0.13, -0.27, 0.41),
                        moments: MomentRequest::VolumeAreaAndFlux,
                        ruled_guard: false,
                        flux: Some(&old_flux),
                        cone_apex: None,
                        boundary: None,
                    };
                    let trim = UvTrim::boundary_of(&uv);
                    let old = integrate_knot_aligned_reference::<_, false>(
                        &s,
                        (0.0, 1.0),
                        (0.0, 1.0),
                        rule,
                        -1.0,
                        &trim,
                        scale,
                        (s.knots_u(), s.knots_v()),
                        Some(12),
                    )
                    .unwrap()
                    .unwrap();
                    let new = integrate_knot_aligned::<_, false>(
                        &s,
                        (0.0, 1.0),
                        (0.0, 1.0),
                        IntegrationRule {
                            ruled_guard: true,
                            flux: Some(&new_flux),
                            ..rule
                        },
                        -1.0,
                        &trim,
                        scale,
                        (s.knots_u(), s.knots_v()),
                    )
                    .unwrap()
                    .unwrap();
                    // The band-local breaks place the `u` windows differently
                    // from the verbatim reference, so the two agree to their
                    // quadrature error, not their rounding: both are held to
                    // an order-20 reading (the Gauss table's highest) of the
                    // same trim.
                    let (truth, truth_flux) = truth_of(&s, rule, &trim, scale);
                    // Below the kernel's orders (5 and 8) the verbatim
                    // reference was refined incidentally by every trim
                    // vertex; the band-local reading is held to the rule's
                    // own error on the untrimmed patch instead.
                    let coarse = if order < 5 {
                        // The volume's own error.
                        4.0 * untrimmed_errors(&s, rule, scale)[1]
                    } else {
                        0.0
                    };
                    let allowance = 2e-11 * old.area.max(1.0) + coarse;
                    assert!(
                        (new.volume - truth.volume).abs()
                            <= 16.0 * (old.volume - truth.volume).abs() + allowance,
                        "{label}, order {order}: {} vs {} (truth {})",
                        old.volume,
                        new.volume,
                        truth.volume
                    );
                    let (old_flux, new_flux) = (old_flux.get().unwrap(), new_flux.get().unwrap());
                    assert!(
                        (new_flux - truth_flux).length()
                            <= 16.0 * (old_flux - truth_flux).length() + allowance,
                        "{label}, order {order}"
                    );
                    // The ruled generator certificate never grows the closure
                    // denominator over the same breaks read without it.
                    let plain = integrate_knot_aligned::<_, false>(
                        &s,
                        (0.0, 1.0),
                        (0.0, 1.0),
                        IntegrationRule { flux: None, ..rule },
                        -1.0,
                        &trim,
                        scale,
                        (s.knots_u(), s.knots_v()),
                    )
                    .unwrap()
                    .unwrap();
                    assert!(
                        new.area <= plain.area + allowance,
                        "closure denominator must not grow"
                    );
                }
            }
        }
    }
}

#[test]
fn knot_aligned_rows_match_the_verbatim_reference() {
    use super::nurbs_rows_oracle_tests::{contribution_bits, surface, surfaces, trims};
    let reference = Point3::new(0.13, -0.27, 0.41);
    let (mut cases, mut banded_cases) = (0, 0);
    let multi_span = surface(
        3,
        3,
        &[0.45],
        &[0.1, 0.24, 0.32, 0.51, 0.67, 0.81, 0.93],
        true,
    );
    for (label, surface) in surfaces()
        .into_iter()
        .chain([("many distinct v spans", multi_span)])
    {
        let scale = PatchScale {
            u: knot_axis_patch_scale(surface.knots_u(), surface.domain_u()),
            v: knot_axis_patch_scale(surface.knots_v(), surface.domain_v()),
        };
        // Carriers with no band whose area density is proven tame (rational
        // ones among them) keep the global breaks, bit for bit.
        let banded = any_band_proven(&surface);
        // The rule's own error on the untrimmed patch, read once per
        // surface for the orders below the kernel's.
        let mut untrimmed = Vec::new();
        if banded {
            for order in [1, 3] {
                for volume_only in [false, true] {
                    let rule = IntegrationRule {
                        order,
                        adaptive: None,
                        knots: Some((surface.knots_u(), surface.knots_v())),
                        reference,
                        moments: MomentRequest::for_flux(volume_only),
                        ruled_guard: false,
                        flux: None,
                        cone_apex: None,
                        boundary: None,
                    };
                    untrimmed.push((
                        (order, volume_only),
                        untrimmed_errors(&surface, rule, scale),
                    ));
                }
            }
        }
        for (trim_label, uv) in trims() {
            // The order-20 readings depend on the request, not the order:
            // read once per trim for each.
            let mut truths: [Option<(FaceContribution, Vec3)>; 2] = [None, None];
            for order in [1, 3, 5, 8] {
                for volume_only in [false, true] {
                    let old_flux = Cell::new(None);
                    let new_flux = Cell::new(None);
                    let rule = IntegrationRule {
                        order,
                        adaptive: None,
                        knots: Some((surface.knots_u(), surface.knots_v())),
                        reference,
                        moments: MomentRequest::for_flux(volume_only),
                        ruled_guard: false,
                        flux: Some(&old_flux),
                        cone_apex: None,
                        boundary: None,
                    };
                    let trim = UvTrim::boundary_of(&uv);
                    let old = integrate_knot_aligned_reference::<_, false>(
                        &surface,
                        (0.0, 1.0),
                        (0.0, 1.0),
                        rule,
                        -1.0,
                        &trim,
                        scale,
                        (surface.knots_u(), surface.knots_v()),
                        None,
                    )
                    .unwrap();
                    let new = integrate_knot_aligned::<_, false>(
                        &surface,
                        (0.0, 1.0),
                        (0.0, 1.0),
                        IntegrationRule {
                            flux: Some(&new_flux),
                            ..rule
                        },
                        -1.0,
                        &trim,
                        scale,
                        (surface.knots_u(), surface.knots_v()),
                    )
                    .unwrap();
                    if !volume_only {
                        let signed = integrate_knot_aligned::<_, false>(
                            &surface,
                            (0.0, 1.0),
                            (0.0, 1.0),
                            IntegrationRule {
                                moments: MomentRequest::SignedVolume,
                                flux: None,
                                ..rule
                            },
                            -1.0,
                            &trim,
                            scale,
                            (surface.knots_u(), surface.knots_v()),
                        )
                        .unwrap();
                        assert_eq!(
                            signed.map(|c| c.volume.to_bits()),
                            new.as_ref().map(|c| c.volume.to_bits()),
                            "{label}, {trim_label}, signed volume order {order}"
                        );
                    }
                    if banded {
                        // Interior `v` knots: each knot band reads its own
                        // `u` breaks, a subset of the verbatim reference's
                        // global ones, so the two agree to their quadrature
                        // error. Both are held to an order-20 reading, on
                        // every field of the contribution.
                        let (old, new) = (old.as_ref().unwrap(), new.as_ref().unwrap());
                        let (truth, truth_flux) = truths[usize::from(volume_only)]
                            .get_or_insert_with(|| truth_of(&surface, rule, &trim, scale))
                            .clone();
                        let allowance = 2e-11 * truth.area.abs().max(1.0);
                        // Below the kernel's orders (5 and 8; order 3 reads
                        // only the volume, as the measure's convergence
                        // guard) a field is also allowed four times the
                        // rule's own error on the untrimmed patch, as the
                        // ruled-generator oracle is.
                        let coarse = untrimmed
                            .iter()
                            .find(|(key, _)| *key == (order, volume_only))
                            .map_or([0.0; 14], |(_, errors)| errors.map(|e| 4.0 * e));
                        let within = |new: f64, old: f64, exact: f64, coarse: f64| {
                            (new - exact).abs() <= 16.0 * (old - exact).abs() + allowance + coarse
                        };
                        let context = format!(
                            "{label}, {trim_label}, order {order}, volume_only {volume_only}"
                        );
                        let fields =
                            |c: &FaceContribution| contribution_bits(c).map(f64::from_bits);
                        let (new_fields, old_fields) = (fields(new), fields(old));
                        // Fields a request leaves unread are zero on both
                        // sides, which `within` admits.
                        for (field, exact) in fields(&truth).into_iter().enumerate() {
                            let (n, o) = (new_fields[field], old_fields[field]);
                            assert!(
                                within(n, o, exact, coarse[field]),
                                "{context}: field {field}: new {n:e} old {o:e} exact {exact:e}"
                            );
                        }
                        let (old_flux, new_flux) =
                            (old_flux.get().unwrap(), new_flux.get().unwrap());
                        assert!(
                            (new_flux - truth_flux).length()
                                <= 16.0 * (old_flux - truth_flux).length() + allowance,
                            "{context}: flux"
                        );
                        banded_cases += 1;
                    } else {
                        assert_eq!(
                            old.as_ref().map(contribution_bits),
                            new.as_ref().map(contribution_bits),
                            "{label}, {trim_label}, order {order}, volume_only {volume_only}"
                        );
                        assert_eq!(
                            old_flux.get().map(|v| v.0.map(f64::to_bits)),
                            new_flux.get().map(|v| v.0.map(f64::to_bits))
                        );
                    }
                    cases += usize::from(old.is_some());
                }
            }
        }
    }
    assert!(cases >= 100, "the knot-aligned path must run: {cases}");
    // Proven-tame carriers with interior `v` knots (the others are held to
    // the reference bit for bit instead).
    assert!(
        banded_cases >= 30,
        "the knot bands must run: {banded_cases}"
    );
}
/// The error of `rule`'s order in every field of the contribution on the
/// whole, untrimmed parameter square, against its order-20 reading: the
/// rule's own error with no trim vertex to refine it.
fn untrimmed_errors(
    surface: &NurbsSurface,
    rule: IntegrationRule<'_>,
    scale: PatchScale,
) -> [f64; 14] {
    let square = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
        .map(|(u, v)| Point2::new(u, v))
        .to_vec();
    let uv = FaceUv {
        boundary: UvLoop::new(square, false, false),
        pockets: Vec::new(),
        bands: Vec::new(),
        u_periodic: false,
        hole_vs: Vec::new(),
        seamless_outer: false,
    };
    let trim = UvTrim::boundary_of(&uv);
    let read = |order| {
        integrate_knot_aligned_reference::<_, false>(
            surface,
            (0.0, 1.0),
            (0.0, 1.0),
            IntegrationRule {
                order,
                flux: None,
                ..rule
            },
            -1.0,
            &trim,
            scale,
            (surface.knots_u(), surface.knots_v()),
            None,
        )
        .unwrap()
        .unwrap()
    };
    let fields = |c: &FaceContribution| {
        super::nurbs_rows_oracle_tests::contribution_bits(c).map(f64::from_bits)
    };
    let (coarse, fine) = (fields(&read(rule.order)), fields(&read(20)));
    std::array::from_fn(|k| (coarse[k] - fine[k]).abs())
}

/// An order-20 reading (the Gauss table's highest) of the verbatim
/// reference, with its flux: far below
/// the quadrature error of every order the oracles compare.
fn truth_of(
    surface: &NurbsSurface,
    rule: IntegrationRule<'_>,
    trim: &UvTrim<'_>,
    scale: PatchScale,
) -> (FaceContribution, Vec3) {
    let flux = Cell::new(None);
    let truth = integrate_knot_aligned_reference::<_, false>(
        surface,
        (0.0, 1.0),
        (0.0, 1.0),
        IntegrationRule {
            order: 20,
            ruled_guard: false,
            flux: Some(&flux),
            ..rule
        },
        -1.0,
        trim,
        scale,
        (surface.knots_u(), surface.knots_v()),
        None,
    )
    .unwrap()
    .unwrap();
    (truth, flux.get().unwrap())
}

#[allow(clippy::too_many_arguments, clippy::cast_precision_loss)]
fn integrate_knot_aligned_reference<S: ParametricSurface, const AREA_ONLY: bool>(
    surface: &S,
    u_range: (f64, f64),
    v_range: (f64, f64),
    rule: IntegrationRule<'_>,
    sign: f64,
    trim: &UvTrim<'_>,
    scale: PatchScale,
    knots: (&[f64], &[f64]),
    v_order: Option<usize>,
) -> Result<Option<FaceContribution>, CheckError> {
    let knots_u = interior_knots(knots.0, u_range);
    let knots_v = interior_knots(knots.1, v_range);
    if knots_u.is_empty() && knots_v.is_empty() {
        return Ok(None);
    }
    let splits = trim.splits_domain();
    let mut breaks = if splits {
        trim.u_breaks(u_range)
    } else {
        vec![u_range.0, u_range.1]
    };
    // Every `u` interval is at least one cell, so the breaks are held to the
    // cap before any is sorted or integrated.
    breaks.extend_from_slice(&knots_u);
    if splits {
        let room = MAX_KNOT_ALIGNED_CELLS.saturating_sub(breaks.len());
        let Some(crossings) = trim.knot_crossing_breaks(u_range, &knots_v, room) else {
            return knot_axis::retry::<_, AREA_ONLY>(
                surface,
                (u_range, v_range),
                rule,
                sign,
                trim,
                scale,
            );
        };
        breaks.extend(crossings);
    }
    if breaks.len() > MAX_KNOT_ALIGNED_CELLS {
        return knot_axis::retry::<_, AREA_ONLY>(
            surface,
            (u_range, v_range),
            rule,
            sign,
            trim,
            scale,
        );
    }
    breaks.compact_sort_by(f64::total_cmp);
    breaks.dedup();

    let cell_u = knot_aligned_cell(u_range, scale.u);
    let cell_v = knot_aligned_cell(v_range, scale.v);
    let gauss_pts = gauss_legendre_points(rule.order);
    let gauss_v = gauss_legendre_points(v_order.unwrap_or(rule.order));
    let budget = MAX_KNOT_ALIGNED_CELLS.saturating_mul(gauss_pts.len());
    let mut acc = Accumulator {
        moments: rule.moments,
        ..Accumulator::default()
    };
    let mut scratch = DerivativeScratch::new();
    let (mut cuts, mut spans) = (Vec::new(), Vec::new());
    // Gauss lines integrated so far, each one `v` sub-cell at one `u`
    // abscissa: `order` of them make one tensor cell.
    // Every interval is integrated, however narrow: no width floor is safe,
    // since the parameter speed is unbounded (a narrow knot span, a steep
    // rational weight), and a sliver costs only its own Gauss lines. The
    // breaks are distinct after `dedup`, so none is empty.
    // Count before evaluating: a refusal after a partial integral otherwise
    // spends the entire cap again on every validation of the same carrier.
    // Both passes use identical abscissas, trim spans and budget arithmetic;
    // the admitted pass retains its original sample/accumulation order.
    for preflight in [true, false] {
        let mut lines = 0usize;
        for w in breaks.windows(2) {
            let (u0, u1) = (w[0], w[1]);
            let nu = knot_aligned_cells(u1 - u0, cell_u);
            let du_patch = (u1 - u0) / nu as f64;
            let u_scale = du_patch / 2.0;
            for iu in 0..nu {
                let u_mid = du_patch.fma(iu as f64, u0) + u_scale;
                for gpu in gauss_pts {
                    let u = u_scale.fma(gpu.x, u_mid);
                    if splits {
                        trim.v_spans_into(u, v_range, &mut cuts, &mut spans);
                    } else {
                        spans.clear();
                        spans.push((v_range.0.min(v_range.1), v_range.0.max(v_range.1)));
                    }
                    for &(a, b) in &spans {
                        let first = knots_v.partition_point(|&k| k <= a);
                        let last = knots_v.partition_point(|&k| k < b);
                        let inner = knots_v.get(first..last).unwrap_or(&[]);
                        let lows = std::iter::once(a).chain(inner.iter().copied());
                        let highs = inner.iter().copied().chain(std::iter::once(b));
                        for (p0, p1) in lows.zip(highs) {
                            let nv = knot_aligned_cells(p1 - p0, cell_v);
                            lines = lines.saturating_add(nv);
                            if lines > budget {
                                return knot_axis::retry::<_, AREA_ONLY>(
                                    surface,
                                    (u_range, v_range),
                                    rule,
                                    sign,
                                    trim,
                                    scale,
                                );
                            }
                            if preflight {
                                continue;
                            }
                            let dv_patch = (p1 - p0) / nv as f64;
                            let v_scale = dv_patch / 2.0;
                            for iv in 0..nv {
                                let v_mid = dv_patch.fma(iv as f64, p0) + v_scale;
                                for gpv in gauss_v {
                                    let v = v_scale.fma(gpv.x, v_mid);
                                    acc.add::<_, AREA_ONLY>(
                                        surface,
                                        u,
                                        v,
                                        gpu.w * gpv.w * u_scale * v_scale,
                                        rule.reference,
                                        &mut scratch,
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    if !AREA_ONLY {
        rule.record_flux(acc.flux(sign));
    }
    Ok(Some(acc.finish(sign)))
}

#[test]
fn knot_band_breaks_are_a_subset_of_the_global_breaks() {
    use super::nurbs_rows_oracle_tests::{surface, surfaces, trims};
    // Each band's `u` breaks are a subset of the global ones, so a band reads
    // no more `u` abscissae than the verbatim reference.
    let multi_span = surface(
        3,
        3,
        &[0.45],
        &[0.1, 0.24, 0.32, 0.51, 0.67, 0.81, 0.93],
        true,
    );
    let mut banded = 0;
    for (label, surface) in surfaces()
        .into_iter()
        .chain([("many distinct v spans", multi_span)])
    {
        let knots_u = interior_knots(surface.knots_u(), (0.0, 1.0));
        let knots_v = interior_knots(surface.knots_v(), (0.0, 1.0));
        for (trim_label, uv) in trims() {
            let trim = UvTrim::boundary_of(&uv);
            let splits = trim.splits_domain();
            let args = (
                &trim,
                splits,
                (0.0, 1.0),
                (0.0, 1.0),
                knots_u.as_slice(),
                knots_v.as_slice(),
            );
            let global = global_knot_band(args.0, args.1, args.2, args.3, args.4, args.5).unwrap();
            let Some(bands) = knot_bands(args.0, args.1, args.2, args.3, args.4, args.5) else {
                assert!(knots_v.is_empty() || !splits, "{label}, {trim_label}");
                continue;
            };
            banded += 1;
            assert_eq!(bands.len(), knots_v.len() + 1, "{label}, {trim_label}");
            let mut lo = 0.0;
            for band in &bands {
                assert_eq!(
                    band.v.0.to_bits(),
                    f64::to_bits(lo),
                    "{label}, {trim_label}: bands tile v"
                );
                lo = band.v.1;
                for b in &band.breaks {
                    assert!(
                        global.breaks.iter().any(|g| g.to_bits() == b.to_bits()),
                        "{label}, {trim_label}: band {:?} break {b} is not a global break",
                        band.v
                    );
                }
            }
            assert_eq!(
                lo.to_bits(),
                1.0f64.to_bits(),
                "{label}, {trim_label}: bands tile v"
            );
            // A band window is a union of global windows and the cell count is
            // subadditive, so no band reads more `u` abscissae.
            let cell_u = knot_aligned_cell(
                (0.0, 1.0),
                knot_axis_patch_scale(surface.knots_u(), surface.domain_u()),
            );
            let rows = |breaks: &[f64]| {
                breaks
                    .windows(2)
                    .map(|w| knot_aligned_cells(w[1] - w[0], cell_u))
                    .sum::<usize>()
            };
            for band in &bands {
                assert!(
                    rows(&band.breaks) <= rows(&global.breaks),
                    "{label}, {trim_label}: rows"
                );
            }
        }
    }
    assert!(banded >= 10, "the knot bands must be built: {banded}");
}

/// Each band's breaks and segment count, read band by band from the whole
/// trim: the one-pass builder's specification.
fn band_by_band(
    margin: f64,
    trim: &UvTrim<'_>,
    u_range: (f64, f64),
    band: (f64, f64),
    knots_u: &[f64],
) -> (Vec<u64>, usize) {
    let tau = std::f64::consts::TAU;
    let shifts: &[f64] = if trim.u_periodic {
        &[0.0, tau, -tau]
    } else {
        &[0.0]
    };
    let mut breaks = vec![u_range.0, u_range.1];
    breaks.extend_from_slice(knots_u);
    let mut segments = 0;
    let mut push = |u: f64| {
        for &shift in shifts {
            if u + shift > u_range.0 && u + shift < u_range.1 {
                breaks.push(u + shift);
            }
        }
    };
    let loops = trim
        .outer
        .into_iter()
        .chain(trim.pockets)
        .map(|l| (l, false))
        .chain(trim.bands.iter().map(|l| (l, true)));
    for (l, wraps) in loops {
        for p in &l.points {
            // Within `margin` of the closed band.
            if band.1 >= p.y() - margin && band.0 <= p.y() + margin {
                push(p.x());
            }
        }
        if l.points.len() < 2 {
            continue;
        }
        for i in 0..l.points.len() {
            let (a, b) = l.crossing_segment(i, wraps);
            let (v_lo, v_hi) = (a.y().min(b.y()), a.y().max(b.y()));
            if !(v_hi < band.0 || v_lo > band.1) {
                segments += 1;
            }
            for k in [band.0, band.1] {
                if k > v_lo && k < v_hi {
                    let t = (k - a.y()) / (b.y() - a.y());
                    push((b.x() - a.x()).fma(t, a.x()));
                }
            }
        }
    }
    breaks.sort_by(f64::total_cmp);
    breaks.dedup();
    (breaks.into_iter().map(f64::to_bits).collect(), segments)
}

#[test]
fn one_pass_knot_bands_match_a_band_by_band_scan() {
    use super::nurbs_rows_oracle_tests::{surface, surfaces, trims};
    let multi_span = surface(
        3,
        3,
        &[0.45],
        &[0.1, 0.24, 0.32, 0.51, 0.67, 0.81, 0.93],
        true,
    );
    // Vertices exactly on the knots `v = 0.3` and `0.7`, and a segment
    // running along one.
    let on_knots = FaceUv {
        boundary: UvLoop::new(
            [(0.1, 0.3), (0.6, 0.3), (0.9, 0.7), (0.5, 0.9), (0.2, 0.7)]
                .map(|(u, v)| Point2::new(u, v))
                .to_vec(),
            false,
            false,
        ),
        pockets: Vec::new(),
        bands: Vec::new(),
        u_periodic: false,
        hole_vs: Vec::new(),
        seamless_outer: false,
    };
    let mut compared = 0;
    for (label, surface) in surfaces()
        .into_iter()
        .chain([("many distinct v spans", multi_span)])
    {
        let knots_u = interior_knots(surface.knots_u(), (0.0, 1.0));
        let knots_v = interior_knots(surface.knots_v(), (0.0, 1.0));
        for (trim_label, uv) in trims().into_iter().chain([("on knots", on_knots.clone())]) {
            let trim = UvTrim::boundary_of(&uv);
            let Some(bands) = knot_bands(
                &trim,
                trim.splits_domain(),
                (0.0, 1.0),
                (0.0, 1.0),
                &knots_u,
                &knots_v,
            ) else {
                continue;
            };
            for band in &bands {
                let (breaks, segments) = band_by_band(4e-12, &trim, (0.0, 1.0), band.v, &knots_u);
                assert_eq!(
                    band.breaks.iter().map(|b| b.to_bits()).collect::<Vec<_>>(),
                    breaks,
                    "{label}, {trim_label}, {:?}",
                    band.v
                );
                assert_eq!(
                    band.segments,
                    Some(segments),
                    "{label}, {trim_label}, {:?}",
                    band.v
                );
                compared += 1;
            }
        }
    }
    assert!(compared >= 50, "bands compared: {compared}");
}

/// A face only a little over 2e-12 tall in `v`, crossing the knot
/// `v = 0.5` with 2⁻⁴² of its height above it, plus a 2⁻⁴⁴ wide leg up to
/// `v = 1`: the part above the knot is under the width threshold of its own
/// band, though not of the window. Clipping the window's spans to each band
/// keeps it, as the global rule does (review of #2191: cutting spans in the
/// band alone dropped about 11 % of the area).
#[test]
fn a_sliver_across_a_knot_keeps_its_part_in_each_band() {
    use super::nurbs_rows_oracle_tests::surface;
    let s = surface(1, 1, &[], &[0.5], false);
    let (low, high, leg) = (
        0.5 - 2f64.powi(-39),
        0.5 + 2f64.powi(-42),
        1.0 - 2f64.powi(-44),
    );
    let uv = FaceUv {
        boundary: UvLoop::new(
            [
                (0.0, low),
                (1.0, low),
                (1.0, 1.0),
                (leg, 1.0),
                (leg, high),
                (0.0, high),
            ]
            .map(|(u, v)| Point2::new(u, v))
            .to_vec(),
            false,
            false,
        ),
        pockets: Vec::new(),
        bands: Vec::new(),
        u_periodic: false,
        hole_vs: Vec::new(),
        seamless_outer: false,
    };
    assert_matches_global_rule(&s, &uv);
}

/// The reviewer's second sliver (re-check of #2191): a strip 2⁻⁴⁰ below and
/// 2⁻⁴⁵ above the knot `v = 0.5`, under the window's width threshold except
/// where a narrow rise above the knot (to 2⁻³⁹) lifts it over. Whether the
/// strip below the knot is kept depends on the rise's vertices, which lie in
/// the band above; the band below must break at them too, or its abscissae
/// miss the kept piece entirely.
#[test]
fn a_rise_above_a_knot_breaks_the_band_below_it() {
    use super::nurbs_rows_oracle_tests::surface;
    let s = surface(1, 1, &[], &[0.5], false);
    let (low, top, peak) = (
        0.5 - 2f64.powi(-40),
        0.5 + 2f64.powi(-45),
        0.5 + 2f64.powi(-39),
    );
    let uv = FaceUv {
        boundary: UvLoop::new(
            [
                (0.0, low),
                (1.0, low),
                (1.0, top),
                (0.2501, top),
                (0.25, peak),
                (0.2499, top),
                (0.0, top),
            ]
            .map(|(u, v)| Point2::new(u, v))
            .to_vec(),
            false,
            false,
        ),
        pockets: Vec::new(),
        bands: Vec::new(),
        u_periodic: false,
        hole_vs: Vec::new(),
        seamless_outer: false,
    };
    assert_matches_global_rule(&s, &uv);
}

/// The banded rule reads `uv` on `s` (it must take the band path) within a
/// millionth of the verbatim global rule's area, which is positive.
fn assert_matches_global_rule(s: &NurbsSurface, uv: &FaceUv) {
    let (old, new) = global_and_banded_areas(s, uv);
    assert!(old > 0.0);
    assert!((new - old).abs() <= 1e-6 * old, "{new} vs {old}");
}

/// The area of `uv` on `s` at order 5 by the verbatim global rule and by
/// the banded rule, which it must take.
fn global_and_banded_areas(s: &NurbsSurface, uv: &FaceUv) -> (f64, f64) {
    let trim = UvTrim::boundary_of(uv);
    let knots_u = interior_knots(s.knots_u(), (0.0, 1.0));
    let knots_v = interior_knots(s.knots_v(), (0.0, 1.0));
    assert!(
        knot_bands(
            &trim,
            trim.splits_domain(),
            (0.0, 1.0),
            (0.0, 1.0),
            &knots_u,
            &knots_v
        )
        .is_some(),
        "the band path must run"
    );
    let scale = PatchScale {
        u: knot_axis_patch_scale(s.knots_u(), s.domain_u()),
        v: knot_axis_patch_scale(s.knots_v(), s.domain_v()),
    };
    let rule = IntegrationRule {
        order: 5,
        adaptive: None,
        knots: Some((s.knots_u(), s.knots_v())),
        reference: Point3::new(0.13, -0.27, 0.41),
        moments: MomentRequest::VolumeAreaAndFlux,
        ruled_guard: false,
        flux: None,
        cone_apex: None,
        boundary: None,
    };
    let old = integrate_knot_aligned_reference::<_, false>(
        s,
        (0.0, 1.0),
        (0.0, 1.0),
        rule,
        -1.0,
        &trim,
        scale,
        (s.knots_u(), s.knots_v()),
        None,
    )
    .unwrap()
    .unwrap();
    let new = integrate_knot_aligned::<_, false>(
        s,
        (0.0, 1.0),
        (0.0, 1.0),
        rule,
        -1.0,
        &trim,
        scale,
        (s.knots_u(), s.knots_v()),
    )
    .unwrap()
    .unwrap();
    (old.area, new.area)
}

/// The second re-check's rise (#2191): a strip 1e-13 below and 5e-14 above
/// the knot `v = 0.5`, under the width threshold (1e-12 of the window)
/// except where a narrow rise to 4.1e-12 above the knot lifts it over. The
/// rise's peak lies past the band margin, so the band below does not break
/// at it. Neither rule breaks where the strip crosses the threshold, so both
/// read that jump to their own quadrature error; on an affine patch (area
/// element 1) the thresholded area is known in closed form, and the banded
/// reading is no further from it than the global one (3.3 % against 3.9 %;
/// 3.4 % against 11.6 % below the knot).
#[test]
fn a_rise_past_the_margin_reads_no_worse_than_the_global_rule() {
    // (u, v) -> (u, v, 0): degree one, the knot `v = 0.5` interior.
    let s = NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![0.0, 0.0, 0.5, 1.0, 1.0],
        (0..2)
            .map(|i| {
                (0..3)
                    .map(|j| Point3::new(f64::from(i), 0.5 * f64::from(j), 0.0))
                    .collect()
            })
            .collect(),
        vec![vec![1.0; 3]; 2],
    )
    .unwrap();
    let (low, top, peak) = (0.5 - 1e-13, 0.5 + 5e-14, 0.5 + 4.1e-12);
    let (left, middle, right) = (0.2499, 0.25, 0.2501);
    let uv = FaceUv {
        boundary: UvLoop::new(
            [
                (0.0, low),
                (1.0, low),
                (1.0, top),
                (right, top),
                (middle, peak),
                (left, top),
                (0.0, top),
            ]
            .map(|(u, v)| Point2::new(u, v))
            .to_vec(),
            false,
            false,
        ),
        pockets: Vec::new(),
        bands: Vec::new(),
        u_periodic: false,
        hole_vs: Vec::new(),
        seamless_outer: false,
    };
    // The strip's width rises linearly from `w0` to `wp` across each flank
    // of the rise and is kept where it passes the threshold.
    let (w0, wp, eps) = (top - low, peak - low, 1e-12);
    let from = (eps - w0) / (wp - w0);
    let flank = middle - left;
    let exact = 2.0 * flank * (w0 * (1.0 - from) + (wp - w0) * (1.0 - from * from) / 2.0);
    let (old, new) = global_and_banded_areas(&s, &uv);
    let (old_error, new_error) = ((old - exact).abs(), (new - exact).abs());
    assert!(
        new_error <= old_error,
        "banded {new:e}, global {old:e}, exact {exact:e}"
    );
    assert!(
        new_error <= 0.05 * exact,
        "banded {new:e}, global {old:e}, exact {exact:e}"
    );
}

/// Every band holds the window's ends and the `u` knots, so 4,096 bands over
/// 4,095 `u` knots pass the break cap before any trim is read: the builder
/// refuses before storing any of them (re-check of #2191).
#[test]
fn knot_bands_refuse_past_the_cap_before_allocating_them() {
    let uv = FaceUv {
        boundary: UvLoop::new(
            [(0.1, 0.1), (0.9, 0.1), (0.9, 0.9), (0.1, 0.9)]
                .map(|(u, v)| Point2::new(u, v))
                .to_vec(),
            false,
            false,
        ),
        ..FaceUv::default()
    };
    let trim = UvTrim::boundary_of(&uv);
    #[allow(clippy::cast_precision_loss)]
    let knots = |n: usize| (1..n).map(|k| k as f64 / n as f64).collect::<Vec<_>>();
    let edges: Vec<f64> = std::iter::once(0.0)
        .chain(knots(4096))
        .chain(std::iter::once(1.0))
        .collect();
    assert_eq!(edges.len() - 1, 4096);
    BAND_ENTRIES_STORED.with(|c| c.set(0));
    assert!(
        trim.banded_u_breaks(
            (0.0, 1.0),
            &edges,
            &knots(4096),
            0.0,
            MAX_KNOT_ALIGNED_CELLS
        )
        .is_none()
    );
    assert_eq!(BAND_ENTRIES_STORED.with(std::cell::Cell::get), 0);
}

/// 200 `v` knots packed within the margin of each other and a trim edge of
/// 60 vertices just above them (second re-check of #2191): the bands
/// themselves fit the cap, but each vertex lands in every band of the
/// cluster, 12,000 entries. The builder refuses without storing past the cap.
#[test]
fn widened_vertices_are_charged_before_they_are_stored() {
    #[allow(clippy::cast_precision_loss)]
    let mut points: Vec<Point2> = (0..60)
        .map(|k| Point2::new(0.1 + 0.8 * k as f64 / 59.0, 0.125 + 1e-14))
        .collect();
    points.extend([Point2::new(0.9, 0.9), Point2::new(0.1, 0.9)]);
    let uv = FaceUv {
        boundary: UvLoop::new(points, false, false),
        ..FaceUv::default()
    };
    let trim = UvTrim::boundary_of(&uv);
    #[allow(clippy::cast_precision_loss)]
    let edges: Vec<f64> = std::iter::once(0.0)
        .chain((1..=200).rev().map(|k| 0.125 - f64::from(k) * 1e-15))
        .chain(std::iter::once(1.0))
        .collect();
    assert!(edges.windows(2).all(|w| w[0] < w[1]));
    let limit = 1000;
    BAND_ENTRIES_STORED.with(|c| c.set(0));
    assert!(
        trim.banded_u_breaks((0.0, 1.0), &edges, &[], 4e-12, limit)
            .is_none()
    );
    let stored = BAND_ENTRIES_STORED.with(std::cell::Cell::get);
    assert!(stored <= limit, "stored {stored} entries past the cap");
}

/// The second re-check's rational face (#2191): a degree-one carrier whose
/// `u` weights run 1 : 100 (`x = 100u / (1 + 99u)`, area density `x′`), one
/// `v` knot at 0.5, trimmed to `v = 0.51` with a step up to `v = 1` over
/// `0.015 < u < 0.06`. The step's vertices refine the steep weight variation
/// below the knot only through the global breaks: read band by band the
/// order-8 area moved by 1.6e-3. A rational carrier keeps the global breaks,
/// so the reading is the verbatim reference's bit for bit, within 1e-8 of
/// the closed form at order 8.
#[test]
fn a_rational_carrier_keeps_the_global_breaks() {
    let s = NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![0.0, 0.0, 0.5, 1.0, 1.0],
        (0..2)
            .map(|i| {
                [(0.0, 0.0), (0.5, 0.0), (0.5, 0.5)]
                    .iter()
                    .map(|&(y, z)| Point3::new(f64::from(i), y, z))
                    .collect()
            })
            .collect(),
        vec![vec![1.0; 3], vec![100.0; 3]],
    )
    .unwrap();
    let uv = FaceUv {
        boundary: UvLoop::new(
            [
                (0.0, 0.0),
                (1.0, 0.0),
                (1.0, 0.51),
                (0.06, 0.51),
                (0.06, 1.0),
                (0.015, 1.0),
                (0.015, 0.51),
                (0.0, 0.51),
            ]
            .map(|(u, v)| Point2::new(u, v))
            .to_vec(),
            false,
            false,
        ),
        pockets: Vec::new(),
        bands: Vec::new(),
        u_periodic: false,
        hole_vs: Vec::new(),
        seamless_outer: false,
    };
    let x = |u: f64| 100.0 * u / (1.0 + 99.0 * u);
    let exact = 0.51 + 0.49 * (x(0.06) - x(0.015));
    assert!(!any_band_proven(&s));
    assert_global_breaks_kept(&s, &uv, exact, 1e-8 * exact);
}

/// Whether `s` is polynomial with an interior `v` knot and a `v` knot band
/// of the unit window whose area density is proven tame: the faces
/// `integrate_knot_aligned` reads band by band.
fn any_band_proven(s: &NurbsSurface) -> bool {
    let knots_v = interior_knots(s.knots_v(), (0.0, 1.0));
    let edges: Vec<f64> = std::iter::once(0.0)
        .chain(knots_v.iter().copied())
        .chain(std::iter::once(1.0))
        .collect();
    !s.is_rational()
        && !knots_v.is_empty()
        && edges
            .windows(2)
            .any(|w| density_conditioned(s, (0.0, 1.0), (w[0], w[1])))
}

/// The third re-check's folded face (#2191): a polynomial biquadratic whose
/// `u` partial nearly vanishes at `u = 1/2`, so its area density is
/// `√((u − 1/2)² + 1e-8)`, trimmed with a notch above its `v` knot whose
/// vertex at `u = 1/2` refines the band below only through the global
/// breaks: read band by band the order-8 area moved by 1.8e-5. The density
/// is not proven tame, so the face keeps the global breaks bit for bit.
#[test]
fn a_folded_carrier_keeps_the_global_breaks() {
    let (y, z) = ([0.0, 0.25, 0.75, 1.0], [0.125, -0.125, 0.125]);
    let s = NurbsSurface::new(
        2,
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
        (0..3)
            .map(|i| {
                y.iter()
                    .map(|&y| Point3::new(f64::from(i) / 20000.0, y, z[i as usize]))
                    .collect()
            })
            .collect(),
        vec![vec![1.0; 4]; 3],
    )
    .unwrap();
    assert!(!any_band_proven(&s));
    let uv = FaceUv {
        boundary: UvLoop::new(
            [
                (0.0, 0.0),
                (1.0, 0.0),
                (1.0, 0.75),
                (0.5, 0.75),
                (0.5, 1.0),
                (0.0, 1.0),
                (0.0, 0.25),
                (1.0 / 9.0, 0.25),
                (1.0 / 9.0, 0.125),
                (0.0, 0.125),
            ]
            .map(|(u, v)| Point2::new(u, v))
            .to_vec(),
            false,
            false,
        ),
        pockets: Vec::new(),
        bands: Vec::new(),
        u_periodic: false,
        hole_vs: Vec::new(),
        seamless_outer: false,
    };
    // ∫ √((u − 1/2)² + c) du in closed form.
    let c = 1e-8_f64;
    let antiderivative = |u: f64| {
        let x = u - 0.5;
        let root = x.hypot(c.sqrt());
        0.5 * (x * root + c * (x + root).ln())
    };
    let integral = |a: f64, b: f64| antiderivative(b) - antiderivative(a);
    let exact = integral(0.0, 1.0) - integral(0.0, 1.0 / 9.0) / 8.0 - integral(0.5, 1.0) / 4.0;
    assert_global_breaks_kept(&s, &uv, exact, 1e-7);
}

/// `uv` on `s` reads as the verbatim reference bit for bit at orders 3, 5
/// and 8, and its order-8 area is within `tolerance` of `exact`.
fn assert_global_breaks_kept(s: &NurbsSurface, uv: &FaceUv, exact: f64, tolerance: f64) {
    let trim = UvTrim::boundary_of(uv);
    let scale = PatchScale {
        u: knot_axis_patch_scale(s.knots_u(), s.domain_u()),
        v: knot_axis_patch_scale(s.knots_v(), s.domain_v()),
    };
    for order in [3, 5, 8] {
        let rule = IntegrationRule {
            order,
            adaptive: None,
            knots: Some((s.knots_u(), s.knots_v())),
            reference: Point3::new(0.13, -0.27, 0.41),
            moments: MomentRequest::Full,
            ruled_guard: false,
            flux: None,
            cone_apex: None,
            boundary: None,
        };
        let old = integrate_knot_aligned_reference::<_, false>(
            s,
            (0.0, 1.0),
            (0.0, 1.0),
            rule,
            -1.0,
            &trim,
            scale,
            (s.knots_u(), s.knots_v()),
            None,
        )
        .unwrap()
        .unwrap();
        let new = integrate_knot_aligned::<_, false>(
            s,
            (0.0, 1.0),
            (0.0, 1.0),
            rule,
            -1.0,
            &trim,
            scale,
            (s.knots_u(), s.knots_v()),
        )
        .unwrap()
        .unwrap();
        assert_eq!(
            super::nurbs_rows_oracle_tests::contribution_bits(&new),
            super::nurbs_rows_oracle_tests::contribution_bits(&old),
            "order {order}"
        );
        if order == 8 {
            assert!(
                (new.area - exact).abs() <= tolerance,
                "{} vs {exact}",
                new.area
            );
        }
    }
}

/// Wherever `density_conditioned` passes a fixture carrier, its area density
/// sampled on a 33 × 33 grid of every knot span cell varies at most
/// `MAX_DENSITY_RATIO`-fold: the cone bound is a bound. The affine patch
/// passes; the folded and rational carriers of the re-checks do not.
#[test]
fn the_density_gate_bounds_the_sampled_density() {
    use super::nurbs_rows_oracle_tests::{surface, surfaces};
    let mut passed = 0;
    for (label, s) in surfaces().into_iter().chain([
        ("affine", surface(1, 1, &[], &[0.5], false)),
        (
            "bicubic, two v knots",
            surface(3, 3, &[0.4], &[0.3, 0.7], false),
        ),
    ]) {
        if !density_conditioned(&s, (0.0, 1.0), (0.0, 1.0)) {
            continue;
        }
        passed += 1;
        let distinct = |knots: &[f64]| {
            let mut k = knots.to_vec();
            k.dedup();
            k
        };
        let (ku, kv) = (distinct(s.knots_u()), distinct(s.knots_v()));
        for cu in ku.windows(2) {
            for cv in kv.windows(2) {
                let (mut lo, mut hi) = (f64::INFINITY, 0.0f64);
                for a in 0..=32 {
                    for b in 0..=32 {
                        let u = cu[0] + (cu[1] - cu[0]) * f64::from(a) / 32.0;
                        let v = cv[0] + (cv[1] - cv[0]) * f64::from(b) / 32.0;
                        let (su, sv) = s.partials(u, v);
                        let density = su.cross(sv).length();
                        lo = lo.min(density);
                        hi = hi.max(density);
                    }
                }
                assert!(
                    hi <= MAX_DENSITY_RATIO * lo,
                    "{label}: cell {cu:?} x {cv:?} density {lo:e}..{hi:e}"
                );
            }
        }
    }
    assert!(passed >= 2, "the gate must pass some carriers: {passed}");
}
