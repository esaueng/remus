//! Per-thread memo of [`super::solid_volume`] readings.
//!
//! A whole-body volume can cost a full tessellation (bodies whose faces the
//! exact routes decline are measured on their closed mesh), and applications
//! read the same body's volume repeatedly — including after operations that
//! never touched it. The memo returns a previous reading of a solid when
//! nothing `solid_volume` reads about it has changed since.
//!
//! # Keys
//!
//! A reading is found two ways:
//!
//! * **Identity.** The PERF-Q02 cache identity ([`remus_topology::CacheIdentity`]):
//!   a lineage that is fresh for every [`Topology`] value and clone, plus a
//!   generation that every allocation, exclusive access (`*_mut`),
//!   replacement, retirement, registry write and restore/rollback bumps
//!   forward and never rewinds. Same identity and solid means the same
//!   topology state, so this is the cheap first test.
//! * **Content.** Everything `solid_volume` reads about the solid, recorded
//!   bit for bit together with every handle on the way: the solid and its
//!   shells (outer first, body class, face order), each face (handle,
//!   reversal, every surface field, wires in order), each wire (handle,
//!   closed flag, body class, oriented edges), each edge once (handle, every
//!   curve field, trim, tolerance, end vertices), each vertex once (handle,
//!   position, tolerance), and the pcurve of every oriented edge use the
//!   tessellator may consult. A mesh also lays a sphere face on the side of
//!   its loops that the shells holding the face tell; where a shell of another
//!   solid has a say in that, the sides read are recorded too. The volume
//!   routes read nothing else of the topology — no other solid, no attributes, journal or naming registries,
//!   and no whole-arena index (the face adjacency they build is local to the
//!   solid) — so equal content means an equal reading even after the
//!   identity moved on: another solid allocated, an unrelated edit, a
//!   checkpoint restore that brought the same state back, or a copy-on-write
//!   clone. Normally handles are recorded verbatim. With measurement reuse
//!   enabled, sorted ranks remove arena padding while retaining equality and
//!   relative handle order, allowing exact reuse after rebuilding an arena.
//!   Whole keys are compared; the hash only finds candidates.
//!
//! The deflection is matched as `solid_volume` uses it: the request is
//! clamped to `volume_tessellation_deflection` (the solid's bounding-box
//! diagonal × 5e-5, rounded down onto a fixed grid) before any mesh is taken, and every route before the
//! clamp is deflection-independent, so two requests that clamp to the same
//! value are the same reading. An entry records the request it was read at
//! and the clamped value; a lookup tries the request first and computes the
//! clamp (one bounding box) only when that misses.
//!
//! Every measured reading is the value a fresh call would return, bit for
//! bit. Errors are never memoized, and a poisoned identity (generation
//! overflow) bypasses the identity test.
//!
//! # Measured readings only
//!
//! Every memoized value was produced by `solid_volume` itself. No operation
//! records a value it derived instead (an earlier revision let the rigid
//! blend move seed its result with the source's reading plus the exact
//! swept prism; that reading differed from a fresh measurement of the result
//! by the mesh route's own bias, so the same solid read differently with a
//! warm memo than with a cold one, and it was removed). A result's first
//! reading is a measurement, served by the per-face mesh reuse where that
//! applies; every reading after it is a hit.
//!
//! # Bounds
//!
//! The memo is **disabled by default** (capacity zero), so library callers
//! and benchmarks keep measuring the uncached computation; an application
//! enables it with [`enable_thread_volume_memo`] (the WASM kernel does, on
//! construction). It retains at most `capacity` readings and `byte_budget`
//! bytes of content keys, evicting oldest first (least recently used with
//! measurement reuse enabled); a reading whose key alone
//! exceeds the budget keeps only its identity.

use std::cell::RefCell;
use std::collections::VecDeque;

use remus_math::curves2d::Curve2D;
use remus_math::det_hash::DetHashSet;
use remus_math::vec::{Point2, Point3, Vec3};
use remus_topology::edge::EdgeCurve;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;
use remus_topology::{BodyClass, CacheIdentity, Topology};

/// Default number of readings retained once the memo is enabled.
pub const DEFAULT_VOLUME_MEMO_CAPACITY: usize = 64;

/// Default bound on retained content-key bytes once the memo is enabled.
pub const DEFAULT_VOLUME_MEMO_BYTE_BUDGET: usize = 16 * 1024 * 1024;

/// Version word leading every content key; bump it when the encoding changes.
const KEY_VERSION: u64 = 0x5245_4d55_5356_4d31;

/// Identity recorded for a reading taken on a poisoned topology: lineage zero
/// is never allocated, so no state ever matches it and the reading is found
/// by content only.
const NO_IDENTITY: CacheIdentity = CacheIdentity {
    lineage: 0,
    generation: 0,
};

/// Deterministic memo statistics.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct VolumeMemoStats {
    /// Readings answered from the memo.
    pub hits: u64,
    /// Of `hits`: found by content after the topology identity had moved on.
    pub content_hits: u64,
    /// Readings that ran the computation while the memo was enabled.
    pub misses: u64,
    /// Readings currently retained.
    pub len: usize,
    /// Bound on retained readings; zero disables the memo.
    pub capacity: usize,
    /// Retained content-key bytes.
    pub retained_bytes: usize,
    /// Bound on `retained_bytes`.
    pub byte_budget: usize,
}

/// A solid's content key and its hash.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ContentKey {
    pub(super) hash: u64,
    pub(super) words: Box<[u64]>,
}

impl ContentKey {
    pub(crate) const fn bytes(&self) -> usize {
        self.words.len() * std::mem::size_of::<u64>()
    }
}

#[derive(Debug, Clone)]
struct Entry {
    identity: CacheIdentity,
    solid: usize,
    /// Bits of a requested deflection known to read this value.
    requested: u64,
    /// Bits of the deflection the reading is taken at (the clamped request).
    effective: u64,
    content: Option<ContentKey>,
    volume: f64,
}

impl Entry {
    /// Whether a request with these deflection bits reads this entry, given
    /// that the content matches. A request equal to the clamped value clamps
    /// to itself, so it reads the same mesh.
    const fn answers(&self, deflection: u64) -> bool {
        self.requested == deflection || self.effective == deflection
    }
}

#[derive(Debug, Default)]
struct VolumeMemo {
    capacity: usize,
    byte_budget: usize,
    entries: VecDeque<Entry>,
    retained_bytes: usize,
    hits: u64,
    content_hits: u64,
    misses: u64,
    /// A [`scoped`] stand-in: canonical (rank) content keys, so a result an
    /// operation rebuilt in fresh handle slots after a rollback is found, and
    /// no hits reported to the measurement-reuse counters.
    scoped: bool,
}

/// Which entry answered, and how it was found.
enum Found {
    Identity(usize),
    Content(usize),
}

impl VolumeMemo {
    const fn enabled(&self) -> bool {
        self.capacity > 0
    }

    fn find(&self, matches: impl Fn(&Entry) -> bool) -> Option<usize> {
        self.entries.iter().position(matches)
    }

    /// Count a hit on entry `index`; a content hit adopts the current
    /// identity so the next reading of this state takes the cheap test.
    fn hit(&mut self, found: Found, identity: Option<CacheIdentity>, solid: usize) -> Option<f64> {
        let (index, by_content) = match found {
            Found::Identity(index) => (index, false),
            Found::Content(index) => (index, true),
        };
        let entry = self.entries.get_mut(index)?;
        if by_content && let Some(identity) = identity {
            entry.identity = identity;
            entry.solid = solid;
        }
        self.hits += 1;
        self.content_hits += u64::from(by_content);
        let volume = entry.volume;
        if !self.scoped {
            super::reuse::record_volume_hit(by_content);
        }
        if super::reuse::is_enabled()
            && let Some(entry) = self.entries.remove(index)
        {
            self.entries.push_back(entry);
        }
        Some(volume)
    }

    fn insert(&mut self, mut entry: Entry) {
        if !self.enabled() {
            return;
        }
        if entry
            .content
            .as_ref()
            .is_some_and(|key| key.bytes() > self.byte_budget)
        {
            entry.content = None;
        }
        // A reading without a content key is only ever found by identity,
        // and identities of one lineage only move forward.
        self.entries.retain(|e| {
            e.content.is_some()
                || e.identity.lineage != entry.identity.lineage
                || e.identity.generation >= entry.identity.generation
        });
        self.retained_bytes = self.entries.iter().map(entry_bytes).sum();
        let bytes = entry_bytes(&entry);
        while !self.entries.is_empty()
            && (self.entries.len() >= self.capacity
                || self.retained_bytes + bytes > self.byte_budget)
        {
            self.evict_front();
        }
        self.retained_bytes += bytes;
        self.entries.push_back(entry);
    }

    fn evict_front(&mut self) {
        if let Some(entry) = self.entries.pop_front() {
            self.retained_bytes -= entry_bytes(&entry);
        }
    }

    fn set_limits(&mut self, capacity: usize, byte_budget: usize) {
        self.capacity = capacity;
        self.byte_budget = byte_budget;
        while !self.entries.is_empty()
            && (self.entries.len() > capacity || self.retained_bytes > byte_budget)
        {
            self.evict_front();
        }
    }
}

fn entry_bytes(entry: &Entry) -> usize {
    entry.content.as_ref().map_or(0, ContentKey::bytes)
}

thread_local! {
    static MEMO: RefCell<VolumeMemo> = RefCell::new(VolumeMemo::default());
}

/// Set how many readings this thread's memo keeps; zero (the default)
/// disables it.
///
/// Shrinking drops the oldest readings first. The content-key byte budget is
/// set to [`DEFAULT_VOLUME_MEMO_BYTE_BUDGET`] unless one was set already.
pub fn set_thread_volume_memo_capacity(capacity: usize) {
    MEMO.with(|memo| {
        if let Ok(mut memo) = memo.try_borrow_mut() {
            let budget = if memo.byte_budget == 0 {
                DEFAULT_VOLUME_MEMO_BYTE_BUDGET
            } else {
                memo.byte_budget
            };
            memo.set_limits(capacity, budget);
        }
    });
}

/// Set both bounds of this thread's memo. A zero capacity disables it; a
/// zero byte budget keeps readings findable by identity only.
pub fn set_thread_volume_memo_limits(capacity: usize, byte_budget: usize) {
    MEMO.with(|memo| {
        if let Ok(mut memo) = memo.try_borrow_mut() {
            memo.set_limits(capacity, byte_budget);
        }
    });
}

/// Enable this thread's memo at [`DEFAULT_VOLUME_MEMO_CAPACITY`] and
/// [`DEFAULT_VOLUME_MEMO_BYTE_BUDGET`] unless it is already enabled (then its
/// bounds and contents are kept).
pub fn enable_thread_volume_memo() {
    MEMO.with(|memo| {
        if let Ok(mut memo) = memo.try_borrow_mut()
            && memo.capacity == 0
        {
            memo.set_limits(
                DEFAULT_VOLUME_MEMO_CAPACITY,
                DEFAULT_VOLUME_MEMO_BYTE_BUDGET,
            );
        }
    });
}

/// Statistics of this thread's memo.
#[must_use]
pub fn thread_volume_memo_stats() -> VolumeMemoStats {
    MEMO.with(|memo| {
        memo.try_borrow()
            .map(|memo| VolumeMemoStats {
                hits: memo.hits,
                content_hits: memo.content_hits,
                misses: memo.misses,
                len: memo.entries.len(),
                capacity: memo.capacity,
                retained_bytes: memo.retained_bytes,
                byte_budget: memo.byte_budget,
            })
            .unwrap_or_default()
    })
}

/// Drop every reading this thread's memo holds; bounds and counters stay.
pub fn clear_thread_volume_memo() {
    MEMO.with(|memo| {
        if let Ok(mut memo) = memo.try_borrow_mut() {
            memo.entries.clear();
            memo.retained_bytes = 0;
        }
    });
}

/// Readings a [`scoped`] memo retains: one operation's inputs and results.
const SCOPED_CAPACITY: usize = 16;

/// Run `f` with this thread's memo enabled when it is not, for an operation
/// that reads the same bodies more than once (the blend cascade measures its
/// unchanged input on every engine attempt, and a rolled-back attempt rebuilt
/// under a guard measures an identical result again).
///
/// Every reading is the value a fresh call returns, bit for bit (see the
/// module docs; the stand-in keys content by canonical rank, as measurement
/// reuse does), so this changes no result. A memo the application already
/// enabled is used as it is. Otherwise a fresh one stands in for the
/// duration and the disabled memo — contents, bounds and counters — is put
/// back afterwards, also on unwind, so nothing outside `f` can observe it.
pub fn scoped<T>(f: impl FnOnce() -> T) -> T {
    struct Restore(Option<VolumeMemo>);
    impl Drop for Restore {
        fn drop(&mut self) {
            if let Some(saved) = self.0.take() {
                MEMO.with(|memo| {
                    if let Ok(mut memo) = memo.try_borrow_mut() {
                        *memo = saved;
                    }
                });
            }
        }
    }
    let saved = MEMO.with(|memo| {
        let mut memo = memo.try_borrow_mut().ok()?;
        if memo.enabled() {
            return None;
        }
        let local = VolumeMemo {
            capacity: SCOPED_CAPACITY,
            byte_budget: DEFAULT_VOLUME_MEMO_BYTE_BUDGET,
            scoped: true,
            ..VolumeMemo::default()
        };
        Some(std::mem::replace(&mut *memo, local))
    });
    let _restore = Restore(saved);
    f()
}

fn memo_enabled() -> bool {
    MEMO.with(|memo| memo.try_borrow().is_ok_and(|memo| memo.enabled()))
}

/// Look up or compute a volume in this thread's memo. A miss passes the
/// exact result of `volume_tessellation_deflection(topo, solid, deflection)`
/// if lookup needed it. The disabled path leaves it to the computation.
/// Borrows end before computation so a nested reading can use the memo.
pub(super) fn memoized(
    topo: &Topology,
    solid: SolidId,
    deflection: f64,
    compute: impl FnOnce(Option<f64>) -> Result<f64, crate::OperationsError>,
) -> Result<f64, crate::OperationsError> {
    super::reuse::record_volume_lookup();
    if !memo_enabled() {
        return compute(None);
    }
    let identity = (!topo.is_cache_poisoned()).then(|| topo.cache_identity());
    let requested = deflection.to_bits();
    let index = solid.index();
    let same_state =
        |e: &Entry| identity.is_some_and(|identity| e.identity == identity) && e.solid == index;
    let lookup = |find: &dyn Fn(&VolumeMemo) -> Option<Found>| {
        MEMO.with(|memo| {
            memo.try_borrow_mut().ok().and_then(|mut memo| {
                let found = find(&memo)?;
                memo.hit(found, identity, index)
            })
        })
    };

    // 1. This very state, at this request.
    if let Some(volume) = lookup(&|memo| {
        memo.find(|e| same_state(e) && e.answers(requested))
            .map(Found::Identity)
    }) {
        return Ok(volume);
    }
    // 2. The same content under another identity, at this request.
    let canonical = super::reuse::is_enabled()
        || MEMO.with(|memo| memo.try_borrow().is_ok_and(|memo| memo.scoped));
    let content = if canonical {
        solid_content_key_with_mode(topo, solid, true)
    } else {
        solid_content_key(topo, solid)
    };
    let same_content = |e: &Entry| content.is_some() && e.content == content;
    if content.is_some()
        && let Some(volume) = lookup(&|memo| {
            memo.find(|e| same_content(e) && e.answers(requested))
                .map(Found::Content)
        })
    {
        return Ok(volume);
    }
    // 3. Another request that clamps to the same mesh.
    let effective =
        super::volume::volume_tessellation_deflection(topo, solid, deflection).to_bits();
    if effective != requested
        && let Some(volume) = lookup(&|memo| {
            memo.find(|e| same_state(e) && e.effective == effective)
                .map(Found::Identity)
                .or_else(|| {
                    memo.find(|e| same_content(e) && e.effective == effective)
                        .map(Found::Content)
                })
        })
    {
        return Ok(volume);
    }
    MEMO.with(|memo| {
        if let Ok(mut memo) = memo.try_borrow_mut() {
            memo.misses += 1;
        }
    });
    let volume = compute(Some(f64::from_bits(effective)))?;
    if identity.is_some() || content.is_some() {
        MEMO.with(|memo| {
            if let Ok(mut memo) = memo.try_borrow_mut() {
                memo.insert(Entry {
                    identity: identity.unwrap_or(NO_IDENTITY),
                    solid: index,
                    requested,
                    effective,
                    content,
                    volume,
                });
            }
        });
    }
    Ok(volume)
}

/// Word sink for a solid content key.
struct ContentWriter {
    words: Vec<u64>,
    // (entity kind, arena index, word offset). Canonical keys retain identity
    // and relative index order, while removing irrelevant arena padding.
    handles: Option<Vec<(u8, usize, usize)>>,
    max_words: Option<usize>,
    overflowed: bool,
}

impl ContentWriter {
    fn new(canonical: bool) -> Self {
        Self {
            words: Vec::new(),
            handles: canonical.then(Vec::new),
            max_words: None,
            overflowed: false,
        }
    }

    fn handle(&mut self, kind: u8, index: usize) {
        if self.overflowed {
            return;
        }
        if let Some(handles) = &mut self.handles {
            if handles.try_reserve(1).is_err() {
                self.overflowed = true;
                return;
            }
            handles.push((kind, index, self.words.len()));
        }
        self.count(index);
    }

    fn word(&mut self, word: u64) {
        if self.overflowed {
            return;
        }
        if self
            .max_words
            .is_some_and(|limit| self.words.len() >= limit)
            || (self.max_words.is_some() && self.words.try_reserve(1).is_err())
        {
            self.overflowed = true;
            return;
        }
        self.words.push(word);
    }

    fn count(&mut self, n: usize) {
        self.word(n as u64);
    }

    fn flag(&mut self, b: bool) {
        self.word(u64::from(b));
    }

    fn real(&mut self, x: f64) {
        self.word(x.to_bits());
    }

    fn reals(&mut self, xs: &[f64]) {
        self.count(xs.len());
        for &x in xs {
            self.real(x);
        }
    }

    fn point(&mut self, p: Point3) {
        self.real(p.x());
        self.real(p.y());
        self.real(p.z());
    }

    fn vector(&mut self, v: Vec3) {
        self.real(v.x());
        self.real(v.y());
        self.real(v.z());
    }

    fn point2(&mut self, p: Point2) {
        self.real(p.x());
        self.real(p.y());
    }

    fn body_class(&mut self, class: BodyClass) {
        self.word(match class {
            BodyClass::Solid => 1,
            BodyClass::Sheet => 2,
            BodyClass::Wire => 3,
            BodyClass::General => 4,
        });
    }

    fn surface(&mut self, surface: &FaceSurface) {
        match surface {
            FaceSurface::Plane { normal, d } => {
                self.word(1);
                self.vector(*normal);
                self.real(*d);
            }
            FaceSurface::Nurbs(s) => {
                self.word(2);
                self.count(s.degree_u());
                self.count(s.degree_v());
                self.reals(s.knots_u());
                self.reals(s.knots_v());
                self.count(s.control_points().len());
                for (row, weights) in s.control_points().iter().zip(s.weights()) {
                    self.count(row.len());
                    for (&p, &w) in row.iter().zip(weights) {
                        self.point(p);
                        self.real(w);
                    }
                }
            }
            FaceSurface::Cylinder(s) => {
                self.word(3);
                self.point(s.origin());
                self.vector(s.axis());
                self.real(s.radius());
                self.vector(s.x_axis());
                self.vector(s.y_axis());
            }
            FaceSurface::Cone(s) => {
                self.word(4);
                self.point(s.apex());
                self.vector(s.axis());
                self.real(s.half_angle());
                self.vector(s.x_axis());
                self.vector(s.y_axis());
            }
            FaceSurface::Sphere(s) => {
                self.word(5);
                self.point(s.center());
                self.real(s.radius());
                self.vector(s.x_axis());
                self.vector(s.y_axis());
                self.vector(s.z_axis());
            }
            FaceSurface::Torus(s) => {
                self.word(6);
                self.point(s.center());
                self.real(s.major_radius());
                self.real(s.minor_radius());
                self.vector(s.x_axis());
                self.vector(s.y_axis());
                self.vector(s.z_axis());
            }
        }
    }

    fn curve(&mut self, curve: &EdgeCurve) {
        match curve {
            EdgeCurve::Line => self.word(1),
            EdgeCurve::NurbsCurve(c) => {
                self.word(2);
                self.count(c.degree());
                self.reals(c.knots());
                self.count(c.control_points().len());
                for (&p, &w) in c.control_points().iter().zip(c.weights()) {
                    self.point(p);
                    self.real(w);
                }
            }
            EdgeCurve::Circle(c) => {
                self.word(3);
                self.point(c.center());
                self.vector(c.normal());
                self.real(c.radius());
                self.vector(c.u_axis());
                self.vector(c.v_axis());
            }
            EdgeCurve::Ellipse(c) => {
                self.word(4);
                self.point(c.center());
                self.vector(c.normal());
                self.real(c.semi_major());
                self.real(c.semi_minor());
                self.vector(c.u_axis());
                self.vector(c.v_axis());
            }
            EdgeCurve::Hyperbola(c) => {
                self.word(5);
                self.point(c.center());
                self.vector(c.normal());
                self.real(c.semi_major());
                self.real(c.semi_minor());
                self.vector(c.u_axis());
                self.vector(c.v_axis());
            }
            EdgeCurve::Parabola(c) => {
                self.word(6);
                self.point(c.vertex());
                self.vector(c.axis_dir());
                self.real(c.focal_length());
                self.vector(c.u_axis());
            }
        }
    }

    fn curve2d(&mut self, curve: &Curve2D) {
        match curve {
            Curve2D::Line(c) => {
                self.word(1);
                self.point2(c.origin());
                self.real(c.direction().x());
                self.real(c.direction().y());
            }
            Curve2D::Circle(c) => {
                self.word(2);
                self.point2(c.center());
                self.real(c.radius());
            }
            Curve2D::Ellipse(c) => {
                self.word(3);
                self.point2(c.center());
                self.real(c.semi_major());
                self.real(c.semi_minor());
                self.real(c.rotation());
            }
            Curve2D::Nurbs(c) => {
                self.word(4);
                self.count(c.degree());
                self.reals(c.knots());
                self.count(c.control_points().len());
                for (&p, &w) in c.control_points().iter().zip(c.weights()) {
                    self.point2(p);
                    self.real(w);
                }
            }
        }
    }

    fn finish(mut self) -> ContentKey {
        if let Some(mut handles) = self.handles {
            // hot: ~29,000 n*log2(n) work, n up to 294 in one criterion --test + native perf pass.
            #[allow(clippy::disallowed_methods)]
            handles.sort_unstable();
            let mut previous = None;
            let mut ordinal = 0_u64;
            for (kind, index, offset) in handles {
                match previous {
                    Some((old_kind, old_index)) if old_kind == kind => {
                        ordinal += u64::from(old_index != index);
                    }
                    _ => ordinal = 0,
                }
                self.words[offset] = ordinal;
                previous = Some((kind, index));
            }
        }
        let mut hash = 0_u64;
        for &word in &self.words {
            hash = (hash.rotate_left(5) ^ word).wrapping_mul(0x517c_c1b7_2722_0a95);
        }
        ContentKey {
            hash,
            words: self.words.into_boxed_slice(),
        }
    }
}

/// Full key shared by the existing volume memo and the reusable area memo.
/// Canonical handles preserve both equality and relative processing order;
/// geometry, request policy and all tolerances remain bitwise exact.
fn append_face(
    w: &mut ContentWriter,
    topo: &Topology,
    face_id: remus_topology::face::FaceId,
    edges_seen: &mut DetHashSet<usize>,
    vertices_seen: &mut DetHashSet<usize>,
) -> Option<()> {
    if w.overflowed {
        return None;
    }
    let face = topo.face(face_id).ok()?;
    w.handle(3, face_id.index());
    w.flag(face.is_reversed());
    w.surface(face.surface());
    w.count(1 + face.inner_wires().len());
    for wire_id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        let wire = topo.wire(wire_id).ok()?;
        w.handle(4, wire_id.index());
        w.flag(wire.is_closed());
        w.body_class(wire.body_class());
        w.count(wire.edges().len());
        for oriented in wire.edges() {
            if w.overflowed {
                return None;
            }
            let edge_id = oriented.edge();
            w.handle(5, edge_id.index());
            w.flag(oriented.is_forward());
            match topo.pcurve_oriented(edge_id, face_id, oriented.is_forward()) {
                Some(pcurve) => {
                    w.flag(true);
                    w.curve2d(pcurve.curve());
                    w.real(pcurve.t_start());
                    w.real(pcurve.t_end());
                }
                None => w.flag(false),
            }
            if !edges_seen.insert(edge_id.index()) {
                continue;
            }
            let edge = topo.edge(edge_id).ok()?;
            w.curve(edge.curve());
            match edge.trim() {
                Some((t0, t1)) => {
                    w.flag(true);
                    w.real(t0);
                    w.real(t1);
                }
                None => w.flag(false),
            }
            match edge.tolerance() {
                Some(tolerance) => {
                    w.flag(true);
                    w.real(tolerance);
                }
                None => w.flag(false),
            }
            for vertex_id in [edge.start(), edge.end()] {
                w.handle(6, vertex_id.index());
                if vertices_seen.insert(vertex_id.index()) {
                    let vertex = topo.vertex(vertex_id).ok()?;
                    w.point(vertex.point());
                    w.real(vertex.tolerance());
                }
            }
        }
    }
    Some(())
}

/// Every solid input with its original handles, independent of measurement
/// reuse settings. Prepared face moves require this identity-sensitive key;
/// canonical measurement matching uses a separate internal mode.
pub fn solid_content_key(topo: &Topology, solid: SolidId) -> Option<ContentKey> {
    solid_content_key_with_mode(topo, solid, false)
}

fn solid_content_key_with_mode(
    topo: &Topology,
    solid: SolidId,
    canonical: bool,
) -> Option<ContentKey> {
    let budget =
        canonical.then(|| MEMO.with(|memo| memo.try_borrow().map_or(0, |m| m.byte_budget)));
    solid_content_key_with_budget(topo, solid, canonical, budget)
}

/// Exact mesher inputs with native handle ordering, under an explicit key cap.
pub fn classification_mesh_key(
    topo: &Topology,
    solid: SolidId,
    budget: usize,
) -> Option<ContentKey> {
    solid_content_key_with_budget(topo, solid, false, Some(budget))
}

fn solid_content_key_with_budget(
    topo: &Topology,
    solid: SolidId,
    canonical: bool,
    budget: Option<usize>,
) -> Option<ContentKey> {
    solid_content_writer(topo, solid, canonical, budget).map(ContentWriter::finish)
}

fn solid_content_writer(
    topo: &Topology,
    solid: SolidId,
    canonical: bool,
    budget: Option<usize>,
) -> Option<ContentWriter> {
    let _key = crate::performance::span("volume.content-key");
    let mut w = ContentWriter::new(canonical);
    w.max_words = budget.map(|bytes| bytes / 8);
    w.word(KEY_VERSION + u64::from(canonical));
    w.handle(1, solid.index());
    let solid_data = topo.solid(solid).ok()?;
    let shells: Vec<_> = std::iter::once(solid_data.outer_shell())
        .chain(solid_data.inner_shells().iter().copied())
        .collect();
    w.count(shells.len());
    let mut edges_seen = DetHashSet::default();
    let mut vertices_seen = DetHashSet::default();
    for &shell_id in &shells {
        let shell = topo.shell(shell_id).ok()?;
        w.handle(2, shell_id.index());
        w.body_class(shell.body_class());
        w.count(shell.faces().len());
        for &face_id in shell.faces() {
            append_face(&mut w, topo, face_id, &mut edges_seen, &mut vertices_seen)?;
        }
    }
    // The meshes behind a volume lay a sphere face on one side of its loops,
    // told by the shells: these, unless another body's have a say.
    let told_within = remus_check::classify::sphere_sides_are_told_within(topo, &shells).ok()?;
    w.flag(told_within);
    if !told_within {
        let faces = remus_topology::explorer::solid_faces(topo, solid).ok()?;
        for &face in &faces {
            w.word(super::sphere_side(topo, face, &faces)?);
            w.word(super::sphere_side(topo, face, &[])?);
        }
    }
    (!w.overflowed).then_some(w)
}

pub(super) fn face_content_key(
    topo: &Topology,
    face: remus_topology::face::FaceId,
    deflection: f64,
    key_byte_budget: usize,
) -> Option<ContentKey> {
    let mut w = ContentWriter::new(true);
    w.max_words = Some(key_byte_budget / 8);
    w.word(KEY_VERSION + 2);
    w.real(deflection);
    // Numerical dispatch and defaults belong to the key as well as geometry.
    w.real(remus_math::chord::DEFAULT_ANGULAR_TOL);
    append_face(
        &mut w,
        topo,
        face,
        &mut DetHashSet::default(),
        &mut DetHashSet::default(),
    )?;
    w.word(super::sphere_side(topo, face, &[])?);
    (!w.overflowed).then(|| w.finish())
}

/// [`solid_content_key`] followed by every face's authoritative loops and
/// coedges — handles, closure, edge use, pcurve and periodic winding — which
/// a face move copies alongside the wires. `None` when an entity is missing.
pub fn solid_move_key(topo: &Topology, solid: SolidId) -> Option<ContentKey> {
    solid_move_key_with_budget(topo, solid, None)
}

pub fn solid_move_key_with_budget(
    topo: &Topology,
    solid: SolidId,
    budget: Option<usize>,
) -> Option<ContentKey> {
    let mut w = solid_content_writer(topo, solid, false, budget)?;
    for face_id in remus_topology::explorer::solid_faces(topo, solid).ok()? {
        let face = topo.face(face_id).ok()?;
        w.count(face.boundary_loops().len());
        for &loop_id in face.boundary_loops() {
            let boundary = topo.face_loop(loop_id).ok()?;
            w.count(loop_id.index());
            w.flag(boundary.is_closed());
            w.count(boundary.coedges().len());
            for &coedge_id in boundary.coedges() {
                if w.overflowed {
                    return None;
                }
                let coedge = topo.coedge(coedge_id).ok()?;
                w.count(coedge_id.index());
                w.count(coedge.edge().index());
                w.flag(coedge.is_forward());
                match coedge.pcurve() {
                    Some(pcurve) => {
                        w.flag(true);
                        w.curve2d(pcurve.curve());
                        w.real(pcurve.t_start());
                        w.real(pcurve.t_end());
                    }
                    None => w.flag(false),
                }
                let winding = coedge.periodic_winding();
                w.word(u64::from(winding.u().cast_unsigned()));
                w.word(u64::from(winding.v().cast_unsigned()));
            }
        }
    }
    (!w.overflowed).then(|| w.finish())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;
    use remus_math::curves2d::{Circle2D, Ellipse2D, Line2D, NurbsCurve2D};
    use remus_topology::pcurve::PCurve;

    /// Tripwire for the content key's completeness: each type it reads
    /// field by field beyond what `remus_check`'s face cache pins is pinned
    /// at its current size, so adding a field fails here until
    /// `ContentWriter` (and this pin) learn about it.
    #[cfg(target_pointer_width = "64")]
    #[test]
    fn content_key_reads_every_pcurve_field() {
        use std::mem::size_of;
        const F: usize = size_of::<f64>();
        assert_eq!(size_of::<Line2D>(), 4 * F);
        assert_eq!(size_of::<Circle2D>(), 3 * F);
        assert_eq!(size_of::<Ellipse2D>(), 5 * F);
        assert_eq!(
            size_of::<NurbsCurve2D>(),
            size_of::<usize>() + 3 * size_of::<Vec<f64>>()
        );
        assert_eq!(size_of::<PCurve>(), size_of::<Curve2D>() + 2 * F);
    }

    #[test]
    fn miss_shares_the_exact_clamp_and_a_disabled_memo_leaves_it_lazy() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_box(&mut topo, 3.0, 4.0, 5.0).unwrap();
        let requested = 1.0;
        let effective =
            super::super::volume::volume_tessellation_deflection(&topo, solid, requested);
        assert!(effective < requested);
        assert_eq!(thread_volume_memo_stats().capacity, 0);
        memoized(&topo, solid, requested, |clamp| {
            assert!(clamp.is_none());
            Ok(60.0)
        })
        .unwrap();
        scoped(|| {
            memoized(&topo, solid, requested, |clamp| {
                assert_eq!(clamp.map(f64::to_bits), Some(effective.to_bits()));
                Ok(60.0)
            })
            .unwrap();
            let mut computed_again = false;
            let hit = memoized(&topo, solid, effective, |_| {
                computed_again = true;
                Ok(60.0)
            })
            .unwrap();
            assert!(!computed_again);
            assert_eq!(hit.to_bits(), 60.0_f64.to_bits());
        });
    }

    /// The scoped stand-in finds a body rebuilt in other handle slots by its
    /// canonical content, answers with the fresh reading's bits, and leaves
    /// the disabled memo exactly as it found it.
    #[test]
    fn scoped_memo_reuses_rebuilt_readings_and_restores_the_disabled_memo() {
        let rounded = |topo: &mut Topology| {
            let plate = crate::primitives::make_box(topo, 40.0, 30.0, 4.0).unwrap();
            let verticals: Vec<_> = remus_topology::explorer::solid_edges(topo, plate)
                .unwrap()
                .into_iter()
                .filter(|&e| {
                    let edge = topo.edge(e).unwrap();
                    let a = topo.vertex(edge.start()).unwrap().point();
                    let b = topo.vertex(edge.end()).unwrap().point();
                    (a.x() - b.x()).abs() < 1e-9 && (a.y() - b.y()).abs() < 1e-9
                })
                .collect();
            crate::blend_ops::fillet_cascade(topo, plate, &verticals, 5.0)
                .unwrap()
                .solid
        };
        let mut first = Topology::new();
        let a = rounded(&mut first);
        let mut second = Topology::new();
        // Shift every handle the rebuild allocates.
        crate::primitives::make_box(&mut second, 1.0, 1.0, 1.0).unwrap();
        let b = rounded(&mut second);
        assert_ne!(a.index(), b.index());
        let fresh = crate::measure::solid_volume(&second, b, 0.1).unwrap();

        let before = thread_volume_memo_stats();
        assert_eq!(before.capacity, 0, "the memo is off by default");
        let (stats, reading) = scoped(|| {
            crate::measure::solid_volume(&first, a, 0.1).unwrap();
            let reading = crate::measure::solid_volume(&second, b, 0.1).unwrap();
            (thread_volume_memo_stats(), reading)
        });
        assert_eq!(stats.content_hits, 1, "{stats:?}");
        assert_eq!(reading.to_bits(), fresh.to_bits());
        assert_eq!(thread_volume_memo_stats(), before);
    }
}
