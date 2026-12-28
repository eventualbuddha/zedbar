//! QR Code decoder utilities
//!
//! This module provides low-level QR code decoding functions including
//! point geometry operations and error correction.
//!
//! Rust port based on C code from the ZBar library.
//! Licensed under LGPL 3.0 or later

use std::{
    cell::LazyCell,
    collections::{HashSet, VecDeque},
    mem::swap,
    ops::{Deref, Range, RangeInclusive},
};

use crate::decoder::BBox;

use encoding_rs::{
    BIG5, Encoding, ISO_8859_2, ISO_8859_3, ISO_8859_4, ISO_8859_5, ISO_8859_6, ISO_8859_7,
    ISO_8859_8, ISO_8859_10, ISO_8859_13, ISO_8859_14, ISO_8859_15, ISO_8859_16, SHIFT_JIS, UTF_8,
    WINDOWS_874, WINDOWS_1252, WINDOWS_1254,
};
use rand::{RngExt, SeedableRng};
use rand_chacha::ChaCha8Rng;
use reed_solomon::Decoder as RSDecoder;

use crate::{
    SymbolType,
    decoder::{Modifier, QrFinderLine},
    image_data::ImageData,
    qrcode::{
        binarize::{binarize, binarize_region, window_logs},
        util::{qr_ihypot, qr_ilog, qr_isqrt},
    },
    symbol::{QrErrorCorrection, QrMetadata, QrMode, QrSegment, Symbol},
};

use super::bch15_5::bch15_5_correct;

/// A line in QR code coordinate space: [A, B, C] for equation Ax + By + C = 0
pub(crate) type qr_line = [i32; 3];

/// A point in QR code coordinate space: [x, y]
pub(crate) type qr_point = [i32; 2];

/// Number of bits in an int (typically 32)
const QR_INT_BITS: i32 = i32::BITS as i32;

/// Log2 of QR_INT_BITS (typically 5 for 32-bit ints)
const QR_INT_LOGBITS: i32 = 5; // qr_ilog(32) = 5

/// Number of bits of sub-module precision for alignment pattern search
const QR_ALIGN_SUBPREC: i32 = 2;

/// Number of bits of sub-module precision for finder pattern coordinates
const QR_FINDER_SUBPREC: i32 = 2;

/// A 14 bit resolution for a homography ensures that the ideal module size for a
/// version 40 code differs from that of a version 39 code by at least 2.
const QR_HOM_BITS: i32 = 14;

/// How far estimated versions may be apart once the homography is fitted.
fn small_version_slack(version: i32) -> i32 {
    (version / 6).max(1)
}

/// How far the versions estimated along the two axes of a finder may be apart,
/// or one of them from the version read from the image, given projective
/// distortion and radial distortion from the lens.
///
/// A version is estimated from the size of a module, so the same error in that
/// size moves a large version much further than a small one.
fn large_version_slack(version: i32) -> i32 {
    (version / 3).max(3)
}

/// How far the versions estimated at two finders may be apart. Modules look
/// larger at the finder nearer to the camera.
fn tilted_version_slack(version: i32) -> i32 {
    (version / 3).max(4)
}

/// Whether two versions are further apart than `slack` allows for the larger.
fn versions_differ(a: i32, b: i32, slack: fn(i32) -> i32) -> bool {
    (a - b).abs() > slack(a.max(b))
}

/// Picks a version from what the two version fields of a code read as, each
/// given with the version estimated at that corner. A read of -1 is a failure.
///
/// A read far from its estimate must be a decoding error: so many bits were
/// wrong that they came close to another valid version. If the two still
/// conflict, the one further from its estimate is likelier to be an error.
fn choose_version(fields: [(i32, i32); 2]) -> Option<i32> {
    fields
        .into_iter()
        .filter(|&(read, estimate)| {
            read >= 0 && !versions_differ(read, estimate, large_version_slack)
        })
        .min_by_key(|&(read, estimate)| (read - estimate).abs())
        .map(|(read, _)| read)
}

/// The version of a code whose finders are `width` apart, given the size of a
/// module, or `None` if no code fits. The module may look so large at a finder
/// close to the camera that a version 1 code seems smaller than that.
fn estimate_version(width: i32, module: i32) -> Option<i32> {
    let beyond_finders = width.wrapping_sub(module.wrapping_mul(8));
    if beyond_finders < 0 {
        return None;
    }
    let version = (beyond_finders / module.wrapping_shl(2)).max(1);
    (version <= 40 + large_version_slack(40)).then_some(version)
}

/// Upper bound on the undecoded finder regions reported from one scan.
///
/// Every triplet of centers that looks like a QR but fails to decode
/// contributes a candidate, and the search over triplets is cubic in the
/// number of centers, so a cluttered image can generate them by the hundred
/// thousand. The regions exist so a caller can re-scan a handful of likely
/// spots at higher resolution; past a few dozen the retry costs far more than
/// it could recover, and the count no longer means "roughly one per undecoded
/// code" the way the public API describes.
const MAX_FAIL_REGIONS: usize = 64;

/// Bounds the work `QrReader::match_centers` may do, in geometric triplet
/// checks.
///
/// The search over triplets is cubic in the number of centers, so an image
/// full of finder patterns needs a limit on every triplet it looks at, not
/// just on those worth a decode attempt. The limit counts work instead of time
/// so that the same image always gives the same result.
#[derive(Debug, Clone, Copy)]
struct SearchBudget(u64);

impl SearchBudget {
    /// A failed decode attempt costs about as much as this many checks.
    const ATTEMPT: u64 = 4096;
    /// What each decoded code adds, so a page of many codes can finish.
    const DECODE_CREDIT: u64 = 64 * Self::ATTEMPT;
    /// The budget for a whole image. The page of 140 codes in the test images
    /// is the most demanding known, at about 4 attempts per center.
    fn for_image(ncenters: usize) -> Self {
        Self((8 * ncenters as u64).clamp(1024, 16384) * Self::ATTEMPT)
    }

    /// Uses up `work`, returning whether any budget is left.
    fn spend(&mut self, work: u64) -> bool {
        self.0 = self.0.saturating_sub(work);
        self.0 > 0
    }
}

/// The search budget for re-scanning region crops of one image.
#[derive(Debug, Clone, Copy)]
struct RegionBudget {
    /// What is left for all regions together.
    pool: SearchBudget,
    /// What is left for the current region, across every scale and polarity it
    /// is scanned at, so that one cluttered region cannot take the whole pool.
    region: SearchBudget,
    /// What is left for local masks in all regions together. They get none of
    /// the pool, which the larger scales may need.
    local: SearchBudget,
}

impl RegionBudget {
    const PER_REGION: u64 = 1024 * SearchBudget::ATTEMPT;
    const POOL: u64 = 4 * Self::PER_REGION;
    const LOCAL: u64 = Self::PER_REGION;

    fn new() -> Self {
        Self {
            pool: SearchBudget(Self::POOL),
            region: SearchBudget(0),
            local: SearchBudget(Self::LOCAL),
        }
    }

    fn begin_region(&mut self) {
        self.region = SearchBudget(self.pool.0.min(Self::PER_REGION));
    }

    fn spend(&mut self, work: u64) {
        self.pool.spend(work);
        self.region.spend(work);
    }
}

/// Helper function: divide with exact rounding
///
/// Rounds towards positive infinity when x > 0, towards negative infinity when x < 0.
/// For x/y where the fractional part is exactly 0.5, rounds away from zero.
fn qr_divround(x: i32, y: i32) -> i32 {
    // The projections feed this saturated coordinates, so both the rounding
    // adjustment and the division itself have to survive `i32::MIN`; C leaves
    // the same expression to wrap.
    x.wrapping_add(x.signum().wrapping_mul(y >> 1))
        .wrapping_div(y)
}

/// Fixed-point multiply with rounding and shift
///
/// Multiplies 32-bit numbers a and b, adds r, and takes bits [s, s+31] of the result.
/// This is used for fixed-point arithmetic to avoid overflow.
fn qr_fixmul(a: i32, b: i32, r: i64, s: i32) -> i32 {
    ((a as i64 * b as i64 + r) >> s.clamp(0, 63)) as i32
}

/// Arithmetic right shift with the count clamped to the width of the value.
///
/// The downscaling exponents in the homography builders come from `qr_ilog` of
/// magnitudes that can span the whole 32-bit range, so they can exceed 31 —
/// which means the transform is too large to represent at all. The only
/// answer left is the sign bit repeated, which is what this gives; C leaves
/// the shift undefined, and on x86 it silently uses `count & 31` instead.
fn qr_shr(x: i32, n: i32) -> i32 {
    x >> n.clamp(0, 31)
}

/// The rounding constant `(1 << s) >> 1` for a downscale of `s` bits, for
/// exponents too large to shift by.
fn qr_round_const(s: i32) -> i64 {
    if s <= 0 { 0 } else { 1i64 << (s - 1).min(62) }
}

/// Extended multiply: multiplies 32-bit numbers a and b, adds r, and returns 64-bit result
///
/// This matches C macro QR_EXTMUL.
fn qr_extmul(a: i32, b: i32, r: i64) -> i64 {
    a as i64 * b as i64 + r
}

/// Project alignment pattern center to corner of QR code
///
/// Given three corners and an alignment pattern center, compute the fourth corner
/// by geometric projection. Returns `Ok((brx, bry))` on success, `Err(-1)` if projection fails.
fn qr_hom_project_alignment_to_corner(
    p: &[qr_point],
    p3: &qr_point,
    dim: i32,
) -> Result<(i32, i32), i32> {
    let p0 = [i64::from(p[0][0]), i64::from(p[0][1])];
    let p1 = [i64::from(p[1][0]), i64::from(p[1][1])];
    let p2 = [i64::from(p[2][0]), i64::from(p[2][1])];
    let p3 = [i64::from(p3[0]), i64::from(p3[1])];
    let dim = i64::from(dim);

    let c21 = i128::from(p2[0]) * i128::from(p1[1]) - i128::from(p2[1]) * i128::from(p1[0]);
    let dx21 = i128::from(p2[0] - p1[0]);
    let dy21 = i128::from(p2[1] - p1[1]);

    let w_signed = i128::from(dim - 7) * c21
        + i128::from(dim - 13) * (i128::from(p0[0]) * dy21 - i128::from(p0[1]) * dx21)
        + 6 * (i128::from(p3[0]) * dy21 - i128::from(p3[1]) * dx21);

    // The projection failed: invalid geometry
    if w_signed == 0 {
        return Err(-1);
    }

    let (w, sign) = if w_signed < 0 {
        (-w_signed, -1i128)
    } else {
        (w_signed, 1i128)
    };

    let brx_num = sign
        * (i128::from(dim - 7) * i128::from(p0[0]) * (i128::from(p3[0]) * dy21)
            + i128::from(dim - 13) * i128::from(p3[0]) * (c21 - i128::from(p0[1]) * dx21)
            + 6 * i128::from(p0[0]) * (c21 - i128::from(p3[1]) * dx21));
    let brx = ((brx_num + brx_num.signum() * (w >> 1)) / w)
        .clamp(i128::from(i32::MIN), i128::from(i32::MAX)) as i32;

    let bry_num = sign
        * (i128::from(dim - 7) * i128::from(p0[1]) * (-i128::from(p3[1]) * dx21)
            + i128::from(dim - 13) * i128::from(p3[1]) * (c21 + i128::from(p0[0]) * dy21)
            + 6 * i128::from(p0[1]) * (c21 + i128::from(p3[0]) * dy21));
    let bry = ((bry_num + bry_num.signum() * (w >> 1)) / w)
        .clamp(i128::from(i32::MIN), i128::from(i32::MAX)) as i32;

    Ok((brx, bry))
}

/// Fit a line to collected edge points, or use axis-aligned fallback if insufficient points
///
/// This is used for edges that have only one finder pattern, where we walk along the edge
/// collecting sample points. If we don't get enough points (> 1), we fall back to an
/// axis-aligned line in the affine coordinate system.
fn qr_hom_fit_edge_line(
    line: &mut qr_line,
    pts: &mut [qr_point],
    npts: usize,
    finder: &qr_finder,
    aff: &qr_aff,
    edge_axis: i32,
) {
    if npts > 1 {
        qr_line_fit_points(line, pts, npts, aff.res);
    } else {
        // Project reference point from the finder pattern
        let p = if edge_axis == 1 {
            // Right edge: project from UR finder, extending 3 modules to the right
            qr_aff_project(aff, finder.o[0] + 3 * finder.size[0], finder.o[1])
        } else {
            // Bottom edge (axis 3): project from DL finder, extending 3 modules down
            qr_aff_project(aff, finder.o[0], finder.o[1] + 3 * finder.size[1])
        };

        // Calculate normalization shift (always uses column 1 of affine matrix)
        let shift = 0.max(
            qr_ilog((aff.fwd[0][1].abs()).max(aff.fwd[1][1].abs()) as u32) - ((aff.res + 1) >> 1),
        );
        let round = (1 << shift) >> 1;

        // Compute line coefficients using appropriate matrix column
        if edge_axis == 1 {
            // Right edge uses column 1 (vertical direction in affine space)
            line[0] = (aff.fwd[1][1] + round) >> shift;
            line[1] = (-aff.fwd[0][1] + round) >> shift;
        } else {
            // Bottom edge uses column 0 (horizontal direction in affine space)
            line[0] = (aff.fwd[1][0] + round) >> shift;
            line[1] = (-aff.fwd[0][0] + round) >> shift;
        }

        // Compute line constant term.
        //
        // zbar writes this out twice, once per edge, and the bottom-edge copy
        // reads its normal out of the *right* edge's line — `l[1][0]*p[0] +
        // l[1][1]*p[1]` where it means `l[3]`. That anchors the bottom edge to
        // a line perpendicular to the one it wants, and only bites when the
        // bottom edge collected at most one sample point, which is why it
        // survived there. Using this edge's own normal is the whole point of
        // the coefficients computed just above.
        line[2] = -(line[0] * p[0] + line[1] * p[1]);
    }
}

/// A cell in the sampling grid for homographic projection
///
/// Represents a mapping from a unit square to a quadrilateral in the image,
/// used for extracting QR code modules with perspective correction.
#[derive(Copy, Clone, Default)]
struct qr_hom_cell {
    /// Forward transformation matrix [3][3]
    pub(crate) fwd: [[i32; 3]; 3],
    /// X offset in image space
    pub(crate) x0: i32,
    /// Y offset in image space
    pub(crate) y0: i32,
    /// U offset in code space
    pub(crate) u0: i32,
    /// V offset in code space
    pub(crate) v0: i32,
}

/// Sampling grid for QR code module extraction
struct qr_sampling_grid {
    /// 2D array of homography cells for mapping between code and image space
    /// cells[i][j] represents the cell at row i, column j
    pub(crate) cells: Vec<Vec<qr_hom_cell>>,
    /// Mask indicating which modules are part of function patterns
    pub(crate) fpmask: Vec<u32>,
    /// Limits for each cell region
    pub(crate) cell_limits: [i32; 6],
}

/// collection of finder lines
#[derive(Default)]
pub(crate) struct QrFinderLines {
    lines: Vec<QrFinderLine>,
}

/// A cluster of finder lines that have been grouped together.
/// Contains indices into the parent ClusteredLines structure.
#[derive(Clone, Default)]
pub(crate) struct Cluster {
    /// Indices into the lines array of the parent ClusteredLines structure.
    line_indices: Vec<usize>,
}

/// Encapsulates finder lines and their clusters.
/// This structure owns both the lines and the clusters, with clusters
/// referencing lines via indices rather than raw pointers.
#[derive(Clone, Default)]
pub(crate) struct ClusteredLines {
    lines: Vec<QrFinderLine>,
    clusters: Vec<Cluster>,
}

impl ClusteredLines {
    /// Create a new ClusteredLines from a vector of lines
    pub fn new(lines: Vec<QrFinderLine>) -> Self {
        Self {
            lines,
            clusters: Vec::new(),
        }
    }

    /// Access a line by index
    pub fn line(&self, idx: usize) -> &QrFinderLine {
        &self.lines[idx]
    }

    /// Get the number of clusters
    pub fn cluster_count(&self) -> usize {
        self.clusters.len()
    }

    /// Get a cluster by index
    pub fn cluster(&self, idx: usize) -> &Cluster {
        &self.clusters[idx]
    }

    /// Access a specific line within a cluster
    pub fn cluster_line(&self, cluster_idx: usize, line_idx: usize) -> &QrFinderLine {
        let line_index = self.clusters[cluster_idx].line_indices[line_idx];
        &self.lines[line_index]
    }

    /// Iterate over lines in a cluster
    pub fn cluster_lines(&self, cluster_idx: usize) -> impl Iterator<Item = &QrFinderLine> + '_ {
        self.clusters[cluster_idx]
            .line_indices
            .iter()
            .map(|&idx| &self.lines[idx])
    }
}

/// A point on the edge of a finder pattern. These are obtained from the
/// endpoints of the lines crossing this particular pattern.
#[derive(Copy, Clone, Default)]
pub(crate) struct qr_finder_edge_pt {
    /// The location of the edge point.
    pos: qr_point,

    /// The (signed) perpendicular distance of the edge point from a line parallel
    /// to the edge passing through the finder center, in (u,v) coordinates.
    /// This is also re-used by RANSAC to store inlier flags.*/
    extent: i32,
}

/// The center of a finder pattern obtained from the crossing of one or more
/// clusters of horizontal finder lines with one or more clusters of vertical
/// finder lines.
#[derive(Clone, Default)]
pub(crate) struct qr_finder_center {
    /// The estimated location of the finder center.
    pos: qr_point,

    /// The list of edge points from the crossing lines.
    edge_pts: Vec<qr_finder_edge_pt>,

    /// The width of the three-module core.
    core: i32,
}

/// One scan across a candidate finder, perpendicular to its surviving
/// cluster. Positions are in subpixel units.
struct FinderProbe {
    /// Position of the scan along the cluster's own axis.
    fixed: i32,
    /// Center of the three-module core, along the scan.
    center: i32,
    /// Midpoints of the outer ring on either side of the core, along the
    /// scan. At most one of them is mirrored from the other.
    edges: [i32; 2],
}

/// Scan across a candidate finder at pixel `fixed` (a column when `axis` is
/// 0, a row when it is 1), starting from the pixel `seed` inside its core.
///
/// The core must be about three modules of black. On at least one side it
/// must be followed by about one module of white and one of black; a side
/// missing that pair has its outer edge mirrored from the other side.
fn probe_finder_cross_section(
    bin: &[u8],
    width: usize,
    height: usize,
    axis: usize,
    fixed: i32,
    seed: i32,
    module: i32,
) -> Option<FinderProbe> {
    let (scan_len, fixed_len) = if axis == 0 {
        (height, width)
    } else {
        (width, height)
    };
    if fixed < 0 || fixed >= fixed_len as i32 {
        return None;
    }
    let black = |p: i32| -> Option<bool> {
        if p < 0 || p >= scan_len as i32 {
            return None;
        }
        let (x, y) = if axis == 0 { (fixed, p) } else { (p, fixed) };
        Some(bin[y as usize * width + x as usize] != 0)
    };
    // Follow a run of `color` from `start` in direction `step`. Stop at its
    // end, the image boundary, or once its length exceeds `max`.
    let run_end = |start: i32, step: i32, color: bool, max: i32| {
        let mut p = start;
        while (p - start).abs() <= max && black(p) == Some(color) {
            p += step;
        }
        p
    };
    let about_one_module = |n: i32| n * 2 >= module && n * 2 <= 3 * module;

    if black(seed) != Some(true) {
        return None;
    }
    let core_start = run_end(seed, -1, true, 5 * module);
    let core_end = run_end(seed, 1, true, 5 * module);
    let core = core_end - core_start - 1;
    if core < 2 * module || core > 4 * module {
        return None;
    }
    let center = (core_start + core_end) * (1 << QR_FINDER_SUBPREC) / 2;

    let mut edges = [None, None];
    for (edge, (start, step)) in edges.iter_mut().zip([(core_start, -1), (core_end, 1)]) {
        let white_end = run_end(start, step, false, 2 * module);
        let ring_end = run_end(white_end, step, true, 2 * module);
        if about_one_module((white_end - start).abs())
            && about_one_module((ring_end - white_end).abs())
        {
            *edge = Some((white_end + ring_end - step) * (1 << QR_FINDER_SUBPREC) / 2);
        }
    }
    let edges = match edges {
        [Some(near), Some(far)] => [near, far],
        [Some(near), None] => [near, 2 * center - near],
        [None, Some(far)] => [2 * center - far, far],
        [None, None] => return None,
    };
    Some(FinderProbe {
        fixed: fixed << QR_FINDER_SUBPREC,
        center,
        edges,
    })
}

/// Recover a finder with one erased outer bar when at least two complete
/// finders already exist. A surviving cluster supplies one axis; three
/// perpendicular probes must confirm the central bar and at least one intact
/// white/black pair. Only the missing outer edge is inferred by symmetry.
/// The normal geometry, format and Reed-Solomon checks still decide whether
/// these candidates belong to a QR code.
///
/// At most `MAX_CLUSTERS` clusters per direction are examined and at most
/// `MAX_RECOVERED` centers added, so in a cluttered image the real damaged
/// finder may be missed.
fn recover_partial_finders(
    centers: &mut Vec<qr_finder_center>,
    horizontal: &ClusteredLines,
    vertical: &ClusteredLines,
    bin: &[u8],
    width: usize,
    height: usize,
) {
    const MAX_CLUSTERS: usize = 64;
    const MAX_RECOVERED: usize = 4;
    let original_count = centers.len();
    for (axis, clusters, direction) in [
        (0, horizontal, Direction::Horizontal),
        (1, vertical, Direction::Vertical),
    ] {
        for i in 0..clusters.cluster_count().min(MAX_CLUSTERS) {
            if centers.len() == original_count + MAX_RECOVERED {
                return;
            }
            let indices = &clusters.cluster(i).line_indices;
            let first = clusters.line(indices[0]);
            let last = clusters.line(*indices.last().unwrap());
            let middle = clusters.line(indices[indices.len() / 2]);
            let mut pos = middle.pos;
            pos[axis] += middle.len / 2;
            pos[1 - axis] = (first.pos[1 - axis] + last.pos[1 - axis]) / 2;
            if centers.iter().any(|c| {
                qr_point_distance2(&c.pos, &pos)
                    < (middle.len as u32).saturating_mul(middle.len as u32)
            }) {
                continue;
            }
            // The cluster must span most of the central three-module bar,
            // rather than just a few coincident scan lines through data.
            let span = last.pos[1 - axis] - first.pos[1 - axis];
            if span < middle.len / 2 || span > middle.len * 2 {
                continue;
            }
            let module = (middle.len >> QR_FINDER_SUBPREC) / 3;
            if module < 2 {
                continue;
            }
            let seed = pos[1 - axis] >> QR_FINDER_SUBPREC;
            let Some(probes) = [-module, 0, module]
                .into_iter()
                .map(|offset| {
                    let fixed = (pos[axis] >> QR_FINDER_SUBPREC) + offset;
                    probe_finder_cross_section(bin, width, height, axis, fixed, seed, module)
                })
                .collect::<Option<Vec<_>>>()
            else {
                continue;
            };
            pos[1 - axis] = probes.iter().map(|p| p.center).sum::<i32>() / 3;
            let mut edge_pts = qr_finder_get_edge_pts(clusters, &[i], direction);
            for probe in probes {
                for edge in probe.edges {
                    let mut point = pos;
                    point[axis] = probe.fixed;
                    point[1 - axis] = edge;
                    edge_pts.push(qr_finder_edge_pt {
                        pos: point,
                        ..Default::default()
                    });
                }
            }
            centers.push(qr_finder_center {
                pos,
                edge_pts,
                core: middle.len,
            });
        }
    }
}

/// Determine if a horizontal line crosses a vertical line.
///
/// # Returns
/// True if the lines cross, false otherwise.
pub(crate) fn qr_finder_lines_are_crossing(hline: &QrFinderLine, vline: &QrFinderLine) -> bool {
    hline.pos[0] <= vline.pos[0]
        && vline.pos[0] < hline.pos[0] + hline.len
        && vline.pos[1] <= hline.pos[1]
        && hline.pos[1] < vline.pos[1] + vline.len
}

/// Translate a point by the given offsets
///
/// Adds dx to the x coordinate and dy to the y coordinate.
pub(crate) fn qr_point_translate(point: &qr_point, dx: i32, dy: i32) -> qr_point {
    [point[0] + dx, point[1] + dy]
}

/// Calculate the squared distance between two points
///
/// Returns the squared Euclidean distance, which avoids the need for
/// expensive square root calculations when only relative distances matter.
///
/// Points are in sub-pixel units, so on a large image two of them can be far
/// enough apart that the square overflows the `int` zbar computes it in, where
/// it wraps and makes the pair look adjacent. Every caller only ranks or
/// thresholds these, so saturating keeps the ordering right for every distance
/// that still fits and collapses the rest — which are all beyond any threshold
/// anyway — onto the same ceiling.
pub(crate) fn qr_point_distance2(p1: &qr_point, p2: &qr_point) -> u32 {
    let dx = p1[0] as i64 - p2[0] as i64;
    let dy = p1[1] as i64 - p2[1] as i64;
    dx.saturating_mul(dx)
        .saturating_add(dy.saturating_mul(dy))
        .min(u32::MAX as i64) as u32
}

/// Check if three points are in counter-clockwise order
///
/// Returns the cross product of the vectors (p1-p0) and (p2-p0).
///
/// - Positive: points are in CCW order (in right-handed coordinate system)
/// - Zero: points are collinear
/// - Negative: points are in CW order
///
/// Like [`qr_point_distance2`], this is a product of coordinate differences
/// taken from unclamped sub-pixel positions, so it leaves 32 bits on a large
/// image. Callers want its sign (which way the triple turns), whether it is
/// zero (collinear), and its magnitude against a threshold — all three survive
/// saturation, where the wraparound the C relies on can reverse the turn.
///
/// The floor is `-i32::MAX` rather than `i32::MIN`, because the RANSAC inlier
/// test takes `.abs()` of the result.
pub(crate) fn qr_point_ccw(p0: &qr_point, p1: &qr_point, p2: &qr_point) -> i32 {
    let dx1 = p1[0] as i64 - p0[0] as i64;
    let dy1 = p1[1] as i64 - p0[1] as i64;
    let dx2 = p2[0] as i64 - p0[0] as i64;
    let dy2 = p2[1] as i64 - p0[1] as i64;

    dx1.saturating_mul(dy2)
        .saturating_sub(dy1.saturating_mul(dx2))
        .clamp(-(i32::MAX as i64), i32::MAX as i64) as i32
}

/// Evaluate a line equation at a point
///
/// Given a line defined by the equation A*x + B*y + C = 0,
/// this returns the value A*x + B*y + C for the given coordinates.
pub(crate) fn qr_line_eval(line: &qr_line, x: i32, y: i32) -> i32 {
    line[0] * x + line[1] * y + line[2]
}

pub(crate) fn qr_line_orient(_l: &mut qr_line, _x: i32, _y: i32) {
    if qr_line_eval(_l, _x, _y) < 0 {
        _l[0] = -_l[0];
        _l[1] = -_l[1];
        _l[2] = -_l[2];
    }
}

pub(crate) fn qr_line_isect(_l0: &qr_line, _l1: &qr_line) -> Option<qr_point> {
    let mut d = (*_l0)[0]
        .wrapping_mul((*_l1)[1])
        .wrapping_sub((*_l0)[1].wrapping_mul((*_l1)[0]));
    if d == 0 {
        return None;
    }
    let mut x = (*_l0)[1]
        .wrapping_mul((*_l1)[2])
        .wrapping_sub((*_l1)[1].wrapping_mul((*_l0)[2]));
    let mut y = (*_l1)[0]
        .wrapping_mul((*_l0)[2])
        .wrapping_sub((*_l0)[0].wrapping_mul((*_l1)[2]));
    if d < 0 {
        x = -x;
        y = -y;
        d = -d;
    }
    Some([qr_divround(x, d), qr_divround(y, d)])
}

/// Fit a line to covariance data using least-squares
///
/// # Parameters
/// - `_x0`, `_y0`: Centroid coordinates
/// - `_sxx`, `_sxy`, `_syy`: Covariance matrix values
/// - `_res`: Resolution bits for scaling
///
/// # Returns
/// Line equation (Ax + By + C = 0)
pub(crate) fn qr_line_fit(
    _x0: i32,
    _y0: i32,
    _sxx: i32,
    _sxy: i32,
    _syy: i32,
    _res: i32,
) -> qr_line {
    let u = (_sxx - _syy).abs();
    let v = -_sxy << 1;
    let w = qr_ihypot(u, v) as i32;

    // Compute shift factor to scale down into manageable range
    // Ensure product of any two of _l[0] and _l[1] fits within _res bits
    let dshift = 0.max(qr_ilog(u.max(v.abs()) as u32) + 1 - ((_res + 1) >> 1));
    let dround = (1 << dshift) >> 1;

    let mut line = qr_line::default();
    if _sxx > _syy {
        line[0] = (v + dround) >> dshift;
        line[1] = (u + w + dround) >> dshift;
    } else {
        line[0] = (u + w + dround) >> dshift;
        line[1] = (v + dround) >> dshift;
    }
    line[2] = -(_x0
        .wrapping_mul(line[0])
        .wrapping_add(_y0.wrapping_mul(line[1])));
    line
}

/// Perform a least-squares line fit to a list of points
///
/// At least two points are required.
///
/// # Parameters
/// - `_l`: Output line (Ax + By + C = 0)
/// - `_p`: Array of points
/// - `_np`: Number of points
/// - `_res`: Resolution bits for scaling
pub(crate) fn qr_line_fit_points(_l: &mut qr_line, _p: &mut [qr_point], _np: usize, _res: i32) {
    let mut sx: i32 = 0;
    let mut sy: i32 = 0;
    let mut xmin = i32::MAX;
    let mut xmax = i32::MIN;
    let mut ymin = i32::MAX;
    let mut ymax = i32::MIN;

    // Compute centroid and bounds
    for point in _p.iter() {
        let px = point[0];
        let py = point[1];
        sx = sx.wrapping_add(px);
        xmin = xmin.min(px);
        xmax = xmax.max(px);
        sy = sy.wrapping_add(py);
        ymin = ymin.min(py);
        ymax = ymax.max(py);
    }

    let xbar = (sx + (_np >> 1) as i32) / _np as i32;
    let ybar = (sy + (_np >> 1) as i32) / _np as i32;

    // Compute shift to prevent overflow in covariance calculation
    let sshift = 0.max(
        qr_ilog(
            (_np as u32).wrapping_mul(
                (xmax - xbar)
                    .max(xbar - xmin)
                    .max(ymax - ybar)
                    .max(ybar - ymin) as u32,
            ),
        ) - ((QR_INT_BITS - 1) >> 1),
    );
    let sround = (1 << sshift) >> 1;

    // Compute covariance matrix
    let mut sxx: i32 = 0;
    let mut sxy: i32 = 0;
    let mut syy: i32 = 0;
    for point in _p.iter().take(_np) {
        let dx = (point[0] - xbar + sround) >> sshift;
        let dy = (point[1] - ybar + sround) >> sshift;
        sxx = sxx.wrapping_add(dx.wrapping_mul(dx));
        sxy = sxy.wrapping_add(dx.wrapping_mul(dy));
        syy = syy.wrapping_add(dy.wrapping_mul(dy));
    }

    *_l = qr_line_fit(xbar, ybar, sxx, sxy, syy, _res);
}

/// An affine homography.
/// This maps from the image (at subpel resolution) to a square domain with
/// power-of-two sides (of res bits) and back.
#[derive(Copy, Clone, Default)]
pub(crate) struct qr_aff {
    /// Forward transformation matrix [2][2]
    pub(crate) fwd: [[i32; 2]; 2],
    /// Inverse transformation matrix [2][2]
    pub(crate) inv: [[i32; 2]; 2],
    /// X offset
    pub(crate) x0: i32,
    /// Y offset
    pub(crate) y0: i32,
    /// Resolution bits
    pub(crate) res: i32,
    /// Inverse resolution bits
    pub(crate) ires: i32,
}

pub(crate) fn qr_aff_init(
    _aff: &mut qr_aff,
    _p0: &qr_point,
    _p1: &qr_point,
    _p2: &qr_point,
    _res: i32,
) {
    // det is ensured to be positive by our caller.
    let dx1 = _p1[0] - _p0[0];
    let dx2 = _p2[0] - _p0[0];
    let dy1 = _p1[1] - _p0[1];
    let dy2 = _p2[1] - _p0[1];
    let det = dx1 * dy2 - dy1 * dx2;
    let ires = i32::max(((qr_ilog(det.unsigned_abs()) as u32 >> 1) - 2) as i32, 0);
    _aff.fwd[0][0] = dx1;
    _aff.fwd[0][1] = dx2;
    _aff.fwd[1][0] = dy1;
    _aff.fwd[1][1] = dy2;
    _aff.inv[0][0] = qr_divround(dy2 << _res, det >> ires);
    _aff.inv[0][1] = qr_divround(-dx2 << _res, det >> ires);
    _aff.inv[1][0] = qr_divround(-dy1 << _res, det >> ires);
    _aff.inv[1][1] = qr_divround(dx1 << _res, det >> ires);
    _aff.x0 = _p0[0];
    _aff.y0 = _p0[1];
    _aff.res = _res;
    _aff.ires = ires;
}

/// Map from the image (at subpel resolution) into the square domain.
pub(crate) fn qr_aff_unproject(_aff: &qr_aff, _x: i32, _y: i32) -> qr_point {
    let x = (_aff.inv[0][0]
        .wrapping_mul(_x.wrapping_sub(_aff.x0))
        .wrapping_add(_aff.inv[0][1].wrapping_mul(_y.wrapping_sub(_aff.y0)))
        .wrapping_add((1 << _aff.ires) >> 1))
        >> _aff.ires;
    let y = (_aff.inv[1][0]
        .wrapping_mul(_x.wrapping_sub(_aff.x0))
        .wrapping_add(_aff.inv[1][1].wrapping_mul(_y.wrapping_sub(_aff.y0)))
        .wrapping_add((1 << _aff.ires) >> 1))
        >> _aff.ires;
    [x, y]
}

/// Map from the square domain into the image (at subpel resolution).
pub(crate) fn qr_aff_project(_aff: &qr_aff, _u: i32, _v: i32) -> qr_point {
    let x = ((_aff.fwd[0][0]
        .wrapping_mul(_u)
        .wrapping_add(_aff.fwd[0][1].wrapping_mul(_v))
        .wrapping_add(1 << (_aff.res - 1)))
        >> _aff.res)
        .wrapping_add(_aff.x0);
    let y = ((_aff.fwd[1][0]
        .wrapping_mul(_u)
        .wrapping_add(_aff.fwd[1][1].wrapping_mul(_v))
        .wrapping_add(1 << (_aff.res - 1)))
        >> _aff.res)
        .wrapping_add(_aff.y0);
    [x, y]
}

/// A full homography.
/// Like the affine homography, this maps from the image (at subpel resolution)
/// to a square domain with power-of-two sides (of res bits) and back.
#[derive(Copy, Clone, Default)]
pub(crate) struct qr_hom {
    fwd: [[i32; 2]; 3],
    inv: [[i32; 2]; 3],
    fwd22: i32,
    inv22: i32,
    x0: i32,
    y0: i32,
    res: i32,
}

/// Initialize a homography mapping from four corner points
///
/// Computes both the forward and inverse homography transformations
/// from the given corner points to a square domain.
#[allow(clippy::too_many_arguments)]
pub(crate) fn qr_hom_init(
    _hom: &mut qr_hom,
    _x0: i32,
    _y0: i32,
    _x1: i32,
    _y1: i32,
    _x2: i32,
    _y2: i32,
    _x3: i32,
    _y3: i32,
    _res: i32,
) {
    // The cofactors below are quadratic in the corner spacing, so on a large
    // enough image they exceed 32 bits even for corners the caller has already
    // range-checked. zbar computes them in `int` and rides the signed overflow
    // into a transform that no longer describes anything; the wrapping here
    // reproduces that rather than trapping, and the resulting homography fails
    // the same way it does there — no sampling grid built from it can satisfy
    // the format-info or Reed-Solomon checks.
    let dx10 = _x1.wrapping_sub(_x0);
    let dx20 = _x2.wrapping_sub(_x0);
    let dx30 = _x3.wrapping_sub(_x0);
    let dx31 = _x3.wrapping_sub(_x1);
    let dx32 = _x3.wrapping_sub(_x2);
    let dy10 = _y1.wrapping_sub(_y0);
    let dy20 = _y2.wrapping_sub(_y0);
    let dy30 = _y3.wrapping_sub(_y0);
    let dy31 = _y3.wrapping_sub(_y1);
    let dy32 = _y3.wrapping_sub(_y2);
    let a20 = (dx32.wrapping_mul(dy10)).wrapping_sub(dx10.wrapping_mul(dy32));
    let a21 = (dx20.wrapping_mul(dy31)).wrapping_sub(dx31.wrapping_mul(dy20));
    let a22 = (dx32.wrapping_mul(dy31)).wrapping_sub(dx31.wrapping_mul(dy32));
    let a20_22 = a20.wrapping_add(a22);
    let a21_22 = a21.wrapping_add(a22);

    // Figure out if we need to downscale anything
    let b0 = qr_ilog(dx10.unsigned_abs().max(dy10.unsigned_abs())) + qr_ilog(a20_22.unsigned_abs());
    let b1 = qr_ilog(dx20.unsigned_abs().max(dy20.unsigned_abs())) + qr_ilog(a21_22.unsigned_abs());
    let b2 = qr_ilog(
        a20.unsigned_abs()
            .max(a21.unsigned_abs())
            .max(a22.unsigned_abs()),
    );
    let s1 = i32::max(0, _res + i32::max(i32::max(b0, b1), b2) - (QR_INT_BITS - 2));
    let r1 = qr_round_const(s1);

    // Compute the final coefficients of the forward transform
    // The 32x32->64 bit multiplies are really needed for accuracy with large versions
    _hom.fwd[0][0] = qr_fixmul(dx10, a20_22, r1, s1);
    _hom.fwd[0][1] = qr_fixmul(dx20, a21_22, r1, s1);
    _hom.x0 = _x0;
    _hom.fwd[1][0] = qr_fixmul(dy10, a20_22, r1, s1);
    _hom.fwd[1][1] = qr_fixmul(dy20, a21_22, r1, s1);
    _hom.y0 = _y0;
    _hom.fwd[2][0] = qr_shr(a20.wrapping_add(r1 as i32), s1);
    _hom.fwd[2][1] = qr_shr(a21.wrapping_add(r1 as i32), s1);
    _hom.fwd22 = if s1 > _res {
        qr_shr(
            a22.wrapping_add((r1 >> _res.clamp(0, 63)) as i32),
            s1 - _res,
        )
    } else {
        a22.wrapping_shl((_res - s1) as u32)
    };

    // Now compute the inverse transform
    let b0 = qr_ilog(
        dx10.unsigned_abs()
            .max(dx20.unsigned_abs())
            .max(dx30.unsigned_abs()),
    ) + qr_ilog(
        _hom.fwd[0][0]
            .unsigned_abs()
            .max(_hom.fwd[1][0].unsigned_abs()),
    );
    let b1 = qr_ilog(
        dy10.unsigned_abs()
            .max(dy20.unsigned_abs())
            .max(dy30.unsigned_abs()),
    ) + qr_ilog(
        _hom.fwd[0][1]
            .unsigned_abs()
            .max(_hom.fwd[1][1].unsigned_abs()),
    );
    let b2 = qr_ilog(a22.unsigned_abs()) - s1;
    let s2 = i32::max(0, i32::max(b0, b1) + b2 - (QR_INT_BITS - 3));
    let r2 = qr_round_const(s2);
    let s1 = s1 + s2;
    let r1 = qr_round_const(s1);

    // The 32x32->64 bit multiplies are really needed for accuracy with large versions
    _hom.inv[0][0] = qr_fixmul(_hom.fwd[1][1], a22, r1, s1);
    _hom.inv[0][1] = qr_fixmul(_hom.fwd[0][1].wrapping_neg(), a22, r1, s1);
    _hom.inv[1][0] = qr_fixmul(_hom.fwd[1][0].wrapping_neg(), a22, r1, s1);
    _hom.inv[1][1] = qr_fixmul(_hom.fwd[0][0], a22, r1, s1);
    _hom.inv[2][0] = qr_fixmul(
        _hom.fwd[1][0],
        _hom.fwd[2][1],
        -qr_extmul(_hom.fwd[1][1], _hom.fwd[2][0], r2),
        s2,
    );
    _hom.inv[2][1] = qr_fixmul(
        _hom.fwd[0][1],
        _hom.fwd[2][0],
        -qr_extmul(_hom.fwd[0][0], _hom.fwd[2][1], r2),
        s2,
    );
    _hom.inv22 = qr_fixmul(
        _hom.fwd[0][0],
        _hom.fwd[1][1],
        -qr_extmul(_hom.fwd[0][1], _hom.fwd[1][0], r2),
        s2,
    );
    _hom.res = _res;
}

/// Fit a homography to correct large-scale perspective distortion
///
/// This function attempts to correct perspective distortion by fitting lines
/// to the edges of the QR code area and then building a homography transformation.
#[allow(clippy::too_many_arguments)]
fn qr_hom_fit(
    _hom: &mut qr_hom,
    _ul: &mut qr_finder,
    _ur: &mut qr_finder,
    _dl: &mut qr_finder,
    _p: &mut [qr_point],
    _aff: &qr_aff,
    rng: &mut ChaCha8Rng,
    img: &[u8],
    _width: i32,
    _height: i32,
) -> i32 {
    let mut l: [qr_line; 4] = [[0; 3]; 4];

    // We attempt to correct large-scale perspective distortion by fitting lines
    // to the edge of the code area.

    // Fitting lines is easy for the edges on which we have two finder patterns.
    // After the fit, UL is guaranteed to be on the proper side, but if either of
    // the other two finder patterns aren't, something is wrong.
    qr_finder_ransac(_ul, _aff, rng, 0);
    qr_finder_ransac(_dl, _aff, rng, 0);
    qr_line_fit_finder_pair(&mut l[0], _aff, _ul, _dl, 0);
    if qr_line_eval(&l[0], _dl.center().pos[0], _dl.center().pos[1]) < 0
        || qr_line_eval(&l[0], _ur.center().pos[0], _ur.center().pos[1]) < 0
    {
        return -1;
    }
    qr_finder_ransac(_ul, _aff, rng, 2);
    qr_finder_ransac(_ur, _aff, rng, 2);
    qr_line_fit_finder_pair(&mut l[2], _aff, _ul, _ur, 2);
    if qr_line_eval(&l[2], _dl.center().pos[0], _dl.center().pos[1]) < 0
        || qr_line_eval(&l[2], _ur.center().pos[0], _ur.center().pos[1]) < 0
    {
        return -1;
    }

    // The edges which only have one finder pattern are more difficult.
    let drv = _ur.size[1] >> 1;
    qr_finder_ransac(_ur, _aff, rng, 1);
    let mut dru = 0;
    if qr_line_fit_finder_edge(&mut l[1], _ur, 1, _aff.res) >= 0 {
        if qr_line_eval(&l[1], _ul.center().pos[0], _ul.center().pos[1]) < 0
            || qr_line_eval(&l[1], _dl.center().pos[0], _dl.center().pos[1]) < 0
        {
            return -1;
        }
        // Figure out the change in ru for a given change in rv when stepping along the fitted line
        dru = match qr_aff_line_step(_aff, &l[1], 1, drv) {
            Ok(v) => v,
            Err(_) => return -1,
        };
    }
    let mut ru = _ur.o[0] + 3 * _ur.size[0] - 2 * dru;
    let mut rv = _ur.o[1] - 2 * drv;

    let dbu = _dl.size[0] >> 1;
    qr_finder_ransac(_dl, _aff, rng, 3);
    let mut dbv = 0;
    if qr_line_fit_finder_edge(&mut l[3], _dl, 3, _aff.res) >= 0 {
        if qr_line_eval(&l[3], _ul.center().pos[0], _ul.center().pos[1]) < 0
            || qr_line_eval(&l[3], _ur.center().pos[0], _ur.center().pos[1]) < 0
        {
            return -1;
        }
        // Figure out the change in bv for a given change in bu when stepping along the fitted line
        dbv = match qr_aff_line_step(_aff, &l[3], 0, dbu) {
            Ok(v) => v,
            Err(_) => return -1,
        };
    }
    let mut bu = _dl.o[0] - 2 * dbu;
    let mut bv = _dl.o[1] + 3 * _dl.size[1] - 2 * dbv;

    // Set up the initial point lists. zbar sizes these up front from the number
    // of steps the walk below can take and doubles them by hand when it runs
    // out; that estimate divides by the step size, which is a module size
    // halved and so may be zero. `Vec` grows on its own, so the estimate is
    // simply not needed here.
    let mut nr = _ur.ninliers[1];
    let mut rlastfit = nr;
    let mut r: Vec<qr_point> = _ur.edge_pts[1][..nr as usize]
        .iter()
        .map(|p| p.pos)
        .collect();

    let mut nb = _dl.ninliers[3];
    let mut blastfit = nb;
    let mut b: Vec<qr_point> = _dl.edge_pts[3][..nb as usize]
        .iter()
        .map(|p| p.pos)
        .collect();

    // Set up the step parameters for the affine projection
    let ox = (_aff.x0 << _aff.res) + (1 << (_aff.res - 1));
    let oy = (_aff.y0 << _aff.res) + (1 << (_aff.res - 1));
    let mut rx = _aff.fwd[0][0] * ru + _aff.fwd[0][1] * rv + ox;
    let mut ry = _aff.fwd[1][0] * ru + _aff.fwd[1][1] * rv + oy;
    let mut drxi = _aff.fwd[0][0] * dru + _aff.fwd[0][1] * drv;
    let mut dryi = _aff.fwd[1][0] * dru + _aff.fwd[1][1] * drv;
    let drxj = _aff.fwd[0][0] * _ur.size[0];
    let dryj = _aff.fwd[1][0] * _ur.size[0];
    let mut bx = _aff.fwd[0][0] * bu + _aff.fwd[0][1] * bv + ox;
    let mut by = _aff.fwd[1][0] * bu + _aff.fwd[1][1] * bv + oy;
    let mut dbxi = _aff.fwd[0][0] * dbu + _aff.fwd[0][1] * dbv;
    let mut dbyi = _aff.fwd[1][0] * dbu + _aff.fwd[1][1] * dbv;
    let dbxj = _aff.fwd[0][1] * _dl.size[1];
    let dbyj = _aff.fwd[1][1] * _dl.size[1];

    // Now step along the lines, looking for new sample points
    let mut nrempty = 0;
    let mut nbempty = 0;
    loop {
        let rdone = rv >= bv.min((_dl.o[1] + bv) >> 1) || nrempty > 14;
        let bdone = bu >= ru.min((_ur.o[0] + ru) >> 1) || nbempty > 14;

        if !rdone && (bdone || rv < bu) {
            let x0 = (rx + drxj) >> (_aff.res + QR_FINDER_SUBPREC);
            let y0 = (ry + dryj) >> (_aff.res + QR_FINDER_SUBPREC);
            let x1 = (rx - drxj) >> (_aff.res + QR_FINDER_SUBPREC);
            let y1 = (ry - dryj) >> (_aff.res + QR_FINDER_SUBPREC);

            let mut pt = qr_point::default();
            let mut ret = qr_finder_quick_crossing_check(img, _width, _height, x0, y0, x1, y1, 1);
            if ret == 0 {
                ret = qr_finder_locate_crossing(img, _width, _height, x0, y0, x1, y1, 1, &mut pt);
            }

            if ret >= 0 {
                if ret == 0 {
                    r.push(pt);
                    let q = qr_aff_unproject(_aff, pt[0], pt[1]);
                    // Move the current point halfway towards the crossing
                    ru = (ru + q[0]) >> 1;
                    // But ensure that rv monotonically increases
                    if q[1] + drv > rv {
                        rv = (rv + q[1]) >> 1;
                    }
                    rx = _aff.fwd[0][0] * ru + _aff.fwd[0][1] * rv + ox;
                    ry = _aff.fwd[1][0] * ru + _aff.fwd[1][1] * rv + oy;
                    nr += 1;
                    // Re-fit the line to update the step direction periodically
                    if nr > 1.max(rlastfit + (rlastfit >> 2)) {
                        qr_line_fit_points(&mut l[1], &mut r, nr as usize, _aff.res);
                        if let Ok(new_dru) = qr_aff_line_step(_aff, &l[1], 1, drv) {
                            dru = new_dru;
                            drxi = _aff.fwd[0][0] * dru + _aff.fwd[0][1] * drv;
                            dryi = _aff.fwd[1][0] * dru + _aff.fwd[1][1] * drv;
                        }
                        rlastfit = nr;
                    }
                }
                nrempty = 0;
            } else {
                nrempty += 1;
            }
            ru += dru;
            // Our final defense: if we overflow, stop
            if rv + drv > rv {
                rv += drv;
            } else {
                nrempty = i32::MAX;
            }
            rx += drxi;
            ry += dryi;
        } else if !bdone {
            let x0 = (bx + dbxj) >> (_aff.res + QR_FINDER_SUBPREC);
            let y0 = (by + dbyj) >> (_aff.res + QR_FINDER_SUBPREC);
            let x1 = (bx - dbxj) >> (_aff.res + QR_FINDER_SUBPREC);
            let y1 = (by - dbyj) >> (_aff.res + QR_FINDER_SUBPREC);

            let mut pt = qr_point::default();
            let mut ret = qr_finder_quick_crossing_check(img, _width, _height, x0, y0, x1, y1, 1);
            if ret == 0 {
                ret = qr_finder_locate_crossing(img, _width, _height, x0, y0, x1, y1, 1, &mut pt);
            }

            if ret >= 0 {
                if ret == 0 {
                    b.push(pt);
                    let q = qr_aff_unproject(_aff, pt[0], pt[1]);
                    // Move the current point halfway towards the crossing
                    // But ensure that bu monotonically increases
                    if q[0] + dbu > bu {
                        bu = (bu + q[0]) >> 1;
                    }
                    bv = (bv + q[1]) >> 1;
                    bx = _aff.fwd[0][0] * bu + _aff.fwd[0][1] * bv + ox;
                    by = _aff.fwd[1][0] * bu + _aff.fwd[1][1] * bv + oy;
                    nb += 1;
                    // Re-fit the line to update the step direction periodically
                    if nb > 1.max(blastfit + (blastfit >> 2)) {
                        qr_line_fit_points(&mut l[3], &mut b, nb as usize, _aff.res);
                        if let Ok(new_dbv) = qr_aff_line_step(_aff, &l[3], 0, dbu) {
                            dbv = new_dbv;
                            dbxi = _aff.fwd[0][0] * dbu + _aff.fwd[0][1] * dbv;
                            dbyi = _aff.fwd[1][0] * dbu + _aff.fwd[1][1] * dbv;
                        }
                        blastfit = nb;
                    }
                }
                nbempty = 0;
            } else {
                nbempty += 1;
            }
            // Our final defense: if we overflow, stop
            if bu + dbu > bu {
                bu += dbu;
            } else {
                nbempty = i32::MAX;
            }
            bv += dbv;
            bx += dbxi;
            by += dbyi;
        } else {
            break;
        }
    }

    // Fit the new lines
    qr_hom_fit_edge_line(&mut l[1], &mut r, nr as usize, _ur, _aff, 1);
    qr_hom_fit_edge_line(&mut l[3], &mut b, nb as usize, _dl, _aff, 3);

    // It's plausible for corners to be somewhat outside the image, but too far
    // and too much of the pattern will be gone for it to be decodable.
    //
    // C writes the upper bound as `_width << QR_FINDER_SUBPREC + 1`, and `+`
    // binds tighter than `<<`, so the shift is by SUBPREC+1: the limit is two
    // image widths in finder units, not one width plus one.
    let corner_in_range = |p: &qr_point| {
        p[0] >= (-_width << QR_FINDER_SUBPREC)
            && p[0] < (_width << (QR_FINDER_SUBPREC + 1))
            && p[1] >= (-_height << QR_FINDER_SUBPREC)
            && p[1] < (_height << (QR_FINDER_SUBPREC + 1))
    };

    // Compute line intersections
    for i in 0..4 {
        _p[i] = match qr_line_isect(&l[i & 1], &l[2 + (i >> 1)]) {
            Some(p) => p,
            None => return -1,
        };
        if !corner_in_range(&_p[i]) {
            return -1;
        }
    }

    // By default, use the edge intersection point for the bottom-right corner
    let mut brx = _p[3][0];
    let mut bry = _p[3][1];

    // However, if our average version estimate is greater than 1, try to search for an alignment pattern
    let version4 = _ul.eversion[0] + _ul.eversion[1] + _ur.eversion[0] + _dl.eversion[1];
    if version4 > 4 {
        let mut cell = qr_hom_cell::default();
        let mut p3 = qr_point::default();
        let dim = 17 + version4;
        qr_hom_cell_init(
            &mut cell,
            0,
            0,
            dim - 1,
            0,
            0,
            dim - 1,
            dim - 1,
            dim - 1,
            _p[0][0],
            _p[0][1],
            _p[1][0],
            _p[1][1],
            _p[2][0],
            _p[2][1],
            _p[3][0],
            _p[3][1],
        );
        if qr_alignment_pattern_search(&mut p3, &cell, dim - 7, dim - 7, 4, img, _width, _height)
            >= 0
        {
            // We do need four points in a square to initialize our homography,
            // so project the point from the alignment center to the corner of the code area
            match qr_hom_project_alignment_to_corner(_p, &p3, dim) {
                // The projected corner gets the same range check as the four
                // intersections above. Unlike them it comes out of a division
                // by a near-degenerate determinant, so it can land hundreds of
                // image widths away — far enough that the products in
                // `qr_hom_init` overflow. zbar has the same gap and rides the
                // wraparound into a garbage transform; there is nothing to
                // salvage from such a projection, so fall back to the edge
                // intersection, which is the corner that would have been used
                // had the alignment search simply failed.
                Ok((x, y)) if corner_in_range(&[x, y]) => {
                    brx = x;
                    bry = y;
                }
                Ok(_) => {}
                Err(_) => return -1,
            }
        }
    }

    // Now we have four points that map to a square: initialize the projection
    qr_hom_init(
        _hom,
        _p[0][0],
        _p[0][1],
        _p[1][0],
        _p[1][1],
        _p[2][0],
        _p[2][1],
        brx,
        bry,
        QR_HOM_BITS,
    );

    0
}

/// Finish a partial projection, converting from homogeneous coordinates to the
/// normal 2-D representation.
/// In loops, we can avoid many multiplies by computing the homogeneous _x, _y,
/// and _w incrementally, but we cannot avoid the divisions, done here.
pub(crate) fn qr_hom_fproject(_hom: &qr_hom, mut _x: i32, mut _y: i32, mut _w: i32) -> qr_point {
    if _w == 0 {
        [
            if _x < 0 { i32::MIN } else { i32::MAX },
            if _y < 0 { i32::MIN } else { i32::MAX },
        ]
    } else {
        if _w < 0 {
            _x = _x.wrapping_neg();
            _y = _y.wrapping_neg();
            _w = _w.wrapping_neg();
        }
        [
            qr_divround(_x, _w).wrapping_add(_hom.x0),
            qr_divround(_y, _w).wrapping_add(_hom.y0),
        ]
    }
}

/// All the information we've collected about a finder pattern in the current
/// configuration.
#[derive(Default)]
struct qr_finder {
    /// The module size along each axis (in the square domain).
    size: [i32; 2],

    /// The version estimated from the module size along each axis.
    eversion: [i32; 2],

    /// The list of classified edge points for each edge.
    edge_pts: [Vec<qr_finder_edge_pt>; 4],

    /// The number of inliers found after running RANSAC on each edge.
    ninliers: [i32; 4],

    /// The center of the finder pattern (in the square domain).
    o: qr_point,

    /// The finder center information from the original image.
    center: qr_finder_center,
}

impl qr_finder {
    /// Gets the finder center information from the original image.
    fn center(&self) -> &qr_finder_center {
        &self.center
    }

    /// Sets the finder center information from the original image.
    fn set_center(&mut self, center: qr_finder_center) {
        self.center = center;
    }

    /// Computes the index of the edge each edge point belongs to, and its (signed)
    /// distance along the corresponding axis from the center of the finder pattern
    /// (in the square domain), using homography projection.
    ///
    /// This is similar to `edge_pts_aff_classify` but uses full homography
    /// projection which can fail (return infinity). Failed projections are marked
    /// with edge=4.
    ///
    /// The resulting list of edge points is sorted by edge index, with ties broken
    /// by extent.
    fn edge_pts_hom_classify(&mut self, hom: &qr_hom) {
        let center = &mut self.center;

        // Clear all edge point vectors
        for edge_vec in &mut self.edge_pts {
            edge_vec.clear();
        }

        for edge_pt in center.edge_pts.iter() {
            let (edge, extent) = match qr_hom_unproject(hom, edge_pt.pos[0], edge_pt.pos[1]) {
                Ok(mut q) => {
                    // Successful projection
                    q = qr_point_translate(&q, -self.o[0], -self.o[1]);
                    let d = i32::from(q[1].abs() > q[0].abs());
                    let e = d << 1 | i32::from(q[d as usize] >= 0);
                    (e, q[d as usize])
                }
                Err(q) => {
                    // Projection failed (went to infinity)
                    (4, q[0])
                }
            };

            if edge < 4 {
                self.edge_pts[edge as usize].push(qr_finder_edge_pt {
                    pos: edge_pt.pos,
                    extent,
                });
            }
        }

        // Sort each edge's points by extent
        for edge_vec in &mut self.edge_pts {
            edge_vec.sort_by_key(|e| e.extent);
        }
    }

    /// Computes the index of the edge each edge point belongs to, and its (signed)
    /// distance along the corresponding axis from the center of the finder pattern
    /// (in the square domain).
    /// The resulting list of edge points is sorted by edge index, with ties broken
    /// by extent.
    fn edge_pts_aff_classify(&mut self, _aff: &qr_aff) {
        let center = &mut self.center;

        // Clear all edge point vectors
        for edge_vec in &mut self.edge_pts {
            edge_vec.clear();
        }

        for edge_pt in center.edge_pts.iter() {
            let mut q = qr_aff_unproject(_aff, edge_pt.pos[0], edge_pt.pos[1]);
            q = qr_point_translate(&q, -self.o[0], -self.o[1]);
            let d = i32::from(q[1].abs() > q[0].abs());
            let e = d << 1 | i32::from(q[d as usize] >= 0);

            self.edge_pts[e as usize].push(qr_finder_edge_pt {
                pos: edge_pt.pos,
                extent: q[d as usize],
            });
        }

        // Sort each edge's points by extent
        for edge_vec in &mut self.edge_pts {
            edge_vec.sort_by_key(|e| e.extent);
        }
    }

    /// Estimates the size of a module after classifying the edge points.
    ///
    /// _width:  The distance between UL and UR in the square domain.
    /// _height: The distance between UL and DL in the square domain.
    ///
    /// Returns 0 on success, or -1 if the module size or version could not be estimated.
    fn estimate_module_size_and_version(&mut self, _width: i32, _height: i32) -> i32 {
        let mut offs = qr_point::default();
        let mut sums: [i32; 4] = [0; 4];
        let mut nsums: [i32; 4] = [0; 4];

        for e in 0..4 {
            let n = self.edge_pts[e].len() as i32;
            if n > 0 {
                // Average the samples for this edge, dropping the top and bottom 25%
                let mut sum: i32 = 0;
                let start = (n >> 2) as usize;
                let end = (n - (n >> 2)) as usize;
                for pt in &self.edge_pts[e][start..end] {
                    sum = sum.wrapping_add(pt.extent);
                }
                let n_trimmed = n - ((n >> 2) << 1);
                let mean = qr_divround(sum, n_trimmed);
                offs[e >> 1] = offs[e >> 1].wrapping_add(mean);
                sums[e] = sum;
                nsums[e] = n_trimmed;
            } else {
                nsums[e] = 0;
                sums[e] = 0;
            }
        }

        // If we have samples on both sides of an axis, refine our idea of where the
        // unprojected finder center is located.
        if !self.edge_pts[0].is_empty() && !self.edge_pts[1].is_empty() {
            self.o[0] = self.o[0].wrapping_sub(offs[0] >> 1);
            sums[0] = sums[0].wrapping_sub((offs[0].wrapping_mul(nsums[0])) >> 1);
            sums[1] = sums[1].wrapping_sub((offs[0].wrapping_mul(nsums[1])) >> 1);
        }
        if !self.edge_pts[2].is_empty() && !self.edge_pts[3].is_empty() {
            self.o[1] = self.o[1].wrapping_sub(offs[1] >> 1);
            sums[2] = sums[2].wrapping_sub((offs[1].wrapping_mul(nsums[2])) >> 1);
            sums[3] = sums[3].wrapping_sub((offs[1].wrapping_mul(nsums[3])) >> 1);
        }

        // We must have _some_ samples along each axis... if we don't, our transform
        // must be pretty severely distorting the original square (e.g., with
        // coordinates so large as to cause overflow).
        let mut nusize = nsums[0].wrapping_add(nsums[1]);
        if nusize <= 0 {
            return -1;
        }

        // The module size is 1/3 the average edge extent.
        nusize = nusize.wrapping_mul(3);
        let mut usize = sums[1].wrapping_sub(sums[0]);
        usize = ((usize.wrapping_shl(1)).wrapping_add(nusize)) / (nusize.wrapping_shl(1));
        if usize <= 0 {
            return -1;
        }

        // Now estimate the version directly from the module size and the distance
        // between the finder patterns.
        // This is done independently using the extents along each axis.
        // If either falls significantly outside the valid range (1 to 40), reject the
        // configuration.
        let Some(uversion) = estimate_version(_width, usize) else {
            return -1;
        };

        // Now do the same for the other axis.
        let mut nvsize = nsums[2].wrapping_add(nsums[3]);
        if nvsize <= 0 {
            return -1;
        }
        nvsize = nvsize.wrapping_mul(3);
        let mut vsize = sums[3].wrapping_sub(sums[2]);
        vsize = ((vsize.wrapping_shl(1)).wrapping_add(nvsize)) / (nvsize.wrapping_shl(1));
        if vsize <= 0 {
            return -1;
        }

        let Some(vversion) = estimate_version(_height, vsize) else {
            return -1;
        };

        // If the estimated version using extents along one axis is significantly
        // different than the estimated version along the other axis, then the axes
        // have significantly different scalings (relative to the grid).
        // This can happen, e.g., when we have multiple adjacent QR codes, and we've
        // picked two finder patterns from one and the third finder pattern from
        // another
        if versions_differ(uversion, vversion, large_version_slack) {
            return -1;
        }

        self.size[0] = usize;
        self.size[1] = vsize;

        // We intentionally do not compute an average version from the sizes along
        // both axes.
        // In the presence of projective distortion, one of them will be much more
        // accurate than the other.
        self.eversion[0] = uversion;
        self.eversion[1] = vversion;

        0
    }
}

/// Eliminate outliers from the classified edge points with RANSAC.
///
/// Uses the RANSAC (RANdom SAmple Consensus) algorithm to identify inliers
/// among the edge points and eliminate outliers.
fn qr_finder_ransac(_f: &mut qr_finder, _hom: &qr_aff, rng: &mut ChaCha8Rng, _e: i32) {
    let edge_idx = _e as usize;
    let n = _f.edge_pts[edge_idx].len() as i32;
    let mut best_ninliers = 0;

    if n > 1 {
        // 17 iterations is enough to guarantee an outlier-free sample with more
        // than 99% probability given as many as 50% outliers.
        let mut max_iters = 17;
        let mut iter_count = 0;

        while iter_count < max_iters {
            iter_count += 1;

            // Pick two random points on this edge
            let p0i = rng.random_range(0..n) as usize;
            let mut p1i = rng.random_range(0..n - 1) as usize;
            if p1i >= p0i {
                p1i += 1;
            }

            let p0 = _f.edge_pts[edge_idx][p0i].pos;
            let p1 = _f.edge_pts[edge_idx][p1i].pos;

            // If the corresponding line is not within 45 degrees of the proper
            // orientation in the square domain, reject it outright.
            // This can happen, e.g., when highly skewed orientations cause points to
            // be misclassified into the wrong edge.
            let mut q0 = qr_aff_unproject(_hom, p0[0], p0[1]);
            let mut q1 = qr_aff_unproject(_hom, p1[0], p1[1]);
            q0 = qr_point_translate(&q0, -_f.o[0], -_f.o[1]);
            q1 = qr_point_translate(&q1, -_f.o[0], -_f.o[1]);

            if (q0[(_e >> 1) as usize] - q1[(_e >> 1) as usize]).abs()
                > (q0[(1 - (_e >> 1)) as usize] - q1[(1 - (_e >> 1)) as usize]).abs()
            {
                continue;
            }

            // Identify the other edge points which are inliers.
            // The squared distance should be distributed as a Chi^2 distribution
            // with one degree of freedom, which means for a 95% confidence the
            // point should lie within a factor 3.8414588 ~= 4 times the expected
            // variance of the point locations.
            // We grossly approximate the standard deviation as 1 pixel in one
            // direction, and 0.5 pixels in the other (because we average two
            // coordinates).
            let thresh = qr_isqrt(
                qr_point_distance2(&p0, &p1).saturating_mul(1 << (2 * QR_FINDER_SUBPREC + 1)),
            ) as i32;
            let mut ninliers = 0;

            for pt in &mut _f.edge_pts[edge_idx][..n as usize] {
                if qr_point_ccw(&p0, &p1, &pt.pos).abs() <= thresh {
                    pt.extent |= 1;
                    ninliers += 1;
                } else {
                    pt.extent &= !1;
                }
            }

            if ninliers > best_ninliers {
                for pt in &mut _f.edge_pts[edge_idx][..n as usize] {
                    pt.extent <<= 1;
                }
                best_ninliers = ninliers;

                // The actual number of iterations required is
                //   log(1-alpha)/log(1-r*r),
                // where alpha is the required probability of taking a sample with
                // no outliers (e.g., 0.99) and r is the estimated ratio of inliers
                // (e.g. ninliers/n).
                // This is just a rough (but conservative) approximation, but it
                // should be good enough to stop the iteration early when we find
                // a good set of inliers.
                if ninliers > n >> 1 {
                    max_iters = (67 * n - 63 * ninliers - 1) / (n << 1);
                }
            }
        }

        // Now collect all the inliers at the beginning of the list.
        //
        // zbar means to swap here but saves the wrong element — `tmp` takes
        // `edge_pts[i]` where it wants `edge_pts[j]` — so it copies the inlier
        // down and drops whatever sat at `j`. Only the first `ninliers` entries
        // are ever read again (the line fit takes that many, and the next
        // classification pass rebuilds the list from scratch), so the two agree
        // on everything observable: over 100k randomised runs driven from a
        // shared random stream, the inlier count and every collected point
        // match, and the difference stays in the tail.
        let mut i = 0;
        let mut j = 0;
        while j < best_ninliers as usize {
            if _f.edge_pts[edge_idx][i].extent & 2 != 0 {
                if j < i {
                    _f.edge_pts[edge_idx].swap(i, j);
                }
                j += 1;
            }
            i += 1;
        }
    }

    _f.ninliers[edge_idx] = best_ninliers;
}

/// Perform a least-squares line fit to an edge of a finder pattern using the inliers found by RANSAC.
fn qr_line_fit_finder_edge(_l: &mut qr_line, _f: &qr_finder, _e: i32, _res: i32) -> i32 {
    let npts = _f.ninliers[_e as usize] as usize;
    if npts < 2 {
        return -1;
    }

    let mut pts: Vec<qr_point> = _f.edge_pts[_e as usize]
        .iter()
        .take(npts)
        .map(|ep| ep.pos)
        .collect();

    qr_line_fit_points(_l, &mut pts, npts, _res);

    // Make sure the center of the finder pattern lies in the positive halfspace of the line.
    qr_line_orient(_l, _f.center().pos[0], _f.center().pos[1]);

    0
}

/// Perform a least-squares line fit to a pair of common finder edges using the inliers found by RANSAC.
///
/// Unlike a normal edge fit, we guarantee that this one succeeds by creating at
/// least one point on each edge using the estimated module size if it has no inliers.
fn qr_line_fit_finder_pair(
    _l: &mut qr_line,
    _aff: &qr_aff,
    _f0: &qr_finder,
    _f1: &qr_finder,
    _e: i32,
) {
    let mut n0 = _f0.ninliers[_e as usize] as usize;
    let n1 = _f1.ninliers[_e as usize] as usize;

    // We could write a custom version of qr_line_fit_points that accesses
    // edge_pts directly, but this saves on code size and doesn't measurably slow things down.
    let npts = usize::max(n0, 1) + usize::max(n1, 1);
    let mut pts = vec![qr_point::default(); npts];

    if n0 > 0 {
        for (i, edge_point) in _f0.edge_pts[_e as usize].iter().take(n0).enumerate() {
            pts[i] = edge_point.pos;
        }
    } else {
        let mut q: qr_point = [_f0.o[0], _f0.o[1]];
        q[(_e >> 1) as usize] += _f0.size[(_e >> 1) as usize] * (2 * (_e & 1) - 1);
        pts[0] = qr_aff_project(_aff, q[0], q[1]);
        n0 += 1;
    }

    if n1 > 0 {
        for (i, edge_point) in _f1.edge_pts[_e as usize].iter().take(n1).enumerate() {
            pts[n0 + i] = edge_point.pos;
        }
    } else {
        let mut q: qr_point = [_f1.o[0], _f1.o[1]];
        q[(_e >> 1) as usize] += _f1.size[(_e >> 1) as usize] * (2 * (_e & 1) - 1);
        pts[n0] = qr_aff_project(_aff, q[0], q[1]);
    }

    qr_line_fit_points(_l, &mut pts, npts, _aff.res);

    // Make sure at least one finder center lies in the positive halfspace.
    qr_line_orient(_l, _f0.center().pos[0], _f0.center().pos[1]);
}

/// Map from the image (at subpel resolution) into the square domain.
/// Returns `Err(point)` with infinity values if the point went to infinity,
/// otherwise returns `Ok(point)` with the projected coordinates.
pub(crate) fn qr_hom_unproject(
    _hom: &qr_hom,
    mut _x: i32,
    mut _y: i32,
) -> Result<qr_point, qr_point> {
    _x = _x.wrapping_sub(_hom.x0);
    _y = _y.wrapping_sub(_hom.y0);
    let mut x = _hom.inv[0][0]
        .wrapping_mul(_x)
        .wrapping_add(_hom.inv[0][1].wrapping_mul(_y));
    let mut y = _hom.inv[1][0]
        .wrapping_mul(_x)
        .wrapping_add(_hom.inv[1][1].wrapping_mul(_y));
    let mut w = (_hom.inv[2][0]
        .wrapping_mul(_x)
        .wrapping_add(_hom.inv[2][1].wrapping_mul(_y))
        .wrapping_add(_hom.inv22)
        .wrapping_add(1 << (_hom.res - 1)))
        >> _hom.res;
    if w == 0 {
        Err([
            if x < 0 { i32::MIN } else { i32::MAX },
            if y < 0 { i32::MIN } else { i32::MAX },
        ])
    } else {
        if w < 0 {
            x = -x;
            y = -y;
            w = -w;
        }
        Ok([qr_divround(x, w), qr_divround(y, w)])
    }
}

/// Bit reading buffer for QR code data
///
/// Bit reading code adapted from libogg/libtheora.
/// Original bit reading code copyright (C) Xiph.Org Foundation 1994-2008, BSD-style license.
pub(crate) struct qr_pack_buf<'a> {
    buf: &'a [u8],
    endbyte: i32,
    endbit: i32,
}

/// Read bits from the pack buffer
///
/// Assumes 0 <= _bits <= 16
/// Returns the read value, or `None` if there aren't enough bits available
pub(crate) fn qr_pack_buf_read(_b: &mut qr_pack_buf, _bits: i32) -> Option<i32> {
    let m = 16 - _bits;
    let bits = _bits + _b.endbit;
    let storage = _b.buf.len() as i32;
    let d = storage - _b.endbyte;

    if d <= 2 {
        // Not the main path
        if d * 8 < bits {
            _b.endbyte += bits >> 3;
            _b.endbit = bits & 7;
            return None;
        }
        // Special case to avoid reading p[0] below, which might be past the end of
        // the buffer; also skips some useless accounting
        else if bits == 0 {
            return Some(0);
        }
    }

    let idx = _b.endbyte as usize;
    let mut ret = u32::from(_b.buf[idx]) << (8 + _b.endbit);
    if bits > 8 {
        ret |= u32::from(_b.buf[idx + 1]) << _b.endbit;
        if bits > 16 {
            ret |= u32::from(_b.buf[idx + 2]) >> (8 - _b.endbit);
        }
    }
    _b.endbyte += bits >> 3;
    _b.endbit = bits & 7;
    Some(((ret & 0xFFFF) >> m) as i32)
}

/// Get the number of bits available to read from the pack buffer
pub(crate) fn qr_pack_buf_avail(_b: &qr_pack_buf) -> i32 {
    let storage = _b.buf.len() as i32;
    ((storage - _b.endbyte) << 3) - _b.endbit
}

/// Calculate the number of codewords in a QR code of a given version
///
/// This is a compact calculation that avoids a lookup table.
/// Returns the total number of data and error correction codewords.
pub(crate) fn qr_code_ncodewords(_version: u32) -> usize {
    if _version == 1 {
        return 26;
    }
    let nalign = (_version / 7) + 2;
    (((_version << 4) * (_version + 8) - (5 * nalign) * (5 * nalign - 2)
        + 36 * u32::from(_version < 7)
        + 83)
        >> 3) as usize
}

/// Clusters adjacent lines into groups that are large enough to be crossing a
/// finder pattern (relative to their length).
///
/// # Parameters
/// - `lines`: The list of lines to cluster.
///   Horizontal lines must be sorted in ascending order by Y coordinate, with ties broken by X coordinate.
///   Vertical lines must be sorted in ascending order by X coordinate, with ties broken by Y coordinate.
/// - `_v`: 0 for horizontal lines, or 1 for vertical lines.
///
/// # Returns
/// A ClusteredLines structure containing the lines and their clusters.
fn qr_finder_cluster_lines(lines: Vec<QrFinderLine>, _v: i32) -> ClusteredLines {
    let nlines = lines.len();
    let mut clustered = ClusteredLines::new(lines);

    if nlines < 2 {
        return clustered;
    }

    // Allocate mark array to track which lines have been clustered
    let mut mark = vec![0u8; nlines];
    // Buffer to store line indices for each cluster as we build it
    let mut neighbor_indices = Vec::with_capacity(nlines);

    for i in 0..(nlines - 1) {
        if mark[i] != 0 {
            continue;
        }

        let cluster_start = neighbor_indices.len();
        neighbor_indices.push(i);
        let mut len = clustered.line(i).len as usize;

        for (j, mj) in mark.iter().enumerate().take(nlines).skip(i + 1) {
            if *mj != 0 {
                continue;
            }

            let last_idx = *neighbor_indices.last().unwrap();
            let a = clustered.line(last_idx);
            let b = clustered.line(j);

            // The clustering threshold is proportional to the size of the lines,
            // since minor noise in large areas can interrupt patterns more easily
            // at high resolutions.
            let thresh = (a.len + 7) >> 2;

            // Check if lines are too far apart perpendicular to their direction
            if (a.pos[(1 - _v) as usize] - b.pos[(1 - _v) as usize]).abs() > thresh {
                break;
            }

            // Check if lines are too far apart along their direction
            if (a.pos[_v as usize] - b.pos[_v as usize]).abs() > thresh {
                continue;
            }

            // Check if line ends are too far apart
            if (a.pos[_v as usize] + a.len - b.pos[_v as usize] - b.len).abs() > thresh {
                continue;
            }

            // Check beginning offset alignment
            if a.boffs > 0
                && b.boffs > 0
                && (a.pos[_v as usize] - a.boffs - b.pos[_v as usize] + b.boffs).abs() > thresh
            {
                continue;
            }

            // Check ending offset alignment
            if a.eoffs > 0
                && b.eoffs > 0
                && (a.pos[_v as usize] + a.len + a.eoffs - b.pos[_v as usize] - b.len - b.eoffs)
                    .abs()
                    > thresh
            {
                continue;
            }

            neighbor_indices.push(j);
            len += b.len as usize;
        }

        let nneighbors = neighbor_indices.len() - cluster_start;

        // We require at least three lines to form a cluster, which eliminates a
        // large number of false positives, saving considerable decoding time.
        // This should still be sufficient for 1-pixel codes with no noise.
        if nneighbors < 3 {
            // Remove the indices we just added since this isn't a valid cluster
            neighbor_indices.truncate(cluster_start);
            continue;
        }

        // The expected number of lines crossing a finder pattern is equal to their
        // average length.
        // We accept the cluster if size is at least 1/3 their average length (this
        // is a very small threshold, but was needed for some test images).
        len = ((len << 1) + nneighbors) / (nneighbors << 1);
        if nneighbors * (5 << QR_FINDER_SUBPREC) >= len {
            // Mark all lines in this cluster
            for &idx in &neighbor_indices[cluster_start..] {
                mark[idx] = 1;
            }

            // Create the cluster
            let cluster = Cluster {
                line_indices: neighbor_indices[cluster_start..].to_vec(),
            };
            clustered.clusters.push(cluster);
        } else {
            // Remove the indices since this cluster didn't meet the threshold
            neighbor_indices.truncate(cluster_start);
        }
    }

    clustered
}

#[derive(Clone, Copy)]
enum Direction {
    Horizontal,
    Vertical,
}

/// Bounding box in subpixel coordinates.
#[derive(Debug, Clone)]
struct SubpixelBBox {
    min_x: i32,
    min_y: i32,
    max_x: i32,
    max_y: i32,
}

impl SubpixelBBox {
    /// Bounding box of a single cluster in subpixel coordinates.
    ///
    /// For horizontal clusters the lines extend along x; for vertical clusters
    /// the lines extend along y.
    fn from_clustered_lines(
        clustered: &ClusteredLines,
        cluster_idx: usize,
        dir: Direction,
    ) -> Self {
        let mut min_x = i32::MAX;
        let mut max_x = i32::MIN;
        let mut min_y = i32::MAX;
        let mut max_y = i32::MIN;
        for line in clustered.cluster_lines(cluster_idx) {
            match dir {
                Direction::Horizontal => {
                    min_x = min_x.min(line.pos[0]);
                    max_x = max_x.max(line.pos[0] + line.len);
                    min_y = min_y.min(line.pos[1]);
                    max_y = max_y.max(line.pos[1]);
                }
                Direction::Vertical => {
                    min_x = min_x.min(line.pos[0]);
                    max_x = max_x.max(line.pos[0]);
                    min_y = min_y.min(line.pos[1]);
                    max_y = max_y.max(line.pos[1] + line.len);
                }
            }
        }
        Self {
            min_x,
            max_x,
            min_y,
            max_y,
        }
    }

    /// Returns the smallest `SubpixelBBox` big enough to contain both `self`
    /// and `other`.
    fn union(&self, other: &Self) -> Self {
        Self {
            min_x: self.min_x.min(other.min_x),
            min_y: self.min_y.min(other.min_y),
            max_x: self.max_x.max(other.max_x),
            max_y: self.max_y.max(other.max_y),
        }
    }

    /// Iteratively merge bboxes that are spatially close. Used to group
    /// finder-line clusters that likely belong to the same QR code.
    ///
    /// Two bboxes merge when they are within `PROX_FACTOR * max_dim` of each
    /// other on both axes, where `max_dim` is the smaller of the two boxes'
    /// max-side. The factor is tuned so that the three finder-pattern clusters
    /// of a single QR (separated by ~7 module widths) always merge, while
    /// clusters from different QR codes stay apart.
    fn merge_nearby_bboxes(boxes: Vec<Self>) -> Vec<Self> {
        const PROX_FACTOR: i32 = 16;
        const FLOOR: i32 = 8 << QR_FINDER_SUBPREC;
        // Safety cap for adversarial inputs where thousands of boxes share the
        // same x-coordinate; normal and cluttered pages finish far below this.
        const MAX_CHECKS: usize = 2_000_000;

        if boxes.len() <= 1 {
            return boxes;
        }

        let reach = |b: &Self| {
            b.width()
                .max(b.height())
                .saturating_mul(PROX_FACTOR)
                .max(FLOOR)
        };

        // Sorting by `min_x` lets each box stop scanning once `other.min_x`
        // exceeds `self.max_x + reach(self)`. Merging `j > i` into `i` never
        // changes `boxes[i].min_x`, so the sort order stays valid across sweeps.
        // Carry the original index so the returned order matches the input's
        // spatial order (used by `truncate(MAX_FAIL_REGIONS)` and `retry_regions`).
        let mut items: Vec<(usize, Self)> = boxes.into_iter().enumerate().collect();
        items.sort_unstable_by_key(|(_, b)| b.min_x);
        let mut checks = 0usize;

        loop {
            let mut merged_any = false;
            let mut alive = vec![true; items.len()];
            'sweep: for i in 0..items.len() {
                if !alive[i] {
                    continue;
                }
                let mut x_limit = items[i].1.max_x.saturating_add(reach(&items[i].1));
                for j in (i + 1)..items.len() {
                    if items[j].1.min_x > x_limit {
                        break;
                    }
                    checks += 1;
                    if checks > MAX_CHECKS {
                        merged_any = false;
                        break 'sweep;
                    }
                    if !alive[j] {
                        continue;
                    }
                    if items[i].1.is_close_to(&items[j].1, PROX_FACTOR) {
                        let merged_box = items[i].1.union(&items[j].1);
                        items[i].0 = items[i].0.min(items[j].0);
                        items[i].1 = merged_box;
                        alive[j] = false;
                        x_limit = items[i].1.max_x.saturating_add(reach(&items[i].1));
                        merged_any = true;
                    }
                }
            }
            let mut keep = alive.into_iter();
            items.retain(|_| keep.next().unwrap_or(false));
            if !merged_any {
                break;
            }
        }

        items.sort_unstable_by_key(|(orig_idx, _)| *orig_idx);
        items.into_iter().map(|(_, b)| b).collect()
    }

    /// Gets the width of this bbox, or 0 if `min_x` is greater than `max_x`.
    fn width(&self) -> i32 {
        (self.max_x - self.min_x).max(0)
    }

    /// Gets the height of this bbox, or 0 if `min_y` is greater than `max_y`.
    fn height(&self) -> i32 {
        (self.max_y - self.min_y).max(0)
    }

    /// Determines whether `self` and `other` are close together based on
    /// `prox_factor`.
    ///
    /// The proximity window is scaled by the smaller of the two boxes'
    /// max-side. Using `min` rather than `max` bounds runaway cascading on
    /// noisy images: once a real QR's three finder clusters have merged into
    /// a single ~7-module-wide region, the window for absorbing further
    /// boxes is governed by whatever small noise cluster is being
    /// considered, not by the merged region's growing size.
    fn is_close_to(&self, other: &Self, prox_factor: i32) -> bool {
        let a_max = self.width().max(self.height());
        let b_max = other.width().max(other.height());
        let bound = a_max.min(b_max);
        // Floor so clusters that happen to be near-zero-dimension on one
        // axis (all horizontal lines have height=0 in subpixel coords)
        // still get a sensible proximity window — this is what allows the
        // legitimate three-finder merge of a clean QR to happen.
        let floor = 8 << QR_FINDER_SUBPREC;
        let prox = bound.saturating_mul(prox_factor).max(floor);
        let dx = (self.min_x - other.max_x).max(other.min_x - self.max_x);
        let dy = (self.min_y - other.max_y).max(other.min_y - self.max_y);
        dx <= prox && dy <= prox
    }
}

enum SubpixelBBoxError {
    InvalidDimensions,
}

impl TryFrom<SubpixelBBox> for BBox {
    type Error = SubpixelBBoxError;

    /// Convert a subpixel bbox to a pixel bbox, rounding outward. Returns
    /// `None` for empty boxes.
    fn try_from(value: SubpixelBBox) -> Result<Self, Self::Error> {
        if value.min_x > value.max_x || value.min_y > value.max_y {
            return Err(SubpixelBBoxError::InvalidDimensions);
        }
        let x = (value.min_x >> QR_FINDER_SUBPREC).max(0) as u32;
        let y = (value.min_y >> QR_FINDER_SUBPREC).max(0) as u32;
        let x2 = ((value.max_x + (1 << QR_FINDER_SUBPREC) - 1) >> QR_FINDER_SUBPREC).max(0) as u32;
        let y2 = ((value.max_y + (1 << QR_FINDER_SUBPREC) - 1) >> QR_FINDER_SUBPREC).max(0) as u32;
        let w = x2.saturating_sub(x);
        let h = y2.saturating_sub(y);
        if w == 0 && h == 0 {
            Err(SubpixelBBoxError::InvalidDimensions)
        } else {
            Ok((x, y, w, h))
        }
    }
}

/// Gets the coordinates of the edge points based on the lines contained in the
/// given list of cluster indices from a ClusteredLines structure.
///
/// Only the edge point position is initialized.
/// The edge label and extent are set by qr_finder_edge_pts_aff_classify()
/// or qr_finder_edge_pts_hom_classify().
fn qr_finder_get_edge_pts(
    clustered: &ClusteredLines,
    cluster_indices: &[usize],
    dir: Direction,
) -> Vec<qr_finder_edge_pt> {
    let mut edge_pts = vec![];
    let v_idx = match dir {
        Direction::Horizontal => 0,
        Direction::Vertical => 1,
    };

    for &cluster_idx in cluster_indices {
        for l in clustered.cluster_lines(cluster_idx) {
            // Add beginning offset edge point if present
            if l.boffs > 0 {
                let mut pt = qr_finder_edge_pt::default();
                pt.pos[0] = l.pos[0];
                pt.pos[1] = l.pos[1];
                pt.pos[v_idx] -= l.boffs;
                edge_pts.push(pt);
            }

            // Add ending offset edge point if present
            if l.eoffs > 0 {
                let mut pt = qr_finder_edge_pt::default();
                pt.pos[0] = l.pos[0];
                pt.pos[1] = l.pos[1];
                pt.pos[v_idx] += l.len + l.eoffs;
                edge_pts.push(pt);
            }
        }
    }
    edge_pts
}

/// Finds horizontal clusters that cross corresponding vertical clusters,
/// presumably corresponding to a finder center.
///
/// # Parameters
/// - `hclustered`: The horizontal lines and their clusters.
/// - `vclustered`: The vertical lines and their clusters.
///
/// # Returns
/// Vec of putative finder centers, each owning its edge points.
pub(crate) fn qr_finder_find_crossings(
    hclustered: &ClusteredLines,
    vclustered: &ClusteredLines,
) -> Vec<qr_finder_center> {
    let nhclusters = hclustered.cluster_count();
    let nvclusters = vclustered.cluster_count();
    let mut hmark = vec![0u8; nhclusters];
    let mut vmark = vec![0u8; nvclusters];

    let mut centers = vec![];

    // TODO: This may need some re-working.
    // We should be finding groups of clusters such that _all_ horizontal lines in
    // _all_ horizontal clusters in the group cross _all_ vertical lines in _all_
    // vertical clusters in the group.
    // This is equivalent to finding the maximum bipartite clique in the
    // connectivity graph, which requires linear programming to solve efficiently.
    // In principle, that is easy to do, but a realistic implementation without
    // floating point is a lot of work (and computationally expensive).
    // Right now we are relying on a sufficient border around the finder patterns
    // to prevent false positives.

    // Bucket vertical clusters by y-cell and horizontal clusters by x-cell so
    // each crossing lookup constrains both coordinates: a point-in-cell lookup
    // narrows the perpendicular axis, and binary search narrows the span axis.
    // Lines spanning more than `MAX_LINE_CELLS` fine cells fall into a coarser
    // 2D cell tier (up to 32,768 px), and anything even longer goes into a
    // budget-bounded fallback list so no layout can trigger O(H*V) scans.
    const CELL_SHIFT: i32 = 6 + QR_FINDER_SUBPREC; // 64 px in subpixel coords
    const COARSE_CELL_SHIFT: i32 = 10 + QR_FINDER_SUBPREC; // 1024 px in subpixel coords
    const MAX_LINE_CELLS: i64 = 32;
    const MAX_OVERFLOW_VISITS: usize = 262_144;

    let mut v_cells: Vec<(i32, i32, usize)> = Vec::with_capacity(nvclusters * 2);
    let mut v_coarse: Vec<(i32, i32, usize)> = Vec::new();
    let mut v_overflow: Vec<(i32, usize)> = Vec::new();
    for j in 0..nvclusters {
        let mid = vclustered.cluster(j).line_indices.len() >> 1;
        let b = vclustered.cluster_line(j, mid);
        if b.len <= 0 {
            continue;
        }
        let y0 = b.pos[1] >> CELL_SHIFT;
        let y1 = b.pos[1].saturating_add(b.len - 1) >> CELL_SHIFT;
        if (y1 as i64 - y0 as i64) < MAX_LINE_CELLS {
            for cell in y0..=y1 {
                v_cells.push((cell, b.pos[0], j));
            }
        } else {
            let cy0 = b.pos[1] >> COARSE_CELL_SHIFT;
            let cy1 = b.pos[1].saturating_add(b.len - 1) >> COARSE_CELL_SHIFT;
            if (cy1 as i64 - cy0 as i64) < MAX_LINE_CELLS {
                for cell in cy0..=cy1 {
                    v_coarse.push((cell, b.pos[0], j));
                }
            } else {
                v_overflow.push((b.pos[0], j));
            }
        }
    }
    v_cells.sort_unstable();
    v_coarse.sort_unstable();
    v_overflow.sort_unstable();

    let mut h_cells: Vec<(i32, i32, usize)> = Vec::with_capacity(nhclusters * 2);
    let mut h_coarse: Vec<(i32, i32, usize)> = Vec::new();
    let mut h_overflow: Vec<(i32, usize)> = Vec::new();
    for j in 0..nhclusters {
        let mid = hclustered.cluster(j).line_indices.len() >> 1;
        let a = hclustered.cluster_line(j, mid);
        if a.len <= 0 {
            continue;
        }
        let x0 = a.pos[0] >> CELL_SHIFT;
        let x1 = a.pos[0].saturating_add(a.len - 1) >> CELL_SHIFT;
        if (x1 as i64 - x0 as i64) < MAX_LINE_CELLS {
            for cell in x0..=x1 {
                h_cells.push((cell, a.pos[1], j));
            }
        } else {
            let cx0 = a.pos[0] >> COARSE_CELL_SHIFT;
            let cx1 = a.pos[0].saturating_add(a.len - 1) >> COARSE_CELL_SHIFT;
            if (cx1 as i64 - cx0 as i64) < MAX_LINE_CELLS {
                for cell in cx0..=cx1 {
                    h_coarse.push((cell, a.pos[1], j));
                }
            } else {
                h_overflow.push((a.pos[1], j));
            }
        }
    }
    h_cells.sort_unstable();
    h_coarse.sort_unstable();
    h_overflow.sort_unstable();

    let mut overflow_visits = 0usize;

    for i in 0..nhclusters {
        if hmark[i] != 0 {
            continue;
        }

        // Get the middle line from this horizontal cluster
        let h_mid_idx = hclustered.cluster(i).line_indices.len() >> 1;
        let a = hclustered.cluster_line(i, h_mid_idx);
        let mut y = 0;
        let mut vneighbor_indices = vec![];

        // Find vertical clusters that cross this horizontal cluster
        let x_start = a.pos[0];
        let x_end = a.pos[0].saturating_add(a.len);
        let y_cell = a.pos[1] >> CELL_SHIFT;
        let y_coarse = a.pos[1] >> COARSE_CELL_SHIFT;

        let mut visit_v = |j: usize| {
            if vmark[j] != 0 {
                return;
            }
            let v_mid_idx = vclustered.cluster(j).line_indices.len() >> 1;
            let b = vclustered.cluster_line(j, v_mid_idx);
            if qr_finder_lines_are_crossing(a, b) {
                vmark[j] = 1;
                y += (b.pos[1] << 1) + b.len;
                if b.boffs > 0 && b.eoffs > 0 {
                    y += b.eoffs - b.boffs;
                }
                vneighbor_indices.push(j);
            }
        };

        let vc_start = v_cells.partition_point(|&(c, vx, _)| (c, vx) < (y_cell, x_start));
        for &(c, vx, j) in &v_cells[vc_start..] {
            if c != y_cell || vx >= x_end {
                break;
            }
            visit_v(j);
        }
        if !v_coarse.is_empty() {
            let vcc_start = v_coarse.partition_point(|&(c, vx, _)| (c, vx) < (y_coarse, x_start));
            for &(c, vx, j) in &v_coarse[vcc_start..] {
                if c != y_coarse || vx >= x_end {
                    break;
                }
                visit_v(j);
            }
        }
        if !v_overflow.is_empty() && overflow_visits < MAX_OVERFLOW_VISITS {
            let vo_start = v_overflow.partition_point(|&(vx, _)| vx < x_start);
            for &(vx, j) in &v_overflow[vo_start..] {
                if vx >= x_end || overflow_visits >= MAX_OVERFLOW_VISITS {
                    break;
                }
                overflow_visits += 1;
                visit_v(j);
            }
        }

        if !vneighbor_indices.is_empty() {
            vneighbor_indices.sort_unstable();
            let mut x = (a.pos[0] << 1) + a.len;
            if a.boffs > 0 && a.eoffs > 0 {
                x += a.eoffs - a.boffs;
            }
            let mut hneighbor_indices = vec![i];

            let j_mid = vneighbor_indices.len() >> 1;
            let v_mid_line_idx = vclustered
                .cluster(vneighbor_indices[j_mid])
                .line_indices
                .len()
                >> 1;
            let b = vclustered.cluster_line(vneighbor_indices[j_mid], v_mid_line_idx);

            // Find additional horizontal clusters that cross the vertical clusters
            let y_start = b.pos[1];
            let y_end = b.pos[1].saturating_add(b.len);
            let x_cell = b.pos[0] >> CELL_SHIFT;
            let x_coarse = b.pos[0] >> COARSE_CELL_SHIFT;

            let mut visit_h = |j: usize| {
                if j <= i || hmark[j] != 0 {
                    return;
                }
                let h_mid_idx = hclustered.cluster(j).line_indices.len() >> 1;
                let a = hclustered.cluster_line(j, h_mid_idx);
                if qr_finder_lines_are_crossing(a, b) {
                    hmark[j] = 1;
                    x += (a.pos[0] << 1) + a.len;
                    if a.boffs > 0 && a.eoffs > 0 {
                        x += a.eoffs - a.boffs;
                    }
                    hneighbor_indices.push(j);
                }
            };

            let hc_start = h_cells.partition_point(|&(c, hy, _)| (c, hy) < (x_cell, y_start));
            for &(c, hy, j) in &h_cells[hc_start..] {
                if c != x_cell || hy >= y_end {
                    break;
                }
                visit_h(j);
            }
            if !h_coarse.is_empty() {
                let hcc_start =
                    h_coarse.partition_point(|&(c, hy, _)| (c, hy) < (x_coarse, y_start));
                for &(c, hy, j) in &h_coarse[hcc_start..] {
                    if c != x_coarse || hy >= y_end {
                        break;
                    }
                    visit_h(j);
                }
            }
            if !h_overflow.is_empty() && overflow_visits < MAX_OVERFLOW_VISITS {
                let ho_start = h_overflow.partition_point(|&(hy, _)| hy < y_start);
                for &(hy, j) in &h_overflow[ho_start..] {
                    if hy >= y_end || overflow_visits >= MAX_OVERFLOW_VISITS {
                        break;
                    }
                    overflow_visits += 1;
                    visit_h(j);
                }
            }
            hneighbor_indices.sort_unstable();

            centers.push(qr_finder_center {
                pos: [
                    ((x as usize + hneighbor_indices.len()) / (hneighbor_indices.len() << 1))
                        as i32,
                    ((y as usize + vneighbor_indices.len()) / (vneighbor_indices.len() << 1))
                        as i32,
                ],
                edge_pts: [
                    qr_finder_get_edge_pts(hclustered, &hneighbor_indices, Direction::Horizontal),
                    qr_finder_get_edge_pts(vclustered, &vneighbor_indices, Direction::Vertical),
                ]
                .concat(),
                core: a.len / 2 + b.len / 2,
            })
        }
    }

    // Sort by coarsely-bucketed edge_pts count (descending), then spatially.
    // Using exact edge_pts count can separate the three finder centers of the
    // same QR code when they have slightly different counts (e.g. 42 vs 44),
    // pushing them into distant regions of the sorted array and making the
    // O(n^3) match_centers search much slower. Bucketing by /8 keeps centers
    // with similar counts together while still prioritizing higher-confidence
    // centers.
    centers.sort_by(|a, b| {
        (b.edge_pts.len() / 8)
            .cmp(&(a.edge_pts.len() / 8))
            .then_with(|| a.pos[1].cmp(&b.pos[1]))
            .then_with(|| a.pos[0].cmp(&b.pos[0]))
    });

    centers
}

/// Mark a given rectangular region as belonging to the function pattern
///
/// Function patterns include finder patterns, timing patterns, and alignment patterns.
/// We store bits column-wise, since that's how they're read out of the grid.
fn qr_sampling_grid_fp_mask_rect(
    _grid: &mut qr_sampling_grid,
    _dim: i32,
    _u: i32,
    _v: i32,
    _w: i32,
    _h: i32,
) {
    let stride = (_dim + QR_INT_BITS - 1) >> QR_INT_LOGBITS;
    for j in _u..(_u + _w) {
        for i in _v..(_v + _h) {
            let idx = (j * stride + (i >> QR_INT_LOGBITS)) as usize;
            _grid.fpmask[idx] |= 1 << (i & (QR_INT_BITS - 1));
        }
    }
}

/// Determine if a given grid location is inside a function pattern
///
/// Returns whether the location (_u, _v) is part of a function pattern.
fn qr_sampling_grid_is_in_fp(_grid: &qr_sampling_grid, _dim: usize, _u: i32, _v: i32) -> bool {
    let idx = _u as usize * ((_dim + QR_INT_BITS as usize - 1) >> QR_INT_LOGBITS as usize)
        + (_v as usize >> QR_INT_LOGBITS as usize);
    ((_grid.fpmask[idx]) >> (_v & (QR_INT_BITS - 1)) & 1) == 1
}

/// The spacing between alignment patterns after the second for versions >= 7
///
/// We could compact this more, but the code to access it would eliminate the gains.
pub(crate) static QR_ALIGNMENT_SPACING: [u8; 34] = [
    16, 18, 20, 22, 24, 26, 28, 20, 22, 24, 24, 26, 28, 28, 22, 24, 24, 26, 26, 28, 28, 24, 24, 26,
    26, 26, 28, 28, 24, 26, 26, 26, 28, 28,
];

/// Bulk data for the number of parity bytes per Reed-Solomon block
pub(crate) static QR_RS_NPAR_VALS: [u8; 71] = [
    // [ 0]
    7, 10, 13, 17, // [ 4]
    10, 16, 22, 28, 26, 26, 26, 22, 24, 22, 22, 26, 24, 18, 22, // [19]
    15, 26, 18, 22, 24, 30, 24, 20, 24, // [28]
    18, 16, 24, 28, 28, 28, 28, 30, 24, // [37]
    20, 18, 18, 26, 24, 28, 24, 30, 26, 28, 28, 26, 28, 30, 30, 22, 20, 24, // [55]
    20, 18, 26, 16, // [59]
    20, 30, 28, 24, 22, 26, 28, 26, 30, 28, 30, 30,
];

/// An offset into QR_RS_NPAR_VALS for each version that gives the number of
/// parity bytes per Reed-Solomon block for each error correction level
pub(crate) static QR_RS_NPAR_OFFS: [u8; 40] = [
    0, 4, 19, 55, 15, 28, 37, 12, 51, 39, 59, 62, 10, 24, 22, 41, 31, 44, 7, 65, 47, 33, 67, 67,
    48, 32, 67, 67, 67, 67, 67, 67, 67, 67, 67, 67, 67, 67, 67, 67,
];

/// The number of Reed-Solomon blocks for each version and error correction level
pub(crate) static QR_RS_NBLOCKS: [[u8; 4]; 40] = [
    [1, 1, 1, 1],
    [1, 1, 1, 1],
    [1, 1, 2, 2],
    [1, 2, 2, 4],
    [1, 2, 4, 4],
    [2, 4, 4, 4],
    [2, 4, 6, 5],
    [2, 4, 6, 6],
    [2, 5, 8, 8],
    [4, 5, 8, 8],
    [4, 5, 8, 11],
    [4, 8, 10, 11],
    [4, 9, 12, 16],
    [4, 9, 16, 16],
    [6, 10, 12, 18],
    [6, 10, 17, 16],
    [6, 11, 16, 19],
    [6, 13, 18, 21],
    [7, 14, 21, 25],
    [8, 16, 20, 25],
    [8, 17, 23, 25],
    [9, 17, 23, 34],
    [9, 18, 25, 30],
    [10, 20, 27, 32],
    [12, 21, 29, 35],
    [12, 23, 34, 37],
    [12, 25, 34, 40],
    [13, 26, 35, 42],
    [14, 28, 38, 45],
    [15, 29, 40, 48],
    [16, 31, 43, 51],
    [17, 33, 45, 54],
    [18, 35, 48, 57],
    [19, 37, 51, 60],
    [19, 38, 53, 63],
    [20, 40, 56, 66],
    [21, 43, 59, 70],
    [22, 45, 62, 74],
    [24, 47, 65, 77],
    [25, 49, 68, 81],
];

#[allow(clippy::too_many_arguments)]
pub(crate) fn qr_finder_quick_crossing_check(
    _img: &[u8],
    _width: i32,
    _height: i32,
    _x0: i32,
    _y0: i32,
    _x1: i32,
    _y1: i32,
    _v: i32,
) -> i32 {
    // The points must be inside the image, and have a !_v:_v:!_v pattern.
    // We don't scan the whole line initially, but quickly reject if the endpoints
    // aren't !_v, or the midpoint isn't _v.
    // If either end point is out of the image, or we don't encounter a _v pixel,
    // we return a negative value, indicating the region should be considered
    // empty.
    // Otherwise, we return a positive value to indicate it is non-empty.
    if _x0 < 0
        || _x0 >= _width
        || _y0 < 0
        || _y0 >= _height
        || _x1 < 0
        || _x1 >= _width
        || _y1 < 0
        || _y1 >= _height
    {
        return -1;
    }

    if (i32::from(_img[(_y0 * _width + _x0) as usize] == 0)) != _v
        || (i32::from(_img[(_y1 * _width + _x1) as usize] == 0)) != _v
    {
        return 1;
    }
    if (i32::from(_img[(((_y0 + _y1) >> 1) * _width + ((_x0 + _x1) >> 1)) as usize] == 0)) == _v {
        return -1;
    }
    0
}

/// Calculate step delta for moving along a line in affine space
///
/// This function computes how much the coordinate `dv` changes when
/// stepping by `du` along a line in an affine coordinate system.
///
/// # Arguments
/// - `aff`: The affine transformation
/// - `line`: The line equation coefficients [A, B, C]
/// - `v`: The coordinate index (0 for x, 1 for y)
/// - `du`: The step amount in the u direction
///
/// # Returns
/// - `Ok(dv)` with the computed step in v direction on success
/// - `Err(-1)` if the line is too steep (>45 degrees from horizontal/vertical)
pub(crate) fn qr_aff_line_step(aff: &qr_aff, line: &qr_line, v: i32, du: i32) -> Result<i32, i32> {
    let l0 = line[0];
    let l1 = line[1];

    // Compute n and d for the step calculation
    let mut n = aff.fwd[0][v as usize] * l0 + aff.fwd[1][v as usize] * l1;
    let mut d = aff.fwd[0][(1 - v) as usize] * l0 + aff.fwd[1][(1 - v) as usize] * l1;

    // Ensure d is positive
    if d < 0 {
        n = -n;
        d = -d;
    }

    // Calculate shift to prevent overflow
    let shift = i32::max(
        0,
        qr_ilog(du as u32) + qr_ilog(n.unsigned_abs()) + 3 - QR_INT_BITS,
    );
    let round = (1 << shift) >> 1;

    n = (n + round) >> shift;
    d = (d + round) >> shift;

    // The line should not be outside 45 degrees of horizontal/vertical
    // This helps ensure loop termination and avoids division by zero
    if n.abs() >= d {
        return Err(-1);
    }

    n *= -du;
    let dv_result = qr_divround(n, d);

    if dv_result.abs() >= du {
        return Err(-1);
    }

    Ok(dv_result)
}

/// Calculate Hamming distance between two values
///
/// Counts the number of bit positions where the values differ,
/// up to a maximum of maxdiff.
pub(crate) fn qr_hamming_dist(y1: u32, y2: u32, maxdiff: i32) -> i32 {
    let mut y = y1 ^ y2;
    let mut ret = 0;

    while ret < maxdiff && y != 0 {
        y &= y - 1;
        ret += 1;
    }

    ret
}

/// BCH(18,6,3) code words for version information
///
/// These codes are used for QR code version information,
/// which must be between 7 and 40 (inclusive).
const BCH18_6_CODES: [u32; 34] = [
    0x07C94, 0x085BC, 0x09A99, 0x0A4D3, 0x0BBF6, 0x0C762, 0x0D847, 0x0E60D, 0x0F928, 0x10B78,
    0x1145D, 0x12A17, 0x13532, 0x149A6, 0x15683, 0x168C9, 0x177EC, 0x18EC4, 0x191E1, 0x1AFAB,
    0x1B08E, 0x1CC1A, 0x1D33F, 0x1ED75, 0x1F250, 0x209D5, 0x216F0, 0x228BA, 0x2379F, 0x24B0B,
    0x2542E, 0x26A64, 0x27541, 0x28C69,
];

/// Decode the version number from a QR code's version information
///
/// Reads the 18-bit version information pattern (6 data bits + 12 parity bits)
/// from the specified direction and uses BCH error correction to recover the version.
fn qr_finder_version_decode(
    _f: &qr_finder,
    _hom: &qr_hom,
    _img: &[u8],
    _width: i32,
    _height: i32,
    _dir: i32,
) -> i32 {
    let mut q = qr_point::default();
    let mut v: u32 = 0;

    // Calculate starting point for version info block
    q[_dir as usize] = _f.o[_dir as usize] - 7 * _f.size[_dir as usize];
    q[(1 - _dir) as usize] = _f.o[(1 - _dir) as usize] - 3 * _f.size[(1 - _dir) as usize];

    // Project the starting point through the homography
    let mut x0 = _hom.fwd[0][0] * q[0] + _hom.fwd[0][1] * q[1];
    let mut y0 = _hom.fwd[1][0] * q[0] + _hom.fwd[1][1] * q[1];
    let mut w0 = _hom.fwd[2][0] * q[0] + _hom.fwd[2][1] * q[1] + _hom.fwd22;

    // Calculate increments for stepping through version info grid
    let dxi = _hom.fwd[0][(1 - _dir) as usize] * _f.size[(1 - _dir) as usize];
    let dyi = _hom.fwd[1][(1 - _dir) as usize] * _f.size[(1 - _dir) as usize];
    let dwi = _hom.fwd[2][(1 - _dir) as usize] * _f.size[(1 - _dir) as usize];
    let dxj = _hom.fwd[0][_dir as usize] * _f.size[_dir as usize];
    let dyj = _hom.fwd[1][_dir as usize] * _f.size[_dir as usize];
    let dwj = _hom.fwd[2][_dir as usize] * _f.size[_dir as usize];

    // Read the 6x3 = 18 bits of version information
    let mut k = 0;
    for _i in 0..6 {
        let mut x = x0;
        let mut y = y0;
        let mut w = w0;
        for _j in 0..3 {
            let p = qr_hom_fproject(_hom, x, y, w);
            v |= (qr_img_get_bit(_img, _width, _height, p[0], p[1]) as u32) << k;
            k += 1;
            x += dxj;
            y += dyj;
            w += dwj;
        }
        x0 += dxi;
        y0 += dyi;
        w0 += dwi;
    }

    // Use BCH error correction to decode the version
    match bch18_6_correct(v) {
        Ok((corrected, _nerrs)) => (corrected >> 12) as i32,
        Err(Bch18_6CorrectError::Unrecoverable) => -1,
    }
}

/// Decode the format information from a QR code
///
/// Reads the 15-bit format information pattern (5 data bits + 10 parity bits)
/// from around the three finder patterns and uses BCH(15,5) error correction
/// to decode it. The function tries all combinations of duplicate samples and
/// picks the most popular valid code.
fn qr_finder_fmt_info_decode(
    _ul: &qr_finder,
    _ur: &qr_finder,
    _dl: &qr_finder,
    _hom: &qr_hom,
    _img: &[u8],
    _width: i32,
    _height: i32,
) -> i32 {
    let mut lo: [u32; 2] = [0; 2];
    let mut hi: [u32; 2] = [0; 2];

    // Read the bits around the UL corner
    lo[0] = 0;
    let mut u = _ul.o[0] + 5 * _ul.size[0];
    let mut v = _ul.o[1] - 3 * _ul.size[1];
    let mut x = _hom.fwd[0][0] * u + _hom.fwd[0][1] * v;
    let mut y = _hom.fwd[1][0] * u + _hom.fwd[1][1] * v;
    let mut w = _hom.fwd[2][0] * u + _hom.fwd[2][1] * v + _hom.fwd22;
    let mut dx = _hom.fwd[0][1] * _ul.size[1];
    let mut dy = _hom.fwd[1][1] * _ul.size[1];
    let mut dw = _hom.fwd[2][1] * _ul.size[1];

    let mut k = 0;
    let mut i = 0;
    loop {
        // Skip the timing pattern row
        if i != 6 {
            let p = qr_hom_fproject(_hom, x, y, w);
            lo[0] |= (qr_img_get_bit(_img, _width, _height, p[0], p[1]) as u32) << k;
            k += 1;
            // Don't advance q in the last iteration... we'll start the next loop from
            // the current position.
            if i >= 8 {
                break;
            }
        }
        x += dx;
        y += dy;
        w += dw;
        i += 1;
    }

    hi[0] = 0;
    dx = -_hom.fwd[0][0] * _ul.size[0];
    dy = -_hom.fwd[1][0] * _ul.size[0];
    dw = -_hom.fwd[2][0] * _ul.size[0];
    while i > 0 {
        i -= 1;
        x += dx;
        y += dy;
        w += dw;
        // Skip the timing pattern column
        if i != 6 {
            let p = qr_hom_fproject(_hom, x, y, w);
            hi[0] |= (qr_img_get_bit(_img, _width, _height, p[0], p[1]) as u32) << k;
            k += 1;
        }
    }

    // Read the bits next to the UR corner
    lo[1] = 0;
    u = _ur.o[0] + 3 * _ur.size[0];
    v = _ur.o[1] + 5 * _ur.size[1];
    x = _hom.fwd[0][0] * u + _hom.fwd[0][1] * v;
    y = _hom.fwd[1][0] * u + _hom.fwd[1][1] * v;
    w = _hom.fwd[2][0] * u + _hom.fwd[2][1] * v + _hom.fwd22;
    dx = -_hom.fwd[0][0] * _ur.size[0];
    dy = -_hom.fwd[1][0] * _ur.size[0];
    dw = -_hom.fwd[2][0] * _ur.size[0];
    for k in 0..8 {
        let p = qr_hom_fproject(_hom, x, y, w);
        lo[1] |= (qr_img_get_bit(_img, _width, _height, p[0], p[1]) as u32) << k;
        x += dx;
        y += dy;
        w += dw;
    }

    // Read the bits next to the DL corner
    hi[1] = 0;
    u = _dl.o[0] + 5 * _dl.size[0];
    v = _dl.o[1] - 3 * _dl.size[1];
    x = _hom.fwd[0][0] * u + _hom.fwd[0][1] * v;
    y = _hom.fwd[1][0] * u + _hom.fwd[1][1] * v;
    w = _hom.fwd[2][0] * u + _hom.fwd[2][1] * v + _hom.fwd22;
    dx = _hom.fwd[0][1] * _dl.size[1];
    dy = _hom.fwd[1][1] * _dl.size[1];
    dw = _hom.fwd[2][1] * _dl.size[1];
    for k in 8..15 {
        let p = qr_hom_fproject(_hom, x, y, w);
        hi[1] |= (qr_img_get_bit(_img, _width, _height, p[0], p[1]) as u32) << k;
        x += dx;
        y += dy;
        w += dw;
    }

    // For each group of bits we have two samples... try them in all combinations
    // and pick the most popular valid code, breaking ties using the number of
    // bit errors.
    let imax = 2 << (hi[0] != hi[1]) as i32;
    let di = 1 + (lo[0] == lo[1]) as i32;
    let mut fmt_info: [i32; 4] = [0; 4];
    let mut count: [i32; 4] = [0; 4];
    let mut nerrs: [i32; 4] = [0; 4];
    let mut nfmt_info = 0;

    let mut i = 0;
    while i < imax {
        let mut v = (lo[(i & 1) as usize] | hi[(i >> 1) as usize]) ^ 0x5412;
        let mut ret = bch15_5_correct(&mut v);
        v >>= 10;
        if ret < 0 {
            ret = 4;
        }

        let mut j = 0;
        loop {
            if j >= nfmt_info {
                fmt_info[j] = v as i32;
                count[j] = 1;
                nerrs[j] = ret;
                nfmt_info += 1;
                break;
            }
            if fmt_info[j] == v as i32 {
                count[j] += 1;
                if ret < nerrs[j] {
                    nerrs[j] = ret;
                }
                break;
            }
            j += 1;
        }
        i += di;
    }

    let mut besti = 0;
    for i in 1..nfmt_info {
        if (nerrs[besti] > 3 && nerrs[i] <= 3)
            || count[i] > count[besti]
            || (count[i] == count[besti] && nerrs[i] < nerrs[besti])
        {
            besti = i;
        }
    }

    if nerrs[besti] < 4 {
        fmt_info[besti]
    } else {
        -1
    }
}

/// Make a data mask for QR code decoding
///
/// Fills a buffer with the specified data mask pattern. The mask is stored
/// column-wise since that's how bits are read out of the QR code grid.
pub(crate) fn qr_make_data_mask(_dim: usize, _pattern: i32) -> Vec<u32> {
    let data_word_count = _dim * ((_dim + QR_INT_BITS as usize - 1) >> QR_INT_LOGBITS as usize);
    let mut _mask = vec![0; data_word_count];
    let stride = (_dim + QR_INT_BITS as usize - 1) >> QR_INT_LOGBITS as usize;

    // Note that we store bits column-wise, since that's how they're read out of the grid.
    match _pattern {
        // Pattern 0: 10101010 (i+j+1&1)
        //            01010101
        //            10101010
        //            01010101
        0 => {
            let mut m: u32 = 0x55;
            for j in 0.._dim {
                // Replicate byte value across all bytes of u32 (like memset does)
                let replicated = m * 0x01010101;
                _mask[j * stride..][..stride].fill(replicated);
                m ^= 0xFF;
            }
        }
        // Pattern 1: 11111111 (i+1&1)
        //            00000000
        //            11111111
        //            00000000
        1 => {
            // Replicate byte value across all bytes of u32 (like memset does)
            _mask[.._dim * stride].fill(0x55555555);
        }
        // Pattern 2: 10010010 ((j+1)%3&1)
        //            10010010
        //            10010010
        //            10010010
        2 => {
            let mut m: u32 = 0xFF;
            for j in 0.._dim {
                // Replicate byte value across all bytes of u32 (like memset does)
                let replicated = (m & 0xFF) * 0x01010101;
                _mask[j * stride..][..stride].fill(replicated);
                m = (m << 8) | (m >> 16);
            }
        }
        // Pattern 3: 10010010 ((i+j+1)%3&1)
        //            00100100
        //            01001001
        //            10010010
        3 => {
            let mut mj: u32 = 0;
            for i in 0..((QR_INT_BITS + 2) / 3) {
                mj |= 1 << (3 * i);
            }
            for j in 0.._dim {
                let mut mi = mj;
                for i in 0..stride {
                    _mask[j * stride + i] = mi;
                    mi = (mi >> (QR_INT_BITS % 3)) | (mi << (3 - (QR_INT_BITS % 3)));
                }
                mj = (mj >> 1) | (mj << 2);
            }
        }
        // Pattern 4: 11100011 ((i>>1)+(j/3)+1&1)
        //            11100011
        //            00011100
        //            00011100
        4 => {
            let mut m: u32 = 7;
            for j in 0.._dim {
                // Replicate byte value across all bytes of u32 (like memset does)
                let replicated = ((0xCC ^ (m & 1).wrapping_neg()) & 0xFF) * 0x01010101;
                _mask[j * stride..][..stride].fill(replicated);
                m = (m >> 1) | (m << 5);
            }
        }
        // Pattern 5: 11111111 !((i*j)%6)
        //            10000010
        //            10010010
        //            10101010
        5 => {
            for j in 0.._dim {
                let mut m: u32 = 0;
                for i in 0..6 {
                    m |= ((((i * j) % 6) == 0) as u32) << i;
                }
                let mut i = 6;
                while i < QR_INT_BITS {
                    m |= m << i;
                    i <<= 1;
                }
                for i in 0..stride {
                    _mask[j * stride + i] = m;
                    m = (m >> (QR_INT_BITS % 6)) | (m << (6 - (QR_INT_BITS % 6)));
                }
            }
        }
        // Pattern 6: 11111111 ((i*j)%3+i*j+1&1)
        //            11100011
        //            11011011
        //            10101010
        6 => {
            for j in 0.._dim {
                let mut m: u32 = 0;
                for i in 0..6 {
                    m |= ((((i * j) % 3 + i * j + 1) & 1) as u32) << i;
                }
                let mut i = 6;
                while i < QR_INT_BITS {
                    m |= m << i;
                    i <<= 1;
                }
                for i in 0..stride {
                    _mask[j * stride + i] = m;
                    m = (m >> (QR_INT_BITS % 6)) | (m << (6 - (QR_INT_BITS % 6)));
                }
            }
        }
        // Pattern 7 (default): 10101010 ((i*j)%3+i+j+1&1)
        //                       00011100
        //                       10001110
        //                       01010101
        _ => {
            for j in 0.._dim {
                let mut m: u32 = 0;
                for i in 0..6 {
                    m |= ((((i * j) % 3 + i + j + 1) & 1) as u32) << i;
                }
                let mut i = 6;
                while i < QR_INT_BITS {
                    m |= m << i;
                    i <<= 1;
                }
                for i in 0..stride {
                    _mask[j * stride + i] = m;
                    m = (m >> (QR_INT_BITS % 6)) | (m << (6 - (QR_INT_BITS % 6)));
                }
            }
        }
    }

    _mask
}

/// Initialize a QR sampling grid
///
/// Sets up the sampling grid for reading QR code data bits from an image.
/// This includes creating homography cells, masking function patterns,
/// and locating alignment patterns.
#[allow(clippy::too_many_arguments)]
fn qr_sampling_grid_init(
    _grid: &mut qr_sampling_grid,
    _version: i32,
    _ul_pos: &qr_point,
    _ur_pos: &qr_point,
    _dl_pos: &qr_point,
    _p: &mut [qr_point],
    _img: &[u8],
    _width: i32,
    _height: i32,
) {
    let mut base_cell = qr_hom_cell {
        fwd: [[0; 3]; 3],
        x0: 0,
        y0: 0,
        u0: 0,
        v0: 0,
    };
    let mut align_pos: [i32; 7] = [0; 7];

    let dim = 17 + (_version << 2);
    let nalign = (_version / 7) + 2;

    // Create a base cell to bootstrap the alignment pattern search
    qr_hom_cell_init(
        &mut base_cell,
        0,
        0,
        dim - 1,
        0,
        0,
        dim - 1,
        dim - 1,
        dim - 1,
        _p[0][0],
        _p[0][1],
        _p[1][0],
        _p[1][1],
        _p[2][0],
        _p[2][1],
        _p[3][0],
        _p[3][1],
    );

    // Allocate the 2D array of cells
    let ncells = nalign as usize - 1;
    _grid.cells = vec![vec![qr_hom_cell::default(); ncells]; ncells];

    // Initialize the function pattern mask
    let stride = ((dim + QR_INT_BITS - 1) >> QR_INT_LOGBITS) as usize;
    _grid.fpmask = vec![0; dim as usize * stride];

    // Mask out the finder patterns (and separators and format info bits)
    qr_sampling_grid_fp_mask_rect(&mut *_grid, dim, 0, 0, 9, 9);
    qr_sampling_grid_fp_mask_rect(&mut *_grid, dim, 0, dim - 8, 9, 8);
    qr_sampling_grid_fp_mask_rect(&mut *_grid, dim, dim - 8, 0, 8, 9);

    // Mask out the version number bits
    if _version > 6 {
        qr_sampling_grid_fp_mask_rect(&mut *_grid, dim, 0, dim - 11, 6, 3);
        qr_sampling_grid_fp_mask_rect(&mut *_grid, dim, dim - 11, 0, 3, 6);
    }

    // Mask out the timing patterns
    qr_sampling_grid_fp_mask_rect(&mut *_grid, dim, 9, 6, dim - 17, 1);
    qr_sampling_grid_fp_mask_rect(&mut *_grid, dim, 6, 9, 1, dim - 17);

    // If we have no alignment patterns (e.g., this is a version 1 code), just use
    // the base cell and hope it's good enough
    if _version < 2 {
        _grid.cells[0][0] = base_cell;
    } else {
        let mut q = vec![qr_point::default(); (nalign * nalign) as usize];
        let mut p = vec![qr_point::default(); (nalign * nalign) as usize];

        // Initialize the alignment pattern position list
        align_pos[0] = 6;
        align_pos[(nalign - 1) as usize] = dim - 7;
        if _version > 6 {
            let d = QR_ALIGNMENT_SPACING[(_version - 7) as usize] as i32;
            for i in (1..(nalign - 1)).rev() {
                align_pos[i as usize] = align_pos[(i + 1) as usize] - d;
            }
        }

        // Three of the corners use a finder pattern instead of a separate alignment pattern
        q[0][0] = 3;
        q[0][1] = 3;
        p[0][0] = _ul_pos[0];
        p[0][1] = _ul_pos[1];
        q[(nalign - 1) as usize][0] = dim - 4;
        q[(nalign - 1) as usize][1] = 3;
        p[(nalign - 1) as usize][0] = _ur_pos[0];
        p[(nalign - 1) as usize][1] = _ur_pos[1];
        q[((nalign - 1) * nalign) as usize][0] = 3;
        q[((nalign - 1) * nalign) as usize][1] = dim - 4;
        p[((nalign - 1) * nalign) as usize][0] = _dl_pos[0];
        p[((nalign - 1) * nalign) as usize][1] = _dl_pos[1];

        // Scan for alignment patterns using a diagonal sweep
        for k in 1..(2 * nalign - 1) {
            let jmax = i32::min(k, nalign - 1) - (if k == nalign - 1 { 1 } else { 0 });
            let jmin = i32::max(0, k - (nalign - 1)) + (if k == nalign - 1 { 1 } else { 0 });
            for j in jmin..=jmax {
                let i = jmax - (j - jmin);
                let k_idx = i * nalign + j;
                let u = align_pos[j as usize];
                let v = align_pos[i as usize];
                q[k_idx as usize][0] = u;
                q[k_idx as usize][1] = v;

                // Mask out the alignment pattern
                qr_sampling_grid_fp_mask_rect(&mut *_grid, dim, u - 2, v - 2, 5, 5);

                // Pick a cell to use to govern the alignment pattern search
                let cell = if i > 1 && j > 1 {
                    // Each predictor is basically a straight-line extrapolation from two
                    // neighboring alignment patterns
                    let mut p0 = qr_hom_cell_project(
                        &_grid.cells[(i - 2) as usize][(j - 1) as usize],
                        u,
                        v,
                        0,
                    );
                    let mut p1 = qr_hom_cell_project(
                        &_grid.cells[(i - 2) as usize][(j - 2) as usize],
                        u,
                        v,
                        0,
                    );
                    let mut p2 = qr_hom_cell_project(
                        &_grid.cells[(i - 1) as usize][(j - 2) as usize],
                        u,
                        v,
                        0,
                    );

                    // Take the median of the predictions as the search center
                    // QR_SORT2I implementation using swap
                    if p0[0] > p1[0] {
                        swap(&mut p0[0], &mut p1[0]);
                    }
                    if p0[1] > p1[1] {
                        swap(&mut p0[1], &mut p1[1]);
                    }
                    if p1[0] > p2[0] {
                        swap(&mut p1[0], &mut p2[0]);
                    }
                    if p1[1] > p2[1] {
                        swap(&mut p1[1], &mut p2[1]);
                    }
                    if p0[0] > p1[0] {
                        swap(&mut p0[0], &mut p1[0]);
                    }
                    if p0[1] > p1[1] {
                        swap(&mut p0[1], &mut p1[1]);
                    }

                    // We need a cell that has the target point at a known (u,v) location
                    qr_hom_cell_init(
                        &mut _grid.cells[(i - 1) as usize][(j - 1) as usize],
                        q[(k_idx - nalign - 1) as usize][0],
                        q[(k_idx - nalign - 1) as usize][1],
                        q[(k_idx - nalign) as usize][0],
                        q[(k_idx - nalign) as usize][1],
                        q[(k_idx - 1) as usize][0],
                        q[(k_idx - 1) as usize][1],
                        q[k_idx as usize][0],
                        q[k_idx as usize][1],
                        p[(k_idx - nalign - 1) as usize][0],
                        p[(k_idx - nalign - 1) as usize][1],
                        p[(k_idx - nalign) as usize][0],
                        p[(k_idx - nalign) as usize][1],
                        p[(k_idx - 1) as usize][0],
                        p[(k_idx - 1) as usize][1],
                        p1[0],
                        p1[1],
                    );
                    &_grid.cells[(i - 1) as usize][(j - 1) as usize]
                } else if i > 1 && j > 0 {
                    &_grid.cells[(i - 2) as usize][(j - 1) as usize]
                } else if i > 0 && j > 1 {
                    &_grid.cells[(i - 1) as usize][(j - 2) as usize]
                } else {
                    &base_cell
                };

                // Use a very small search radius
                qr_alignment_pattern_search(
                    &mut p[k_idx as usize],
                    cell,
                    u,
                    v,
                    2,
                    _img,
                    _width,
                    _height,
                );

                if i > 0 && j > 0 {
                    qr_hom_cell_init(
                        &mut _grid.cells[(i - 1) as usize][(j - 1) as usize],
                        q[(k_idx - nalign - 1) as usize][0],
                        q[(k_idx - nalign - 1) as usize][1],
                        q[(k_idx - nalign) as usize][0],
                        q[(k_idx - nalign) as usize][1],
                        q[(k_idx - 1) as usize][0],
                        q[(k_idx - 1) as usize][1],
                        q[k_idx as usize][0],
                        q[k_idx as usize][1],
                        p[(k_idx - nalign - 1) as usize][0],
                        p[(k_idx - nalign - 1) as usize][1],
                        p[(k_idx - nalign) as usize][0],
                        p[(k_idx - nalign) as usize][1],
                        p[(k_idx - 1) as usize][0],
                        p[(k_idx - 1) as usize][1],
                        p[k_idx as usize][0],
                        p[k_idx as usize][1],
                    );
                }
            }
        }
    }

    // Set the limits over which each cell is used
    let last_cell_idx = _grid.cells.len() - 1;
    _grid.cell_limits[..last_cell_idx].copy_from_slice(&align_pos[1..][..last_cell_idx]);
    _grid.cell_limits[last_cell_idx] = dim;

    // Produce a bounding square for the code
    _p[0] = qr_hom_cell_project(&_grid.cells[0][0], -1, -1, 1);
    _p[1] = qr_hom_cell_project(&_grid.cells[0][last_cell_idx], (dim << 1) - 1, -1, 1);
    _p[2] = qr_hom_cell_project(&_grid.cells[last_cell_idx][0], -1, (dim << 1) - 1, 1);
    _p[3] = qr_hom_cell_project(
        &_grid.cells[last_cell_idx][last_cell_idx],
        (dim << 1) - 1,
        (dim << 1) - 1,
        1,
    );

    // Clamp the points somewhere near the image. C writes the upper bound as
    // `_width << QR_FINDER_SUBPREC + 1`, and `+` binds tighter than `<<`, so
    // it is a shift by SUBPREC+1 — twice the image width in finder units, not
    // one width plus one.
    for point in _p {
        point[0] = i32::max(
            -(_width << QR_FINDER_SUBPREC),
            i32::min(point[0], _width << (QR_FINDER_SUBPREC + 1)),
        );
        point[1] = i32::max(
            -(_height << QR_FINDER_SUBPREC),
            i32::min(point[1], _height << (QR_FINDER_SUBPREC + 1)),
        );
    }
}

/// Sample QR code data bits from an image using the sampling grid
///
/// Reads bits from the image using the homography cells in the sampling grid,
/// XORing them with the data mask pattern. Bits are stored column-wise.
fn qr_sampling_grid_sample(
    _grid: &qr_sampling_grid,
    _dim: usize,
    _fmt_info: i32,
    _img: &[u8],
    _width: i32,
    _height: i32,
) -> Vec<u32> {
    // We initialize the buffer with the data mask and XOR bits into it as we read
    // them out of the image instead of unmasking in a separate step
    let mut _data_bits = qr_make_data_mask(_dim, _fmt_info & 7);
    let stride = (_dim + QR_INT_BITS as usize - 1) >> QR_INT_LOGBITS as usize;
    let mut u0 = 0;

    // We read data cell-by-cell to avoid having to constantly change which
    // projection we're using as we read each bit.
    // Note that bits are stored column-wise, since that's how we'll scan them.
    for j in 0.._grid.cells.len() {
        let u1 = _grid.cell_limits[j];
        let mut v0 = 0;
        for i in 0.._grid.cells.len() {
            let v1 = _grid.cell_limits[i];
            let cell = &_grid.cells[i][j];
            let du = u0 - cell.u0;
            let dv = v0 - cell.v0;
            let mut x0 = cell.fwd[0][0] * du + cell.fwd[0][1] * dv + cell.fwd[0][2];
            let mut y0 = cell.fwd[1][0] * du + cell.fwd[1][1] * dv + cell.fwd[1][2];
            let mut w0 = cell.fwd[2][0] * du + cell.fwd[2][1] * dv + cell.fwd[2][2];

            for u in u0..u1 {
                let mut x = x0;
                let mut y = y0;
                let mut w = w0;
                for v in v0..v1 {
                    // Skip doing all the divisions and bounds checks if the bit is in the
                    // function pattern
                    if !qr_sampling_grid_is_in_fp(_grid, _dim, u, v) {
                        let p = qr_hom_cell_fproject(cell, x, y, w);
                        _data_bits[(u as usize) * stride + ((v >> QR_INT_LOGBITS) as usize)] ^=
                            (qr_img_get_bit(_img, _width, _height, p[0], p[1]) as u32)
                                << (v & (QR_INT_BITS - 1));
                    }
                    x += cell.fwd[0][1];
                    y += cell.fwd[1][1];
                    w += cell.fwd[2][1];
                }
                x0 += cell.fwd[0][0];
                y0 += cell.fwd[1][0];
                w0 += cell.fwd[2][0];
            }
            v0 = v1;
        }
        u0 = u1;
    }
    _data_bits
}

/// Whether at least 3 in 5 timing pattern modules have the right color. About
/// half of them do where there is no code.
fn qr_timing_is_plausible(
    grid: &qr_sampling_grid,
    dim: i32,
    mask: &[u8],
    width: i32,
    height: i32,
) -> bool {
    let bit = |u, v| qr_sampling_grid_get_bit(grid, mask, width, height, u, v);
    let timing = 6 << QR_TIMING_SUBPREC;
    let right: i32 = (8..dim - 8)
        .map(|i| {
            let (at, dark) = (i << QR_TIMING_SUBPREC, 1 - (i & 1));
            i32::from(bit(at, timing) == dark) + i32::from(bit(timing, at) == dark)
        })
        .sum();
    right * 5 >= 2 * (dim - 16) * 3
}

/// Sample the data bits from the average gray level of each module, compared
/// with a threshold from the modules around it. `du` and `dv` move the module
/// centers, in `QR_TIMING_SUBPREC` units.
#[allow(clippy::too_many_arguments)]
fn qr_sampling_grid_average(
    grid: &qr_sampling_grid,
    dim: usize,
    fmt_info: i32,
    gray: &[u8],
    width: i32,
    height: i32,
    du: &[i32],
    dv: &[i32],
) -> Vec<u32> {
    let mut levels = vec![0i32; dim * dim];
    for u in 0..dim {
        for v in 0..dim {
            let cell = &grid.cells[qr_sampling_grid_cell_index(grid, v as i32)]
                [qr_sampling_grid_cell_index(grid, u as i32)];
            let mut sum = 0;
            for a in -1..=1 {
                for b in -1..=1 {
                    let p = qr_hom_cell_project_wide(
                        cell,
                        ((u as i32) << QR_TIMING_SUBPREC) + du[u] + 2 * a,
                        ((v as i32) << QR_TIMING_SUBPREC) + dv[v] + 2 * b,
                        QR_TIMING_SUBPREC,
                    );
                    let x = (p[0] >> QR_FINDER_SUBPREC).clamp(0, width - 1);
                    let y = (p[1] >> QR_FINDER_SUBPREC).clamp(0, height - 1);
                    sum += i32::from(gray[(y * width + x) as usize]);
                }
            }
            levels[u * dim + v] = sum;
        }
    }
    let mut bits = qr_make_data_mask(dim, fmt_info & 7);
    let stride = (dim + QR_INT_BITS as usize - 1) >> QR_INT_LOGBITS as usize;
    let around = |i: usize| i.saturating_sub(3)..(i + 4).min(dim);
    for u in 0..dim {
        for v in 0..dim {
            if qr_sampling_grid_is_in_fp(grid, dim, u as i32, v as i32) {
                continue;
            }
            // Halfway between the average dark and the average light module.
            let near = || around(u).flat_map(|a| &levels[a * dim..][around(v)]);
            let count = (around(u).len() * around(v).len()) as i32;
            let sum: i32 = near().sum();
            let (mut dark, mut darks) = (0, 0);
            for level in near().filter(|&&level| level < sum / count) {
                dark += level;
                darks += 1;
            }
            let threshold = if darks == 0 {
                sum / count
            } else {
                (dark / darks + (sum - dark) / (count - darks)) / 2
            };
            let bit = u32::from(levels[u * dim + v] < threshold);
            bits[u * stride + (v >> QR_INT_LOGBITS)] ^= bit << (v & (QR_INT_BITS as usize - 1));
        }
    }
    bits
}

/// Sub-module precision of the timing-pattern grid correction: offsets and
/// scan positions are in eighths of a module.
const QR_TIMING_SUBPREC: i32 = 3;

/// The largest version whose timing patterns are uninterrupted. From version
/// 7 on, alignment patterns sit on row and column 6.
const QR_TIMING_MAX_VERSION: i32 = 6;

/// The largest per-module offset the timing patterns are trusted to report,
/// in modules. An acceptance limit, not a recovery range.
const QR_TIMING_MAX_OFFSET: f32 = 0.75;

/// The cell owning grid coordinate `c` along one axis.
fn qr_sampling_grid_cell_index(_grid: &qr_sampling_grid, c: i32) -> usize {
    let n = _grid.cells.len();
    _grid.cell_limits[..n]
        .iter()
        .position(|&limit| c < limit)
        .unwrap_or(n - 1)
}

/// Read the binarized pixel under grid position `(u, v)`, both in
/// `QR_TIMING_SUBPREC` units, through the cell that owns it.
fn qr_sampling_grid_get_bit(
    _grid: &qr_sampling_grid,
    _img: &[u8],
    _width: i32,
    _height: i32,
    u: i32,
    v: i32,
) -> i32 {
    let cell = &_grid.cells[qr_sampling_grid_cell_index(_grid, v >> QR_TIMING_SUBPREC)]
        [qr_sampling_grid_cell_index(_grid, u >> QR_TIMING_SUBPREC)];
    let p = qr_hom_cell_project_wide(cell, u, v, QR_TIMING_SUBPREC);
    qr_img_get_bit(_img, _width, _height, p[0], p[1])
}

/// Sample the data bits like [`qr_sampling_grid_sample`], but with each
/// module center moved by `du[u]` and `dv[v]`, in `QR_TIMING_SUBPREC` units.
///
/// Runs only after plain sampling failed error correction, so it takes the
/// simple route of one projection per module.
#[allow(clippy::too_many_arguments)]
fn qr_sampling_grid_sample_offset(
    _grid: &qr_sampling_grid,
    _dim: usize,
    _fmt_info: i32,
    _img: &[u8],
    _width: i32,
    _height: i32,
    du: &[i32],
    dv: &[i32],
) -> Vec<u32> {
    let mut _data_bits = qr_make_data_mask(_dim, _fmt_info & 7);
    let stride = (_dim + QR_INT_BITS as usize - 1) >> QR_INT_LOGBITS as usize;
    for u in 0.._dim as i32 {
        for v in 0.._dim as i32 {
            if qr_sampling_grid_is_in_fp(_grid, _dim, u, v) {
                continue;
            }
            let bit = qr_sampling_grid_get_bit(
                _grid,
                _img,
                _width,
                _height,
                (u << QR_TIMING_SUBPREC) + du[u as usize],
                (v << QR_TIMING_SUBPREC) + dv[v as usize],
            );
            _data_bits[(u as usize) * stride + ((v >> QR_INT_LOGBITS) as usize)] ^=
                (bit as u32) << (v & (QR_INT_BITS - 1));
        }
    }
    _data_bits
}

/// Measure how far each column and row of modules sits from where the
/// sampling grid expects it, using the two timing patterns.
///
/// A scan of a print or a screenshot resampled to a few pixels per module
/// can carry a smooth warp of half a module or more that no homography
/// anchored on the finders can express. The timing patterns on row 6 and
/// column 6 give the true boundary of every interior module along each
/// axis; if the warp is separable, those boundaries place every module.
///
/// Returns per-column and per-row offsets in `QR_TIMING_SUBPREC` units, or
/// `None` when either pattern does not read as exactly the expected
/// alternation or any offset exceeds `QR_TIMING_MAX_OFFSET`.
fn qr_timing_offsets(
    _grid: &qr_sampling_grid,
    _version: i32,
    _img: &[u8],
    _width: i32,
    _height: i32,
) -> Option<(Vec<i32>, Vec<i32>)> {
    if _version > QR_TIMING_MAX_VERSION {
        return None;
    }
    let dim = 17 + (_version << 2);
    let nominal = 6 << QR_TIMING_SUBPREC;
    // Each timing pattern is one module wide, so a scan along it must run
    // at the position the other axis actually puts it, or it grazes the
    // neighboring column or row. Measure one axis at the nominal position,
    // the other at the corrected one, then re-measure the first.
    let du = qr_timing_axis_offsets(_grid, dim, _img, _width, _height, true, nominal)?;
    let dv = qr_timing_axis_offsets(_grid, dim, _img, _width, _height, false, nominal + du[6])?;
    let du = qr_timing_axis_offsets(_grid, dim, _img, _width, _height, true, nominal + dv[6])
        .unwrap_or(du);
    Some((du, dv))
}

/// Offsets along one axis: the horizontal timing pattern on row 6 gives
/// column offsets, the vertical one on column 6 gives row offsets. `fixed`
/// is the scan line's position on the other axis, in `QR_TIMING_SUBPREC`
/// units.
fn qr_timing_axis_offsets(
    _grid: &qr_sampling_grid,
    dim: i32,
    _img: &[u8],
    _width: i32,
    _height: i32,
    horizontal: bool,
    fixed: i32,
) -> Option<Vec<i32>> {
    let one = 1 << QR_TIMING_SUBPREC;
    // Row 6 and column 6 each run along the edge of two finders, so the
    // scan is bracketed by a seven-module dark run at either end. Walk the
    // whole axis, center of module 0 to center of module `dim - 1`.
    let start = 0;
    let end = (dim - 1) * one;
    let raw: Vec<i32> = (start..=end)
        .map(|s| {
            let (u, v) = if horizontal { (s, fixed) } else { (fixed, s) };
            qr_sampling_grid_get_bit(_grid, _img, _width, _height, u, v)
        })
        .collect();
    // A scan line grazing a pixel edge can flip for a single step; a short
    // majority vote removes that without moving real boundaries.
    let bits: Vec<i32> = (0..raw.len())
        .map(|i| {
            let lo = i.saturating_sub(2);
            let hi = (i + 3).min(raw.len());
            let window = &raw[lo..hi];
            (window.iter().sum::<i32>() * 2 > window.len() as i32) as i32
        })
        .collect();
    // Both ends must sit inside a finder edge: dark, and dark for at least
    // five modules before the first transition.
    let min_run = 5 * one as usize;
    let first_white = bits.iter().position(|&b| b == 0)?;
    let last_white = bits.iter().rposition(|&b| b == 0)?;
    if first_white < min_run || bits.len() - 1 - last_white < min_run {
        return None;
    }
    // Boundaries in modules. A transition between samples k-1 and k sits
    // half a step before sample k.
    let boundaries: Vec<f32> = (1..bits.len())
        .filter(|&k| bits[k] != bits[k - 1])
        .map(|k| (start + k as i32) as f32 / one as f32 - 0.5 / one as f32)
        .collect();
    qr_timing_offsets_from_boundaries(dim, &boundaries)
}

/// Turn the measured boundaries along a timing scan, finder edge through
/// finder edge, into an offset for every module along the axis.
///
/// Modules 7 through `dim - 8` are measured directly. The finder columns
/// are function patterns on the timing row, so their offsets cannot be
/// read; they ramp linearly from the measured finder edge to zero at the
/// outer corner of the code, which the sampling grid's base cell maps
/// exactly.
fn qr_timing_offsets_from_boundaries(dim: i32, boundaries: &[f32]) -> Option<Vec<i32>> {
    // Finder edge, separator edge, one boundary per alternation, separator
    // edge, finder edge.
    if boundaries.len() != (dim - 13) as usize {
        return None;
    }
    let mut offsets = vec![0f32; dim as usize];
    for u in 7..=dim - 8 {
        let k = (u - 7) as usize;
        let center = (boundaries[k] + boundaries[k + 1]) / 2.0;
        offsets[u as usize] = center - u as f32;
    }
    let left_edge = boundaries[0] - 6.5;
    let right_edge = boundaries[(dim - 14) as usize] - (dim as f32 - 7.5);
    for u in 0..7 {
        offsets[u as usize] = left_edge * (u as f32 + 0.5) / 7.0;
    }
    for u in dim - 7..dim {
        offsets[u as usize] = right_edge * (dim as f32 - 0.5 - u as f32) / 7.0;
    }
    if offsets.iter().any(|o| o.abs() > QR_TIMING_MAX_OFFSET) {
        return None;
    }
    let one = (1 << QR_TIMING_SUBPREC) as f32;
    Some(offsets.iter().map(|o| (o * one).round() as i32).collect())
}

/// Group sampled bits into Reed-Solomon blocks and correct them.
///
/// Returns the concatenated data codewords and the number of corrected
/// errors, or `Err(())` when a block cannot be corrected or uses more parity
/// than the version allows.
fn qr_correct_blocks(
    version: i32,
    ecc_level: i32,
    data_bits: &[u32],
    fpmask: &[u32],
    dim: usize,
) -> Result<(Vec<u8>, i32), ()> {
    let nblocks = QR_RS_NBLOCKS[(version - 1) as usize][ecc_level as usize] as usize;
    let npar = QR_RS_NPAR_VALS
        [(QR_RS_NPAR_OFFS[(version - 1) as usize] as usize) + (ecc_level as usize)]
        as usize;
    let ncodewords = qr_code_ncodewords(version as u32);
    let block_sz = ncodewords / nblocks;
    let nshort_blocks = nblocks - (ncodewords % nblocks);

    let mut block_data = vec![0u8; ncodewords];
    let mut block_positions = vec![0usize; nblocks];
    for i in 1..nblocks {
        block_positions[i] = block_positions[i - 1] + block_sz + (i > nshort_blocks) as usize;
    }
    qr_samples_unpack(
        &mut block_data,
        block_positions,
        block_sz - npar,
        nshort_blocks,
        data_bits,
        fpmask,
        dim,
    );

    let mut ndata = 0;
    let mut processed = 0;
    let mut ret = 0;
    for i in 0..nblocks {
        let block_szi = block_sz + (i >= nshort_blocks) as usize;
        let block = &mut block_data[processed..][..block_szi];
        let original = block.to_vec();
        let decoder = RSDecoder::new(npar);
        ret = match decoder.correct(&original, None) {
            Ok(corrected) => {
                let corrected = corrected.to_vec();
                block.copy_from_slice(&corrected);
                original
                    .iter()
                    .zip(&corrected)
                    .filter(|(a, b)| a != b)
                    .count() as i32
            }
            Err(_) => -1,
        };
        // For version 1 symbols and version 2-L and 3-L symbols, we aren't
        // allowed to use all the parity bytes for correction. They are
        // instead used to improve detection.
        if ret < 0
            || (version == 1 && ret > ((ecc_level + 1) << 1))
            || (version == 2 && ecc_level == 0 && ret > 4)
        {
            return Err(());
        }
        let ndatai = block_szi - npar;
        block_data.copy_within(processed..processed + ndatai, ndata);
        processed += block_szi;
        ndata += ndatai;
    }
    block_data.truncate(ndata);
    Ok((block_data, ret))
}

/// Arrange sample bits into bytes and Reed-Solomon blocks
///
/// Takes the bit data read from the QR code and groups it into bytes,
/// distributing those bytes across the Reed-Solomon blocks.
/// The block pointers are advanced by this routine.
pub(crate) fn qr_samples_unpack(
    block_data: &mut [u8],
    mut block_positions: Vec<usize>,
    _nshort_data: usize,
    mut _nshort_blocks: usize,
    _data_bits: &[u32],
    _fp_mask: &[u32],
    _dim: usize,
) {
    let _nblocks = block_positions.len();
    let stride = (_dim + QR_INT_BITS as usize - 1) >> QR_INT_LOGBITS as usize;

    // If _all_ the blocks are short, don't skip anything
    if _nshort_blocks >= _nblocks {
        _nshort_blocks = 0;
    }

    let mut bits: u32 = 0;
    let mut biti = 0;
    let mut blocki = 0;
    let mut blockj = 0;
    let mut j = _dim - 1;

    // Scan columns in pairs from right to left
    while j > 0 {
        // Scan up a pair of columns
        let mut nbits = ((_dim - 1) & (QR_INT_BITS as usize - 1)) + 1;
        let l = j * stride;

        for i in (0..stride).rev() {
            let data1 = _data_bits[l + i];
            let fp_mask1 = _fp_mask[l + i];
            let data2 = _data_bits[l + i - stride];
            let fp_mask2 = _fp_mask[l + i - stride];

            let mut nbits_inner = nbits;
            while nbits_inner > 0 {
                nbits_inner -= 1;
                // Pull a bit from the right column
                if ((fp_mask1 >> nbits_inner) & 1) == 0 {
                    bits = (bits << 1) | ((data1 >> nbits_inner) & 1);
                    biti += 1;
                }
                // Pull a bit from the left column
                if ((fp_mask2 >> nbits_inner) & 1) == 0 {
                    bits = (bits << 1) | ((data2 >> nbits_inner) & 1);
                    biti += 1;
                }
                // If we finished a byte, drop it in a block
                if biti >= 8 {
                    biti -= 8;
                    let pos = block_positions[blocki];
                    block_data[pos] = (bits >> biti) as u8;
                    block_positions[blocki] += 1;
                    blocki += 1;

                    if blocki >= _nblocks {
                        blockj += 1;
                        blocki = if blockj == _nshort_data {
                            _nshort_blocks
                        } else {
                            0
                        };
                    }
                }
            }
            nbits = QR_INT_BITS as usize;
        }

        if j < 2 {
            break;
        }
        j -= 2;
        // Skip the column with the vertical timing pattern
        if j == 6 {
            j -= 1;
        }

        // Scan down a pair of columns
        let l = j * stride;
        for i in 0..stride {
            let mut data1 = _data_bits[l + i];
            let mut fp_mask1 = _fp_mask[l + i];
            let mut data2 = _data_bits[l + i - stride];
            let mut fp_mask2 = _fp_mask[l + i - stride];
            let mut nbits = usize::min(_dim - (i << QR_INT_LOGBITS as usize), QR_INT_BITS as usize);

            while nbits > 0 {
                nbits -= 1;
                // Pull a bit from the right column
                if (fp_mask1 & 1) == 0 {
                    bits = (bits << 1) | (data1 & 1);
                    biti += 1;
                }
                data1 >>= 1;
                fp_mask1 >>= 1;

                // Pull a bit from the left column
                if (fp_mask2 & 1) == 0 {
                    bits = (bits << 1) | (data2 & 1);
                    biti += 1;
                }
                data2 >>= 1;
                fp_mask2 >>= 1;

                // If we finished a byte, drop it in a block
                if biti >= 8 {
                    biti -= 8;
                    let pos = block_positions[blocki];
                    block_data[pos] = (bits >> biti) as u8;
                    block_positions[blocki] += 1;
                    blocki += 1;

                    if blocki >= _nblocks {
                        blockj += 1;
                        blocki = if blockj == _nshort_data {
                            _nshort_blocks
                        } else {
                            0
                        };
                    }
                }
            }
        }

        if j < 2 {
            break;
        }
        j -= 2;
    }
}

/// The characters available in QR_MODE_ALNUM
const QR_ALNUM_TABLE: &[u8; 45] = b"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ $%*+-./:";

enum Bch18_6CorrectError {
    Unrecoverable,
}

/// Correct a BCH(18,6,3) code word
///
/// Takes a code word and attempts to correct errors using the BCH(18,6,3) code.
///
/// Returns:
/// - `Ok((corrected_value, num_errors))` where `num_errors` is 0-3
/// - `Err(Bch18_6CorrectError::Unrecoverable)` if more than 3 errors were detected
fn bch18_6_correct(y: u32) -> Result<(u32, i32), Bch18_6CorrectError> {
    // Check the easy case first: see if the data bits were uncorrupted
    let x = y >> 12;
    if (7..=40).contains(&x) {
        let nerrs = qr_hamming_dist(y, BCH18_6_CODES[(x - 7) as usize], 4);
        if nerrs < 4 {
            return Ok((BCH18_6_CODES[(x - 7) as usize], nerrs));
        }
    }

    // Exhaustive search is faster than field operations in GF(19)
    for (i, &code) in BCH18_6_CODES.iter().enumerate() {
        if i + 7 != (y >> 12) as usize {
            let nerrs = qr_hamming_dist(y, code, 4);
            if nerrs < 4 {
                return Ok((code, nerrs));
            }
        }
    }

    Err(Bch18_6CorrectError::Unrecoverable)
}

/// Initialize a homography cell for mapping between code and image space
///
/// This computes a homographic transformation from a quadrilateral in code space
/// (u0,v0)-(u1,v1)-(u2,v2)-(u3,v3) to a quadrilateral in image space
/// (x0,y0)-(x1,y1)-(x2,y2)-(x3,y3).
///
/// The transformation handles both affine and projective distortion, with careful
/// attention to numerical stability through dynamic range scaling.
#[allow(clippy::too_many_arguments)]
fn qr_hom_cell_init(
    cell: &mut qr_hom_cell,
    u0: i32,
    v0: i32,
    u1: i32,
    v1: i32,
    u2: i32,
    v2: i32,
    u3: i32,
    v3: i32,
    x0: i32,
    y0: i32,
    x1: i32,
    y1: i32,
    x2: i32,
    y2: i32,
    x3: i32,
    y3: i32,
) {
    // Compute deltas for source points (code space)
    let du10 = u1 - u0;
    let du20 = u2 - u0;
    let du30 = u3 - u0;
    let du31 = u3 - u1;
    let du32 = u3 - u2;
    let dv10 = v1 - v0;
    let dv20 = v2 - v0;
    let dv30 = v3 - v0;
    let dv31 = v3 - v1;
    let dv32 = v3 - v2;

    // Compute coefficients of forward transform from unit square to source configuration
    let a20 = du32 * dv10 - du10 * dv32;
    let a21 = du20 * dv31 - du31 * dv20;
    let a22 = if a20 != 0 || a21 != 0 {
        // Non-affine arrangement
        du32 * dv31 - du31 * dv32
    } else {
        // Affine arrangement - no scaling needed for larger dynamic range
        1
    };
    let a00 = du10 * (a20 + a22);
    let a01 = du20 * (a21 + a22);
    let a10 = dv10 * (a20 + a22);
    let a11 = dv20 * (a21 + a22);

    // Compute inverse transform
    let i00_full = a11 * a22;
    let i01_full = -a01 * a22;
    let i10_full = -a10 * a22;
    let i11_full = a00 * a22;
    let i20_full = a10 * a21 - a11 * a20;
    let i21_full = a01 * a20 - a00 * a21;
    let i22 = a00 * a11 - a01 * a10;

    // Invert coefficients: divide i22 by all others
    // Zero means "infinity", used to signal when divisor is zero
    // QR_FLIPSIGNI flips sign of result if original value was negative
    let i00 = if i00_full != 0 {
        let result = qr_divround(i22, i00_full.abs());
        if i00_full < 0 { -result } else { result }
    } else {
        0
    };
    let i01 = if i01_full != 0 {
        let result = qr_divround(i22, i01_full.abs());
        if i01_full < 0 { -result } else { result }
    } else {
        0
    };
    let i10 = if i10_full != 0 {
        let result = qr_divround(i22, i10_full.abs());
        if i10_full < 0 { -result } else { result }
    } else {
        0
    };
    let i11 = if i11_full != 0 {
        let result = qr_divround(i22, i11_full.abs());
        if i11_full < 0 { -result } else { result }
    } else {
        0
    };
    let i20 = if i20_full != 0 {
        let result = qr_divround(i22, i20_full.abs());
        if i20_full < 0 { -result } else { result }
    } else {
        0
    };
    let i21 = if i21_full != 0 {
        let result = qr_divround(i22, i21_full.abs());
        if i21_full < 0 { -result } else { result }
    } else {
        0
    };

    // Compute map from unit square to image.
    //
    // These cofactors are quadratic in the corner spacing, and the corners
    // come from a projection that can run far outside the image, so they leave
    // 32 bits. See `qr_hom_init`, which computes the same thing from the same
    // kind of input: the wrapping is what the C does, and a cell built from
    // wrapped cofactors goes on to fail the checks downstream.
    let dx10 = x1.wrapping_sub(x0);
    let dx20 = x2.wrapping_sub(x0);
    let dx30 = x3.wrapping_sub(x0);
    let dx31 = x3.wrapping_sub(x1);
    let dx32 = x3.wrapping_sub(x2);
    let dy10 = y1.wrapping_sub(y0);
    let dy20 = y2.wrapping_sub(y0);
    let dy30 = y3.wrapping_sub(y0);
    let dy31 = y3.wrapping_sub(y1);
    let dy32 = y3.wrapping_sub(y2);
    let a20 = (dx32.wrapping_mul(dy10)).wrapping_sub(dx10.wrapping_mul(dy32));
    let a21 = (dx20.wrapping_mul(dy31)).wrapping_sub(dx31.wrapping_mul(dy20));
    let a22 = (dx32.wrapping_mul(dy31)).wrapping_sub(dx31.wrapping_mul(dy32));
    let a20_22 = a20.wrapping_add(a22);
    let a21_22 = a21.wrapping_add(a22);

    // Figure out if we need to downscale
    let b0 = qr_ilog(dx10.unsigned_abs().max(dy10.unsigned_abs())) + qr_ilog(a20_22.unsigned_abs());
    let b1 = qr_ilog(dx20.unsigned_abs().max(dy20.unsigned_abs())) + qr_ilog(a21_22.unsigned_abs());
    let b2 = qr_ilog(
        a20.unsigned_abs()
            .max(a21.unsigned_abs())
            .max(a22.unsigned_abs()),
    );
    let shift = i32::max(
        0,
        i32::max(i32::max(b0, b1), b2) - (QR_INT_BITS - 3 - QR_ALIGN_SUBPREC),
    );
    let round = qr_round_const(shift);

    // Compute final coefficients of forward transform
    let a00 = qr_fixmul(dx10, a20_22, round, shift);
    let a01 = qr_fixmul(dx20, a21_22, round, shift);
    let a10 = qr_fixmul(dy10, a20_22, round, shift);
    let a11 = qr_fixmul(dy20, a21_22, round, shift);

    // Compose the two transforms (divide by inverted coefficients)
    cell.fwd[0][0] = (if i00 != 0 { qr_divround(a00, i00) } else { 0 })
        + (if i10 != 0 { qr_divround(a01, i10) } else { 0 });
    cell.fwd[0][1] = (if i01 != 0 { qr_divround(a00, i01) } else { 0 })
        + (if i11 != 0 { qr_divround(a01, i11) } else { 0 });
    cell.fwd[1][0] = (if i00 != 0 { qr_divround(a10, i00) } else { 0 })
        + (if i10 != 0 { qr_divround(a11, i10) } else { 0 });
    cell.fwd[1][1] = (if i01 != 0 { qr_divround(a10, i01) } else { 0 })
        + (if i11 != 0 { qr_divround(a11, i11) } else { 0 });
    cell.fwd[2][0] = qr_shr(
        (if i00 != 0 { qr_divround(a20, i00) } else { 0 })
            .wrapping_add(if i10 != 0 { qr_divround(a21, i10) } else { 0 })
            .wrapping_add(if i20 != 0 { qr_divround(a22, i20) } else { 0 })
            .wrapping_add(round as i32),
        shift,
    );
    cell.fwd[2][1] = qr_shr(
        (if i01 != 0 { qr_divround(a20, i01) } else { 0 })
            .wrapping_add(if i11 != 0 { qr_divround(a21, i11) } else { 0 })
            .wrapping_add(if i21 != 0 { qr_divround(a22, i21) } else { 0 })
            .wrapping_add(round as i32),
        shift,
    );
    cell.fwd[2][2] = qr_shr(a22.wrapping_add(round as i32), shift);

    // Compute offsets to distribute rounding error over whole range
    // (instead of concentrating it in the (u3,v3) corner)
    let project = |du: i32, dv: i32| {
        let x = (cell.fwd[0][0].wrapping_mul(du)).wrapping_add(cell.fwd[0][1].wrapping_mul(dv));
        let y = (cell.fwd[1][0].wrapping_mul(du)).wrapping_add(cell.fwd[1][1].wrapping_mul(dv));
        let w = (cell.fwd[2][0].wrapping_mul(du))
            .wrapping_add(cell.fwd[2][1].wrapping_mul(dv))
            .wrapping_add(cell.fwd[2][2]);
        (x, y, w)
    };
    let mut a02 = 0i32;
    let mut a12 = 0i32;
    for (du, dv, dx, dy) in [
        (du10, dv10, dx10, dy10),
        (du20, dv20, dx20, dy20),
        (du30, dv30, dx30, dy30),
    ] {
        let (x, y, w) = project(du, dv);
        a02 = a02.wrapping_add(dx.wrapping_mul(w).wrapping_sub(x));
        a12 = a12.wrapping_add(dy.wrapping_mul(w).wrapping_sub(y));
    }

    cell.fwd[0][2] = a02.wrapping_add(2) >> 2;
    cell.fwd[1][2] = a12.wrapping_add(2) >> 2;
    cell.x0 = x0;
    cell.y0 = y0;
    cell.u0 = u0;
    cell.v0 = v0;
}

/// Get a bit from a binarized image
///
/// Samples a pixel from the binarized image, with coordinates in QR_FINDER_SUBPREC
/// subpixel units. Clamps coordinates to valid image bounds.
pub(crate) fn qr_img_get_bit(img: &[u8], width: i32, height: i32, mut x: i32, mut y: i32) -> i32 {
    x >>= QR_FINDER_SUBPREC;
    y >>= QR_FINDER_SUBPREC;
    let y_clamped = y.clamp(0, height - 1);
    let x_clamped = x.clamp(0, width - 1);
    let idx = y_clamped * width + x_clamped;
    if img[idx as usize] != 0 { 1 } else { 0 }
}

/// Finish a partial projection, converting from homogeneous coordinates to the
/// normal 2-D representation.
/// In loops, we can avoid many multiplies by computing the homogeneous _x, _y,
/// and _w incrementally, but we cannot avoid the divisions, done here.
fn qr_hom_cell_fproject(_cell: &qr_hom_cell, mut _x: i32, mut _y: i32, mut _w: i32) -> qr_point {
    if _w == 0 {
        [
            if _x < 0 { i32::MIN } else { i32::MAX },
            if _y < 0 { i32::MIN } else { i32::MAX },
        ]
    } else {
        if _w < 0 {
            _x = _x.wrapping_neg();
            _y = _y.wrapping_neg();
            _w = _w.wrapping_neg();
        }
        [
            qr_divround(_x, _w).wrapping_add(_cell.x0),
            qr_divround(_y, _w).wrapping_add(_cell.y0),
        ]
    }
}

fn qr_hom_cell_project(_cell: &qr_hom_cell, mut _u: i32, mut _v: i32, _res: i32) -> qr_point {
    _u -= _cell.u0 << _res;
    _v -= _cell.v0 << _res;
    qr_hom_cell_fproject(
        _cell,
        _cell.fwd[0][0] * _u + _cell.fwd[0][1] * _v + (_cell.fwd[0][2] << _res),
        _cell.fwd[1][0] * _u + _cell.fwd[1][1] * _v + (_cell.fwd[1][2] << _res),
        _cell.fwd[2][0] * _u + _cell.fwd[2][1] * _v + (_cell.fwd[2][2] << _res),
    )
}

/// [`qr_hom_cell_project`] with the products and the division done in 64
/// bits.
///
/// `qr_hom_cell_init` scales the forward coefficients to leave
/// `QR_ALIGN_SUBPREC` bits of headroom above `dim`, which the existing
/// callers at `res` 0 and 1 stay inside. The timing-pattern correction
/// projects at `QR_TIMING_SUBPREC`, one bit past that budget, so it goes
/// through here.
fn qr_hom_cell_project_wide(_cell: &qr_hom_cell, _u: i32, _v: i32, _res: i32) -> qr_point {
    let u = (_u - (_cell.u0 << _res)) as i64;
    let v = (_v - (_cell.v0 << _res)) as i64;
    let f = |i: usize| {
        _cell.fwd[i][0] as i64 * u + _cell.fwd[i][1] as i64 * v + ((_cell.fwd[i][2] as i64) << _res)
    };
    let (mut x, mut y, mut w) = (f(0), f(1), f(2));
    if w == 0 {
        return [
            if x < 0 { i32::MIN } else { i32::MAX },
            if y < 0 { i32::MIN } else { i32::MAX },
        ];
    }
    if w < 0 {
        x = -x;
        y = -y;
        w = -w;
    }
    let divround = |a: i64| (a + a.signum() * (w >> 1)) / w;
    [
        (divround(x) + _cell.x0 as i64).clamp(i32::MIN as i64, i32::MAX as i64) as i32,
        (divround(y) + _cell.y0 as i64).clamp(i32::MIN as i64, i32::MAX as i64) as i32,
    ]
}

/// Locate the crossing of a finder or alignment pattern along a line
///
/// Uses Bresenham's algorithm to trace along the line and find the exact
/// transitions from !_v to _v and back. Returns the midpoint of the segment.
///
/// Returns 0 on success, -1 if no crossing found.
#[allow(clippy::too_many_arguments)]
pub(crate) fn qr_finder_locate_crossing(
    img: &[u8],
    width: i32,
    _height: i32,
    x0: i32,
    y0: i32,
    x1: i32,
    y1: i32,
    v: i32,
    p: &mut qr_point,
) -> i32 {
    let mut x0_pos = [x0, y0];
    let mut x1_pos = [x1, y1];
    let dx = [(x1 - x0).abs(), (y1 - y0).abs()];
    let steep = if dx[1] > dx[0] { 1 } else { 0 };
    let step = [if x0 < x1 { 1 } else { -1 }, if y0 < y1 { 1 } else { -1 }];
    let derr = dx[1 - steep];

    // Find the first crossing from !v to v
    let mut err = 0;
    loop {
        // If we make it all the way to the other side, there's no crossing
        if x0_pos[steep] == x1_pos[steep] {
            return -1;
        }
        x0_pos[steep] += step[steep];
        err += derr;
        if (err << 1) > dx[steep] {
            x0_pos[1 - steep] += step[1 - steep];
            err -= dx[steep];
        }
        let pixel = img[(x0_pos[1] * width + x0_pos[0]) as usize];
        if ((pixel == 0) as i32) != v {
            break;
        }
    }

    // Find the last crossing from v to !v
    err = 0;
    loop {
        if x0_pos[steep] == x1_pos[steep] {
            break;
        }
        x1_pos[steep] -= step[steep];
        err += derr;
        if (err << 1) > dx[steep] {
            x1_pos[1 - steep] -= step[1 - steep];
            err -= dx[steep];
        }
        let pixel = img[(x1_pos[1] * width + x1_pos[0]) as usize];
        if ((pixel == 0) as i32) != v {
            break;
        }
    }

    // Return the midpoint of the v segment
    p[0] = ((x0_pos[0] + x1_pos[0] + 1) << QR_FINDER_SUBPREC) >> 1;
    p[1] = ((x0_pos[1] + x1_pos[1] + 1) << QR_FINDER_SUBPREC) >> 1;
    0
}

/// The 5x5 alignment pattern, one bit per module.
const ALIGNMENT_PATTERN: u32 = 0x1F8D63F;

/// Compare the image at (x0, y0) with the 5x5 alignment pattern
///
/// Samples a 5x5 grid of pixels at the template positions in p, moved so its center is at
/// (x0, y0). Returns the samples as a packed 25-bit value and how many of them differ from the
/// pattern, or `None` as soon as a row brings the differences to `limit`.
#[allow(clippy::too_many_arguments)]
fn qr_alignment_pattern_match(
    p: &[[qr_point; 5]; 5],
    x0: i32,
    y0: i32,
    img: &[u8],
    width: i32,
    height: i32,
    limit: i32,
) -> Option<(u32, i32)> {
    // The template positions come from a projection that may have collapsed,
    // so the offsets can be arbitrary. `qr_img_get_bit` clamps whatever it is
    // handed to the image, and zbar lets these wrap on the way there.
    let dx = x0.wrapping_sub(p[2][2][0]);
    let dy = y0.wrapping_sub(p[2][2][1]);
    let mut v = 0u32;
    let mut dist = 0;
    let mut k = 0;
    for pi in p {
        for pij in pi {
            let x = pij[0].wrapping_add(dx);
            let y = pij[1].wrapping_add(dy);
            let bit = qr_img_get_bit(img, width, height, x, y) as u32;
            v |= bit << k;
            dist += (bit ^ ((ALIGNMENT_PATTERN >> k) & 1)) as i32;
            k += 1;
        }
        if dist >= limit {
            return None;
        }
    }
    Some((v, dist))
}

/// Search for an alignment pattern near the given location
///
/// Searches for an alignment pattern around the specified grid coordinates (u, v)
/// within a radius of r modules. Returns 0 on success, -1 if the best match is too poor.
#[allow(clippy::too_many_arguments)]
fn qr_alignment_pattern_search(
    p: &mut qr_point,
    cell: &qr_hom_cell,
    _u: i32,
    _v: i32,
    r: i32,
    img: &[u8],
    width: i32,
    height: i32,
) -> i32 {
    let mut pattern: [[qr_point; 5]; 5] = [[Default::default(); 5]; 5];
    let mut nc = [0_i32; 4];
    let mut c: [qr_point; 4] = [[0; 2]; 4];
    let mut pc = qr_point::default();

    // Build up a basic template using cell to control shape and scale
    let u = (_u - 2) - cell.u0;
    let v = (_v - 2) - cell.v0;
    let mut x0 = cell.fwd[0][0] * u + cell.fwd[0][1] * v + cell.fwd[0][2];
    let mut y0 = cell.fwd[1][0] * u + cell.fwd[1][1] * v + cell.fwd[1][2];
    let mut w0 = cell.fwd[2][0] * u + cell.fwd[2][1] * v + cell.fwd[2][2];
    let dxdu = cell.fwd[0][0];
    let dydu = cell.fwd[1][0];
    let dwdu = cell.fwd[2][0];
    let dxdv = cell.fwd[0][1];
    let dydv = cell.fwd[1][1];
    let dwdv = cell.fwd[2][1];

    for item in pattern.iter_mut() {
        let mut x = x0;
        let mut y = y0;
        let mut w = w0;
        for subitem in item.iter_mut() {
            *subitem = qr_hom_cell_fproject(cell, x, y, w);
            x += dxdu;
            y += dydu;
            w += dwdu;
        }
        x0 += dxdv;
        y0 += dydv;
        w0 += dwdv;
    }

    let mut bestx = pattern[2][2][0];
    let mut besty = pattern[2][2][1];
    let (mut best_match, mut best_dist) =
        qr_alignment_pattern_match(&pattern, bestx, besty, img, width, height, i32::MAX)
            .expect("no limit to exceed");

    if best_dist > 0 {
        let u = _u - cell.u0;
        let v = _v - cell.v0;
        let mut x = (cell.fwd[0][0] * u + cell.fwd[0][1] * v + cell.fwd[0][2]) << QR_ALIGN_SUBPREC;
        let mut y = (cell.fwd[1][0] * u + cell.fwd[1][1] * v + cell.fwd[1][2]) << QR_ALIGN_SUBPREC;
        let mut w = (cell.fwd[2][0] * u + cell.fwd[2][1] * v + cell.fwd[2][2]) << QR_ALIGN_SUBPREC;

        // Search an area at most r modules around the target location, in concentric squares
        for i in 1..(r << QR_ALIGN_SUBPREC) {
            let side_len = (i << 1) - 1;
            x -= dxdu + dxdv;
            y -= dydu + dydv;
            w -= dwdu + dwdv;

            for j in 0..(4 * side_len) {
                // A zero homogeneous coordinate puts this probe at infinity,
                // which `qr_hom_cell_fproject` reports as `i32::MIN`/`MAX`.
                // There is nothing to sample there, and letting it win the
                // match would carry a saturated coordinate into every offset
                // computed from the centre below.
                if w != 0 {
                    pc = qr_hom_cell_fproject(cell, x, y, w);
                    if let Some((match_val, dist)) = qr_alignment_pattern_match(
                        &pattern, pc[0], pc[1], img, width, height, best_dist,
                    ) {
                        best_match = match_val;
                        best_dist = dist;
                        bestx = pc[0];
                        besty = pc[1];
                    }
                }

                let dir = if j < 2 * side_len {
                    if j >= side_len { 1 } else { 0 }
                } else if j >= 3 * side_len {
                    1
                } else {
                    0
                };

                if j < 2 * side_len {
                    x += cell.fwd[0][dir];
                    y += cell.fwd[1][dir];
                    w += cell.fwd[2][dir];
                } else {
                    x -= cell.fwd[0][dir];
                    y -= cell.fwd[1][dir];
                    w -= cell.fwd[2][dir];
                }

                if best_dist == 0 {
                    break;
                }
            }
            if best_dist == 0 {
                break;
            }
        }
    }

    // If the best result we got was sufficiently bad, reject the match
    if best_dist > 6 {
        p[0] = pattern[2][2][0];
        p[1] = pattern[2][2][1];
        return -1;
    }

    // Everything below treats these as positions in the image: it slides the
    // template by the distance from its own centre to the best centre, walks
    // crossings between template points, and nudges the centre by their
    // average. A point that is not in the image makes all of that meaningless,
    // and the offsets leave 32 bits long before the sampler's clamp could
    // apply. Both the template and the search that produced the centre come
    // out of a projection that goes singular as the geometry degenerates, so
    // they can be arbitrarily far away; zbar rides the wraparound.
    let in_image = |q: &qr_point| {
        q[0] >= (-width << QR_FINDER_SUBPREC)
            && q[0] < (width << (QR_FINDER_SUBPREC + 1))
            && q[1] >= (-height << QR_FINDER_SUBPREC)
            && q[1] < (height << (QR_FINDER_SUBPREC + 1))
    };
    if !in_image(&[bestx, besty]) || !pattern.iter().flatten().all(in_image) {
        p[0] = pattern[2][2][0];
        p[1] = pattern[2][2][1];
        return -1;
    }

    // Now try to get a more accurate location of the pattern center
    let dx = bestx - pattern[2][2][0];
    let dy = besty - pattern[2][2][1];

    // We consider 8 lines across the finder pattern in turn
    const MASK_TESTS: [[u32; 2]; 8] = [
        [0x1040041, 0x1000001],
        [0x0041040, 0x0001000],
        [0x0110110, 0x0100010],
        [0x0011100, 0x0001000],
        [0x0420084, 0x0400004],
        [0x0021080, 0x0001000],
        [0x0006C00, 0x0004400],
        [0x0003800, 0x0001000],
    ];
    const MASK_COORDS: [[usize; 2]; 8] = [
        [0, 0],
        [1, 1],
        [4, 0],
        [3, 1],
        [2, 0],
        [2, 1],
        [0, 2],
        [1, 2],
    ];

    for i in 0..8 {
        if (best_match & MASK_TESTS[i][0]) == MASK_TESTS[i][1] {
            let x0 = (pattern[MASK_COORDS[i][1]][MASK_COORDS[i][0]][0] + dx) >> QR_FINDER_SUBPREC;
            if x0 < 0 || x0 >= width {
                continue;
            }
            let y0 = (pattern[MASK_COORDS[i][1]][MASK_COORDS[i][0]][1] + dy) >> QR_FINDER_SUBPREC;
            if y0 < 0 || y0 >= height {
                continue;
            }
            let x1 = (pattern[4 - MASK_COORDS[i][1]][4 - MASK_COORDS[i][0]][0] + dx)
                >> QR_FINDER_SUBPREC;
            if x1 < 0 || x1 >= width {
                continue;
            }
            let y1 = (pattern[4 - MASK_COORDS[i][1]][4 - MASK_COORDS[i][0]][1] + dy)
                >> QR_FINDER_SUBPREC;
            if y1 < 0 || y1 >= height {
                continue;
            }
            if qr_finder_locate_crossing(
                img,
                width,
                height,
                x0,
                y0,
                x1,
                y1,
                (i & 1) as i32,
                &mut pc,
            ) == 0
            {
                let cx = pc[0] - bestx;
                let cy = pc[1] - besty;
                if (i & 1) != 0 {
                    // Weight crossings around the center dot more highly
                    nc[i >> 1] += 3;
                    c[i >> 1][0] += cx + (cx << 1);
                    c[i >> 1][1] += cy + (cy << 1);
                } else {
                    nc[i >> 1] += 1;
                    c[i >> 1][0] += cx;
                    c[i >> 1][1] += cy;
                }
            }
        }
    }

    // Sum offsets from lines in orthogonal directions
    for i in 0..2 {
        let a = nc[i << 1];
        let b = nc[(i << 1) | 1];
        if a != 0 && b != 0 {
            let w = i32::max(a, b);
            c[i << 1][0] = qr_divround(w * (b * c[i << 1][0] + a * c[(i << 1) | 1][0]), a * b);
            c[i << 1][1] = qr_divround(w * (b * c[i << 1][1] + a * c[(i << 1) | 1][1]), a * b);
            nc[i << 1] = w << 1;
        } else {
            c[i << 1][0] += c[(i << 1) | 1][0];
            c[i << 1][1] += c[(i << 1) | 1][1];
            nc[i << 1] += b;
        }
    }

    // Average offsets from pairs of orthogonal lines
    c[0][0] += c[2][0];
    c[0][1] += c[2][1];
    nc[0] += nc[2];

    // If we actually found any such lines, apply the adjustment
    if nc[0] != 0 {
        bestx += qr_divround(c[0][0], nc[0]);
        besty += qr_divround(c[0][1], nc[0]);
    }

    p[0] = bestx;
    p[1] = besty;
    0
}

// QR Code data structures and functions
//
pub(crate) struct QrReader {
    /// The random number generator used by RANSAC.
    pub(crate) rng: rand_chacha::ChaCha8Rng,
    ///  current finder state, horizontal and vertical lines
    pub(crate) finder_lines: [QrFinderLines; 2],
    /// Whether a code whose plain sampling fails error correction is
    /// re-sampled with the offsets its timing patterns report. Always on in
    /// production; a test turns it off to show the correction did the work.
    pub(crate) timing_correction: bool,
    /// What is left for matching centers in the current image.
    budget: SearchBudget,
    /// Takes the place of a budget per image while region crops are scanned.
    region_budget: Option<RegionBudget>,
    /// The current search's triplets that passed every check that does not
    /// read the mask, but did not decode.
    unread: Vec<[usize; 3]>,
    /// The unread triplets of finished searches, with each search's centers.
    unread_searches: Vec<(Vec<qr_finder_center>, Vec<[usize; 3]>)>,
    /// What was located since they were last taken, but failed error correction.
    misreads: Vec<Misread>,
    /// How many modules may still be averaged, in the current image or in all
    /// region crops together.
    averages_left: u64,
    /// The symbols of each scan that read a code with a local mask, until
    /// they are taken. `decode` returns only what it read without one.
    pub(crate) local_symbols: Vec<Symbol>,
    /// Work spent on every image so far, for tests to check the budgets by.
    #[cfg(test)]
    total_spent: u64,
}

impl Default for QrReader {
    /// Allocates a client reader handle.
    fn default() -> Self {
        Self {
            rng: ChaCha8Rng::from_seed([0u8; 32]),
            finder_lines: [QrFinderLines::default(), QrFinderLines::default()],
            timing_correction: true,
            budget: SearchBudget::for_image(0),
            region_budget: None,
            unread: Vec::new(),
            unread_searches: Vec::new(),
            misreads: Vec::new(),
            averages_left: 0,
            local_symbols: Vec::new(),
            #[cfg(test)]
            total_spent: 0,
        }
    }
}

/// The size of a module of the code with these finder centers, in subpixels.
fn triplet_module(centers: [&qr_finder_center; 3]) -> i64 {
    centers.iter().map(|c| i64::from(c.core)).sum::<i64>() / 9
}

/// The columns and rows of the image that hold the code with these finder
/// centers: the centers and the three points that complete a parallelogram
/// with them, plus half a finder and the quiet zone.
fn triplet_spans(
    centers: [&qr_finder_center; 3],
    width: usize,
    height: usize,
) -> (Range<usize>, Range<usize>) {
    let margin = 8 * triplet_module(centers);
    let span = |axis: usize, len: usize| {
        let [a, b, c] = centers.map(|center| i64::from(center.pos[axis]));
        let ends = [a, b, c, a + b - c, a + c - b, b + c - a];
        let pixel = |v: i64| (v >> QR_FINDER_SUBPREC).clamp(0, len as i64) as usize;
        let low = pixel(ends.into_iter().min().unwrap_or(0) - margin);
        let high = pixel(ends.into_iter().max().unwrap_or(0) + margin);
        low..high
    };
    (span(0, width), span(1, height))
}

/// Whether the corner of a code without a finder is within two modules of
/// where `triplet_spans` expects it. Its margin beyond the code is wider.
fn is_nearly_parallelogram(code: &qr_code_data) -> bool {
    let [ul, ur, dl, dr] = code.bbox.map(|p| p.map(i64::from));
    let modules = 17 + 4 * i64::from(code.version);
    let side = (0..2).map(|i| (ur[i] - ul[i]).abs()).max().unwrap_or(0);
    (0..2).all(|i| (ur[i] + dl[i] - ul[i] - dr[i]).abs() * modules <= 2 * side)
}

/// Patches of the mask are worth making in place of the whole of it if they
/// read no more than one pixel in this many of the image's.
const PATCHES_SHARE: usize = 2;

/// How many modules may be averaged in one image, and again in all of its
/// region crops together: enough for eight codes of the largest version.
const MAX_AVERAGED_MODULES: u64 = 8 * 177 * 177;

/// Local masks may cover at most one pixel in this many of the image's.
const LOCAL_MASK_SHARE: usize = 2;

/// Why three finder centers did not decode as one code.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Unread {
    /// The centers rule a code out, whatever the mask holds.
    Geometry,
    /// The centers fit a code, but reading it from the mask failed.
    Mask,
}

/// A code whose finders and format information were read, but whose data was
/// not.
struct Misread {
    /// The upper left, upper right and lower left finder.
    centers: [qr_point; 3],
    bbox: [qr_point; 4],
    /// The versions the code may have.
    versions: RangeInclusive<i32>,
    fmt_info: i32,
}

/// A mask of the whole image and the finder lines in it.
#[derive(Default)]
pub(crate) struct SearchedMask {
    mask: Vec<u8>,
    lines: [Vec<QrFinderLine>; 2],
}

/// What came of searching one set of finder lines.
struct LineSearch {
    /// Regions that may hold a code that was not decoded.
    fail_regions: Vec<BBox>,
    /// Whether some lines look like finders that are not part of any code read.
    finders_left: bool,
}

/// The edges most recently crossed along one scan line of a mask.
#[derive(Clone, Copy)]
struct MaskEdges([i32; 6]);

impl MaskEdges {
    /// Edges too far away to look like part of a finder.
    const NONE: Self = Self([-(1 << 24); 6]);

    /// Adds an edge at pixel `at` of a scan along `axis`, on line `fixed`.
    /// Returns a finder line if a finder's five runs just ended there.
    fn cross(
        &mut self,
        at: usize,
        fixed: usize,
        axis: usize,
        ends_dark: bool,
    ) -> Option<QrFinderLine> {
        // Unlike `rotate_left`, this needs no function call.
        let [_, a, b, c, d, e] = self.0;
        self.0 = [a, b, c, d, e, (at as i32) << QR_FINDER_SUBPREC];
        if !ends_dark {
            return None;
        }
        let edges = &self.0;
        let size = i64::from(edges[5] - edges[0]);
        // Whether two runs together are `modules` wide, give or take half a
        // module. Pairs are used because blur widens one run and narrows the
        // next.
        let pair_is = |i: usize, modules: i64| {
            let doubled = 14 * i64::from(edges[i + 2] - edges[i]);
            (size * (2 * modules - 1)..size * (2 * modules + 1)).contains(&doubled)
        };
        if size < 7 << QR_FINDER_SUBPREC
            || !(pair_is(0, 2) && pair_is(1, 4) && pair_is(2, 4) && pair_is(3, 2))
        {
            return None;
        }
        let mut pos = [((fixed as i32) << QR_FINDER_SUBPREC) + (1 << (QR_FINDER_SUBPREC - 1)); 2];
        pos[axis] = edges[2];
        Some(QrFinderLine {
            pos,
            len: edges[3] - edges[2],
            boffs: edges[2] - (edges[0] + edges[1]) / 2,
            eoffs: (edges[4] + edges[5]) / 2 - edges[3],
        })
    }
}

/// Calls `f` with each index at which masks `a` and `b` differ.
fn for_each_difference(a: &[u8], b: &[u8], mut f: impl FnMut(usize)) {
    let (a_words, a_rest) = a.as_chunks::<8>();
    let (b_words, b_rest) = b.as_chunks::<8>();
    for (n, (&a, &b)) in a_words.iter().zip(b_words).enumerate() {
        // Mask bytes are 0 or 0xFF, so each byte that differs is all ones.
        let mut differing = u64::from_le_bytes(a) ^ u64::from_le_bytes(b);
        while differing != 0 {
            let byte = differing.trailing_zeros() / 8;
            f(n * 8 + byte as usize);
            differing &= !(0xFF << (byte * 8));
        }
    }
    let done = a_words.len() * 8;
    for (i, (a, b)) in a_rest.iter().zip(b_rest).enumerate() {
        if a != b {
            f(done + i);
        }
    }
}

/// Finds horizontal and vertical lines through finders in a binarized image.
fn finder_lines_in_mask(mask: &[u8], width: usize, height: usize) -> [Vec<QrFinderLine>; 2] {
    let (mut hlines, mut vlines) = (Vec::new(), Vec::new());
    let blank = vec![0; width];
    let mut above = &blank[..];
    let mut columns = vec![MaskEdges::NONE; width];
    for (y, row) in mask.chunks_exact(width).take(height).enumerate() {
        let mut edges = MaskEdges::NONE;
        if row[0] != 0 {
            edges.cross(0, y, 0, false);
        }
        for_each_difference(&row[..width - 1], &row[1..], |x| {
            hlines.extend(edges.cross(x + 1, y, 0, row[x] != 0));
        });
        if row[width - 1] != 0 {
            hlines.extend(edges.cross(width, y, 0, true));
        }
        for_each_difference(above, row, |x| {
            vlines.extend(columns[x].cross(y, x, 1, above[x] != 0));
        });
        above = row;
    }
    for_each_difference(above, &blank, |x| {
        vlines.extend(columns[x].cross(height, x, 1, true));
    });
    [hlines, vlines]
}

/// The number of centers above which `likely_triplets` go first.
const MANY_CENTERS: usize = 16;

/// Whether three finder centers are placed like those of one QR code.
fn is_near_right_isosceles(
    a: &qr_finder_center,
    b: &qr_finder_center,
    c: &qr_finder_center,
) -> bool {
    // Quick geometric pre-filter: for a valid QR code, the
    // three finder centers form a right isosceles triangle.
    // Check two properties:
    // 1. Distance ratio: max_dist² < 6 * min_dist²
    // 2. Right angle: max_dist² ≈ sum of the other two dist²
    //    (Pythagorean theorem, with generous tolerance for
    //    perspective distortion)
    // These checks are much cheaper than try_configuration.
    let d_ab = qr_point_distance2(&a.pos, &b.pos);
    let d_ac = qr_point_distance2(&a.pos, &c.pos);
    let d_bc = qr_point_distance2(&b.pos, &c.pos);
    let max_d = d_ab.max(d_ac).max(d_bc);
    let min_d = d_ab.min(d_ac).min(d_bc);
    // The middle of the three, without summing them —
    // three squared distances do not fit in a `u32`.
    let mid_d = (d_ab as u64 + d_ac as u64 + d_bc as u64) - max_d as u64 - min_d as u64;
    if min_d == 0 || max_d > min_d.saturating_mul(6) {
        return false;
    }
    // For a right triangle, max ≈ min + mid. Allow 50% error
    // for perspective distortion.
    let sum = min_d as u64 + mid_d;
    let max_d64 = max_d as u64;
    max_d64.saturating_mul(2) <= sum.saturating_mul(3)
        && sum.saturating_mul(2) <= max_d64.saturating_mul(3)
}

/// Whether `pos` is inside the quadrilateral with corners `[ul, ur, dl, dr]`,
/// which may be mirrored.
fn bbox_contains(bbox: &[qr_point; 4], pos: &qr_point) -> bool {
    let [ul, ur, dl, dr] = bbox;
    let turns = [(ul, ur), (ur, dr), (dr, dl), (dl, ul)].map(|(a, b)| qr_point_ccw(a, b, pos));
    turns.iter().all(|&t| t >= 0) || turns.iter().all(|&t| t <= 0)
}

/// Picks the triplets of centers most likely to belong to one code: close
/// together and alike in size. Each center's best triplet comes first, then
/// each center's second best, and so on.
fn likely_triplets(centers: &[qr_finder_center], budget: &mut SearchBudget) -> Vec<[usize; 3]> {
    const NEIGHBORS: usize = 24;
    const PER_CENTER: usize = 2;

    let mut ranked = Vec::new();
    let mut near = Vec::with_capacity(centers.len());
    for (i, a) in centers.iter().enumerate() {
        let work = centers.len() + NEIGHBORS * NEIGHBORS / 2;
        if !budget.spend(work as u64) {
            break;
        }

        near.clear();
        near.extend(centers.iter().enumerate().filter_map(|(j, b)| {
            let alike = a.core.min(b.core) as i64 * 2 >= a.core.max(b.core) as i64;
            (j != i && alike).then(|| (qr_point_distance2(&a.pos, &b.pos), j))
        }));
        if near.len() > NEIGHBORS {
            near.select_nth_unstable(NEIGHBORS);
            near.truncate(NEIGHBORS);
        }
        near.sort_unstable();

        let mut triplets = Vec::new();
        for (n, &(d_ak, k)) in near.iter().enumerate() {
            for &(d_aj, j) in &near[..n] {
                // `a` is the corner between the two shorter sides.
                let d_jk = qr_point_distance2(&centers[j].pos, &centers[k].pos);
                if d_jk >= d_ak && is_near_right_isosceles(a, &centers[j], &centers[k]) {
                    triplets.push((d_aj as u64 + d_ak as u64, j, k));
                }
            }
        }
        triplets.sort_unstable();
        triplets.truncate(PER_CENTER);
        ranked.extend(triplets.iter().enumerate().map(|(rank, &(size, j, k))| {
            let mut triplet = [i, j, k];
            triplet.sort_unstable();
            (rank, size, triplet)
        }));
    }
    ranked.sort_unstable();
    ranked.into_iter().map(|(_, _, triplet)| triplet).collect()
}

impl QrReader {
    /// Makes the images scanned until `end_regions` share one search budget.
    pub(crate) fn begin_regions(&mut self) {
        self.averages_left = MAX_AVERAGED_MODULES;
        self.region_budget = Some(RegionBudget::new());
    }

    /// Moves on to the next region, which gets its own part of the shared
    /// budget. Returns `false` if there is nothing left for it.
    pub(crate) fn next_region(&mut self) -> bool {
        self.region_budget.as_mut().is_none_or(|budget| {
            budget.begin_region();
            budget.region.0 > 0
        })
    }

    /// The work spent so far, and the most that one image with `ncenters`
    /// centers and all of its region crops may spend.
    #[cfg(test)]
    pub(crate) fn spent_and_limit(&self, ncenters: usize) -> (u64, u64) {
        let first_search = SearchBudget::for_image(ncenters).0;
        let limit =
            first_search + 2 * (first_search / 4) + RegionBudget::POOL + RegionBudget::LOCAL;
        (self.total_spent, limit)
    }

    /// Gives each scanned image its own search budget again.
    pub(crate) fn end_regions(&mut self) {
        self.region_budget = None;
    }

    /// reset finder state between scans
    pub(crate) fn reset(&mut self) {
        self.rng = ChaCha8Rng::from_seed([0u8; 32]);
        self.finder_lines[0].lines.clear();
        self.finder_lines[1].lines.clear();
    }

    /// Compute one bounding box per spatially-distinct group of finder
    /// clusters, in subpixel coordinates then converted to pixel bboxes.
    ///
    /// The clusters that survived `qr_finder_cluster_lines` are already
    /// filtered to genuine-looking finder patterns. Clusters that are close
    /// together in the image are merged into a single region since they
    /// likely belong to the same QR code; clusters from distinct QRs stay
    /// separate so each can be cropped and retried individually.
    fn finder_line_regions(hclustered: &ClusteredLines, vclustered: &ClusteredLines) -> Vec<BBox> {
        let mut boxes = Vec::with_capacity(hclustered.cluster_count() + vclustered.cluster_count());
        for i in 0..hclustered.cluster_count() {
            boxes.push(SubpixelBBox::from_clustered_lines(
                hclustered,
                i,
                Direction::Horizontal,
            ));
        }
        for i in 0..vclustered.cluster_count() {
            boxes.push(SubpixelBBox::from_clustered_lines(
                vclustered,
                i,
                Direction::Vertical,
            ));
        }
        let merged = SubpixelBBox::merge_nearby_bboxes(boxes);
        merged
            .into_iter()
            .filter_map(|bbox| bbox.try_into().ok())
            .collect()
    }

    /// Build cluster-derived failure regions lazily, falling back to `raw_bbox`
    /// when too few clusters survive, and cap to `MAX_FAIL_REGIONS`.
    fn cluster_fail_regions(
        hclustered: &ClusteredLines,
        vclustered: &ClusteredLines,
        raw_bbox: Option<BBox>,
    ) -> Vec<BBox> {
        let mut fail_regions = Self::finder_line_regions(hclustered, vclustered);
        let total_clusters = hclustered.cluster_count() + vclustered.cluster_count();
        if total_clusters < 3
            && let Some(bb) = raw_bbox
            && !fail_regions.contains(&bb)
        {
            fail_regions.push(bb);
        } else if fail_regions.is_empty()
            && let Some(bb) = raw_bbox
        {
            fail_regions.push(bb);
        }
        fail_regions.truncate(MAX_FAIL_REGIONS);
        fail_regions
    }

    /// Fallback bounding box over ALL raw finder lines in O(n) time.
    ///
    /// Only used when clustering produces no usable clusters. On noisy
    /// images (e.g. redacted documents), this is a very loose bbox; the
    /// cluster-based `finder_line_regions` path gives much tighter boxes.
    fn raw_finder_line_bbox([hlines, vlines]: &[Vec<QrFinderLine>; 2]) -> Option<BBox> {
        if hlines.is_empty() && vlines.is_empty() {
            return None;
        }

        let mut min_x = i32::MAX;
        let mut max_x = i32::MIN;
        let mut min_y = i32::MAX;
        let mut max_y = i32::MIN;

        for line in hlines {
            min_x = min_x.min(line.pos[0]);
            max_x = max_x.max(line.pos[0] + line.len);
            min_y = min_y.min(line.pos[1]);
            max_y = max_y.max(line.pos[1]);
        }

        for line in vlines {
            min_x = min_x.min(line.pos[0]);
            max_x = max_x.max(line.pos[0]);
            min_y = min_y.min(line.pos[1]);
            max_y = max_y.max(line.pos[1] + line.len);
        }

        SubpixelBBox {
            min_x,
            min_y,
            max_x,
            max_y,
        }
        .try_into()
        .ok()
    }

    /// Try to decode a QR code with the given configuration of three finder patterns.
    ///
    /// This function tries different orderings of the three finder pattern centers
    /// to find a valid QR code configuration, estimates module size and version,
    /// fits a homography transformation, and attempts to decode the QR code.
    ///
    /// Returns the version number if successful, -1 otherwise.
    pub(crate) fn try_configuration(
        &mut self,
        qrdata: &mut qr_code_data,
        img: Option<&[u8]>,
        _width: i32,
        _height: i32,
        centers: &mut [qr_finder_center],
        centers_indexes: [usize; 3],
    ) -> Result<i32, Unread> {
        let mut unread = Unread::Geometry;
        let mut ci: [usize; 7] = [0; 7];
        let mut maxd: u32;

        let mut i0: usize;

        // Sort the points in counter-clockwise order
        let ccw = qr_point_ccw(
            &centers[centers_indexes[0]].pos,
            &centers[centers_indexes[1]].pos,
            &centers[centers_indexes[2]].pos,
        );

        // Colinear points can't be the corners of a quadrilateral
        if ccw == 0 {
            return Err(unread);
        }

        // Include a few extra copies of the cyclical list to avoid mods
        ci[6] = 0;
        ci[3] = 0;
        ci[0] = 0;
        ci[4] = if ccw < 0 { 2 } else { 1 };
        ci[1] = ci[4];
        ci[5] = if ccw < 0 { 1 } else { 2 };
        ci[2] = ci[5];

        // Assume the points farthest from each other are the opposite corners,
        // and find the top-left point
        maxd = qr_point_distance2(
            &centers[centers_indexes[1]].pos,
            &centers[centers_indexes[2]].pos,
        );
        i0 = 0;
        for i in 1..3 {
            let d = qr_point_distance2(
                &centers[centers_indexes[ci[i + 1]]].pos,
                &centers[centers_indexes[ci[i + 2]]].pos,
            );
            if d > maxd {
                i0 = i;
                maxd = d;
            }
        }

        // However, try all three possible orderings, just to be sure (a severely
        // skewed projection could move opposite corners closer than adjacent)
        for i in i0..i0 + 3 {
            let mut aff = qr_aff::default();
            let mut hom = qr_hom::default();
            let mut ul = qr_finder::default();
            let mut ur = qr_finder::default();
            let mut dl = qr_finder::default();
            let mut bbox: [qr_point; 4] = Default::default();

            let mut fmt_info: i32;

            // FIXME: stop cloning these values
            ul.set_center(centers[centers_indexes[ci[i]]].clone());
            ur.set_center(centers[centers_indexes[ci[i + 1]]].clone());
            dl.set_center(centers[centers_indexes[ci[i + 2]]].clone());

            // Estimate the module size and version number from the two opposite corners.
            // The module size is not constant in the image, so we compute an affine
            // projection from the three points we have to a square domain, and
            // estimate it there.
            // Although it should be the same along both axes, we keep separate
            // estimates to account for any remaining projective distortion.
            let res: i32 = QR_INT_BITS
                - 2
                - QR_FINDER_SUBPREC
                - qr_ilog((i32::max(_width, _height) - 1) as u32);
            qr_aff_init(
                &mut aff,
                &ul.center().pos,
                &ur.center().pos,
                &dl.center().pos,
                res,
            );
            ur.o = qr_aff_unproject(&aff, ur.center().pos[0], ur.center().pos[1]);
            ur.edge_pts_aff_classify(&aff);
            if ur.estimate_module_size_and_version(1 << res, 1 << res) < 0 {
                continue;
            }
            dl.o = qr_aff_unproject(&aff, dl.center().pos[0], dl.center().pos[1]);
            dl.edge_pts_aff_classify(&aff);
            if dl.estimate_module_size_and_version(1 << res, 1 << res) < 0 {
                continue;
            }

            // If the estimated versions are significantly different, reject the
            // configuration
            if versions_differ(ur.eversion[1], dl.eversion[0], tilted_version_slack) {
                continue;
            }

            ul.o = qr_aff_unproject(&aff, ul.center().pos[0], ul.center().pos[1]);
            ul.edge_pts_aff_classify(&aff);
            if ul.estimate_module_size_and_version(1 << res, 1 << res) < 0
                || versions_differ(ul.eversion[1], ur.eversion[1], tilted_version_slack)
                || versions_differ(ul.eversion[0], dl.eversion[0], tilted_version_slack)
            {
                continue;
            }

            // If we made it this far, upgrade the affine homography to a full
            // homography
            unread = Unread::Mask;
            let Some(img) = img else {
                break;
            };
            if qr_hom_fit(
                &mut hom,
                &mut ul,
                &mut ur,
                &mut dl,
                &mut bbox,
                &aff,
                &mut self.rng,
                img,
                _width,
                _height,
            ) < 0
            {
                continue;
            }

            qrdata.bbox = bbox;

            ul.o =
                qr_hom_unproject(&hom, ul.center().pos[0], ul.center().pos[1]).unwrap_or_default();
            ur.o =
                qr_hom_unproject(&hom, ur.center().pos[0], ur.center().pos[1]).unwrap_or_default();
            dl.o =
                qr_hom_unproject(&hom, dl.center().pos[0], dl.center().pos[1]).unwrap_or_default();
            ur.edge_pts_hom_classify(&hom);
            let width = ur.o[0] - ul.o[0];
            let height = ur.o[0] - ul.o[0];
            if ur.estimate_module_size_and_version(width, height) < 0 {
                continue;
            }
            dl.edge_pts_hom_classify(&hom);
            let width = dl.o[1] - ul.o[1];
            let height = dl.o[1] - ul.o[1];
            if dl.estimate_module_size_and_version(width, height) < 0 {
                continue;
            }

            // If we have a small version (less than 7), there's no encoded version
            // information. If the estimated version on the two corners matches and is
            // sufficiently small, we assume this is the case. If they differ and no
            // version can be read, the code may have any small version between them.
            let smaller = ur.eversion[1].min(dl.eversion[0]);
            let larger = ur.eversion[1].max(dl.eversion[0]);
            let versions = if smaller == larger && larger < 7 {
                smaller..=larger
            } else {
                // If the estimated versions are significantly different, reject the
                // configuration
                if versions_differ(ur.eversion[1], dl.eversion[0], tilted_version_slack) {
                    continue;
                }

                // Otherwise we try to read the actual version data from the image.
                let ur_read = qr_finder_version_decode(&ur, &hom, img, _width, _height, 0);
                let dl_read = qr_finder_version_decode(&dl, &hom, img, _width, _height, 1);
                match choose_version([(ur_read, ur.eversion[1]), (dl_read, dl.eversion[0])]) {
                    Some(version) => version..=version,
                    None if smaller < 7 => {
                        let larger = larger.min(6);
                        // Each version is another attempt at decoding.
                        let more = u64::from((larger - smaller).unsigned_abs());
                        self.budget.spend(more * SearchBudget::ATTEMPT);
                        smaller..=larger
                    }
                    None => continue,
                }
            };

            let ul_pos = ul.center().pos;
            ul.edge_pts_hom_classify(&hom);
            let width = ur.o[0] - dl.o[0];
            let height = dl.o[1] - ul.o[1];
            if ul.estimate_module_size_and_version(width, height) < 0
                || versions_differ(ul.eversion[1], ur.eversion[1], small_version_slack)
                || versions_differ(ul.eversion[0], dl.eversion[0], small_version_slack)
            {
                continue;
            }

            let misread = |ur: &qr_finder, dl: &qr_finder, bbox, fmt_info| Misread {
                centers: [ul_pos, ur.center().pos, dl.center().pos],
                bbox,
                versions: versions.clone(),
                fmt_info,
            };
            fmt_info = qr_finder_fmt_info_decode(&ul, &ur, &dl, &hom, img, _width, _height);
            if fmt_info < 0
                || qrdata.decode_any_version(
                    &ul.center().pos,
                    &ur.center().pos,
                    &dl.center().pos,
                    versions.clone(),
                    fmt_info,
                    img,
                    _width,
                    _height,
                    self.timing_correction,
                ) < 0
            {
                if fmt_info >= 0 {
                    self.misreads.push(misread(&ur, &dl, bbox, fmt_info));
                }

                // The code may be flipped.
                // Try again, swapping the UR and DL centers.
                // We should get a valid version either way, so it's relatively cheap to
                // check this, as we've already filtered out a lot of invalid
                // configurations.
                // Swap using temporary variables to avoid borrow checker issues
                let t = hom.inv[0][0];
                hom.inv[0][0] = hom.inv[1][0];
                hom.inv[1][0] = t;
                let t = hom.inv[0][1];
                hom.inv[0][1] = hom.inv[1][1];
                hom.inv[1][1] = t;
                hom.fwd[0].swap(0, 1);
                hom.fwd[1].swap(0, 1);
                hom.fwd[2].swap(0, 1);
                ul.o.swap(0, 1);
                ul.size.swap(0, 1);
                ur.o.swap(0, 1);
                ur.size.swap(0, 1);
                dl.o.swap(0, 1);
                dl.size.swap(0, 1);

                fmt_info = qr_finder_fmt_info_decode(&ul, &dl, &ur, &hom, img, _width, _height);
                if fmt_info < 0 {
                    continue;
                }

                let t = bbox[1][0];
                bbox[1][0] = bbox[2][0];
                bbox[2][0] = t;
                let t = bbox[1][1];
                bbox[1][1] = bbox[2][1];
                bbox[2][1] = t;
                qrdata.bbox = bbox;

                if qrdata.decode_any_version(
                    &ul.center().pos,
                    &dl.center().pos,
                    &ur.center().pos,
                    versions.clone(),
                    fmt_info,
                    img,
                    _width,
                    _height,
                    self.timing_correction,
                ) < 0
                {
                    self.misreads.push(misread(&dl, &ur, bbox, fmt_info));
                    continue;
                }
            }

            return Ok(i32::from(qrdata.version));
        }

        Err(unread)
    }

    /// Add a found finder line to the reader's line list
    pub(crate) fn found_line(&mut self, dir: i32, line: &QrFinderLine) -> i32 {
        self.finder_lines[dir as usize].lines.push(*line);
        0
    }

    /// Match finder centers and decode QR codes.
    ///
    /// Only triplets containing at least one center at index `first_new` or
    /// later are tried, so a second pass over newly appended centers does not
    /// repeat triplets that already failed. Pass 0 to try every triplet.
    #[allow(clippy::too_many_arguments)]
    fn match_centers(
        &mut self,
        qrlist: &mut qr_code_data_list,
        _centers: &mut [qr_finder_center],
        first_new: usize,
        img: &[u8],
        width: i32,
        height: i32,
        triplet_fail_regions: &mut Vec<BBox>,
    ) {
        // This may be a search inside a code that another search has read.
        let outer = std::mem::take(&mut self.unread);
        self.search_triplets(
            qrlist,
            _centers,
            first_new,
            img,
            width,
            height,
            triplet_fail_regions,
        );
        let unread = std::mem::replace(&mut self.unread, outer);
        if !unread.is_empty() {
            self.unread_searches.push((_centers.to_vec(), unread));
        }
    }

    /// The search of `match_centers`, which lists the triplets left unread.
    #[allow(clippy::too_many_arguments)]
    fn search_triplets(
        &mut self,
        qrlist: &mut qr_code_data_list,
        _centers: &mut [qr_finder_center],
        first_new: usize,
        img: &[u8],
        width: i32,
        height: i32,
        triplet_fail_regions: &mut Vec<BBox>,
    ) {
        let mut mark = vec![0u8; _centers.len()];

        // The exhaustive search below is cubic, so among many centers it would
        // run out of budget before it got to most of the codes. Half of the
        // budget is kept for it, for codes that don't look likely.
        let mut tried = HashSet::new();
        if first_new == 0 && _centers.len() > MANY_CENTERS {
            let reserve = self.budget.0 / 2;
            self.budget.0 -= reserve;
            // Ranking gets at most half of the rest, to leave some for decoding.
            let mut ranking = SearchBudget(self.budget.0 / 2);
            self.budget.0 -= ranking.0;
            let likely = likely_triplets(_centers, &mut ranking);
            self.budget.0 += ranking.0;
            for triplet in likely {
                if self.budget.0 == 0 {
                    break;
                }
                if triplet.iter().all(|&i| mark[i] == 0) && tried.insert(triplet) {
                    self.try_triplet(
                        qrlist,
                        _centers,
                        &mut mark,
                        triplet,
                        img,
                        width,
                        height,
                        triplet_fail_regions,
                    );
                }
            }
            self.budget.0 += reserve;
        }

        for i in 0.._centers.len() {
            for j in i + 1.._centers.len() {
                if mark[i] != 0 {
                    break;
                }

                for k in (j + 1).max(first_new).._centers.len() {
                    if mark[i] != 0 || mark[j] != 0 {
                        break;
                    }

                    if mark[k] == 0 {
                        if !self.budget.spend(1) {
                            return;
                        }

                        if !is_near_right_isosceles(&_centers[i], &_centers[j], &_centers[k])
                            || tried.contains(&[i, j, k])
                        {
                            continue;
                        }
                        self.try_triplet(
                            qrlist,
                            _centers,
                            &mut mark,
                            [i, j, k],
                            img,
                            width,
                            height,
                            triplet_fail_regions,
                        );
                        // We're unlikely to find a valid code in all this
                        // clutter, so give up once the budget is gone.
                        if self.budget.0 == 0 {
                            return;
                        }
                    }
                }
            }
        }
    }

    /// Tries to decode the code whose finder centers are `triplet`, and marks
    /// the centers it uses or covers.
    #[allow(clippy::too_many_arguments)]
    fn try_triplet(
        &mut self,
        qrlist: &mut qr_code_data_list,
        _centers: &mut [qr_finder_center],
        mark: &mut [u8],
        triplet: [usize; 3],
        img: &[u8],
        width: i32,
        height: i32,
        triplet_fail_regions: &mut Vec<BBox>,
    ) {
        let [i, j, k] = triplet;
        let mut qrdata = qr_code_data::default();
        let attempt =
            self.try_configuration(&mut qrdata, Some(img), width, height, _centers, triplet);
        if attempt == Err(Unread::Mask) {
            self.unread.push(triplet);
        }

        if attempt.is_ok() {
            // Convert the bounding box we're returning to the user to normal
            // image coordinates
            for point in qrdata.bbox.as_mut_slice() {
                point[0] >>= QR_FINDER_SUBPREC;
                point[1] >>= QR_FINDER_SUBPREC;
            }

            // Before the search for a code inside this one,
            // which draws on the same budget.
            self.budget.0 += SearchBudget::DECODE_CREDIT;

            // Mark these centers as used
            mark[i] = 1;
            mark[j] = 1;
            mark[k] = 1;

            // Find any other finder centers located inside this code
            let mut ninside = 0;
            for l in 0.._centers.len() {
                let pos = _centers[l].pos.map(|p| p >> QR_FINDER_SUBPREC);
                if mark[l] == 0 && bbox_contains(&qrdata.bbox, &pos) {
                    mark[l] = 2;
                    ninside += 1;
                }
            }

            if ninside >= 3 {
                // We might have a "Double QR": a code inside a code.
                // Copy the relevant centers to a new array and do a search confined
                // to that subset.
                let mut inside = vec![];
                for l in 0.._centers.len() {
                    if mark[l] == 2 {
                        inside.push(_centers[l].clone());
                    }
                }
                self.match_centers(
                    qrlist,
                    &mut inside,
                    0,
                    img,
                    width,
                    height,
                    triplet_fail_regions,
                );
            }

            // Mark _all_ such centers used: codes cannot partially overlap
            for m in mark.iter_mut() {
                if *m == 2 {
                    *m = 1;
                }
            }

            // Add the data to the list
            qrlist.qrdata.push(qrdata);
        } else {
            // The triplet passed the right-isosceles geometric
            // pre-filter (so it really does look like a QR's
            // three finder patterns) but `try_configuration`
            // couldn't decode it. Record a tight bbox over just
            // these three centers so the retry path can crop
            // and upscale this specific candidate, instead of
            // falling back to a much looser cluster bbox that
            // may sweep in unrelated noise from across the
            // image.
            let pi = &_centers[i].pos;
            let pj = &_centers[j].pos;
            let pk = &_centers[k].pos;
            let min_x = pi[0].min(pj[0]).min(pk[0]) >> QR_FINDER_SUBPREC;
            let max_x = pi[0].max(pj[0]).max(pk[0]) >> QR_FINDER_SUBPREC;
            let min_y = pi[1].min(pj[1]).min(pk[1]) >> QR_FINDER_SUBPREC;
            let max_y = pi[1].max(pj[1]).max(pk[1]) >> QR_FINDER_SUBPREC;
            if min_x >= 0
                && min_y >= 0
                && max_x > min_x
                && max_y > min_y
                && triplet_fail_regions.len() < MAX_FAIL_REGIONS
            {
                let region = (
                    min_x as u32,
                    min_y as u32,
                    (max_x - min_x) as u32,
                    (max_y - min_y) as u32,
                );
                // Failing triplets that share two centers
                // produce the same box over and over.
                if !triplet_fail_regions.contains(&region) {
                    triplet_fail_regions.push(region);
                }
            }

            self.budget.spend(SearchBudget::ATTEMPT);
        }
    }

    /// Decodes QR codes using only the finder lines in the mask, before any
    /// scan lines are read. If that reads none, or sees signs of one it did not
    /// read, the image needs an ordinary scan, which can reuse the mask.
    pub(crate) fn decode_quickly(&mut self, img: &ImageData) -> Result<Vec<Symbol>, SearchedMask> {
        let (width, height) = (img.width as usize, img.height as usize);
        if width == 0 || height == 0 {
            return Err(SearchedMask::default());
        }
        let mask = binarize(&img.data, width, height, 0);
        let lines = finder_lines_in_mask(&mask, width, height);
        let mut qrlist = qr_code_data_list::default();
        // A smaller budget, since an image that needs more is scanned again.
        let search = self.search_lines(lines.clone(), &mut qrlist, &&mask, img, 4, false);
        self.misreads.clear();
        let unread_inside =
            std::mem::take(&mut self.unread_searches)
                .iter()
                .any(|(centers, unread)| {
                    unread
                        .iter()
                        .any(|triplet| !qrlist.rules_out(&triplet.map(|i| centers[i].pos)))
                });
        let symbols = qrlist.extract_text();
        let incomplete = symbols
            .iter()
            .any(|symbol| symbol.symbol_type() == SymbolType::Partial);
        if symbols.is_empty() || search.finders_left || unread_inside || incomplete {
            self.reset();
            return Err(SearchedMask { mask, lines });
        }
        Ok(symbols)
    }

    /// Decode QR codes from an image.
    ///
    /// Returns decoded symbols plus candidate regions where QR finder
    /// patterns were detected but decoding failed. Each region is a
    /// bounding box suitable for cropping and upscaling before retry.
    /// Regions from different QR codes are kept separate.
    ///
    /// `searched` is what `decode_quickly` left of the image, if it was tried.
    pub(crate) fn decode(
        &mut self,
        img: &mut ImageData,
        searched: Option<SearchedMask>,
    ) -> (Vec<Symbol>, Vec<BBox>) {
        let (width, height) = (img.width as usize, img.height as usize);
        let lines = std::mem::take(&mut self.finder_lines).map(|l| l.lines);
        let mut qrlist = qr_code_data_list::default();

        let (searched_mask, mask_lines) = searched.map(|s| (s.mask, s.lines)).unzip();
        let mask = LazyCell::new(|| {
            searched_mask.unwrap_or_else(|| binarize(&img.data, width, height, 0))
        });
        self.misreads.clear();
        if self.region_budget.is_none() {
            self.averages_left = MAX_AVERAGED_MODULES;
        }
        let mut averaged = Vec::new();
        let first = self.search_with_mask(&lines, &mut qrlist, &mask, img, mask_lines);
        // Using the mask at all binarizes the whole image.
        if !self.misreads.is_empty() {
            self.read_averages(&mut averaged, &qrlist, &mask, img);
        }
        let mut regions = first.fail_regions;

        // Uneven light across a code can need a smaller binarization window.
        if self.region_budget.is_some() && first.finders_left {
            let mut window = window_logs(width, height, 0);
            for shift in 1..=2 {
                let smaller = window_logs(width, height, shift);
                let spent = self.region_budget.is_some_and(|b| b.region.0 == 0);
                if !qrlist.qrdata.is_empty() || smaller == window || spent {
                    break;
                }
                window = smaller;
                let mask = LazyCell::new(|| binarize(&img.data, width, height, shift));
                self.search_with_mask(&lines, &mut qrlist, &mask, img, None);
                if !self.misreads.is_empty() {
                    self.read_averages(&mut averaged, &qrlist, &mask, img);
                }
            }
        }

        let symbols = qrlist.extract_text();
        if !symbols.is_empty() {
            regions.clear();
        }

        // Local masks are drawn in another buffer of the same size.
        drop(mask);

        // A page much lighter or darker than a small code sets the threshold
        // in place of the code.
        averaged.retain(|(centers, _)| !qrlist.rules_out(centers));
        let reads = self.decode_locally(&mut qrlist, &mut averaged, img, width, height);
        if reads + averaged.len() > 0 {
            qrlist
                .qrdata
                .extend(averaged.into_iter().map(|(_, code)| code));
            self.local_symbols.extend(qrlist.extract_text());
        }

        debug_assert!(regions.len() <= MAX_FAIL_REGIONS);
        (symbols, regions)
    }

    /// Matches a few centers against only the parts of the mask around the
    /// triplets that fit a code, which spares a large image most of its
    /// binarization. Returns whether the patches were enough: every triplet
    /// that fits a code was read or covered, no center is left over, and no
    /// code may reach out of its patch. If not, nothing has changed and the
    /// whole mask is needed.
    fn match_centers_in_patches(
        &mut self,
        qrlist: &mut qr_code_data_list,
        centers: &[qr_finder_center],
        gray: &[u8],
        width: usize,
        height: usize,
        triplet_fail_regions: &mut Vec<BBox>,
    ) -> bool {
        if centers.len() > MANY_CENTERS {
            return false;
        }
        let window = window_logs(width, height, 0);
        let mut centers = centers.to_vec();
        let mut patches: Vec<(Range<usize>, Range<usize>)> = Vec::new();
        for i in 0..centers.len() {
            for j in i + 1..centers.len() {
                for k in j + 1..centers.len() {
                    let fits = is_near_right_isosceles(&centers[i], &centers[j], &centers[k])
                        && self.try_configuration(
                            &mut qr_code_data::default(),
                            None,
                            width as i32,
                            height as i32,
                            &mut centers,
                            [i, j, k],
                        ) == Err(Unread::Mask);
                    if !fits {
                        continue;
                    }
                    let (xs, ys) =
                        triplet_spans([&centers[i], &centers[j], &centers[k]], width, height);
                    // Triplets that share centers share most of a patch.
                    let overlaps =
                        |r: &Range<usize>, s: &Range<usize>| r.start < s.end && s.start < r.end;
                    match patches
                        .iter_mut()
                        .find(|(pxs, pys)| overlaps(pxs, &xs) && overlaps(pys, &ys))
                    {
                        Some((pxs, pys)) => {
                            *pxs = pxs.start.min(xs.start)..pxs.end.max(xs.end);
                            *pys = pys.start.min(ys.start)..pys.end.max(ys.end);
                        }
                        None => patches.push((xs, ys)),
                    }
                }
            }
        }
        // Binarizing a patch reads half a window more on each side.
        let pixels: usize = patches
            .iter()
            .map(|(xs, ys)| (xs.len() + (1 << window.0)) * (ys.len() + (1 << window.1)))
            .sum();
        if patches.is_empty() || pixels > width * height / PATCHES_SHARE {
            return false;
        }

        let mut mask = vec![0; width * height];
        for (xs, ys) in patches {
            binarize_region(gray, width, height, xs, ys, window, &mut mask);
        }
        let before = (
            self.rng.clone(),
            self.budget,
            qrlist.qrdata.len(),
            self.unread_searches.len(),
        );
        let (w, h) = (width as i32, height as i32);
        self.match_centers(qrlist, &mut centers, 0, &mask, w, h, triplet_fail_regions);
        // The whole mask is used next if anything is left to read.
        self.misreads.clear();
        let read = &qrlist.qrdata[before.2..];
        if !read.is_empty()
            && read.iter().all(is_nearly_parallelogram)
            && self.unread_searches.len() == before.3
            && centers.iter().all(|c| qrlist.covers(&c.pos))
        {
            return true;
        }
        (self.rng, self.budget) = (before.0, before.1);
        qrlist.qrdata.truncate(before.2);
        self.unread_searches.truncate(before.3);
        triplet_fail_regions.clear();
        false
    }

    /// Retries what was located on `mask` but misread, with the average of each
    /// module's gray levels instead of a single pixel of the mask.
    fn read_averages(
        &mut self,
        averaged: &mut Vec<([qr_point; 3], qr_code_data)>,
        qrlist: &qr_code_data_list,
        mask: &[u8],
        img: &ImageData,
    ) {
        for misread in std::mem::take(&mut self.misreads) {
            let centers = misread.centers;
            if qrlist.rules_out(&centers) || averaged.iter().any(|(_, c)| c.rules_out(&centers)) {
                continue;
            }
            let mut code = qr_code_data::default();
            if code.decode_averages(
                &misread,
                mask,
                &img.data,
                img.width as i32,
                img.height as i32,
                &mut self.averages_left,
            ) {
                for point in code.bbox.as_mut_slice() {
                    *point = point.map(|p| p >> QR_FINDER_SUBPREC);
                }
                averaged.push((centers, code));
            }
        }
    }

    /// Retries the unread triplets, smallest first, each against a mask of
    /// its surroundings made with a window of 4 to 8 of its modules: wider
    /// than the core of a finder, and reaching no further from the code than
    /// its quiet zone, so that the page has no part in the threshold. Returns
    /// the number of codes added to `qrlist`.
    fn decode_locally(
        &mut self,
        qrlist: &mut qr_code_data_list,
        averaged: &mut Vec<([qr_point; 3], qr_code_data)>,
        img: &ImageData,
        width: usize,
        height: usize,
    ) -> usize {
        let gray = &img.data;
        let mut searches = std::mem::take(&mut self.unread_searches);
        let mut triplets: Vec<(usize, [usize; 3])> = Vec::new();
        for (i, (_, unread)) in searches.iter().enumerate() {
            triplets.extend(unread.iter().map(|&triplet| (i, triplet)));
        }
        triplets.sort_by_cached_key(|&(search, triplet)| {
            let [a, b, c] = triplet.map(|i| searches[search].0[i].pos);
            qr_point_distance2(&a, &b)
                .max(qr_point_distance2(&a, &c))
                .max(qr_point_distance2(&b, &c))
        });

        let ncenters = searches.iter().map(|(centers, _)| centers.len()).max();
        self.budget = match self.region_budget {
            Some(budget) => budget.local,
            None => SearchBudget(SearchBudget::for_image(ncenters.unwrap_or(0)).0 / 4),
        };
        #[cfg(test)]
        let granted = self.budget.0;

        let image_window = window_logs(width, height, 0);
        let mut pixels_left = width * height / LOCAL_MASK_SHARE;
        let mut mask = Vec::new();
        let mut reads = 0;
        for (search, triplet) in triplets {
            if self.budget.0 == 0 {
                break;
            }
            let centers = triplet.map(|i| &searches[search].0[i]);
            let at = centers.map(|center| center.pos);
            if at.iter().any(|pos| qrlist.covers(pos))
                || averaged.iter().any(|(_, code)| code.rules_out(&at))
            {
                continue;
            }
            let module = triplet_module(centers);
            let log = ((4 * module) >> QR_FINDER_SUBPREC).max(16).cast_unsigned();
            let log = log.next_power_of_two().ilog2();
            let window = (log.min(image_window.0), log.min(image_window.1));
            if window == image_window {
                continue;
            }

            let (xs, ys) = triplet_spans(centers, width, height);
            // Binarizing a region reads half a window more on each side.
            let pixels = (xs.len() + (1 << window.0)) * (ys.len() + (1 << window.1));
            if xs.is_empty() || ys.is_empty() || pixels > pixels_left {
                continue;
            }
            pixels_left -= pixels;
            self.budget.spend(SearchBudget::ATTEMPT);

            // Light everywhere but around the current triplet.
            if mask.is_empty() {
                mask = vec![0; width * height];
            }
            let (rows, columns) = (ys.clone(), xs.clone());
            binarize_region(gray, width, height, xs, ys, window, &mut mask);
            let mut qrdata = qr_code_data::default();
            let (w, h) = (width as i32, height as i32);
            let centers = &mut searches[search].0;
            let attempt = self.try_configuration(&mut qrdata, Some(&mask), w, h, centers, triplet);
            if attempt.is_err() {
                self.read_averages(averaged, qrlist, &mask, img);
            }
            self.misreads.clear();
            for y in rows {
                mask[y * width..][columns.clone()].fill(0);
            }
            if attempt.is_ok() {
                for point in qrdata.bbox.as_mut_slice() {
                    point[0] >>= QR_FINDER_SUBPREC;
                    point[1] >>= QR_FINDER_SUBPREC;
                }
                qrlist.qrdata.push(qrdata);
                reads += 1;
            }
        }

        if let Some(regions) = &mut self.region_budget {
            regions.local = self.budget;
        }
        #[cfg(test)]
        {
            self.total_spent += granted - self.budget.0;
        }
        reads
    }

    /// Decode codes from the scan lines' finder lines, and if any finders are
    /// left or `mask_lines` are given, again with those found in the mask added. Returns the outcome of
    /// the first search.
    fn search_with_mask(
        &mut self,
        lines: &[Vec<QrFinderLine>; 2],
        qrlist: &mut qr_code_data_list,
        mask: &LazyCell<Vec<u8>, impl FnOnce() -> Vec<u8>>,
        img: &ImageData,
        mask_lines: Option<[Vec<QrFinderLine>; 2]>,
    ) -> LineSearch {
        let (width, height) = (img.width as usize, img.height as usize);
        // Retries use only the first search's regions. Those found with the
        // mask add few codes for the time they take.
        // Patches spare binarizing the whole image, unless that is done already.
        let in_patches = self.region_budget.is_none() && mask_lines.is_none();
        let first = self.search_lines(lines.clone(), qrlist, mask, img, 1, in_patches);

        // Noise in a photo adds edges that hide most of a finder's lines, but
        // leaves its mask intact. Lines already found in the mask may belong to
        // a code that the scan lines do not show.
        if first.finders_left || mask_lines.is_some() {
            let mut lines = lines.clone();
            let found = mask_lines.unwrap_or_else(|| finder_lines_in_mask(mask, width, height));
            for (axis, (lines, found)) in lines.iter_mut().zip(found).enumerate() {
                lines.extend(found);
                lines.retain(|line| {
                    let mut middle = line.pos;
                    middle[axis] += line.len / 2;
                    !qrlist.covers(&middle)
                });
            }
            lines[0].sort_by_key(|l| (l.pos[1], l.pos[0]));
            // Clutter that used up one budget is unlikely to reward another.
            self.search_lines(lines, qrlist, mask, img, 4, false);
        }
        first
    }

    /// Decode codes from one set of horizontal and vertical finder lines,
    /// adding them to `qrlist`. The search may use the image's or region's
    /// budget divided by `budget_divisor`.
    fn search_lines(
        &mut self,
        lines: [Vec<QrFinderLine>; 2],
        qrlist: &mut qr_code_data_list,
        mask: &impl Deref<Target = Vec<u8>>,
        img: &ImageData,
        budget_divisor: u64,
        in_patches: bool,
    ) -> LineSearch {
        let (width, height) = (img.width as usize, img.height as usize);
        let raw_bbox = Self::raw_finder_line_bbox(&lines);
        let too_few_lines = lines.iter().any(|l| l.len() < 9);
        // Linear barcodes have such lines too, but only along one axis. A crop
        // was picked for its finder lines, so there one axis is enough.
        let may_be_finders = lines.iter().all(|l| !l.is_empty())
            || (self.region_budget.is_some() && raw_bbox.is_some());
        let failed = |fail_regions| LineSearch {
            fail_regions,
            finders_left: may_be_finders,
        };
        if too_few_lines {
            return failed(raw_bbox.into_iter().collect());
        }

        let (hclustered, vclustered) = Self::cluster_finder_lines(lines);
        let total_clusters = hclustered.cluster_count() + vclustered.cluster_count();

        let mut centers = if hclustered.cluster_count() >= 2 && vclustered.cluster_count() >= 2 {
            qr_finder_find_crossings(&hclustered, &vclustered)
        } else {
            Vec::new()
        };

        // Each center consumes at least one cluster per axis. Recovery needs
        // another cluster from the damaged finder, so fewer than five total
        // clusters rules it out when there are two centers. Five or more is
        // only a necessary condition: a center can consume multiple clusters.
        let can_recover = centers.len() == 2 && total_clusters >= 5;
        if centers.len() < 3 && !can_recover {
            return failed(Self::cluster_fail_regions(
                &hclustered,
                &vclustered,
                raw_bbox,
            ));
        }

        let available = match self.region_budget {
            Some(budget) => budget.region,
            None => SearchBudget::for_image(centers.len()),
        };
        self.budget = SearchBudget(available.0 / budget_divisor);
        let granted = self.budget.0;
        if granted == 0 {
            // Another search would have no budget either.
            return LineSearch {
                fail_regions: Self::cluster_fail_regions(&hclustered, &vclustered, raw_bbox),
                finders_left: false,
            };
        }

        let found_before = qrlist.qrdata.len();
        let mut triplet_fail_regions: Vec<BBox> = Vec::new();

        let in_patches = in_patches
            && self.match_centers_in_patches(
                qrlist,
                &centers,
                &img.data,
                width,
                height,
                &mut triplet_fail_regions,
            );
        if centers.len() >= 3 && !in_patches {
            self.match_centers(
                qrlist,
                &mut centers,
                0,
                mask,
                width as i32,
                height as i32,
                &mut triplet_fail_regions,
            );
        }

        // Recover a damaged third finder only after ordinary decoding fails.
        // Data modules can produce a few spurious centers, so allow a small
        // pool rather than requiring exactly two. With at most eight original
        // centers and four recovered ones, the second pass tries only triplets
        // containing a recovered center: at most C(12,3) - C(8,3) = 164,
        // independent of image size or the number of noisy clusters.
        //
        // This is skipped when any of these lines led to a code, or when there
        // are more than eight centers, so a damaged code sharing an image
        // with a clean one, or sitting among many others, is not recovered.
        if qrlist.qrdata.len() == found_before && centers.len() <= 8 {
            let original_count = centers.len();
            recover_partial_finders(&mut centers, &hclustered, &vclustered, mask, width, height);
            if centers.len() > original_count {
                self.match_centers(
                    qrlist,
                    &mut centers,
                    original_count,
                    mask,
                    width as i32,
                    height as i32,
                    &mut triplet_fail_regions,
                );
            }
        }

        let spent = granted.saturating_sub(self.budget.0);
        if let Some(budget) = &mut self.region_budget {
            budget.spend(spent);
        }
        #[cfg(test)]
        {
            self.total_spent += spent;
        }

        // Prefer the tight bboxes from triplets that geometrically look like a
        // QR but couldn't be decoded, since those pin the failure to the actual
        // QR location. Fall back to the looser cluster regions only when no
        // such triplet survived (e.g. when the detected centers didn't even
        // pass the right-isosceles filter).
        if triplet_fail_regions.is_empty() {
            triplet_fail_regions = Self::cluster_fail_regions(&hclustered, &vclustered, raw_bbox);
        }
        LineSearch {
            fail_regions: triplet_fail_regions,
            finders_left: qrlist.qrdata.is_empty()
                || centers.iter().any(|center| !qrlist.covers(&center.pos)),
        }
    }

    /// Cluster the horizontal and vertical finder lines.
    ///
    /// Horizontal lines must be sorted by y.
    fn cluster_finder_lines(
        [hlines, mut vlines]: [Vec<QrFinderLine>; 2],
    ) -> (ClusteredLines, ClusteredLines) {
        let hclustered = qr_finder_cluster_lines(hlines, 0);

        // Vertical lines need to be sorted by X (ties broken by Y) before clustering.
        vlines.sort_by_key(|l| l.pos);
        let vclustered = qr_finder_cluster_lines(vlines, 1);
        (hclustered, vclustered)
    }
}

/// QR code data mode
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum qr_mode {
    /// Numeric digits ('0'...'9')
    Num = 1,
    /// Alphanumeric characters ('0'...'9', 'A'...'Z', plus punctuation ' ', '$', '%', '*', '+', '-', '.', '/', ':')
    Alnum = 2,
    /// Structured-append header
    Struct = 3,
    /// Raw 8-bit bytes
    Byte = 4,
    /// FNC1 marker in first position (GS1 formatting)
    Fnc1_1st = 5,
    /// Extended Channel Interpretation code
    Eci = 7,
    /// SJIS kanji characters
    Kanji = 8,
    /// FNC1 marker in second position (industry application)
    Fnc1_2nd = 9,
}

impl TryFrom<i32> for qr_mode {
    type Error = ();

    fn try_from(value: i32) -> Result<Self, Self::Error> {
        Ok(match value {
            1 => Self::Num,
            2 => Self::Alnum,
            3 => Self::Struct,
            4 => Self::Byte,
            5 => Self::Fnc1_1st,
            7 => Self::Eci,
            8 => Self::Kanji,
            9 => Self::Fnc1_2nd,
            _ => return Err(()),
        })
    }
}

/// Data payload for a QR code data entry
#[derive(Clone)]
pub(crate) enum qr_code_data_payload {
    /// Numeric digits ('0'...'9')
    Numeric(Vec<u8>),
    /// Alphanumeric characters ('0'...'9', 'A'...'Z', plus punctuation ' ', '$', '%', '*', '+', '-', '.', '/', ':')
    Alphanumeric(Vec<u8>),
    /// Structured-append header
    #[allow(dead_code)]
    StructuredAppendedHeaderData(qr_code_data_sa),
    /// Raw 8-bit bytes
    Bytes(Vec<u8>),
    /// FNC1 marker in first position (GS1 formatting)
    Fnc1FirstPositionMarker,
    /// Extended Channel Interpretation code
    ExtendedChannelInterpretation(u32),
    /// SJIS kanji characters
    Kanji(Vec<u8>),
    /// FNC1 marker in second position (industry application)
    ApplicationIndicator(i32),
}

/// Structured-append data
#[derive(Debug, Copy, Clone, Default)]
pub(crate) struct qr_code_data_sa {
    pub(crate) sa_index: u8,
    pub(crate) sa_size: u8,
    pub(crate) sa_parity: u8,
}

/// A single QR code data entry
pub(crate) struct qr_code_data_entry {
    /// The payload
    pub(crate) payload: qr_code_data_payload,
}

/// Low-level QR code data
#[derive(Default)]
pub(crate) struct qr_code_data {
    /// The decoded data entries
    pub(crate) entries: Vec<qr_code_data_entry>,
    /// The code version (1...40)
    pub(crate) version: u8,
    /// The ECC level (0...3, corresponding to 'L', 'M', 'Q', and 'H')
    pub(crate) ecc_level: u8,
    /// The index of this code in the structured-append group
    pub(crate) sa_index: u8,
    /// The size of the structured-append group, or 0 if there was no S-A header
    pub(crate) sa_size: u8,
    /// The parity of the entire structured-append group
    pub(crate) sa_parity: u8,
    /// The parity of this code
    pub(crate) self_parity: u8,
    /// An approximate bounding box for the code
    pub(crate) bbox: [qr_point; 4],
}

impl qr_code_data {
    /// Describe how the code was encoded. `eci` is the designator in force,
    /// carried from one code of a structured-append group to the next.
    fn metadata(&self, eci: &mut Option<u32>) -> QrMetadata {
        let mut segments = Vec::new();
        for entry in &self.entries {
            let (mode, data) = match &entry.payload {
                qr_code_data_payload::Numeric(data) => (QrMode::Numeric, data),
                qr_code_data_payload::Alphanumeric(data) => (QrMode::Alphanumeric, data),
                qr_code_data_payload::Bytes(data) => (QrMode::Byte, data),
                qr_code_data_payload::Kanji(data) => (QrMode::Kanji, data),
                qr_code_data_payload::ExtendedChannelInterpretation(val) => {
                    *eci = Some(*val);
                    continue;
                }
                qr_code_data_payload::StructuredAppendedHeaderData(_)
                | qr_code_data_payload::Fnc1FirstPositionMarker
                | qr_code_data_payload::ApplicationIndicator(_) => continue,
            };
            segments.push(QrSegment {
                mode,
                eci: *eci,
                data: data.clone(),
            });
        }
        QrMetadata {
            version: self.version,
            error_correction: match self.ecc_level {
                0 => QrErrorCorrection::L,
                1 => QrErrorCorrection::M,
                2 => QrErrorCorrection::Q,
                _ => QrErrorCorrection::H,
            },
            segments,
        }
    }

    /// Parse QR code data from corrected codewords
    ///
    /// Decodes the various data modes (numeric, alphanumeric, byte, Kanji, etc.)
    /// and populates the qr_code_data structure.
    pub(crate) fn parse(&mut self, _version: i32, data: &[u8]) -> i32 {
        // The number of bits used to encode the character count for each version range and data mode
        const LEN_BITS: [[i32; 4]; 3] = [
            [10, 9, 8, 8],    // Versions 1-9
            [12, 11, 16, 10], // Versions 10-26
            [14, 13, 16, 12], // Versions 27-40
        ];

        let mut self_parity: u32 = 0;

        // Entries are stored directly in the struct during parsing
        self.entries = vec![];
        self.sa_size = 0;

        // The versions are divided into 3 ranges that each use a different number of bits for length fields
        let len_bits_idx = (if _version > 9 { 1 } else { 0 }) + (if _version > 26 { 1 } else { 0 });

        let mut qpb = qr_pack_buf {
            buf: data,
            endbyte: 0,
            endbit: 0,
        };

        // While we have enough bits to read a mode...
        while qr_pack_buf_avail(&qpb) >= 4 {
            let Some(mode) = qr_pack_buf_read(&mut qpb, 4) else {
                return -1;
            };

            // Mode 0 is a terminator
            if mode == 0 {
                break;
            }

            let Ok(mode) = qr_mode::try_from(mode) else {
                // Unknown mode - we can't skip it, so fail
                return -1;
            };

            let payload = match mode {
                qr_mode::Num => {
                    let Some(len) = qr_pack_buf_read(&mut qpb, LEN_BITS[len_bits_idx][0]) else {
                        return -1;
                    };

                    let count = len / 3;
                    let rem = len % 3;
                    if qr_pack_buf_avail(&qpb) < 10 * count + 7 * ((rem >> 1) & 1) + 4 * (rem & 1) {
                        return -1;
                    }

                    let mut data = vec![0; len as usize];
                    let mut buf = data.as_mut_slice();

                    // Read groups of 3 digits encoded in 10 bits
                    for _ in 0..count {
                        let Some(bits) = qr_pack_buf_read(&mut qpb, 10) else {
                            return -1;
                        };
                        let bits = bits as u32;
                        if bits >= 1000 {
                            return -1;
                        }
                        let c = b'0' + (bits / 100) as u8;
                        self_parity ^= c as u32;
                        buf[0] = c;
                        buf = &mut buf[1..];

                        let bits = bits % 100;
                        let c = b'0' + (bits / 10) as u8;
                        self_parity ^= c as u32;
                        buf[0] = c;
                        buf = &mut buf[1..];

                        let c = b'0' + (bits % 10) as u8;
                        self_parity ^= c as u32;
                        buf[0] = c;
                        buf = &mut buf[1..];
                    }

                    // Read the last two digits encoded in 7 bits
                    if rem > 1 {
                        let Some(bits) = qr_pack_buf_read(&mut qpb, 7) else {
                            return -1;
                        };
                        let bits = bits as u32;
                        if bits >= 100 {
                            return -1;
                        }
                        let c = b'0' + (bits / 10) as u8;
                        self_parity ^= c as u32;
                        buf[0] = c;
                        buf = &mut buf[1..];

                        let c = b'0' + (bits % 10) as u8;
                        self_parity ^= c as u32;
                        buf[0] = c;
                    }
                    // Or the last one digit encoded in 4 bits
                    else if rem != 0 {
                        let Some(bits) = qr_pack_buf_read(&mut qpb, 4) else {
                            return -1;
                        };
                        let bits = bits as u32;
                        if bits >= 10 {
                            return -1;
                        }
                        let c = b'0' + bits as u8;
                        self_parity ^= c as u32;
                        buf[0] = c;
                    }

                    qr_code_data_payload::Numeric(data)
                }
                qr_mode::Alnum => {
                    let Some(len) = qr_pack_buf_read(&mut qpb, LEN_BITS[len_bits_idx][1]) else {
                        return -1;
                    };

                    let count = len >> 1;
                    let rem = len & 1;
                    if qr_pack_buf_avail(&qpb) < 11 * count + 6 * rem {
                        return -1;
                    }

                    let mut data = vec![0; len as usize];
                    let mut buf = data.as_mut_slice();

                    // Read groups of two characters encoded in 11 bits
                    for _ in 0..count {
                        let Some(bits) = qr_pack_buf_read(&mut qpb, 11) else {
                            return -1;
                        };
                        let bits = bits as u32;
                        if bits >= 2025 {
                            return -1;
                        }
                        let c = QR_ALNUM_TABLE[(bits / 45) as usize];
                        self_parity ^= c as u32;
                        buf[0] = c;
                        buf = &mut buf[1..];

                        let c = QR_ALNUM_TABLE[(bits % 45) as usize];
                        self_parity ^= c as u32;
                        buf[0] = c;
                        buf = &mut buf[1..];
                    }

                    // Read the last character encoded in 6 bits
                    if rem != 0 {
                        let Some(bits) = qr_pack_buf_read(&mut qpb, 6) else {
                            return -1;
                        };
                        let bits = bits as u32;
                        if bits >= 45 {
                            return -1;
                        }
                        let c = QR_ALNUM_TABLE[bits as usize];
                        self_parity ^= c as u32;
                        buf[0] = c;
                    }

                    qr_code_data_payload::Alphanumeric(data)
                }
                qr_mode::Struct => {
                    // Structured-append header
                    let Some(bits) = qr_pack_buf_read(&mut qpb, 16) else {
                        return -1;
                    };

                    let mut sa = qr_code_data_sa::default();

                    // If this is the first S-A header, save it
                    if self.sa_size == 0 {
                        let sa_index = ((bits >> 12) & 0xF) as u8;
                        let sa_size = (((bits >> 8) & 0xF) + 1) as u8;
                        if sa_index >= sa_size {
                            return -1;
                        }
                        self.sa_index = sa_index;
                        sa.sa_index = sa_index;
                        self.sa_size = sa_size;
                        sa.sa_size = sa_size;
                        self.sa_parity = (bits & 0xFF) as u8;
                        sa.sa_parity = self.sa_parity;
                    }

                    qr_code_data_payload::StructuredAppendedHeaderData(sa)
                }
                qr_mode::Byte => {
                    let Some(len) = qr_pack_buf_read(&mut qpb, LEN_BITS[len_bits_idx][2]) else {
                        return -1;
                    };
                    if len < 0 {
                        return -1;
                    }

                    if qr_pack_buf_avail(&qpb) < len << 3 {
                        return -1;
                    }

                    let mut data = vec![0; len as usize];

                    for b in data.iter_mut() {
                        let Some(c) = qr_pack_buf_read(&mut qpb, 8) else {
                            return -1;
                        };
                        let c = c as u8;
                        self_parity ^= c as u32;
                        *b = c;
                    }

                    qr_code_data_payload::Bytes(data)
                }
                qr_mode::Fnc1_1st => {
                    // FNC1 first position marker
                    // No data to read
                    qr_code_data_payload::Fnc1FirstPositionMarker
                }
                qr_mode::Eci => {
                    // Extended Channel Interpretation. The designator is
                    // variable-width like UTF-8: `0bbbbbbb`, `10bbbbbb bbbbbbbb`
                    // or `110bbbbb` followed by two more bytes.
                    //
                    // ISO/IEC 18004 Table 4: one codeword `0bbbbbbb` for
                    // 0..=127, two `10bbbbbb bbbbbbbb` for 0..=16383, three
                    // `110bbbbb bbbbbbbb bbbbbbbb` for 0..=999999, where
                    // b...b is the binary value — "the bit sequence after the
                    // first 0 bit is the binary representation of the ECI
                    // Assignment number" (7.4.2.2).
                    //
                    // zbar masks the lead byte with `bits & 0x3F << 8` (and
                    // `& 0x1F << 16`), where `<<` binds tighter than `&`, so it
                    // ands an 8-bit value against a mask that has no bits below
                    // 0x100: the lead byte's payload is dropped and every
                    // two-byte designator collapses onto its trailing byte.
                    // The shift belongs to the payload, as below.
                    let Some(bits) = qr_pack_buf_read(&mut qpb, 8) else {
                        return -1;
                    };

                    let val = if (bits & 0x80) == 0 {
                        // One byte
                        bits as u32
                    } else if (bits & 0x40) == 0 {
                        // Two bytes
                        let mut val = ((bits & 0x3F) as u32) << 8;
                        let Some(bits) = qr_pack_buf_read(&mut qpb, 8) else {
                            return -1;
                        };
                        val |= bits as u32;
                        val
                    } else if (bits & 0x20) == 0 {
                        // Three bytes
                        let mut val = ((bits & 0x1F) as u32) << 16;
                        let Some(bits) = qr_pack_buf_read(&mut qpb, 16) else {
                            return -1;
                        };
                        val |= bits as u32;
                        if val >= 1000000 {
                            return -1;
                        }
                        val
                    } else {
                        // Invalid lead byte
                        return -1;
                    };

                    qr_code_data_payload::ExtendedChannelInterpretation(val)
                }
                qr_mode::Kanji => {
                    let Some(len) = qr_pack_buf_read(&mut qpb, LEN_BITS[len_bits_idx][3]) else {
                        return -1;
                    };
                    if len < 0 {
                        return -1;
                    }

                    if qr_pack_buf_avail(&qpb) < 13 * len {
                        return -1;
                    }

                    let mut data = vec![0; (2 * len) as usize];

                    // Decode 2-byte SJIS characters encoded in 13 bits
                    for i in 0..(len as usize) {
                        let Some(bits) = qr_pack_buf_read(&mut qpb, 13) else {
                            return -1;
                        };
                        let mut bits = bits as u32;
                        bits = (((bits / 0xC0) << 8) | (bits % 0xC0)) + 0x8140;
                        if bits >= 0xA000 {
                            bits += 0x4000;
                        }
                        self_parity ^= bits;
                        data[i * 2] = (bits >> 8) as u8;
                        data[i * 2 + 1] = (bits & 0xFF) as u8;
                    }

                    qr_code_data_payload::Kanji(data)
                }
                qr_mode::Fnc1_2nd => {
                    // FNC1 second position marker
                    let Some(bits) = qr_pack_buf_read(&mut qpb, 8) else {
                        return -1;
                    };
                    if !((0..100).contains(&bits)
                        || (165..191).contains(&bits)
                        || (197..223).contains(&bits))
                    {
                        return -1;
                    }
                    qr_code_data_payload::ApplicationIndicator(bits)
                }
            };

            self.entries.push(qr_code_data_entry { payload });
        }

        // Store the parity of the data from this code
        self.self_parity = (((self_parity >> 8) ^ self_parity) & 0xFF) as u8;

        0
    }

    /// Sample, error-correct and parse the code whose finder centers are
    /// given. `refine` enables the timing-pattern grid correction when plain
    /// sampling fails error correction.
    #[allow(clippy::too_many_arguments)]
    fn decode(
        &mut self,
        _ul_pos: &qr_point,
        _ur_pos: &qr_point,
        _dl_pos: &qr_point,
        version: i32,
        _fmt_info: i32,
        _img: &[u8],
        _width: i32,
        _height: i32,
        refine: bool,
    ) -> i32 {
        let mut grid: qr_sampling_grid = qr_sampling_grid {
            cells: Vec::new(),
            fpmask: Vec::new(),
            cell_limits: [0; 6],
        };

        // Read the bits out of the image
        qr_sampling_grid_init(
            &mut grid,
            version,
            _ul_pos,
            _ur_pos,
            _dl_pos,
            &mut self.bbox,
            _img,
            _width,
            _height,
        );

        let dim = 17 + (version << 2) as usize;
        let ecc_level = (_fmt_info >> 3) ^ 1;

        let data_bits = qr_sampling_grid_sample(&grid, dim, _fmt_info, _img, _width, _height);
        let mut corrected = qr_correct_blocks(version, ecc_level, &data_bits, &grid.fpmask, dim);

        // When the finder-anchored grid reads too many modules wrong, the
        // timing patterns may still place them: re-sample with the module
        // offsets they report and correct again.
        let timing = if refine && corrected.is_err() {
            qr_timing_offsets(&grid, version, _img, _width, _height)
        } else {
            None
        };
        if let Some((du, dv)) = timing {
            let data_bits = qr_sampling_grid_sample_offset(
                &grid, dim, _fmt_info, _img, _width, _height, &du, &dv,
            );
            corrected = qr_correct_blocks(version, ecc_level, &data_bits, &grid.fpmask, dim);
        }

        let Ok((block_data, _)) = corrected else {
            return -1;
        };

        // Parse the corrected bitstream
        let parsed = self.parse(version, &block_data);
        if parsed < 0 {
            self.clear();
        }
        self.version = version as u8;
        self.ecc_level = ecc_level as u8;
        parsed
    }

    /// Decodes a code that may have any of `versions`. Returns -1 if none fits.
    #[allow(clippy::too_many_arguments)]
    fn decode_any_version(
        &mut self,
        ul_pos: &qr_point,
        ur_pos: &qr_point,
        dl_pos: &qr_point,
        mut versions: RangeInclusive<i32>,
        fmt_info: i32,
        img: &[u8],
        width: i32,
        height: i32,
        refine: bool,
    ) -> i32 {
        let bbox = self.bbox;
        let read = versions.any(|version| {
            self.bbox = bbox;
            self.decode(
                ul_pos, ur_pos, dl_pos, version, fmt_info, img, width, height, refine,
            ) >= 0
        });
        if read { 0 } else { -1 }
    }

    /// Decodes `misread` from the average gray level of each module, as far as
    /// `modules_left` allows.
    fn decode_averages(
        &mut self,
        misread: &Misread,
        mask: &[u8],
        gray: &[u8],
        width: i32,
        height: i32,
        modules_left: &mut u64,
    ) -> bool {
        let [ul, ur, dl] = &misread.centers;
        let fmt_info = misread.fmt_info;
        let ecc_level = (fmt_info >> 3) ^ 1;
        misread.versions.clone().any(|version| {
            let dim = 17 + (version << 2) as usize;
            let mut charge_pass = || {
                let left = modules_left.checked_sub((dim * dim) as u64)?;
                *modules_left = left;
                Some(())
            };
            if charge_pass().is_none() {
                return false;
            }
            let mut grid = qr_sampling_grid {
                cells: Vec::new(),
                fpmask: Vec::new(),
                cell_limits: [0; 6],
            };
            self.bbox = misread.bbox;
            qr_sampling_grid_init(
                &mut grid,
                version,
                ul,
                ur,
                dl,
                &mut self.bbox,
                mask,
                width,
                height,
            );
            let read = |du: &[i32], dv: &[i32]| {
                let bits =
                    qr_sampling_grid_average(&grid, dim, fmt_info, gray, width, height, du, dv);
                qr_correct_blocks(version, ecc_level, &bits, &grid.fpmask, dim).ok()
            };
            if !qr_timing_is_plausible(&grid, dim as i32, mask, width, height) {
                return false;
            }
            let centered = vec![0; dim];
            let corrected = read(&centered, &centered).or_else(|| {
                let (du, dv) = qr_timing_offsets(&grid, version, mask, width, height)?;
                charge_pass()?;
                read(&du, &dv)
            });
            let Some((data, _)) = corrected else {
                return false;
            };
            if self.parse(version, &data) < 0 {
                self.clear();
                return false;
            }
            self.version = version as u8;
            self.ecc_level = ecc_level as u8;
            true
        })
    }

    /// Whether no other code can have its finders at `centers`, given that this
    /// one was read: codes do not overlap, except for one well inside another.
    fn rules_out(&self, centers: &[qr_point; 3]) -> bool {
        let pixels = centers.map(|c| c.map(|p| p >> QR_FINDER_SUBPREC));
        let inside = pixels.iter().filter(|p| bbox_contains(&self.bbox, p));
        match inside.count() {
            0 => false,
            // Half as long is a quarter as long squared.
            3 => {
                let [_, ur, dl, _] = &self.bbox;
                let [a, b, c] = &pixels;
                let sides = [(a, b), (b, c), (c, a)].map(|(p, q)| qr_point_distance2(p, q));
                let longest = sides.into_iter().max().unwrap_or(0);
                u64::from(longest) * 4 >= u64::from(qr_point_distance2(ur, dl))
            }
            _ => true,
        }
    }

    /// Clear a QR code data structure.
    pub(crate) fn clear(&mut self) {
        for entry in self.entries.iter_mut() {
            match &mut entry.payload {
                qr_code_data_payload::Numeric(items)
                | qr_code_data_payload::Alphanumeric(items)
                | qr_code_data_payload::Bytes(items)
                | qr_code_data_payload::Kanji(items) => items.clear(),
                qr_code_data_payload::StructuredAppendedHeaderData(_)
                | qr_code_data_payload::Fnc1FirstPositionMarker
                | qr_code_data_payload::ExtendedChannelInterpretation(_)
                | qr_code_data_payload::ApplicationIndicator(_) => {}
            }
        }
    }
}

/// List of QR code data
#[derive(Default)]
pub(crate) struct qr_code_data_list {
    pub(crate) qrdata: Vec<qr_code_data>,
}

impl qr_code_data_list {
    /// Whether any code covers `pos`, a finder position.
    fn covers(&self, pos: &qr_point) -> bool {
        let pixel = pos.map(|p| p >> QR_FINDER_SUBPREC);
        self.qrdata.iter().any(|q| bbox_contains(&q.bbox, &pixel))
    }

    /// Whether a code that was read rules out another one at `centers`.
    fn rules_out(&self, centers: &[qr_point; 3]) -> bool {
        self.qrdata.iter().any(|code| code.rules_out(centers))
    }

    pub(crate) fn extract_text(&self) -> Vec<Symbol> {
        let mut symbols = vec![];

        let qrdata = &self.qrdata;
        let mut mark = vec![0u8; qrdata.len()];

        for i in 0..qrdata.len() {
            if mark[i] == 0 {
                let mut sa: [i32; 16] = [-1; 16];
                let sa_size;

                if qrdata[i].sa_size > 0 {
                    sa_size = qrdata[i].sa_size as usize;
                    let sa_parity = qrdata[i].sa_parity;
                    for j in i..qrdata.len() {
                        if mark[j] == 0
                            && qrdata[j].sa_size as usize == sa_size
                            && (qrdata[j].sa_index as usize) < sa_size
                            && qrdata[j].sa_parity == sa_parity
                            && sa[qrdata[j].sa_index as usize] < 0
                        {
                            sa[qrdata[j].sa_index as usize] = j as i32;
                            mark[j] = 1;
                        }
                    }
                    if sa[..sa_size].iter().all(|&idx| idx < 0) {
                        continue;
                    }
                } else {
                    sa[0] = i as i32;
                    sa_size = 1;
                }

                let mut sa_ctext = 0;
                let mut fnc1 = 0;
                let mut fnc1_2ai = 0;
                let mut has_kanji = false;

                for j in 0..sa_size {
                    if sa[j] >= 0 {
                        let qrdataj = &qrdata[sa[j] as usize];
                        for entry in &qrdataj.entries {
                            match entry.payload {
                                qr_code_data_payload::Fnc1FirstPositionMarker => {
                                    if fnc1 == 0 {
                                        fnc1 = Modifier::Gs1.bit();
                                    }
                                }
                                qr_code_data_payload::ApplicationIndicator(ai) => {
                                    if fnc1 == 0 {
                                        fnc1 = Modifier::Aim.bit();
                                        fnc1_2ai = ai;
                                        sa_ctext += 2;
                                    }
                                }
                                qr_code_data_payload::Kanji(ref data) => {
                                    has_kanji = true;
                                    sa_ctext += data.len() << 2;
                                }
                                qr_code_data_payload::Bytes(ref data) => {
                                    sa_ctext += data.len() << 2;
                                }
                                qr_code_data_payload::Numeric(ref data)
                                | qr_code_data_payload::Alphanumeric(ref data) => {
                                    sa_ctext += data.len();
                                }
                                qr_code_data_payload::StructuredAppendedHeaderData(_)
                                | qr_code_data_payload::ExtendedChannelInterpretation(_) => {
                                    // does not count toward `sa_ctext`
                                }
                            }
                        }
                    }
                }

                let mut sa_text: Vec<u8> = Vec::with_capacity(sa_ctext + 1);
                let mut sa_raw: Vec<u8> = Vec::with_capacity(sa_ctext + 1);
                if fnc1 == Modifier::Aim.bit() {
                    if fnc1_2ai < 100 {
                        sa_text.push(b'0' + (fnc1_2ai / 10) as u8);
                        sa_text.push(b'0' + (fnc1_2ai % 10) as u8);
                        sa_raw.push(b'0' + (fnc1_2ai / 10) as u8);
                        sa_raw.push(b'0' + (fnc1_2ai % 10) as u8);
                    } else {
                        sa_text.push((fnc1_2ai - 100) as u8);
                        sa_raw.push((fnc1_2ai - 100) as u8);
                    }
                }

                let mut eci: Option<&'static Encoding> = None;
                let mut eci_designator = None;
                // Note: encoding_rs treats ISO-8859-1 as WINDOWS-1252 per WHATWG spec,
                // but for QR codes we want the actual ISO-8859-1 behavior (bytes 0x80-0x9F as-is)
                // So we use WINDOWS_1252 which is close enough for most cases
                // Order: Try UTF-8 first (strict), then SHIFT_JIS, then others, WINDOWS_1252 last (accepts anything)
                let mut enc_list: VecDeque<&'static Encoding> =
                    VecDeque::from(vec![UTF_8, SHIFT_JIS, BIG5, WINDOWS_1252]);
                let mut text_err = false;
                let mut bytebuf: Vec<u8> = Vec::with_capacity(sa_ctext + 1);
                let mut component_syms = Vec::new();
                let mut incomplete = false;

                let mut j = 0;
                while j < sa_size {
                    let mut sym = Symbol::new(SymbolType::QrCode);

                    if sa[j] < 0 {
                        incomplete = true;
                        component_syms.push(Symbol::new(SymbolType::Partial));
                        let mut k = j + 1;
                        while k < sa_size && sa[k] < 0 {
                            component_syms.push(Symbol::new(SymbolType::Partial));
                            k += 1;
                        }
                        j = k;
                        if j >= sa_size {
                            break;
                        }
                        // A part is missing between two we do have: mark the
                        // break so a caller can see where text is absent
                        // rather than reading across the seam.
                        if !text_err {
                            sa_text.push(0);
                        }
                        sa_raw.push(0);
                    }

                    let qrdataj = &qrdata[sa[j] as usize];
                    sym.add_point(qrdataj.bbox[0][0], qrdataj.bbox[0][1]);
                    sym.add_point(qrdataj.bbox[2][0], qrdataj.bbox[2][1]);
                    sym.add_point(qrdataj.bbox[3][0], qrdataj.bbox[3][1]);
                    sym.add_point(qrdataj.bbox[1][0], qrdataj.bbox[1][1]);
                    sym.qr_metadata = Some(qrdataj.metadata(&mut eci_designator));

                    let entries = &qrdataj.entries;
                    for entry in entries.iter() {
                        // A run of byte/kanji segments is converted as one unit,
                        // so flush it as soon as some other mode turns up.
                        if !bytebuf.is_empty()
                            && !matches!(
                                entry.payload,
                                qr_code_data_payload::Bytes(_) | qr_code_data_payload::Kanji(_)
                            )
                        {
                            sa_raw.extend_from_slice(&bytebuf);
                            if !text_err
                                && !flush_byte_run(
                                    &bytebuf,
                                    eci,
                                    has_kanji,
                                    &mut enc_list,
                                    &mut sa_text,
                                )
                            {
                                text_err = true;
                            }
                            bytebuf.clear();
                        }

                        match &entry.payload {
                            qr_code_data_payload::Numeric(data) => {
                                if !text_err {
                                    sa_text.extend_from_slice(data);
                                }
                                sa_raw.extend_from_slice(data);
                            }
                            qr_code_data_payload::Alphanumeric(data) => {
                                // `sa_raw` keeps the characters as the symbol
                                // carries them, escapes and all; only the text
                                // output gets the GS1 substitution.
                                if !text_err {
                                    push_alnum_segment(&mut sa_text, data, fnc1 != 0);
                                }
                                sa_raw.extend_from_slice(data);
                            }
                            qr_code_data_payload::Bytes(data)
                            | qr_code_data_payload::Kanji(data) => {
                                bytebuf.extend_from_slice(data);
                            }
                            qr_code_data_payload::ExtendedChannelInterpretation(val) => {
                                eci = eci_encoding(*val).or(eci);
                            }
                            _ => {}
                        }
                    }

                    // Flush at the end of each code, not of the whole group: a
                    // multi-byte character may be split across the segments of
                    // one code, but not across two separate codes.
                    if !bytebuf.is_empty() {
                        sa_raw.extend_from_slice(&bytebuf);
                        if !text_err
                            && !flush_byte_run(
                                &bytebuf,
                                eci,
                                has_kanji,
                                &mut enc_list,
                                &mut sa_text,
                            )
                        {
                            text_err = true;
                        }
                        bytebuf.clear();
                    }

                    // Add the symbol to our collection
                    component_syms.push(sym);
                    j += 1;
                }

                sa_raw.shrink_to_fit();
                let data = if text_err {
                    sa_raw.clone()
                } else {
                    sa_text.shrink_to_fit();
                    sa_text
                };

                if sa_size == 1 {
                    // Single QR code - add it directly
                    if let Some(mut sym) = component_syms.into_iter().next() {
                        sym.data = data;
                        sym.raw_data = Some(sa_raw);
                        sym.text_invalid = text_err;
                        sym.modifiers = fnc1;
                        symbols.push(sym);
                    }
                } else {
                    // A structured-append group: one symbol standing for
                    // the whole message, with the codes that make it up as
                    // its components. If any of them is missing the text is
                    // a fragment, and reporting a fragment as a complete QR
                    // code gives a caller no way to tell — so the group is
                    // reported as `Partial`, with the missing places held
                    // by `Partial` components.
                    let sa_type = if incomplete {
                        SymbolType::Partial
                    } else {
                        SymbolType::QrCode
                    };
                    let mut sa_sym = Symbol::new(sa_type);
                    sa_sym.components = component_syms;
                    sa_sym.data = data;
                    sa_sym.raw_data = Some(sa_raw);
                    sa_sym.text_invalid = text_err;
                    sa_sym.modifiers = fnc1;
                    symbols.push(sa_sym);
                }
            }
        }

        symbols
    }
}

fn text_is_latin1(text: &[u8]) -> bool {
    text.iter().all(|&c| !(0x80..0xA0).contains(&c))
}

/// Picks between Shift-JIS and Big5, which share most of their byte pairs, or
/// returns `None` if the text isn't valid Big5.
fn guess_shift_jis_or_big5(text: &[u8]) -> Option<&'static Encoding> {
    let is_valid = |enc: &'static Encoding| {
        enc.decode_without_bom_handling_and_without_replacement(text)
            .is_some()
    };
    if !is_valid(BIG5) {
        None
    } else if is_valid(SHIFT_JIS) && shift_jis_cost(text) < big5_cost(text) {
        Some(SHIFT_JIS)
    } else {
        Some(BIG5)
    }
}

/// Roughly how many bits `text` takes to spell in Shift-JIS, going by how
/// often each kind of character is used. The likelier reading costs less.
fn shift_jis_cost(text: &[u8]) -> u32 {
    let is_halfwidth = |c| (0xA1..=0xDF).contains(&c);
    let mut has_halfwidth = false;
    let cost = spelling_cost(text, |prev, c, rest| {
        if is_halfwidth(c) {
            has_halfwidth = true;
            return match c {
                _ if !halfwidth_kana_fits(prev, c) => 12,
                // ｡ ｢ ｣ ､ ･
                0xA1..=0xA5 => 5,
                // ｰ ﾝ ﾞ ﾟ
                0xB0 | 0xDD..=0xDF => 3,
                _ => 6,
            };
        }
        match u16::from_be_bytes([c, rest.next().copied().unwrap_or(0)]) {
            // Hiragana and full-width katakana
            0x829F..=0x8396 => 7,
            // Punctuation, full-width ASCII and the common kanji
            0x8140..=0x8197 | 0x824F..=0x829A | 0x889F..=0x9872 => 11,
            _ => 20,
        }
    });
    // Few codes use half-width katakana at all.
    cost + if has_halfwidth { 6 } else { 0 }
}

/// Like [`shift_jis_cost`], for Big5.
fn big5_cost(text: &[u8]) -> u32 {
    spelling_cost(text, |_, c, rest| {
        match u16::from_be_bytes([c, rest.next().copied().unwrap_or(0)]) {
            // Punctuation, then the common characters by stroke count
            0xA140..=0xA1FE | 0xA440..=0xADFE => 11,
            0xAE40..=0xBCFE => 13,
            0xBD40..=0xC67E => 14,
            // The rare characters
            0xC940..=0xF9D5 => 20,
            // Symbols and extensions such as HKSCS
            _ => 24,
        }
    })
}

/// Adds up the cost of each character. `cost` gets the lead byte before a
/// non-ASCII character, its own lead byte, and the bytes after it.
fn spelling_cost(
    text: &[u8],
    mut cost: impl FnMut(u8, u8, &mut std::slice::Iter<u8>) -> u32,
) -> u32 {
    let mut total = 0;
    let mut prev = 0u8;
    let mut rest = text.iter();
    while let Some(&c) = rest.next() {
        total += if c.is_ascii() {
            6
        } else {
            cost(prev, c, &mut rest)
        };
        if prev != 0 && prev.is_ascii() != c.is_ascii() {
            total += 3;
        }
        prev = c;
    }
    total
}

/// Whether half-width katakana or punctuation `c` can follow the byte `prev`.
fn halfwidth_kana_fits(prev: u8, c: u8) -> bool {
    match c {
        // ｡ ｣ ､
        0xA1 | 0xA4 => !matches!(prev, 0 | 0xA1 | 0xA2 | 0xA4 | 0xA5),
        0xA3 => !matches!(prev, 0 | 0xA2 | 0xA4 | 0xA5),
        // ･
        0xA5 => !matches!(prev, 0xA1 | 0xA2 | 0xA4),
        // ｦ ｯ ﾝ
        0xA6 | 0xAF | 0xDD => !matches!(prev, 0 | 0xA1 | 0xA2 | 0xA4 | 0xA5),
        // ｧ to ｫ, mostly after ｲ ｳ ｴ ｼ ﾁ ﾂ ﾃ ﾄ ﾌ or ﾞ
        0xA7..=0xAB => matches!(prev, 0xB2..=0xB4 | 0xBC | 0xC1..=0xC4 | 0xCC | 0xDE),
        // ｬ ｭ ｮ after ｷ ｼ ﾁ ﾃ ﾆ ﾋ ﾌ ﾐ ﾘ or a mark
        0xAC..=0xAE => matches!(
            prev,
            0xB7 | 0xBC | 0xC1 | 0xC3 | 0xC6 | 0xCB | 0xCC | 0xD0 | 0xD8 | 0xDE | 0xDF
        ),
        // ｰ
        0xB0 => prev >= 0xA7 && !matches!(prev, 0xAF | 0xDD),
        // ﾞ after ｳ, ｶ to ﾄ or ﾊ to ﾎ
        0xDE => matches!(prev, 0xB3 | 0xB6..=0xC4 | 0xCA..=0xCE),
        // ﾟ after ﾊ to ﾎ
        0xDF => matches!(prev, 0xCA..=0xCE),
        _ => true,
    }
}

fn enc_list_mtf(enc_list: &mut VecDeque<&'static Encoding>, enc: &'static Encoding) {
    if let Some(pos) = enc_list.iter().position(|&e| e == enc) {
        let e = enc_list.remove(pos).unwrap();
        enc_list.push_front(e);
    }
}

/// The UTF-8 byte order mark.
const UTF8_BOM: &[u8] = &[0xEF, 0xBB, 0xBF];

/// The character set an ECI designator names, or `None` when this decoder has
/// no encoder for it — in which case the byte run is auto-detected instead,
/// which is also what happens for a designator no QR decoder is expected to
/// understand.
///
/// ECI 3..=18 select ISO 8859-1 through -16 (there is no -12, hence the gap at
/// 14), 20 is Shift-JIS and 26 is UTF-8. ISO/IEC 18004 does not carry the
/// assignments itself — 7.4.2.1 defers to the AIM ECI specification — so these
/// come from agreement between independent implementations and are checked by
/// round trip: `zint` encodes text in each character set and this decodes it
/// back unchanged (`test_qr_eci_selects_the_named_charset`).
///
/// Note that this library resolves the character set and returns text, which
/// is not what 18004 clause 14.3 asks a conforming decoder to do — that says
/// the ECI shall be transmitted as an escape `\\nnnnnn`, a backslash followed
/// by the six-digit assignment number, leaving the interpretation to the
/// application (and a literal backslash in the data doubled). Every decoder
/// in common use resolves instead, including zbar and ZXing, and callers of a
/// Rust library expect a decoded string rather than an escaped byte stream. `encoding_rs` implements the WHATWG
/// Encoding Standard, which unifies a few of these with their Windows
/// counterparts: the two differ only over 0x80..0xA0, where ISO 8859 puts
/// seldom-used C1 controls and the Windows code pages put printable
/// punctuation. Real-world payloads in that range are overwhelmingly the
/// latter, so the substitution is the more useful reading, not just the
/// available one.
///
/// ECI 0, 1 and 2 select code page 437, which `encoding_rs` does not implement.
fn eci_encoding(eci: u32) -> Option<&'static Encoding> {
    Some(match eci {
        1 | 3 => WINDOWS_1252, // ISO 8859-1
        4 => ISO_8859_2,       // Latin-2
        5 => ISO_8859_3,       // Latin-3
        6 => ISO_8859_4,       // Latin-4
        7 => ISO_8859_5,       // Cyrillic
        8 => ISO_8859_6,       // Arabic
        9 => ISO_8859_7,       // Greek
        10 => ISO_8859_8,      // Hebrew
        11 => WINDOWS_1254,    // ISO 8859-9, Turkish
        12 => ISO_8859_10,     // Latin-6
        13 => WINDOWS_874,     // ISO 8859-11, Thai
        15 => ISO_8859_13,     // Latin-7
        16 => ISO_8859_14,     // Latin-8
        17 => ISO_8859_15,     // Latin-9
        18 => ISO_8859_16,     // Latin-10
        20 => SHIFT_JIS,
        26 => UTF_8,
        _ => return None,
    })
}

/// Convert an accumulated run of byte-mode (and kanji-mode) bytes to text and
/// append it to `sa_text`.
///
/// The run is accumulated across adjacent byte/kanji segments so that a
/// multi-byte character split across two segments still converts, and is
/// flushed as soon as a segment of some other mode — or the end of the code —
/// is reached.
///
/// Returns `false` if the run could not be converted, which drops the symbol.
fn flush_byte_run(
    bytebuf: &[u8],
    eci: Option<&'static Encoding>,
    has_kanji: bool,
    enc_list: &mut VecDeque<&'static Encoding>,
    sa_text: &mut Vec<u8>,
) -> bool {
    // An ECI designator names the character set outright. The spec says data
    // is then treated as coming from that set even in kanji mode.
    if let Some(enc) = eci {
        let (text, had_errors) = enc.decode_without_bom_handling(bytebuf);
        if had_errors {
            return false;
        }
        sa_text.extend_from_slice(text.as_bytes());
        return true;
    }

    // Otherwise guess: promote one candidate to the front of the list on a
    // cheap classification, then try the list in order.
    if has_kanji {
        // Data encoded in kanji mode means the byte segments are probably
        // Shift-JIS too.
        enc_list_mtf(enc_list, SHIFT_JIS);
    } else if let Some(rest) = bytebuf.strip_prefix(UTF8_BOM)
        && let (text, false) = UTF_8.decode_without_bom_handling(rest)
    {
        // UTF-8 is rarely announced with an ECI, so a BOM is the most reliable
        // in-band signal for it. If the rest is not valid UTF-8 (e.g. arbitrary
        // binary data that happens to start with EF BB BF), fall through rather
        // than discarding the symbol.
        sa_text.extend_from_slice(text.as_bytes());
        enc_list_mtf(enc_list, UTF_8);
        return true;
    } else if std::str::from_utf8(bytebuf).is_ok() {
        // Text in another encoding is rarely valid UTF-8 by accident, while
        // UTF-8 is often valid Big5 as well. This also covers ASCII.
        enc_list_mtf(enc_list, UTF_8);
    } else if let Some(enc) = guess_shift_jis_or_big5(bytebuf) {
        // Only a guess, so it leaves the order for later runs alone.
        let (text, _) = enc.decode_without_bom_handling(bytebuf);
        sa_text.extend_from_slice(text.as_bytes());
        return true;
    }

    // ISO 8859-1 is the character set the standard names as the default, but
    // its 0x80..0xA0 range holds seldom-used C1 controls that in practice are
    // far more often the lead bytes of some other encoding. Demote it to last
    // place when the run uses that range — demote, not skip, because it is the
    // catch-all that makes this loop total: every byte decodes as *something*
    // under it, so a run that no other candidate accepts still produces text
    // instead of discarding the whole symbol.
    if !text_is_latin1(bytebuf)
        && let Some(pos) = enc_list.iter().position(|&e| e == WINDOWS_1252)
    {
        let e = enc_list.remove(pos).unwrap();
        enc_list.push_back(e);
    }

    for &enc in &*enc_list {
        let (text, had_errors) = enc.decode_without_bom_handling(bytebuf);
        if !had_errors {
            sa_text.extend_from_slice(text.as_bytes());
            enc_list_mtf(enc_list, enc);
            return true;
        }
    }
    false
}

/// Append an alphanumeric segment, applying the GS1 escapes when the code
/// carries an FNC1 marker.
///
/// Alphanumeric mode has no code point for the GS (0x1D) field separator that
/// GS1 uses to end a variable-length element, so GS1 transmits it as `%`, and
/// escapes a literal `%` by doubling it. ISO/IEC 18004 7.4.8.2 puts the
/// obligation on the reader: "Decoders encountering % in these symbols shall
/// transmit it as ASCII/JIS8 value 1D_HEX, and if %% is encountered it shall
/// be transmitted as a single % character." Without this pass a GS1 QR code
/// reports `…LOT1%17251231` where the separator belongs, and doubles every
/// literal percent sign.
///
/// The substitution belongs to alphanumeric mode alone — the same clause has
/// byte mode carry a literal GS — and applies under either FNC1 position.
fn push_alnum_segment(sa_text: &mut Vec<u8>, data: &[u8], fnc1: bool) {
    if !fnc1 {
        sa_text.extend_from_slice(data);
        return;
    }
    let mut rest = data;
    while let Some(i) = rest.iter().position(|&c| c == b'%') {
        sa_text.extend_from_slice(&rest[..i]);
        if rest.get(i + 1) == Some(&b'%') {
            sa_text.push(b'%');
            rest = &rest[i + 2..];
        } else {
            sa_text.push(0x1D);
            rest = &rest[i + 1..];
        }
    }
    sa_text.extend_from_slice(rest);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mask_lines_cross_the_middle_of_a_finder() {
        const MODULE: usize = 3;
        let (width, height) = (31, 33);
        // The second finder touches the right and bottom edges.
        for (x0, y0) in [(5, 8), (10, 12)] {
            let mut mask = vec![0u8; width * height];
            for y in 0..7 * MODULE {
                for x in 0..7 * MODULE {
                    let ring = [x, y].map(|c| (c / MODULE).abs_diff(3)).into_iter().max();
                    if ring != Some(2) {
                        mask[(y0 + y) * width + x0 + x] = 0xFF;
                    }
                }
            }

            let found = finder_lines_in_mask(&mask, width, height);
            for (axis, lines) in found.iter().enumerate() {
                let start = [x0, y0];
                let core = start[1 - axis] + 2 * MODULE..start[1 - axis] + 5 * MODULE;
                let across: Vec<_> = lines.iter().map(|l| l.pos[1 - axis]).collect();
                let middles: Vec<_> = core.map(|c| c as i32 * 4 + 2).collect();
                assert_eq!(across, middles);
                for line in lines {
                    assert_eq!(line.pos[axis], (start[axis] + 2 * MODULE) as i32 * 4);
                    assert_eq!((line.len, line.boffs, line.eoffs), (36, 18, 18));
                }
            }
        }
    }

    #[test]
    fn mask_edges_far_along_a_scan_line_do_not_overflow() {
        let mut edges = MaskEdges::NONE;
        let start = 100_000_000;
        let lines = [0, 1, 2, 5, 6, 7]
            .into_iter()
            .enumerate()
            .filter_map(|(i, at)| edges.cross(start + at, 0, 0, i % 2 == 1));
        assert_eq!(lines.count(), 1);
    }

    #[test]
    fn conflicting_versions_resolve_to_the_one_nearer_its_estimate() {
        let cases = [
            ([(25, 25), (25, 26)], Some(25)),
            ([(25, 26), (28, 25)], Some(25)),
            ([(28, 25), (25, 26)], Some(25)),
            ([(24, 25), (26, 25)], Some(24)),
            ([(-1, 25), (28, 25)], Some(28)),
            ([(28, 25), (-1, 25)], Some(28)),
            ([(7, 25), (28, 25)], Some(28)),
            ([(7, 3), (7, 4)], Some(7)),
            ([(7, 25), (-1, 25)], None),
            ([(-1, 4), (-1, 4)], None),
        ];
        for (fields, expected) in cases {
            assert_eq!(choose_version(fields), expected, "{fields:?}");
        }
    }

    #[test]
    fn center_retry_requires_a_new_center() {
        // Use a real encoded payload and ideal finder geometry, so this tests
        // which candidates can actually decode, rather than loop indices.
        const MODULE: i32 = 4;
        let payload = b"retry boundary";
        let code = qrcode::QrCode::new(payload).unwrap();
        let gray = code
            .render::<image::Luma<u8>>()
            .module_dimensions(MODULE as u32, MODULE as u32)
            .build();
        let width = gray.width() as i32;
        let height = gray.height() as i32;
        let bin = binarize(gray.as_raw(), width as usize, height as usize, 0);
        // Four quiet-zone modules plus 3.5 modules to a finder center.
        let near = 15 * MODULE / 2;
        let far = near + (code.width() as i32 - 7) * MODULE;
        let centers: Vec<_> = [[near, near], [far, near], [near, far]]
            .into_iter()
            .map(|pixel_pos| {
                let pos = pixel_pos.map(|p| p << QR_FINDER_SUBPREC);
                let mut edge_pts = Vec::new();
                for axis in 0..2 {
                    for side in [-3, 3] {
                        for offset in [-1, 0, 1] {
                            let mut point = pos;
                            point[axis] += side * MODULE * (1 << QR_FINDER_SUBPREC);
                            point[1 - axis] += offset * MODULE * (1 << QR_FINDER_SUBPREC);
                            edge_pts.push(qr_finder_edge_pt {
                                pos: point,
                                ..Default::default()
                            });
                        }
                    }
                }
                qr_finder_center {
                    pos,
                    edge_pts,
                    core: (3 * MODULE) << QR_FINDER_SUBPREC,
                }
            })
            .collect();

        for (first_new, add_distractor, expected) in [
            (0, false, true),  // Ordinary pass.
            (2, false, true),  // Third finder is exactly the first new center.
            (3, false, false), // No new centers.
            (3, true, false),  // New noise must not cause the old code to be retried.
        ] {
            let mut candidates = centers.clone();
            if add_distractor {
                candidates.push(qr_finder_center::default());
            }
            let mut qrlist = qr_code_data_list::default();
            QrReader::default().match_centers(
                &mut qrlist,
                &mut candidates,
                first_new,
                &bin,
                width,
                height,
                &mut Vec::new(),
            );
            let decoded: Vec<_> = qrlist
                .extract_text()
                .iter()
                .map(|s| s.data().to_vec())
                .collect();
            let expected = if expected {
                vec![payload.to_vec()]
            } else {
                Vec::new()
            };
            assert_eq!(
                decoded, expected,
                "first_new={first_new}, distractor={add_distractor}"
            );
        }
    }

    /// A code-space to image-space cell for a version with `dim` modules
    /// whose corner module centers land on `corners`, in finder subpixels.
    fn cell_for(dim: i32, corners: [[i32; 2]; 4]) -> qr_hom_cell {
        let mut cell = qr_hom_cell::default();
        let [p0, p1, p2, p3] = corners;
        qr_hom_cell_init(
            &mut cell,
            0,
            0,
            dim - 1,
            0,
            0,
            dim - 1,
            dim - 1,
            dim - 1,
            p0[0],
            p0[1],
            p1[0],
            p1[1],
            p2[0],
            p2[1],
            p3[0],
            p3[1],
        );
        cell
    }

    #[test]
    fn wide_projector_matches_the_narrow_one_inside_its_budget() {
        let dim = 37;
        let cells = [
            cell_for(dim, [[100, 120], [2000, 180], [60, 1900], [1700, 1750]]),
            cell_for(dim, [[400, 400], [1840, 400], [400, 1840], [1840, 1840]]),
        ];
        for cell in &cells {
            for res in 0..=1 {
                for u in 0..dim {
                    for v in 0..dim {
                        assert_eq!(
                            qr_hom_cell_project_wide(cell, u << res, v << res, res),
                            qr_hom_cell_project(cell, u << res, v << res, res),
                            "res {res} at ({u}, {v})"
                        );
                    }
                }
            }
        }
    }

    /// A version 6 grid on a 4000px image with one corner pulled 40% inward,
    /// projected at timing resolution with every module pushed to the offset
    /// bound, matches a floating-point evaluation of the same cell. Debug
    /// builds would also panic here on any `i32` overflow in the production
    /// path.
    #[test]
    fn wide_projector_agrees_with_floating_point_at_timing_resolution() {
        let dim = 41;
        let s = 4000 << QR_FINDER_SUBPREC;
        let cell = cell_for(
            dim,
            [
                [200, 300],
                [s - 200, 500],
                [400, s - 400],
                [s * 3 / 5, s * 3 / 5],
            ],
        );
        let res = QR_TIMING_SUBPREC;
        let bound = (QR_TIMING_MAX_OFFSET * (1 << res) as f32) as i32;
        let reference = |u: i32, v: i32| -> [f64; 2] {
            let u = (u - (cell.u0 << res)) as f64;
            let v = (v - (cell.v0 << res)) as f64;
            let row = |i: usize| {
                cell.fwd[i][0] as f64 * u
                    + cell.fwd[i][1] as f64 * v
                    + (cell.fwd[i][2] as f64) * (1 << res) as f64
            };
            let w = row(2);
            [row(0) / w + cell.x0 as f64, row(1) / w + cell.y0 as f64]
        };
        let mut checked = 0;
        for u in 0..dim {
            for v in 0..dim {
                // Data modules at the bound, and the timing scan lines.
                let offsets: &[(i32, i32)] = if u == 6 || v == 6 {
                    &[(0, 0)]
                } else {
                    &[(-bound, -bound), (0, 0), (bound, bound), (-bound, bound)]
                };
                for &(du, dv) in offsets {
                    let (pu, pv) = ((u << res) + du, (v << res) + dv);
                    let got = qr_hom_cell_project_wide(&cell, pu, pv, res);
                    let want = reference(pu, pv);
                    for axis in 0..2 {
                        assert!(
                            (got[axis] as f64 - want[axis]).abs() <= 1.0,
                            "({u}, {v}) offset ({du}, {dv}) axis {axis}: {} vs {}",
                            got[axis],
                            want[axis]
                        );
                    }
                    checked += 1;
                }
            }
        }
        assert!(checked > 4 * 1000);
    }

    /// Render `payload` with a four-module quiet zone and return the
    /// grayscale image, its size, and the module count.
    fn rendered(
        payload: &[u8],
        version: i32,
        ec: qrcode::EcLevel,
        module: i32,
    ) -> (Vec<u8>, i32, i32, i32) {
        let code =
            qrcode::QrCode::with_version(payload, qrcode::Version::Normal(version as i16), ec)
                .expect("encode");
        let gray = code
            .render::<image::Luma<u8>>()
            .module_dimensions(module as u32, module as u32)
            .build();
        let (w, h) = (gray.width() as i32, gray.height() as i32);
        (gray.into_raw(), w, h, code.width() as i32)
    }

    fn binarized(gray: &[u8], w: i32, h: i32) -> Vec<u8> {
        binarize(gray, w as usize, h as usize, 0)
    }

    fn image_data(gray: &[u8], width: usize, height: usize) -> ImageData {
        ImageData {
            width: width as u32,
            height: height as u32,
            data: gray.to_vec(),
        }
    }

    /// Flips a sixth of the pixels of a render, except around its finders.
    fn speckle(gray: &mut [u8], width: i32, dim: i32, module: i32) {
        let mut state = 1u32;
        for (i, pixel) in (0..).zip(gray) {
            let [u, v] = [i % width, i / width].map(|p| p / module - 4);
            let near_finder = (u < 9 || u >= dim - 8) && v < 9 || u < 9 && v >= dim - 8;
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            if !near_finder && u < dim && v < dim && state >> 16 < 0x2AAA {
                *pixel ^= 0xFF;
            }
        }
    }

    fn speckled(payload: &[u8]) -> ImageData {
        let (mut gray, w, h, dim) = rendered(payload, 1, qrcode::EcLevel::Q, 6);
        speckle(&mut gray, w, dim, 6);
        image_data(&gray, w as usize, h as usize)
    }

    /// Finds the lines through the finders of `img` and decodes it.
    fn decode_image(reader: &mut QrReader, img: &mut ImageData) -> (Vec<Symbol>, Vec<BBox>) {
        let (w, h) = (img.width as usize, img.height as usize);
        let mask = binarize(&img.data, w, h, 0);
        for (lines, found) in reader
            .finder_lines
            .iter_mut()
            .zip(finder_lines_in_mask(&mask, w, h))
        {
            lines.lines = found;
        }
        reader.decode(img, None)
    }

    #[test]
    fn a_speckled_code_is_read_from_averages_and_kept_apart() {
        let mut reader = QrReader::default();
        let (symbols, regions) = decode_image(&mut reader, &mut speckled(b"speckled"));
        assert!(symbols.is_empty());
        assert!(!regions.is_empty());
        let data: Vec<_> = reader.local_symbols.iter().map(|s| s.data()).collect();
        assert_eq!(data, [b"speckled"]);
    }

    #[test]
    fn a_speckled_code_is_read_around_or_inside_another() {
        for speckle_outer in [true, false] {
            let (mut page, w, h, dim) = rendered(b"outer", 6, qrcode::EcLevel::H, 16);
            let (mut inner, iw, ih, inner_dim) = rendered(b"inner", 1, qrcode::EcLevel::Q, 6);
            if speckle_outer {
                speckle(&mut page, w, dim, 16);
            } else {
                speckle(&mut inner, iw, inner_dim, 6);
            }
            for (y, row) in ((h - ih) / 2..).zip(inner.chunks(iw as usize)) {
                let start = (y * w + (w - iw) / 2) as usize;
                page[start..][..row.len()].copy_from_slice(row);
            }

            let mut reader = QrReader::default();
            let mut img = image_data(&page, w as usize, h as usize);
            let (symbols, _) = decode_image(&mut reader, &mut img);
            let data = |symbols: &[Symbol]| -> Vec<_> {
                symbols.iter().map(|s| s.data().to_vec()).collect()
            };
            let (clean, noisy) = if speckle_outer {
                (b"inner", b"outer")
            } else {
                (b"outer", b"inner")
            };
            assert_eq!(data(&symbols), [clean]);
            assert!(data(&reader.local_symbols).contains(&noisy.to_vec()));
        }
    }

    #[test]
    fn a_read_code_rules_out_all_but_much_smaller_codes_inside() {
        let code = qr_code_data {
            bbox: [[0, 0], [100, 0], [0, 100], [100, 100]],
            ..Default::default()
        };
        let at = |x: i32, y: i32, side: i32| {
            [[x, y], [x + side, y], [x, y + side]].map(|c| c.map(|p| p << QR_FINDER_SUBPREC))
        };
        assert!(code.rules_out(&at(10, 10, 80)));
        assert!(code.rules_out(&at(60, 60, 80)));
        assert!(!code.rules_out(&at(40, 40, 30)));
        assert!(!code.rules_out(&at(-50, -50, 200)));
        assert!(!code.rules_out(&at(200, 0, 80)));
    }

    #[test]
    fn every_averaging_pass_uses_the_limit() {
        let (gray, w, h, dim) = rendered(b"passes", 2, qrcode::EcLevel::M, 4);
        let mask = binarized(&gray, w, h);
        // Located on the mask, but with no gray levels to read.
        let blank = vec![0; gray.len()];
        let centers = [(3, 3), (dim - 4, 3), (3, dim - 4)].map(|(u, v)| module_center(u, v, 4));
        let corners = [(0, 0), (dim - 1, 0), (0, dim - 1), (dim - 1, dim - 1)];
        let misread = Misread {
            centers,
            bbox: corners.map(|(u, v)| module_center(u, v, 4)),
            versions: 2..=2,
            fmt_info: 0,
        };
        let pass = (dim * dim) as u64;
        for (left, expected) in [(pass * 3, pass), (pass * 2 - 1, pass - 1), (5, 5)] {
            let mut modules_left = left;
            let mut code = qr_code_data::default();
            assert!(!code.decode_averages(&misread, &mask, &blank, w, h, &mut modules_left));
            assert_eq!(modules_left, expected);
        }
    }

    #[test]
    fn timing_pattern_tells_a_code_from_none() {
        let (gray, w, h, dim) = rendered(b"timing", 3, qrcode::EcLevel::M, 4);
        let mut bin = binarized(&gray, w, h);
        let grid = grid_for(&bin, w, h, 3, 4);
        assert!(qr_timing_is_plausible(&grid, dim, &bin, w, h));
        for color in [0, 0xFF] {
            bin.fill(color);
            assert!(!qr_timing_is_plausible(&grid, dim, &bin, w, h));
        }
    }

    #[test]
    fn averaging_stops_at_its_limit() {
        let modules = 21 * 21;
        for (left, expected) in [(modules - 1, 0), (modules, 1)] {
            let mut img = speckled(b"speckled");
            let mut reader = QrReader::default();
            reader.begin_regions();
            assert!(reader.next_region());
            reader.averages_left = left;
            let _ = decode_image(&mut reader, &mut img);
            assert_eq!(reader.local_symbols.len(), expected, "{left} left");
        }
    }

    /// The center of module `(u, v)` of a render with a four-module quiet
    /// zone, in finder subpixels.
    fn module_center(u: i32, v: i32, module: i32) -> qr_point {
        [
            ((4 + u) * module * 2 + module) << QR_FINDER_SUBPREC >> 1,
            ((4 + v) * module * 2 + module) << QR_FINDER_SUBPREC >> 1,
        ]
    }

    /// A sampling grid for a clean render, built the way `decode` builds it.
    fn grid_for(bin: &[u8], w: i32, h: i32, version: i32, module: i32) -> qr_sampling_grid {
        let dim = 17 + (version << 2);
        let mut grid = qr_sampling_grid {
            cells: Vec::new(),
            fpmask: Vec::new(),
            cell_limits: [0; 6],
        };
        let mut bbox = [
            module_center(0, 0, module),
            module_center(dim - 1, 0, module),
            module_center(0, dim - 1, module),
            module_center(dim - 1, dim - 1, module),
        ];
        qr_sampling_grid_init(
            &mut grid,
            version,
            &module_center(3, 3, module),
            &module_center(dim - 4, 3, module),
            &module_center(3, dim - 4, module),
            &mut bbox,
            bin,
            w,
            h,
        );
        grid
    }

    /// Format info of a code with the given level and mask, as the decoder
    /// sees it: ECC bits then mask, with the ECC bits in finder order.
    fn fmt_info(ec: qrcode::EcLevel, mask: i32) -> i32 {
        let ecc = match ec {
            qrcode::EcLevel::L => 0,
            qrcode::EcLevel::M => 1,
            qrcode::EcLevel::Q => 2,
            qrcode::EcLevel::H => 3,
        };
        ((ecc ^ 1) << 3) | mask
    }

    /// The mask a clean render used, found by trying each one.
    fn find_mask(
        grid: &qr_sampling_grid,
        version: i32,
        ec: qrcode::EcLevel,
        bin: &[u8],
        w: i32,
        h: i32,
    ) -> i32 {
        let dim = 17 + (version << 2);
        (0..8)
            .find(|&mask| {
                let fi = fmt_info(ec, mask);
                let bits = qr_sampling_grid_sample(grid, dim as usize, fi, bin, w, h);
                qr_correct_blocks(version, (fi >> 3) ^ 1, &bits, &grid.fpmask, dim as usize)
                    .map(|(_, errors)| errors == 0)
                    .unwrap_or(false)
            })
            .expect("one mask decodes a clean render without errors")
    }

    #[test]
    fn offset_sampler_with_zero_offsets_matches_the_plain_sampler() {
        let (version, ec, module) = (3, qrcode::EcLevel::M, 4);
        let (gray, w, h, dim) = rendered(b"zero offsets change nothing", version, ec, module);
        let bin = binarized(&gray, w, h);
        let grid = grid_for(&bin, w, h, version, module);
        let fi = fmt_info(ec, find_mask(&grid, version, ec, &bin, w, h));
        let zeros = vec![0i32; dim as usize];
        assert_eq!(
            qr_sampling_grid_sample_offset(&grid, dim as usize, fi, &bin, w, h, &zeros, &zeros),
            qr_sampling_grid_sample(&grid, dim as usize, fi, &bin, w, h)
        );
    }

    #[test]
    fn timing_offsets_from_boundaries_enforce_count_and_bound() {
        let dim = 37;
        let nominal: Vec<f32> = (0..dim - 13).map(|k| 6.5 + k as f32).collect();
        let zero = qr_timing_offsets_from_boundaries(dim, &nominal).expect("clean boundaries");
        assert_eq!(zero, vec![0; dim as usize]);

        assert!(
            qr_timing_offsets_from_boundaries(dim, &nominal[1..]).is_none(),
            "one short"
        );
        let mut extra = nominal.clone();
        extra.push(30.0);
        assert!(
            qr_timing_offsets_from_boundaries(dim, &extra).is_none(),
            "one long"
        );

        // Module 12 sits between boundaries 11.5 and 12.5, indices 5 and 6.
        let mut shifted = nominal.clone();
        shifted[5] += 0.5;
        shifted[6] += 0.5;
        let got = qr_timing_offsets_from_boundaries(dim, &shifted).expect("within the bound");
        assert_eq!(got[12], 4, "half a module in eighths");
        assert_eq!(got[11], 2, "the neighbor shares one moved boundary");

        shifted[5] += 0.4;
        shifted[6] += 0.4;
        assert!(
            qr_timing_offsets_from_boundaries(dim, &shifted).is_none(),
            "past the bound"
        );

        // The outermost finder edge is extrapolated toward the corner, so a
        // large shift there is bounded too.
        let mut edge = nominal.clone();
        edge[0] -= 0.9;
        assert!(qr_timing_offsets_from_boundaries(dim, &edge).is_none());
    }

    #[test]
    fn timing_offsets_read_a_clean_render_and_reject_a_damaged_module() {
        let (version, ec, module) = (3, qrcode::EcLevel::M, 4);
        let (gray, w, h, _) = rendered(b"timing pattern gate", version, ec, module);
        let mut bin = binarized(&gray, w, h);
        let grid = grid_for(&bin, w, h, version, module);
        let (du, dv) = qr_timing_offsets(&grid, version, &bin, w, h).expect("clean timing");
        assert!(du.iter().chain(&dv).all(|o| o.abs() <= 1), "{du:?} {dv:?}");

        // Flip the dark timing module at (10, 6).
        let x0 = (4 + 10) * module;
        let y0 = (4 + 6) * module;
        for y in y0..y0 + module {
            for x in x0..x0 + module {
                let p = &mut bin[(y * w + x) as usize];
                *p = if *p != 0 { 0 } else { 0xFF };
            }
        }
        assert!(qr_timing_offsets(&grid, version, &bin, w, h).is_none());
    }

    #[test]
    fn timing_offsets_are_not_measured_above_version_six() {
        let (version, ec, module) = (7, qrcode::EcLevel::M, 4);
        let (gray, w, h, _) = rendered(
            b"version seven has alignment patterns on row six",
            version,
            ec,
            module,
        );
        let bin = binarized(&gray, w, h);
        let grid = grid_for(&bin, w, h, version, module);
        assert!(qr_timing_offsets(&grid, version, &bin, w, h).is_none());
    }

    /// Warp a clean grayscale render with a smooth per-column and per-row
    /// displacement, then binarize it. The displacement is one sine period
    /// across the code, so it vanishes at the finder columns and peaks at
    /// `amp` pixels a quarter of the way in, like a screenshot resampled
    /// through a non-uniform scale. Returns the binarized image and a map
    /// from clean pixel positions to warped ones.
    fn warped(
        gray: &[u8],
        w: i32,
        h: i32,
        module: i32,
        dim: i32,
        amp: f64,
    ) -> (Vec<u8>, impl Fn([i32; 2]) -> [i32; 2]) {
        let origin = (4 * module) as f64;
        let span = (dim * module) as f64;
        let fx = move |x: f64| amp * ((x - origin) / span * std::f64::consts::TAU).sin();
        let fy = move |y: f64| amp * 0.5 * ((y - origin) / span * std::f64::consts::TAU).cos();
        let sample = |x: f64, y: f64| -> f64 {
            let x = x.clamp(0.0, (w - 1) as f64);
            let y = y.clamp(0.0, (h - 1) as f64);
            let (x0, y0) = (x.floor() as i32, y.floor() as i32);
            let (x1, y1) = ((x0 + 1).min(w - 1), (y0 + 1).min(h - 1));
            let (fx, fy) = (x - x0 as f64, y - y0 as f64);
            let g = |x: i32, y: i32| gray[(y * w + x) as usize] as f64;
            g(x0, y0) * (1.0 - fx) * (1.0 - fy)
                + g(x1, y0) * fx * (1.0 - fy)
                + g(x0, y1) * (1.0 - fx) * fy
                + g(x1, y1) * fx * fy
        };
        let mut out = vec![0u8; (w * h) as usize];
        for y in 0..h {
            for x in 0..w {
                out[(y * w + x) as usize] =
                    sample(x as f64 - fx(x as f64), y as f64 - fy(y as f64)).round() as u8;
            }
        }
        let bin = binarize(&out, w as usize, h as usize, 0);
        // Solve x - fx(x) = source by fixed-point iteration.
        let forward = move |p: [i32; 2]| {
            let mut x = p[0] as f64;
            let mut y = p[1] as f64;
            for _ in 0..8 {
                x = p[0] as f64 + fx(x);
                y = p[1] as f64 + fy(y);
            }
            [x.round() as i32, y.round() as i32]
        };
        (bin, forward)
    }

    /// A finder center with edge points three modules out on each side,
    /// every position passed through `map`.
    fn finder_center(
        pixel: [i32; 2],
        module: i32,
        map: &impl Fn([i32; 2]) -> [i32; 2],
    ) -> qr_finder_center {
        let sub = |p: [i32; 2]| p.map(|c| c << QR_FINDER_SUBPREC);
        let mut edge_pts = Vec::new();
        for axis in 0..2 {
            for side in [-3, 3] {
                for offset in [-1, 0, 1] {
                    let mut point = pixel;
                    point[axis] += side * module;
                    point[1 - axis] += offset * module;
                    edge_pts.push(qr_finder_edge_pt {
                        pos: sub(map(point)),
                        ..Default::default()
                    });
                }
            }
        }
        qr_finder_center {
            pos: sub(map(pixel)),
            edge_pts,
            core: (3 * module) << QR_FINDER_SUBPREC,
        }
    }

    /// The same warped image, decoded with and without the timing-pattern
    /// correction, from fresh reader state each time.
    #[test]
    fn timing_correction_decodes_a_warped_render_the_plain_grid_cannot() {
        let (version, ec, module) = (5, qrcode::EcLevel::M, 3);
        let payload = b"https://zedbar.invalid/warped-grid?resampled=true&px=3";
        let (gray, w, h, dim) = rendered(payload, version, ec, module);
        // Half a module at the peaks. At 1.0 px the plain grid still
        // decodes; at 2.0 px the finder-edge fit upstream of sampling fails,
        // so neither path reaches Reed-Solomon.
        let (bin, map) = warped(&gray, w, h, module, dim, 1.5);
        let center =
            |u: i32, v: i32| [(4 + u) * module + module / 2, (4 + v) * module + module / 2];
        let centers = vec![
            finder_center(center(3, 3), module, &map),
            finder_center(center(dim - 4, 3), module, &map),
            finder_center(center(3, dim - 4), module, &map),
        ];

        let decode = |timing_correction: bool| -> Vec<Vec<u8>> {
            let mut reader = QrReader {
                timing_correction,
                ..Default::default()
            };
            let mut qrlist = qr_code_data_list::default();
            reader.match_centers(
                &mut qrlist,
                &mut centers.clone(),
                0,
                &bin,
                w,
                h,
                &mut Vec::new(),
            );
            qrlist
                .extract_text()
                .iter()
                .map(|s| s.data().to_vec())
                .collect()
        };
        assert_eq!(
            decode(false),
            Vec::<Vec<u8>>::new(),
            "the plain grid must fail on this warp"
        );
        assert_eq!(decode(true), vec![payload.to_vec()]);
    }

    /// Pixel coordinates → subpixel SubpixelBBox.
    fn px_bbox(x: i32, y: i32, w: i32, h: i32) -> SubpixelBBox {
        let s = QR_FINDER_SUBPREC;
        SubpixelBBox {
            min_x: x << s,
            min_y: y << s,
            max_x: (x + w) << s,
            max_y: (y + h) << s,
        }
    }

    /// Regression for the failure mode where a real, tight QR finder-cluster
    /// region absorbs distant unrelated noise clusters during merging, growing
    /// the candidate region past the retry path's per-image area filter.
    ///
    /// The geometry is taken from a real noisy redacted-document scan whose
    /// pre-merge clusters were: six legitimate ~7×7 finder clusters around a
    /// small QR in the upper-right of a 793×1121 page, plus two ~3×2 noise
    /// clusters far below at y≈747 and y≈993.
    ///
    /// Once the legitimate clusters merge into one ~78×78 region, the merged
    /// region's *own* size must NOT feed back into the proximity threshold —
    /// otherwise distant tiny clusters get pulled in too. `is_close_to` uses
    /// the smaller of the two boxes' max-side to bound the window, so the
    /// noise clusters' tiny sizes keep them separate.
    ///
    /// Prompted by this comment: https://github.com/eventualbuddha/zedbar/issues/32#issuecomment-4400283578
    #[test]
    fn merge_does_not_cascade_into_distant_noise() {
        // QR's six pre-merge finder clusters (legitimate; should merge together).
        let mut boxes = vec![
            px_bbox(721, 232, 7, 7),
            px_bbox(651, 233, 7, 6),
            px_bbox(650, 302, 7, 7),
            px_bbox(651, 233, 6, 7),
            px_bbox(651, 302, 6, 7),
            px_bbox(721, 232, 6, 7),
        ];
        // Two distant tiny noise clusters in the bottom of the page.
        boxes.push(px_bbox(194, 747, 3, 2));
        boxes.push(px_bbox(198, 993, 4, 2));

        let merged = SubpixelBBox::merge_nearby_bboxes(boxes);

        // Expect: 1 box for the QR, 2 separate noise boxes — three total.
        assert_eq!(
            merged.len(),
            3,
            "expected QR cluster + 2 noise clusters to stay separate, got bboxes: {:?}",
            merged
                .iter()
                .map(|b| (
                    b.min_x >> QR_FINDER_SUBPREC,
                    b.min_y >> QR_FINDER_SUBPREC,
                    b.width() >> QR_FINDER_SUBPREC,
                    b.height() >> QR_FINDER_SUBPREC,
                ))
                .collect::<Vec<_>>()
        );

        // The QR cluster should be the largest of the three and roughly
        // 78×78 pixels — i.e. it absorbed its own six finder clusters but
        // nothing else.
        let qr_bbox = merged
            .iter()
            .max_by_key(|b| (b.width() as i64) * (b.height() as i64))
            .expect("merged is non-empty");
        let w_px = qr_bbox.width() >> QR_FINDER_SUBPREC;
        let h_px = qr_bbox.height() >> QR_FINDER_SUBPREC;
        assert!(
            (70..=90).contains(&w_px) && (70..=90).contains(&h_px),
            "expected QR merged region near 78×78 px, got {w_px}×{h_px}",
        );
    }

    /// Sanity: the legitimate three-finder merge of a clean QR still happens.
    /// Three ~7×7 finder clusters at the corners of a v1-sized QR (21 modules
    /// × ~3 px per module ≈ 63 px square) must collapse to a single bbox.
    #[test]
    fn merge_combines_three_finder_clusters() {
        let boxes = vec![
            px_bbox(0, 0, 7, 7),  // upper-left finder
            px_bbox(56, 0, 7, 7), // upper-right finder
            px_bbox(0, 56, 7, 7), // lower-left finder
        ];
        let merged = SubpixelBBox::merge_nearby_bboxes(boxes);
        assert_eq!(
            merged.len(),
            1,
            "three-finder merge should produce one bbox"
        );
    }

    /// Finder-line positions are sub-pixel and unclamped, so two candidate
    /// centres can be far enough apart that the squared distance leaves 32
    /// bits. Every caller only ranks or thresholds the result, so it saturates
    /// — the alternative, which is what the `int` in the C original does, is to
    /// wrap and report two points at opposite ends of the image as adjacent.
    #[test]
    fn point_distance2_saturates_instead_of_wrapping() {
        // Comfortably inside the range: exact.
        assert_eq!(qr_point_distance2(&[0, 0], &[3, 4]), 25);
        assert_eq!(qr_point_distance2(&[-3, -4], &[0, 0]), 25);
        assert_eq!(qr_point_distance2(&[65535, 0], &[0, 0]), 65535 * 65535);

        // Beyond it: pinned to the ceiling, and still ordered against
        // everything that fits.
        assert_eq!(qr_point_distance2(&[i32::MAX, 0], &[i32::MIN, 0]), u32::MAX);
        assert_eq!(qr_point_distance2(&[0, 200_000], &[0, -200_000]), u32::MAX);
        assert!(qr_point_distance2(&[0, 100_000], &[0, 0]) > 65535 * 65535);
    }

    /// The turn direction of three candidate finder centres, from the same
    /// unclamped sub-pixel positions as [`qr_point_distance2`]. Saturating
    /// keeps the sign, the collinear case and any threshold comparison intact;
    /// wrapping, which is what the C does, can report a left turn as a right
    /// one.
    #[test]
    fn point_ccw_saturates_instead_of_wrapping() {
        // Inside the range: exact, and oriented the way the name says.
        assert_eq!(qr_point_ccw(&[0, 0], &[1, 0], &[0, 1]), 1);
        assert_eq!(qr_point_ccw(&[0, 0], &[0, 1], &[1, 0]), -1);
        assert_eq!(qr_point_ccw(&[0, 0], &[2, 2], &[4, 4]), 0);
        assert_eq!(
            qr_point_ccw(&[0, 0], &[30_000, 0], &[0, 30_000]),
            30_000 * 30_000
        );

        // Beyond it: pinned, still signed, and still safe to take `.abs()` of.
        let far = qr_point_ccw(&[0, 0], &[i32::MAX, 0], &[0, i32::MAX]);
        assert_eq!(far, i32::MAX);
        let far_neg = qr_point_ccw(&[0, 0], &[0, i32::MAX], &[i32::MAX, 0]);
        assert_eq!(far_neg, -i32::MAX);
        assert_eq!(far_neg.abs(), i32::MAX);
        assert_eq!(
            qr_point_ccw(&[i32::MIN, i32::MIN], &[i32::MAX, 0], &[0, i32::MAX]),
            i32::MAX
        );
    }

    #[test]
    fn each_missing_structured_append_code_has_a_placeholder() {
        let code = |sa_index, text: &[u8]| qr_code_data {
            entries: vec![qr_code_data_entry {
                payload: qr_code_data_payload::Bytes(text.to_vec()),
            }],
            sa_index,
            sa_size: 5,
            ..Default::default()
        };
        let list = qr_code_data_list {
            qrdata: vec![code(0, b"first"), code(3, b"fourth")],
        };
        let symbols = list.extract_text();
        assert_eq!(symbols.len(), 1);
        assert_eq!(symbols[0].data(), b"first\0fourth");
        let found: Vec<bool> = symbols[0]
            .components()
            .iter()
            .map(|c| c.symbol_type() == SymbolType::QrCode)
            .collect();
        assert_eq!(found, [true, false, false, true, false]);
    }

    #[test]
    fn eci_carries_over_to_later_structured_append_codes() {
        use qr_code_data_payload::{Bytes, ExtendedChannelInterpretation as Eci};
        let code = |sa_index, payloads: Vec<qr_code_data_payload>| qr_code_data {
            entries: payloads
                .into_iter()
                .map(|payload| qr_code_data_entry { payload })
                .collect(),
            sa_index,
            sa_size: 4,
            ..Default::default()
        };
        let list = qr_code_data_list {
            qrdata: vec![
                code(0, vec![Bytes(b"a".to_vec())]),
                code(1, vec![Eci(7), Bytes(vec![0xBF])]),
                code(2, vec![Bytes(vec![0xE0])]),
                code(3, vec![Eci(26), Bytes("é".as_bytes().to_vec())]),
            ],
        };
        let symbols = list.extract_text();
        assert_eq!(symbols[0].data_string(), Some("aПрé"));
        let ecis: Vec<_> = symbols[0]
            .components()
            .iter()
            .map(|c| c.qr_metadata().unwrap().segments[0].eci)
            .collect();
        assert_eq!(ecis, [None, Some(7), Some(7), Some(26)]);
    }

    fn decode_byte_run(bytes: &[u8]) -> String {
        let mut enc_list = VecDeque::from(vec![UTF_8, SHIFT_JIS, BIG5, WINDOWS_1252]);
        let mut text = Vec::new();
        assert!(flush_byte_run(bytes, None, false, &mut enc_list, &mut text));
        String::from_utf8(text).unwrap()
    }

    #[test]
    fn byte_runs_prefer_valid_utf8_over_big5() {
        for text in ["José Müller, Zürich", "MECARD:N:測試;;", r"a\b"] {
            assert_eq!(decode_byte_run(text.as_bytes()), text);
        }
        // Valid Big5 as well, so only the order of the checks decides.
        assert!(!BIG5.decode("José Müller, Zürich".as_bytes()).2);
    }

    #[test]
    fn byte_runs_tell_shift_jis_from_big5() {
        for text in [
            "日本",
            "東京都 渋谷区",
            "ﾃﾞｻﾞｲﾝQR",
            "ｼｬｯﾄﾀﾞｳﾝ",
            "ﾊﾞｰｺｰﾄﾞ",
            "ｶﾀｶﾅﾃｽﾄ｡",
            "｢ﾃﾞｻﾞｲﾝ｣",
            "ｺｰﾄﾞｦﾖﾝﾃﾞﾈ",
            "ﾃﾞｻﾞｲﾝQR･ﾃｽﾄ",
            "ﾒｰｶｰ｢ｿﾆｰ｣",
            "QRｦﾖﾐﾄﾘﾏｽ｡",
            "｢ｶﾀｶﾅﾃｽﾄ｡｣",
            "ﾃﾞｻﾞｲﾝ･･･ﾃｽﾄ",
            "ｺｰﾋｰ",
            "珈琲ｺｰﾋｰ",
        ] {
            let (sjis, _, _) = SHIFT_JIS.encode(text);
            assert_eq!(decode_byte_run(&sjis), text);
        }
        // Many of these are also plausible half-width katakana.
        for text in [
            "MECARD:N:測試;;",
            "謝謝",
            "應該",
            "台北市信義區",
            "請問這裡是哪裡",
            "毫無疑問",
            "將親城裡一天",
            "還有個",
        ] {
            let (big5, _, _) = BIG5.encode(text);
            assert_eq!(decode_byte_run(&big5), text);
        }
        // The last character is in HKSCS, which `BIG5` can't encode.
        assert_eq!(decode_byte_run(b"\xAD\xBB\xB4\xE4\x90\x68"), "香港邨");
    }

    #[test]
    fn a_guessed_run_does_not_decide_later_ones() {
        for runs in [
            [(BIG5, "測試"), (SHIFT_JIS, "日本"), (BIG5, "測試")],
            [
                (WINDOWS_1252, "café"),
                (BIG5, "測試"),
                (WINDOWS_1252, "© 2025"),
            ],
            [
                (WINDOWS_1252, "café"),
                (SHIFT_JIS, "ﾃﾞｻﾞｲﾝQR"),
                (WINDOWS_1252, "© 2025"),
            ],
        ] {
            let mut enc_list = VecDeque::from(vec![UTF_8, SHIFT_JIS, BIG5, WINDOWS_1252]);
            let mut text = Vec::new();
            for (enc, run) in runs {
                let (bytes, _, _) = enc.encode(run);
                assert!(flush_byte_run(
                    &bytes,
                    None,
                    false,
                    &mut enc_list,
                    &mut text
                ));
            }
            assert_eq!(String::from_utf8(text).unwrap(), runs.map(|r| r.1).concat());
        }
    }

    #[test]
    fn a_cluttered_region_leaves_budget_for_the_others() {
        let mut reader = QrReader::default();
        reader.begin_regions();
        for _ in 0..RegionBudget::POOL / RegionBudget::PER_REGION {
            assert!(reader.next_region());
            let budget = reader.region_budget.as_mut().unwrap();
            // The first scan of a region may leave nothing for its later ones.
            budget.spend(budget.region.0);
            assert_eq!(budget.region.0, 0);
        }
        assert!(!reader.next_region());

        reader.end_regions();
        assert!(reader.next_region());
    }

    #[test]
    fn bbox_contains_only_points_inside() {
        let upright = [[10, 10], [50, 10], [10, 50], [50, 50]];
        let mirrored = [[10, 10], [10, 50], [50, 10], [50, 50]];
        for bbox in [upright, mirrored] {
            assert!(bbox_contains(&bbox, &[30, 20]));
            for outside in [[30, 5], [5, 30], [55, 30], [30, 55]] {
                assert!(!bbox_contains(&bbox, &outside));
            }
        }
    }

    /// Whether a code is found once `arrange` has added noise to its centers.
    fn decodes_among_noise(
        budget: u64,
        arrange: impl FnOnce(Vec<qr_finder_center>) -> Vec<qr_finder_center>,
    ) -> bool {
        const SIZE: usize = 1000;
        let (gray, width, _, dim) = rendered(b"noisy", 2, qrcode::EcLevel::M, NOISE_MODULE);
        let mut page = vec![255; SIZE * SIZE];
        for (row, line) in gray.chunks(width as usize).zip(page.chunks_mut(SIZE)) {
            line[..row.len()].copy_from_slice(row);
        }
        let near = 15 * NOISE_MODULE / 2;
        let far = near + (dim - 7) * NOISE_MODULE;
        let code = [[near, near], [far, near], [near, far]].map(noise_center);
        let mut reader = QrReader {
            budget: SearchBudget(budget),
            ..Default::default()
        };
        let mut qrlist = qr_code_data_list::default();
        reader.match_centers(
            &mut qrlist,
            &mut arrange(code.to_vec()),
            0,
            &binarize(&page, SIZE, SIZE, 0),
            SIZE as i32,
            SIZE as i32,
            &mut Vec::new(),
        );
        qrlist.qrdata.len() == 1
    }

    /// Unread triplets that all fit a code in a blank page.
    fn unreadable_triplets(count: usize) -> (Vec<qr_finder_center>, Vec<[usize; 3]>) {
        let far = NOISE_MODULE * 14;
        let centers = [[60, 60], [60 + far, 60], [60, 60 + far]].map(noise_center);
        (centers.to_vec(), vec![[0, 1, 2]; count])
    }

    #[test]
    fn local_masks_stay_within_their_budgets() {
        const SIDE: usize = 4000;
        let page = vec![255; SIDE * SIDE];
        let mut qrlist = qr_code_data_list::default();

        let mut reader = QrReader::default();
        reader.unread_searches.push(unreadable_triplets(300));
        assert_eq!(
            reader.decode_locally(
                &mut qrlist,
                &mut Vec::new(),
                &image_data(&page, SIDE, SIDE),
                SIDE,
                SIDE
            ),
            0
        );
        assert_eq!(reader.total_spent, 256 * SearchBudget::ATTEMPT);

        // Retries have an allowance of their own.
        let mut reader = QrReader::default();
        reader.begin_regions();
        assert!(reader.next_region());
        let budget = reader.region_budget.as_mut().unwrap();
        budget.local = SearchBudget(10 * SearchBudget::ATTEMPT);
        reader.unread_searches.push(unreadable_triplets(300));
        assert_eq!(
            reader.decode_locally(
                &mut qrlist,
                &mut Vec::new(),
                &image_data(&page, SIDE, SIDE),
                SIDE,
                SIDE
            ),
            0
        );
        let budget = reader.region_budget.unwrap();
        assert_eq!(budget.local.0, 0);
        assert_eq!(budget.region.0, RegionBudget::PER_REGION);
        assert_eq!(budget.pool.0, RegionBudget::POOL);
    }

    #[test]
    fn every_version_tried_with_a_local_mask_uses_its_budget() {
        const SIDE: usize = 1000;
        let page = vec![255; SIDE * SIDE];
        // The modules at the last finder are smaller, as in a larger version.
        let far = NOISE_MODULE * 14;
        let centers = [
            noise_center([60, 60]),
            noise_center([60 + far, 60]),
            finder_center([60, 60 + far], NOISE_MODULE - 1, &|p| p),
        ];
        let mut reader = QrReader::default();
        reader
            .unread_searches
            .push((centers.to_vec(), vec![[0, 1, 2]]));
        let _ = reader.decode_locally(
            &mut qr_code_data_list::default(),
            &mut Vec::new(),
            &image_data(&page, SIDE, SIDE),
            SIDE,
            SIDE,
        );
        assert_eq!(reader.total_spent, 2 * SearchBudget::ATTEMPT);
    }

    #[test]
    fn local_masks_count_the_pixels_around_them() {
        const SIDE: usize = 1000;
        let page = vec![255; SIDE * SIDE];
        let mut reader = QrReader::default();
        reader.unread_searches.push(unreadable_triplets(300));
        let _ = reader.decode_locally(
            &mut qr_code_data_list::default(),
            &mut Vec::new(),
            &image_data(&page, SIDE, SIDE),
            SIDE,
            SIDE,
        );
        let attempts = reader.total_spent / SearchBudget::ATTEMPT;
        // The codes alone would leave room for 22.
        assert_eq!(attempts, 18);
    }

    #[test]
    fn patches_of_the_mask_do_unless_a_center_is_left_over() {
        const SIZE: usize = 1000;
        let (gray, width, _, dim) = rendered(b"patches", 2, qrcode::EcLevel::M, NOISE_MODULE);
        let mut page = vec![255; SIZE * SIZE];
        for (row, line) in gray.chunks(width as usize).zip(page.chunks_mut(SIZE)) {
            line[..row.len()].copy_from_slice(row);
        }
        let near = 15 * NOISE_MODULE / 2;
        let far = near + (dim - 7) * NOISE_MODULE;
        let mut centers = [[near, near], [far, near], [near, far]]
            .map(noise_center)
            .to_vec();

        let mut reader = QrReader::default();
        let mut qrlist = qr_code_data_list::default();
        let mut regions = Vec::new();
        assert!(reader.match_centers_in_patches(
            &mut qrlist,
            &centers,
            &page,
            SIZE,
            SIZE,
            &mut regions
        ));
        assert_eq!(qrlist.qrdata.len(), 1);

        centers.push(noise_center([800, 800]));
        let mut reader = QrReader::default();
        let mut qrlist = qr_code_data_list::default();
        let (rng, budget) = (reader.rng.clone(), reader.budget.0);
        assert!(!reader.match_centers_in_patches(
            &mut qrlist,
            &centers,
            &page,
            SIZE,
            SIZE,
            &mut regions
        ));
        assert!(qrlist.qrdata.is_empty() && regions.is_empty());
        assert!(reader.rng == rng && reader.budget.0 == budget);
        assert!(reader.unread_searches.is_empty());
    }

    /// Draws a code seen at an angle: its corners are at `(at, at)`, at `side`
    /// to the right and below, and at `stretch * side` along the diagonal.
    fn draw_tilted(page: &mut [u8], width: usize, at: f64, side: f64, stretch: f64, code: &[bool]) {
        let modules = code.len().isqrt() as i64;
        let tilt = (1.0 - stretch) / (2.0 * stretch - 1.0);
        for (i, pixel) in page.iter_mut().enumerate() {
            let [x, y] = [i % width, i / width].map(|p| (p as f64 + 0.5 - at) / side);
            let scale = 1.0 + tilt - tilt * (x + y);
            let [u, v] = [x, y].map(|p| (p / scale * modules as f64).floor() as i64);
            let near = |m: i64, margin: i64| (-margin..modules + margin).contains(&m);
            if scale > 0.0 && near(u, 4) && near(v, 4) {
                let dark = near(u, 0) && near(v, 0) && code[(v * modules + u) as usize];
                *pixel = if dark { 20 } else { 235 };
            }
        }
    }

    #[test]
    fn version_1_is_the_smallest_estimate_unless_finders_overlap() {
        let cases = [
            (140, 10, Some(1)),
            (220, 10, Some(3)),
            (140, 13, Some(1)),
            (140, 17, Some(1)),
            (140, 18, None),
            (2240, 10, None),
        ];
        for (width, module, expected) in cases {
            assert_eq!(
                estimate_version(width, module),
                expected,
                "{width} {module}"
            );
        }
    }

    /// Draws a code whose modules shrink by `tilt` from left to right and from
    /// top to bottom, and scans it.
    fn scan_tilted(version: i16, tilt: [f64; 2]) -> Vec<Vec<u8>> {
        const SIZE: usize = 700;
        let code = qrcode::QrCode::with_version(
            b"tilted",
            qrcode::Version::Normal(version),
            qrcode::EcLevel::M,
        )
        .unwrap();
        let (code, modules) = (code.to_colors(), code.width() as i64);
        let page: Vec<u8> = (0..SIZE * SIZE)
            .map(|i| {
                let [x, y] = [i % SIZE, i / SIZE].map(|p| (p as f64 + 0.5 - 100.0) / 500.0);
                let scale = 1.0 - tilt[0] * x - tilt[1] * y;
                let [u, v] = [x, y].map(|p| (p / scale * modules as f64).floor() as i64);
                let inside = |m: i64| (0..modules).contains(&m);
                let dark = inside(u)
                    && inside(v)
                    && code[(v * modules + u) as usize] == qrcode::Color::Dark;
                if dark { 20 } else { 235 }
            })
            .collect();
        let mut image = crate::Image::from_gray(&page, SIZE as u32, SIZE as u32).unwrap();
        let config = crate::DecoderConfig::new().enable(crate::config::QrCode);
        let result = crate::Scanner::with_config(config).scan(&mut image);
        result.symbols().iter().map(|s| s.data().to_vec()).collect()
    }

    #[test]
    fn tilted_codes_are_read() {
        let cases = [
            (1, [0.1, -0.2]),
            (1, [-0.1, 0.3]),
            (4, [0.1, 0.6]),
            (8, [0.0, 0.2]),
        ];
        for (version, tilt) in cases {
            let read = scan_tilted(version, tilt);
            assert_eq!(read, [b"tilted"], "version {version}, tilt {tilt:?}");
        }
    }

    #[test]
    fn whole_mask_is_used_if_a_tilted_code_leaves_its_patch() {
        const SIZE: usize = 2000;
        let code = |payload: &[u8], version, ec| -> Vec<bool> {
            qrcode::QrCode::with_version(payload, qrcode::Version::Normal(version), ec)
                .unwrap()
                .to_colors()
                .into_iter()
                .map(|color| color == qrcode::Color::Dark)
                .collect()
        };
        let mut page = vec![180; SIZE * SIZE];
        let outer = code(b"outer", 15, qrcode::EcLevel::H);
        draw_tilted(&mut page, SIZE, 200.0, 600.0, 1.4, &outer);
        let inner = code(b"inner", 8, qrcode::EcLevel::L);
        draw_tilted(&mut page, SIZE, 780.0, 180.0, 1.5, &inner);

        let mut image = crate::Image::from_gray(&page, SIZE as u32, SIZE as u32).unwrap();
        let config = crate::DecoderConfig::new().enable(crate::config::QrCode);
        let result = crate::Scanner::with_config(config).scan(&mut image);
        let mut data: Vec<_> = result.symbols().iter().map(|s| s.data()).collect();
        data.sort();
        assert_eq!(data, [b"inner", b"outer"]);
    }

    #[test]
    fn far_corner_must_be_near_that_of_a_parallelogram() {
        let code = |corner| qr_code_data {
            version: 1,
            bbox: [[0, 0], [210, 0], [0, 210], corner],
            ..Default::default()
        };
        assert!(is_nearly_parallelogram(&code([228, 195])));
        assert!(!is_nearly_parallelogram(&code([235, 210])));
        assert!(!is_nearly_parallelogram(&code([210, 185])));
    }

    const NOISE_MODULE: i32 = 4;

    fn noise_center(pixel: [i32; 2]) -> qr_finder_center {
        finder_center(pixel, NOISE_MODULE, &|p| p)
    }

    /// The last center is too large to match the others, so the code is only
    /// found if the likely triplets of the noise leave some budget.
    #[test]
    fn unlikely_triplets_are_tried_despite_noise() {
        let budget = 40 * SearchBudget::ATTEMPT;
        assert!(decodes_among_noise(budget, |mut centers| {
            centers[2].core *= 3;
            centers.extend((0..49).map(|i| noise_center([300 + i % 7 * 90, 300 + i / 7 * 90])));
            centers
        }));
    }

    /// The code's centers are far apart in the list, so it is only found if
    /// ranking the triplets leaves enough budget to try the best ones.
    #[test]
    fn ranking_many_centers_leaves_budget_for_decoding() {
        assert!(decodes_among_noise(150_000, |code| {
            let mut centers: Vec<_> = (0..200).map(|i| noise_center([i * 4 + 50, 900])).collect();
            for (i, center) in [0, 170, 199].into_iter().zip(code) {
                centers[i] = center;
            }
            centers
        }));
    }

    /// No three centers in a row form a right triangle, so none gets as far as
    /// a decode attempt, but looking at them all has to be paid for.
    #[test]
    fn geometric_checks_use_up_the_budget() {
        const FEW: u64 = MANY_CENTERS as u64;
        const TRIPLETS: u64 = FEW * (FEW - 1) * (FEW - 2) / 6;

        for (ncenters, budget, left) in [
            (FEW, TRIPLETS + 10, 10),
            (FEW, 100, 0),
            (50, 100, 0),
            (50, 20_000, 0),
        ] {
            let mut centers: Vec<_> = (0..ncenters as i32)
                .map(|i| qr_finder_center {
                    pos: [(i * 9) << QR_FINDER_SUBPREC, 4 << QR_FINDER_SUBPREC],
                    ..Default::default()
                })
                .collect();
            let mut reader = QrReader {
                budget: SearchBudget(budget),
                ..Default::default()
            };
            reader.match_centers(
                &mut qr_code_data_list::default(),
                &mut centers,
                0,
                &[0; 450 * 9],
                450,
                9,
                &mut Vec::new(),
            );
            assert_eq!(reader.budget.0, left);
        }
    }

    /// Both homography builders take four image corners and form cofactors
    /// that are quadratic in the spacing between them. The corners come from
    /// projections that go singular as the geometry degenerates — one of them
    /// reports a point at infinity as `i32::MIN`/`MAX` outright — so the
    /// cofactors have to survive corners anywhere in the range. zbar computes
    /// them in `int` and lets them wrap; what must not happen is a trap.
    #[test]
    fn homographies_survive_saturated_corners() {
        const EXTREMES: [i32; 5] = [i32::MIN, -100_000, 0, 100_000, i32::MAX];

        for &a in &EXTREMES {
            for &b in &EXTREMES {
                let mut hom = qr_hom::default();
                qr_hom_init(&mut hom, a, b, b, a, a, a, b, b, QR_HOM_BITS);

                let mut cell = qr_hom_cell::default();
                // Code-space corners stay a sane unit square; it is the image
                // corners that come from the runaway projection.
                qr_hom_cell_init(
                    &mut cell, 0, 0, 176, 0, 0, 176, 176, 176, a, b, b, a, a, a, b, b,
                );
            }
        }
    }

    #[test]
    fn alignment_pattern_match_stops_only_at_the_limit() {
        const SIZE: i32 = 5;
        let at = |i: i32| i << QR_FINDER_SUBPREC;
        let template: [[qr_point; 5]; 5] =
            std::array::from_fn(|y| std::array::from_fn(|x| [at(x as i32), at(y as i32)]));
        let mut rng = ChaCha8Rng::seed_from_u64(0);
        for _ in 0..1_000 {
            // Flip up to all 25 modules of a perfect pattern.
            let flips =
                (0..rng.random_range(0..40)).fold(0, |v, _| v | 1 << rng.random_range(0..25));
            let bits = ALIGNMENT_PATTERN ^ flips;
            let img: Vec<u8> = (0..25).map(|k| ((bits >> k) & 1) as u8).collect();
            let distance = u32::count_ones(flips) as i32;
            for limit in 0..=26 {
                assert_eq!(
                    qr_alignment_pattern_match(&template, at(2), at(2), &img, SIZE, SIZE, limit),
                    (distance < limit).then_some((bits, distance)),
                );
            }
        }
    }

    #[test]
    fn merge_nearby_bboxes_merges_cluster_behind_many_isolated_boxes() {
        let mut boxes: Vec<SubpixelBBox> = (0..200)
            .map(|i| px_bbox((i % 20) * 500, (i / 20) * 500, 4, 4))
            .collect();
        // 60 nearby boxes at the end that should collapse into one region.
        for i in 0..60 {
            boxes.push(px_bbox(20_000 + (i % 10) * 6, 20_000 + (i / 10) * 6, 4, 4));
        }
        let merged = SubpixelBBox::merge_nearby_bboxes(boxes);
        assert_eq!(merged.len(), 201);
    }

    #[test]
    fn merge_nearby_bboxes_preserves_small_qr_among_many_clutter_boxes() {
        let mut boxes: Vec<SubpixelBBox> = (0..350)
            .map(|i| px_bbox(1_000 + (i % 25) * 800, 1_000 + (i / 25) * 800, 14, 12))
            .collect();
        // Three small finder clusters of a single QR at the top-left.
        boxes.push(px_bbox(10, 10, 4, 4));
        boxes.push(px_bbox(40, 10, 4, 4));
        boxes.push(px_bbox(10, 40, 4, 4));

        let merged = SubpixelBBox::merge_nearby_bboxes(boxes);
        assert_eq!(merged.len(), 351);
        assert!(merged.iter().any(|b| {
            (b.min_x >> QR_FINDER_SUBPREC) == 10
                && (b.min_y >> QR_FINDER_SUBPREC) == 10
                && (b.max_x >> QR_FINDER_SUBPREC) == 44
                && (b.max_y >> QR_FINDER_SUBPREC) == 44
        }));
    }

    #[test]
    fn find_crossings_handles_column_and_row_aligned_clusters() {
        let make_line = |x: i32, y: i32, len: i32| QrFinderLine {
            pos: [x << QR_FINDER_SUBPREC, y << QR_FINDER_SUBPREC],
            len: len << QR_FINDER_SUBPREC,
            boffs: 2 << QR_FINDER_SUBPREC,
            eoffs: 2 << QR_FINDER_SUBPREC,
        };

        for (column_aligned, len, step) in [
            (true, 8, 20),
            (false, 8, 20),
            (true, 2_500, 3_000),
            (false, 2_500, 3_000),
        ] {
            let mut hlines = Vec::new();
            let mut vlines = Vec::new();
            let mut hclusters = Vec::new();
            let mut vclusters = Vec::new();

            for i in 0..2_000 {
                let (x, y) = if column_aligned {
                    (20, i * step)
                } else {
                    (i * step, 20)
                };
                let idx = hlines.len();
                hlines.push(make_line(x, y + len / 2, len));
                hclusters.push(Cluster {
                    line_indices: vec![idx],
                });
                vlines.push(make_line(x + len / 2, y, len));
                vclusters.push(Cluster {
                    line_indices: vec![idx],
                });
            }

            let hclustered = ClusteredLines {
                lines: hlines,
                clusters: hclusters,
            };
            let vclustered = ClusteredLines {
                lines: vlines,
                clusters: vclusters,
            };

            let centers = qr_finder_find_crossings(&hclustered, &vclustered);
            assert_eq!(centers.len(), 2_000);
        }
    }

    #[test]
    fn binary_payload_with_utf8_bom_or_bad_eci_keeps_raw_data() {
        use qr_code_data_payload::{Bytes, ExtendedChannelInterpretation as Eci};

        // Arbitrary binary starting with EF BB BF (UTF-8 BOM) followed by
        // invalid UTF-8 must fall through to the catch-all rather than being
        // discarded or losing bytes to BOM sniffing.
        let bom_binary = vec![0xEF, 0xBB, 0xBF, 0xA4, 0xA4];
        let list = qr_code_data_list {
            qrdata: vec![qr_code_data {
                entries: vec![qr_code_data_entry {
                    payload: Bytes(bom_binary.clone()),
                }],
                ..Default::default()
            }],
        };
        let symbols = list.extract_text();
        assert_eq!(symbols.len(), 1);
        assert_eq!(symbols[0].raw_data(), Some(bom_binary.as_slice()));
        assert!(symbols[0].data_string().is_some_and(|s| !s.is_empty()));

        // Leading FF FE must not be eaten as a UTF-16LE BOM.
        let utf16_bom = vec![0xFF, 0xFE];
        let list = qr_code_data_list {
            qrdata: vec![qr_code_data {
                entries: vec![qr_code_data_entry {
                    payload: Bytes(utf16_bom.clone()),
                }],
                ..Default::default()
            }],
        };
        let symbols = list.extract_text();
        assert_eq!(symbols.len(), 1);
        assert_eq!(symbols[0].raw_data(), Some(utf16_bom.as_slice()));
        assert!(symbols[0].data_string().is_some_and(|s| !s.is_empty()));

        // Explicit ECI 26 (UTF-8) with invalid UTF-8 bytes keeps raw_data and
        // reports None for data_string().
        let bad_utf8 = vec![0xFF, 0xFE, 0x80];
        let list = qr_code_data_list {
            qrdata: vec![qr_code_data {
                entries: vec![
                    qr_code_data_entry { payload: Eci(26) },
                    qr_code_data_entry {
                        payload: Bytes(bad_utf8.clone()),
                    },
                ],
                ..Default::default()
            }],
        };
        let symbols = list.extract_text();
        assert_eq!(symbols.len(), 1);
        assert_eq!(symbols[0].raw_data(), Some(bad_utf8.as_slice()));
        assert_eq!(symbols[0].data_string(), None);

        // Explicit ECI 5 (ISO-8859-3) with bytes C2 A5 (undefined in ISO-8859-3,
        // even though they happen to be valid UTF-8 "¥") keeps raw_data and
        // still reports None for data_string().
        let utf8_but_bad_eci5 = vec![0xC2, 0xA5];
        let list = qr_code_data_list {
            qrdata: vec![qr_code_data {
                entries: vec![
                    qr_code_data_entry { payload: Eci(5) },
                    qr_code_data_entry {
                        payload: Bytes(utf8_but_bad_eci5.clone()),
                    },
                ],
                ..Default::default()
            }],
        };
        let symbols = list.extract_text();
        assert_eq!(symbols.len(), 1);
        assert_eq!(symbols[0].raw_data(), Some(utf8_but_bad_eci5.as_slice()));
        assert_eq!(symbols[0].data_string(), None);
    }

    #[test]
    fn structured_append_rejects_out_of_range_index() {
        // Mode 3 (Struct) with sa_index=5, sa_size=2 (encoded as 1), parity=0.
        // Bits: 0011 0101 0001 0000 0000 0000 => [0x35, 0x10, 0x00]
        let mut parsed = qr_code_data::default();
        assert_eq!(parsed.parse(1, &[0x35, 0x10, 0x00]), -1);

        // Even if constructed directly, an entry with sa_index >= sa_size must
        // not emit an empty Partial symbol.
        let list = qr_code_data_list {
            qrdata: vec![qr_code_data {
                entries: vec![qr_code_data_entry {
                    payload: qr_code_data_payload::Bytes(b"ab".to_vec()),
                }],
                sa_index: 5,
                sa_size: 2,
                ..Default::default()
            }],
        };
        assert!(list.extract_text().is_empty());
    }

    #[test]
    fn alignment_corner_projection_handles_large_coordinates() {
        // Square QR (version 2, dim=25) at > 12,500 px (> 50,000 subpixels)
        // where i32 multiplication p2[0] * p1[1] would overflow.
        let dim = 25;
        let base = 50_000;
        let step = 400; // 100 px per module
        let ul = [base, base];
        let ur = [base + (dim - 1) * step, base];
        let dl = [base, base + (dim - 1) * step];
        let align = [base + (dim - 7) * step, base + (dim - 7) * step];
        let expected_dr = (base + (dim - 1) * step, base + (dim - 1) * step);
        assert_eq!(
            qr_hom_project_alignment_to_corner(&[ul, ur, dl], &align, dim),
            Ok(expected_dr)
        );
    }

    #[test]
    fn a_fast_search_leaves_no_misreads() {
        let code = qrcode::QrCode::new("mirrored").unwrap();
        let modules = code.width();
        let side = (modules + 8) * 6;
        let mut page = vec![235; side * side];
        for (i, pixel) in page.iter_mut().enumerate() {
            // Swapping the axes mirrors the code.
            let [u, v] = [i / side, i % side].map(|p| (p / 6).wrapping_sub(4));
            if u < modules && v < modules && code[(u, v)] == qrcode::Color::Dark {
                *pixel = 25;
            }
        }
        let mut reader = QrReader::default();
        let symbols = reader.decode_quickly(&image_data(&page, side, side));
        assert_eq!(symbols.map(|s| s.len()).ok(), Some(1));
        assert!(reader.misreads.is_empty());
    }

    #[test]
    fn qr_reader_reset_reseeds_rng() {
        let mut reader = QrReader::default();
        let expected: u64 = reader.rng.random();
        let _ = reader.rng.random::<u64>();
        reader.reset();
        let after_reset: u64 = reader.rng.random();
        assert_eq!(after_reset, expected);
    }
}
