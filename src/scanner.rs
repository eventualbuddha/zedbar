//! Image scanner for finding barcodes in 2D images
//!
//! The [`Scanner`] is the main entry point for barcode scanning operations.
//! It processes grayscale images to detect and decode barcodes.
//!
//! # Example
//!
//! ```no_run
//! use zedbar::{Image, Scanner};
//!
//! // Create a scanner with every supported symbology enabled.
//! let mut scanner = Scanner::new();
//!
//! // Or build a scanner with only the symbologies you need.
//! use zedbar::{DecoderConfig, config::*};
//! let config = DecoderConfig::new()
//!     .enable(QrCode)
//!     .enable(Ean13);
//! let mut scanner = Scanner::with_config(config);
//!
//! // Scan an image
//! # let data = vec![0u8; 640 * 480];
//! let mut image = Image::from_gray(&data, 640, 480).unwrap();
//! let result = scanner.scan(&mut image);
//!
//! for symbol in &result {
//!     println!("{:?}: {:?}", symbol.symbol_type(), symbol.data_string());
//! }
//! ```

use crate::config::DecoderConfig;
use crate::image::Image;
use crate::img_scanner::ImageScanner;
use crate::symbol::{Bounds, Point, Symbol, SymbolType};

/// A region where QR finder patterns were detected but decoding failed.
///
/// The bounding box describes the area in the original image where
/// finder pattern lines were found. To attempt decoding, crop the
/// image to this region (with padding for the quiet zone) and
/// upscale before re-scanning.
///
/// # Example
///
/// ```no_run
/// # use zedbar::{Image, Scanner};
/// # let data = vec![0u8; 800 * 600];
/// # let mut image = Image::from_gray(&data, 800, 600).unwrap();
/// # let mut scanner = Scanner::new();
/// let result = scanner.scan(&mut image);
///
/// for region in result.finder_regions() {
///     let pad = region.width.max(region.height) / 2;
///     let x = region.x.saturating_sub(pad);
///     let y = region.y.saturating_sub(pad);
///     let w = (region.width + 2 * pad).min(image.width() - x);
///     let h = (region.height + 2 * pad).min(image.height() - y);
///
///     if let Some(cropped) = image.crop(x, y, w, h) {
///         if let Some(mut upscaled) = cropped.upscale(4) {
///             let retry = scanner.scan(&mut upscaled);
///             for symbol in retry.symbols() {
///                 println!("Recovered: {}", symbol.data_string().unwrap_or(""));
///             }
///         }
///     }
/// }
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FinderRegion {
    /// X coordinate of the top-left corner (pixels).
    pub x: u32,
    /// Y coordinate of the top-left corner (pixels).
    pub y: u32,
    /// Width of the bounding box (pixels).
    pub width: u32,
    /// Height of the bounding box (pixels).
    pub height: u32,
}

/// Result of scanning an image for barcodes.
///
/// Contains decoded symbols and metadata about regions where
/// QR finder patterns were detected but decoding failed.
///
/// `ScanResult` implements [`Deref<Target = [Symbol]>`](std::ops::Deref) and
/// [`IntoIterator`], so most code that previously worked with `Vec<Symbol>`
/// continues to work unchanged.
pub struct ScanResult {
    symbols: Vec<Symbol>,
    finder_regions: Vec<FinderRegion>,
}

impl ScanResult {
    pub(crate) fn new(symbols: Vec<Symbol>, finder_regions: Vec<FinderRegion>) -> Self {
        Self {
            symbols,
            finder_regions,
        }
    }

    /// The decoded barcode symbols.
    pub fn symbols(&self) -> &[Symbol] {
        &self.symbols
    }

    /// Consumes the result and returns the decoded symbols.
    pub fn into_symbols(self) -> Vec<Symbol> {
        self.symbols
    }

    /// Regions where QR finder patterns were detected but no QR code
    /// was successfully decoded.
    ///
    /// Each entry is a separate cluster of finder patterns — typically
    /// one per undecoded QR code in the image. Cropping and upscaling
    /// each region may yield successful decodes.
    ///
    /// The count is capped: an image dense with finder-like patterns can
    /// produce candidates faster than any caller could usefully act on them,
    /// so only the first several dozen are reported.
    ///
    /// Empty when no undecoded regions were found, or when the `qrcode`
    /// feature is disabled.
    pub fn finder_regions(&self) -> &[FinderRegion] {
        &self.finder_regions
    }
}

// Backward-compatible: `for symbol in scanner.scan(&mut img)` still works.
impl IntoIterator for ScanResult {
    type Item = Symbol;
    type IntoIter = std::vec::IntoIter<Symbol>;

    fn into_iter(self) -> Self::IntoIter {
        self.symbols.into_iter()
    }
}

impl<'a> IntoIterator for &'a ScanResult {
    type Item = &'a Symbol;
    type IntoIter = std::slice::Iter<'a, Symbol>;

    fn into_iter(self) -> Self::IntoIter {
        self.symbols.iter()
    }
}

// Backward-compatible: `result.is_empty()`, `result.len()`, indexing all work.
impl std::ops::Deref for ScanResult {
    type Target = [Symbol];
    fn deref(&self) -> &[Symbol] {
        &self.symbols
    }
}

/// Image scanner that can find barcodes in 2D images
///
/// # Example
/// ```no_run
/// use zedbar::config::*;
/// use zedbar::{Scanner, DecoderConfig, Image};
///
/// // Create scanner with type-safe configuration
/// let config = DecoderConfig::new()
///     .enable(Ean13)
///     .enable(QrCode)
///     .position_tracking(true)
///     .scan_density(1, 1);
///
/// let mut scanner = Scanner::with_config(config);
///
/// // Scan an image
/// let data = vec![0u8; 640 * 480];
/// let mut image = Image::from_gray(&data, 640, 480).unwrap();
/// let result = scanner.scan(&mut image);
/// ```
pub struct Scanner {
    scanner: ImageScanner,
    retries: Vec<Retry>,
    /// The pixels of each image re-scanned so far, for tests to check limits by.
    /// What the scans of the current image read with local masks. It is kept
    /// from the retries, so that they run as if it had not been read.
    local_symbols: Vec<Symbol>,
    #[cfg(test)]
    rescanned: Vec<u64>,
}

/// A way of deriving an image to re-scan when the full-resolution pass
/// leaves a QR code undecoded. Listed cheapest first, which is the order
/// they run in.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Retry {
    /// Crop and upscale each undecoded finder region.
    UndecodedRegions,
    /// Box-filter a large image to half and then quarter size.
    Downscaled,
    /// Smooth the whole image with a 3x3 Gaussian.
    Smoothed,
}

impl Retry {
    fn enabled(config: &DecoderConfig) -> Vec<Retry> {
        let mut retries = Vec::new();
        if config.retry_undecoded_regions {
            retries.push(Retry::UndecodedRegions);
        }
        if config.retry_downscaled {
            retries.push(Retry::Downscaled);
        }
        if config.retry_smoothed {
            retries.push(Retry::Smoothed);
        }
        retries
    }
}

/// Carries a point in a derived image back to the original frame as
/// `p * num / den + offset`, rounded to nearest.
#[derive(Debug, Clone, Copy)]
struct Mapping {
    num: i32,
    den: i32,
    dx: i32,
    dy: i32,
}

impl Mapping {
    const IDENTITY: Self = Self {
        num: 1,
        den: 1,
        dx: 0,
        dy: 0,
    };

    /// A crop whose top-left corner is at `(x, y)`, upscaled by `scale`.
    fn upscaled_crop(scale: u32, x: u32, y: u32) -> Self {
        Self {
            num: 1,
            den: scale as i32,
            dx: x as i32,
            dy: y as i32,
        }
    }

    /// The image downscaled by `scale`, with output pixel `(0, 0)` centered
    /// on source pixel `(offset, offset)`.
    fn downscaled(scale: i32, offset: i32) -> Self {
        Self {
            num: scale,
            den: 1,
            dx: offset,
            dy: offset,
        }
    }

    fn apply(&self, pt: &mut Point) {
        pt.x = (pt.x * self.num + self.den / 2) / self.den + self.dx;
        pt.y = (pt.y * self.num + self.den / 2) / self.den + self.dy;
    }
}

impl Scanner {
    /// Create a new image scanner with every supported symbology enabled.
    ///
    /// Equivalent to `Scanner::with_config(DecoderConfig::all())`. Convenient
    /// for exploratory use; for production use, prefer
    /// [`Scanner::with_config()`] with a
    /// [`DecoderConfig::new()`](DecoderConfig::new) that opts into only the
    /// symbologies you actually need.
    pub fn new() -> Self {
        Self::with_config(DecoderConfig::all())
    }

    /// Create a new image scanner with custom configuration
    ///
    /// This is the recommended way to create a scanner with specific settings.
    ///
    /// # Example
    /// ```no_run
    /// use zedbar::config::*;
    /// use zedbar::{Scanner, DecoderConfig};
    ///
    /// let config = DecoderConfig::new()
    ///     .enable(Ean13)
    ///     .enable(Code39)
    ///     .set_length_limits(Code39, 4, 20)
    ///     .position_tracking(true);
    ///
    /// let scanner = Scanner::with_config(config);
    /// ```
    pub fn with_config(config: DecoderConfig) -> Self {
        let retries = Retry::enabled(&config);
        Self {
            scanner: ImageScanner::with_config(config),
            retries,
            local_symbols: Vec::new(),
            #[cfg(test)]
            rescanned: Vec::new(),
        }
    }

    /// Scan an image for barcodes
    ///
    /// Returns a [`ScanResult`] containing decoded symbols and any
    /// undecoded QR finder regions. Check [`ScanResult::finder_regions()`]
    /// to find areas that may contain QR codes too small to decode at
    /// the current resolution.
    ///
    /// When [`DecoderConfig::retry_undecoded_regions`] is enabled, each
    /// undecoded finder region is automatically cropped and re-scanned at up
    /// to four times its size, within a limit on the pixels re-scanned. Only
    /// QR and SQ codes are taken from those re-scans — the regions come from
    /// QR finder patterns, and a linear symbology gains nothing from upscaling
    /// a fragment it already saw at full resolution.
    /// Recovered symbols have their coordinates mapped back to the original
    /// image frame.
    ///
    /// When [`DecoderConfig::retry_downscaled`] is enabled and no QR or SQ
    /// code has been found by then, a large image is box-filtered to half
    /// and then quarter size and re-scanned, which recovers codes in photos
    /// of screens whose pixel grid defeats finder detection at full
    /// resolution. The same symbol filter and coordinate mapping apply.
    ///
    /// When [`DecoderConfig::retry_smoothed`] is enabled, still no QR or SQ
    /// code has been found, and an undecoded finder region remains, the
    /// image is smoothed with a 3x3 Gaussian and re-scanned once, which
    /// closes the halftone gaps that keep a scanned print from decoding. The
    /// same symbol filter applies.
    ///
    /// These re-scans take no account of a small QR code that could only be
    /// read by leaving out the light of the page around it.
    pub fn scan(&mut self, image: &mut Image) -> ScanResult {
        let (mut symbols, raw_regions) = self.scanner.scan_image(image.as_mut_image());
        self.local_symbols = self.scanner.take_local_symbols();
        let mut finder_regions: Vec<FinderRegion> = raw_regions
            .into_iter()
            .map(|(x, y, w, h)| FinderRegion {
                x,
                y,
                width: w,
                height: h,
            })
            .collect();

        for i in 0..self.retries.len() {
            match self.retries[i] {
                // A leftover region may point at a second, smaller code next
                // to one already decoded, so this runs regardless.
                Retry::UndecodedRegions => {
                    if !finder_regions.is_empty() {
                        let regions = std::mem::take(&mut finder_regions);
                        finder_regions = self.retry_regions(image, &mut symbols, regions);
                    }
                }
                Retry::Downscaled => self.retry_whole_image(
                    image,
                    &mut symbols,
                    &mut finder_regions,
                    Self::retry_downscaled,
                ),
                // Smoothing helps a code that was located but not read, so
                // an image with no finder patterns at all skips the pass.
                Retry::Smoothed if !finder_regions.is_empty() => self.retry_whole_image(
                    image,
                    &mut symbols,
                    &mut finder_regions,
                    Self::retry_smoothed,
                ),
                Retry::Smoothed => {}
            }
        }

        for local in std::mem::take(&mut self.local_symbols) {
            finder_regions.retain(|region| !covers_middle(&local, region));
            add_local_symbol(&mut symbols, local);
        }
        ScanResult::new(symbols, finder_regions)
    }

    /// Scan a derived image and add the QR and SQ codes it yields, with
    /// their coordinates carried back to the original frame. Returns whether
    /// it yielded any.
    ///
    /// The linear decoders are left out: every retry is driven by QR finder
    /// patterns, and a derived image carries no detail they did not already
    /// have at full resolution — only more scan lines across a fragment of
    /// the image, which is how a short read happens. Interleaved 2 of 5 is
    /// the clearest case: any even-length substring of one is itself a valid
    /// symbol.
    fn rescan(&mut self, derived: &mut Image, mapping: Mapping, symbols: &mut Vec<Symbol>) -> bool {
        #[cfg(test)]
        self.rescanned
            .push(u64::from(derived.width()) * u64::from(derived.height()));
        let (mut found, _) = self.scanner.scan_image_2d(derived.as_mut_image());
        let mut local = self.scanner.take_local_symbols();
        for sym in found.iter_mut().chain(&mut local) {
            let components = sym.components.iter_mut().flat_map(|c| &mut c.pts);
            for pt in sym.pts.iter_mut().chain(components) {
                mapping.apply(pt);
            }
        }
        self.local_symbols.extend(local);
        if found.is_empty() {
            return false;
        }
        merge_symbols(symbols, found);
        true
    }

    /// Run a whole-image retry, which exists to find a code the earlier
    /// passes missed entirely, so one already in hand makes it redundant.
    /// A region the full-resolution pass could not decode is resolved once
    /// a recovered code covers it; the rest stay undecoded.
    fn retry_whole_image(
        &mut self,
        image: &Image,
        symbols: &mut Vec<Symbol>,
        finder_regions: &mut Vec<FinderRegion>,
        retry: fn(&mut Self, &Image, &mut Vec<Symbol>),
    ) {
        if symbols.iter().any(|s| is_2d(s.symbol_type())) {
            return;
        }
        let before = symbols.len();
        retry(self, image, symbols);
        let recovered: Vec<Bounds> = symbols[before..]
            .iter()
            .filter_map(Symbol::bounds)
            .collect();
        finder_regions.retain(|region| !recovered.iter().any(|b| intersects(region, b)));
    }

    /// Crop, upscale and re-scan each undecoded finder region. Returns the
    /// regions that still did not decode.
    fn retry_regions(
        &mut self,
        image: &Image,
        symbols: &mut Vec<Symbol>,
        finder_regions: Vec<FinderRegion>,
    ) -> Vec<FinderRegion> {
        // A crop alone can be enough, since the QR reader then tries smaller
        // binarization windows; enlarging it helps with small modules.
        const SCALES: [u32; 4] = [1, 2, 3, 4];

        // Skip retry for regions that cover more than 10% of the image
        // area — on large images a big region is almost always a false
        // positive from a 1D barcode. Small images (< 200px on either
        // side) are exempt because a legitimate single QR often fills
        // most of the frame.
        let apply_area_filter = image.width() >= 200 && image.height() >= 200;
        let image_area = image.width() as u64 * image.height() as u64;
        let area_limit = image_area / 10;

        // A cluttered image can report dozens of candidates, so cap how many
        // are actually retried; the rest are handed back unresolved for the
        // caller to deal with as it sees fit.
        //
        // Taking the first N is not arbitrary. Finder centers are sorted by
        // (bucketed) edge-point count before the triplet search, so the
        // per-triplet candidates — which are the ones reported whenever any
        // triplet looked like a QR — arrive in descending order of confidence.
        // The cluster-derived fallback is only spatially ordered, but it is
        // used solely when no triplet survived at all.
        const MAX_RETRIED_REGIONS: usize = 16;

        // A rescan costs time in proportion to its pixels, so limit those of
        // each one and of all together. In a large image, a crop may be
        // enlarged up to the size of the largest crop there.
        const MIN_RESCAN_LIMIT: u64 = 4_000_000;
        const MAX_TOTAL_PIXELS: u64 = 24_000_000;
        let max_rescan_pixels = (4 * area_limit).max(MIN_RESCAN_LIMIT);

        let mut unresolved: Vec<FinderRegion> = Vec::new();
        let mut retried = 0usize;
        let mut pixels_left = MAX_TOTAL_PIXELS;
        self.scanner.begin_qr_regions();
        for region in finder_regions {
            // Pad by 50% of the region size on each side for quiet zone
            let pad_x = region.width / 2;
            let pad_y = region.height / 2;
            let cx = region.x.saturating_sub(pad_x);
            let cy = region.y.saturating_sub(pad_y);
            let cw = (region.width + 2 * pad_x).min(image.width().saturating_sub(cx));
            let ch = (region.height + 2 * pad_y).min(image.height().saturating_sub(cy));

            let region_area = region.width as u64 * region.height as u64;
            let crop_area = cw as u64 * ch as u64;
            if retried >= MAX_RETRIED_REGIONS
                || (apply_area_filter && region_area > area_limit)
                || crop_area > pixels_left.min(max_rescan_pixels)
                || !self.scanner.next_qr_region()
            {
                unresolved.push(region);
                continue;
            }
            let Some(mut crop) = image.crop(cx, cy, cw, ch) else {
                unresolved.push(region);
                continue;
            };

            retried += 1;
            let decoded = SCALES.iter().any(|&scale| {
                let pixels = crop_area * u64::from(scale * scale);
                if pixels > pixels_left.min(max_rescan_pixels) {
                    return false;
                }
                pixels_left -= pixels;
                let mapping = Mapping::upscaled_crop(scale, cx, cy);
                if scale == 1 {
                    return self.rescan(&mut crop, mapping, symbols);
                }
                crop.upscale(scale)
                    .is_some_and(|mut enlarged| self.rescan(&mut enlarged, mapping, symbols))
            });
            if !decoded {
                unresolved.push(region);
            }
        }
        self.scanner.end_qr_regions();

        unresolved
    }

    /// Re-scan the image at half and quarter size, keeping any QR or SQ
    /// codes found. Stops at the first size that decodes one.
    fn retry_downscaled(&mut self, image: &Image, symbols: &mut Vec<Symbol>) {
        // A photographed QR module spans several pixels, so halving a large
        // image keeps the code decodable while the screen's pixel grid
        // averages out. Below this size halving starts costing codes the
        // full-resolution pass could read, and the pixel grid of a screen is
        // no longer resolved anyway. Checked before every step, so the
        // quarter-size pass needs an image about twice this size.
        const MIN_SIDE: u32 = 1024;
        const MAX_STEPS: u32 = 2;

        // Output pixel (x, y) of `downscale(2)` is centered on source pixel
        // (2x + 2, 2y + 2). Compose that over the steps taken so far.
        let mut scale = 1i32;
        let mut offset = 0i32;
        let mut current = None;

        for _ in 0..MAX_STEPS {
            let source = current.as_ref().unwrap_or(image);
            if source.width().min(source.height()) < MIN_SIDE {
                return;
            }
            let Some(mut smaller) = source.downscale(2) else {
                return;
            };
            offset += 2 * scale;
            scale *= 2;

            if self.rescan(&mut smaller, Mapping::downscaled(scale, offset), symbols) {
                return;
            }
            current = Some(smaller);
        }
    }

    /// Re-scan a smoothed copy of the image, keeping any QR or SQ codes
    /// found. Smoothing keeps the image size, so coordinates carry over.
    fn retry_smoothed(&mut self, image: &Image, symbols: &mut Vec<Symbol>) {
        self.rescan(&mut image.smooth(), Mapping::IDENTITY, symbols);
    }
}

/// Adds a symbol read with a local mask, unless the same code was also read
/// without one. A structured-append group takes the place of its fragments.
fn add_local_symbol(symbols: &mut Vec<Symbol>, local: Symbol) {
    if !symbols.iter().any(|s| is_same_or_fragment(&local, s)) {
        symbols.retain(|s| !is_same_or_fragment(s, &local));
        symbols.push(local);
    }
}

/// The symbol and its components. Only the components of a structured-append
/// group have positions.
fn parts(symbol: &Symbol) -> impl Iterator<Item = &Symbol> {
    std::iter::once(symbol).chain(&symbol.components)
}

/// Whether two symbols are the same QR code, or the first is the same
/// structured-append group as the second with no more of its codes read.
fn is_same_or_fragment(a: &Symbol, b: &Symbol) -> bool {
    let is_qr = |s: &Symbol| matches!(s.symbol_type(), SymbolType::QrCode | SymbolType::Partial);
    let holds_middle = |code: &Symbol, bounds: Bounds| {
        let x = i64::from(bounds.x) + i64::from(bounds.width / 2);
        let y = i64::from(bounds.y) + i64::from(bounds.height / 2);
        outline_contains(code, x, y)
    };
    // Each holds the middle of the other, unlike a code inside a larger one.
    let same_place = |(a, b): (&Symbol, &Symbol)| match (a.bounds(), b.bounds()) {
        (Some(at), Some(bt)) => holds_middle(b, at) && holds_middle(a, bt),
        (a, _) => a.is_none(),
    };
    is_qr(a)
        && is_qr(b)
        && a.components.len() == b.components.len()
        && (a.data == b.data || !a.components.is_empty())
        && parts(a).zip(parts(b)).all(same_place)
}

/// Whether the middle of a finder region is inside a symbol or one of its
/// components.
fn covers_middle(symbol: &Symbol, region: &FinderRegion) -> bool {
    let x = i64::from(region.x + region.width / 2);
    let y = i64::from(region.y + region.height / 2);
    parts(symbol).any(|s| outline_contains(s, x, y))
}

/// Whether a point is inside the four corners of a QR code.
fn outline_contains(code: &Symbol, x: i64, y: i64) -> bool {
    // The corners are in order around the code.
    let next = code.pts.iter().cycle().skip(1);
    let turns = code.pts.iter().zip(next).map(|(a, b)| {
        let (ax, ay) = (i64::from(a.x), i64::from(a.y));
        (i64::from(b.x) - ax) * (y - ay) - (i64::from(b.y) - ay) * (x - ax)
    });
    !code.pts.is_empty() && (turns.clone().all(|t| t >= 0) || turns.clone().all(|t| t <= 0))
}

/// Whether a finder region and a symbol's bounding box share any area.
fn intersects(region: &FinderRegion, bounds: &Bounds) -> bool {
    let (rx0, ry0) = (region.x as i64, region.y as i64);
    let (rx1, ry1) = (rx0 + region.width as i64, ry0 + region.height as i64);
    let (bx0, by0) = (bounds.x as i64, bounds.y as i64);
    let (bx1, by1) = (bx0 + bounds.width as i64, by0 + bounds.height as i64);
    rx0 < bx1 && bx0 < rx1 && ry0 < by1 && by0 < ry1
}

/// The symbologies a QR-driven retry is allowed to contribute.
fn is_2d(sym: SymbolType) -> bool {
    matches!(sym, SymbolType::QrCode | SymbolType::SqCode)
}

/// Append the retry's symbols that the earlier passes did not already find.
fn merge_symbols(symbols: &mut Vec<Symbol>, retry_symbols: Vec<Symbol>) {
    for sym in retry_symbols {
        if !symbols
            .iter()
            .any(|s| s.symbol_type() == sym.symbol_type() && s.data == sym.data)
        {
            symbols.push(sym);
        }
    }
}

impl Default for Scanner {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Almost any three of these finder patterns look like the corners of a
    /// code, and so do those in each of the region crops.
    #[cfg(feature = "qrcode")]
    #[test]
    fn region_retries_share_one_search_budget() {
        const SIDE: usize = 20;
        const DIM: usize = SIDE * 9;
        let data: Vec<u8> = (0..DIM * DIM)
            .map(|i| {
                let (x, y) = (i % DIM % 9, i / DIM % 9);
                let ring = x.abs_diff(4).max(y.abs_diff(4));
                if ring < 2 || ring == 3 { 0 } else { 255 }
            })
            .collect();
        let config = DecoderConfig::new()
            .enable(crate::config::QrCode)
            .retry_undecoded_regions(true);
        let mut scanner = Scanner::with_config(config);
        let _ = scanner.scan(&mut Image::from_gray(&data, DIM as u32, DIM as u32).unwrap());

        let (spent, limit) = scanner.scanner.qr.spent_and_limit(SIDE * SIDE);
        assert!(spent > 0);
        assert!(spent <= limit, "spent {spent}, over the limit of {limit}");
    }

    #[cfg(feature = "qrcode")]
    #[test]
    fn region_retries_decode_small_inverted_qr() {
        let code = qrcode::QrCode::new(b"hello world 123").unwrap();
        let qr = code
            .render::<image::Luma<u8>>()
            .module_dimensions(4, 4)
            .quiet_zone(true)
            .build();
        let small = image::imageops::resize(&qr, 48, 48, image::imageops::FilterType::Triangle);
        let (w, h) = (800u32, 800u32);
        let mut raw = vec![20u8; (w * h) as usize];
        for y in 0..48 {
            for x in 0..48 {
                raw[(350 + y as usize) * w as usize + (350 + x as usize)] =
                    255 - small.get_pixel(x, y)[0];
            }
        }

        let plain_cfg = DecoderConfig::new()
            .enable(crate::config::QrCode)
            .test_inverted(true);
        let mut plain = Scanner::with_config(plain_cfg);
        let plain_res = plain.scan(&mut Image::from_gray(&raw, w, h).unwrap());
        assert!(plain_res.symbols().is_empty());
        assert!(!plain_res.finder_regions().is_empty());

        let retry_cfg = DecoderConfig::new()
            .enable(crate::config::QrCode)
            .test_inverted(true)
            .retry_undecoded_regions(true);
        let mut retry = Scanner::with_config(retry_cfg);
        let retry_res = retry.scan(&mut Image::from_gray(&raw, w, h).unwrap());
        assert_eq!(retry_res.symbols().len(), 1);
        assert_eq!(retry_res.symbols()[0].data, b"hello world 123");
    }

    /// A page with a small code on a light grey card at (700, 200).
    #[cfg(feature = "qrcode")]
    fn page_with_small_code(page: u8, payload: &[u8]) -> image::GrayImage {
        let card = qrcode::QrCode::new(payload)
            .unwrap()
            .render::<image::Luma<u8>>()
            .module_dimensions(3, 3)
            .dark_color(image::Luma([25]))
            .light_color(image::Luma([212]))
            .build();
        let mut image = image::GrayImage::from_pixel(1920, 1080, image::Luma([page]));
        image::imageops::replace(&mut image, &card, 700, 200);
        image
    }

    #[cfg(feature = "qrcode")]
    #[test]
    fn plain_scan_reads_a_small_code_on_a_dark_or_white_page() {
        for page in [12, 120, 235] {
            let image = page_with_small_code(page, b"https://example.com/page");
            let mut scanner =
                Scanner::with_config(DecoderConfig::new().enable(crate::config::QrCode));
            let result = scanner.scan(&mut Image::from_gray(image.as_raw(), 1920, 1080).unwrap());
            assert_eq!(result.symbols().len(), 1, "page of {page}");
            assert_eq!(result.symbols()[0].data, b"https://example.com/page");
            assert!(result.finder_regions().is_empty(), "page of {page}");
        }
    }

    #[cfg(feature = "qrcode")]
    #[test]
    fn region_retries_follow_a_code_read_with_a_local_mask() {
        let mut image = page_with_small_code(235, b"https://example.com/page");
        let tiny = qrcode::QrCode::new(b"hello world 123")
            .unwrap()
            .render::<image::Luma<u8>>()
            .module_dimensions(4, 4)
            .build();
        let tiny = image::imageops::resize(&tiny, 48, 48, image::imageops::FilterType::Triangle);
        image::imageops::replace(&mut image, &tiny, 1200, 700);
        let mut image = Image::from_gray(image.as_raw(), 1920, 1080).unwrap();

        let plain = Scanner::with_config(DecoderConfig::new().enable(crate::config::QrCode))
            .scan(&mut image);
        assert_eq!(plain.symbols().len(), 1);
        assert_eq!(plain.finder_regions().len(), 1);

        let mut data: Vec<_> = retry_scanner()
            .scan(&mut image)
            .into_iter()
            .map(|symbol| symbol.data)
            .collect();
        data.sort();
        assert_eq!(data, [&b"hello world 123"[..], b"https://example.com/page"]);
    }

    #[cfg(feature = "qrcode")]
    #[test]
    fn inverted_image_is_tried_after_a_code_read_with_a_local_mask() {
        let mut image = page_with_small_code(235, b"https://example.com/page");
        let mut inverted = qrcode::QrCode::new(b"inverted")
            .unwrap()
            .render::<image::Luma<u8>>()
            .module_dimensions(6, 6)
            .build();
        image::imageops::invert(&mut inverted);
        image::imageops::replace(&mut image, &inverted, 1200, 600);

        let config = DecoderConfig::new()
            .enable(crate::config::QrCode)
            .test_inverted(true);
        let mut data: Vec<_> = Scanner::with_config(config)
            .scan(&mut Image::from_gray(image.as_raw(), 1920, 1080).unwrap())
            .into_iter()
            .map(|symbol| symbol.data)
            .collect();
        data.sort();
        assert_eq!(data, [&b"https://example.com/page"[..], b"inverted"]);
    }

    #[cfg(feature = "qrcode")]
    #[test]
    fn downscaling_goes_on_after_a_code_read_with_a_local_mask() {
        const SIDE: u32 = 2400;
        let render = |payload: &[u8], module, dark, light| {
            qrcode::QrCode::new(payload)
                .unwrap()
                .render::<image::Luma<u8>>()
                .module_dimensions(module, module)
                .dark_color(image::Luma([dark]))
                .light_color(image::Luma([light]))
                .build()
        };
        // Halving the image leaves a stripe that hides this code's finders.
        let mut striped = render(b"striped", 32, 30, 235);
        for (_, y, pixel) in striped.enumerate_pixels_mut() {
            let (base, gain) = if y % 8 < 4 { (0.0, 0.45) } else { (110.0, 0.6) };
            pixel[0] = (base + gain * f32::from(pixel[0])) as u8;
        }
        let small = render(b"small", 7, 25, 212);
        let mut page = image::GrayImage::from_pixel(SIDE, SIDE, image::Luma([235]));
        image::imageops::replace(&mut page, &striped, 100, 100);
        image::imageops::replace(&mut page, &small, 1800, 1800);
        let image = Image::from_gray(page.as_raw(), SIDE, SIDE).unwrap();

        let mut scanner = Scanner::with_config(DecoderConfig::new().enable(crate::config::QrCode));
        let mut symbols = Vec::new();
        scanner.retry_downscaled(&image, &mut symbols);
        assert_eq!(scanner.rescanned.len(), 2);
        assert!(symbols.iter().any(|symbol| symbol.data == b"striped"));
        assert_eq!(scanner.local_symbols[0].data, b"small");
    }

    #[cfg(feature = "qrcode")]
    #[test]
    fn smoothing_is_tried_after_a_code_read_with_a_local_mask() {
        let image = page_with_small_code(235, b"https://example.com/page");
        let config = DecoderConfig::new()
            .enable(crate::config::QrCode)
            .retry_smoothed(true);
        let mut scanner = Scanner::with_config(config);
        let result = scanner.scan(&mut Image::from_gray(image.as_raw(), 1920, 1080).unwrap());
        assert_eq!(result.symbols().len(), 1);
        assert!(result.finder_regions().is_empty());
        assert_eq!(scanner.rescanned, [1920 * 1080]);
    }

    fn symbol(symbol_type: SymbolType, data: &[u8], corners: &[(i32, i32)]) -> Symbol {
        let mut symbol = Symbol::new(symbol_type);
        symbol.data = data.to_vec();
        for &(x, y) in corners {
            symbol.add_point(x, y);
        }
        symbol
    }

    #[test]
    fn local_symbols_add_only_new_codes() {
        let square = |x| [(x, 0), (x, 20), (x + 20, 20), (x + 20, 0)];
        let code = |x| symbol(SymbolType::QrCode, b"code", &square(x));
        let mut symbols = vec![code(0)];
        add_local_symbol(&mut symbols, code(2));
        assert_eq!(symbols.len(), 1);
        add_local_symbol(&mut symbols, code(100));
        assert_eq!(symbols.len(), 2);

        // The bounding boxes of these overlap, but not the codes.
        let diamond = |x, y| {
            let corners = [
                (x + 50, y),
                (x, y + 50),
                (x + 50, y + 100),
                (x + 100, y + 50),
            ];
            symbol(SymbolType::QrCode, b"code", &corners)
        };
        let mut symbols = vec![diamond(0, 0)];
        add_local_symbol(&mut symbols, diamond(60, 60));
        assert_eq!(symbols.len(), 2);

        let inner = [(5, 5), (5, 9), (9, 9), (9, 5)];
        let mut symbols = vec![symbol(SymbolType::QrCode, b"code", &inner)];
        add_local_symbol(&mut symbols, code(0));
        assert_eq!(symbols.len(), 2);
        let mut symbols = vec![code(0)];
        add_local_symbol(&mut symbols, symbol(SymbolType::QrCode, b"code", &inner));
        assert_eq!(symbols.len(), 2);

        let group = |symbol_type, data, xs: [Option<i32>; 2]| {
            let mut group = symbol(symbol_type, data, &[]);
            group.components = xs
                .map(|x| match x {
                    Some(x) => symbol(SymbolType::QrCode, b"", &square(x)),
                    None => symbol(SymbolType::Partial, b"", &[]),
                })
                .to_vec();
            group
        };
        let fragment = |x| group(SymbolType::Partial, b"a", [Some(x), None]);
        let whole = |x| group(SymbolType::QrCode, b"ab", [Some(x), Some(x + 100)]);
        let mut symbols = vec![fragment(200)];
        // A retry can shift the corners a little.
        add_local_symbol(&mut symbols, whole(201));
        assert_eq!(symbols.len(), 1);
        assert_eq!(symbols[0].data, b"ab");
        add_local_symbol(&mut symbols, fragment(202));
        assert_eq!(symbols.len(), 1);
        add_local_symbol(&mut symbols, whole(500));
        assert_eq!(symbols.len(), 2);
    }

    #[test]
    fn region_beside_a_rotated_code_is_not_covered() {
        let diamond = symbol(
            SymbolType::QrCode,
            b"",
            &[(50, 0), (0, 50), (50, 100), (100, 50)],
        );
        let region = |x, y| FinderRegion {
            x,
            y,
            width: 10,
            height: 10,
        };
        assert!(covers_middle(&diamond, &region(45, 45)));
        assert!(!covers_middle(&diamond, &region(5, 5)));
    }

    #[cfg(feature = "qrcode")]
    fn retry_scanner() -> Scanner {
        Scanner::with_config(
            DecoderConfig::new()
                .enable(crate::config::QrCode)
                .retry_undecoded_regions(true),
        )
    }

    #[cfg(feature = "qrcode")]
    #[test]
    fn region_rescans_stay_within_the_pixel_limits() {
        // A re-scan may have 4.8 MP in an image of this size.
        let (width, height) = (4000, 3000);
        let blank = vec![255; (width * height) as usize];
        let image = Image::from_gray(&blank, width, height).unwrap();
        // The crop of a region is twice as wide and high.
        let region = |width, height| FinderRegion {
            x: 1000,
            y: 1000,
            width,
            height,
        };
        let regions = vec![
            region(500, 500),
            region(600, 500),
            region(600, 500),
            region(600, 500),
            region(600, 500),
            region(100, 100),
        ];

        let mut scanner = retry_scanner();
        let unresolved = scanner.retry_regions(&image, &mut Vec::new(), regions);
        assert_eq!(unresolved.len(), 6);
        // 3x is over the limit for one re-scan.
        let mut expected = vec![1_000_000, 4_000_000];
        // The largest crop allowed just fits at 2x.
        expected.extend([1_200_000, 4_800_000].repeat(3));
        // With 1 MP left, the fifth region doesn't fit, nor the last at 4x.
        expected.extend([40_000, 160_000, 360_000]);
        assert_eq!(scanner.rescanned, expected);
    }

    #[cfg(feature = "qrcode")]
    #[test]
    fn region_too_large_to_retry_leaves_room_for_others() {
        const SIDE: u32 = 8000;
        let code = qrcode::QrCode::new(b"small code")
            .unwrap()
            .render::<image::Luma<u8>>()
            .module_dimensions(3, 3)
            .build();
        let mut page = image::GrayImage::from_pixel(SIDE, SIDE, image::Luma([255]));
        image::imageops::replace(&mut page, &code, 100, 100);
        let image = Image::from_gray(page.as_raw(), SIDE, SIDE).unwrap();

        // The padded crop of each large region is over the limit for all.
        let large = FinderRegion {
            x: 2500,
            y: 2500,
            width: 2500,
            height: 2500,
        };
        let mut regions = vec![large; 16];
        regions.push(FinderRegion {
            x: 100,
            y: 100,
            width: code.width(),
            height: code.height(),
        });

        let mut symbols = Vec::new();
        let unresolved = retry_scanner().retry_regions(&image, &mut symbols, regions);
        assert_eq!(symbols.len(), 1);
        assert_eq!(unresolved.len(), 16);
    }

    #[cfg(feature = "qrcode")]
    #[test]
    fn region_retries_read_a_code_across_a_shadow_edge() {
        let code = qrcode::QrCode::new(b"https://example.com/shadow")
            .unwrap()
            .render::<image::Luma<u8>>()
            .module_dimensions(5, 5)
            .build();
        let side = code.width();
        let mut page = image::GrayImage::from_pixel(side * 4, side * 4, image::Luma([255]));
        image::imageops::replace(&mut page, &code, side as i64, side as i64);
        // A slanted shadow over part of the code leaves a tenth of the light.
        for (x, y, pixel) in page.enumerate_pixels_mut() {
            let shadow = (((x + y / 3) as f32 - 1.6 * side as f32) / 10.0).clamp(0.0, 1.0);
            let reflected = 60.0 + pixel[0] as f32 * 0.69;
            pixel[0] = (reflected * (1.0 - 0.9 * shadow)) as u8;
        }
        let image = Image::from_gray(page.as_raw(), side * 4, side * 4).unwrap();
        let region = FinderRegion {
            x: side,
            y: side,
            width: side,
            height: side,
        };

        let mut symbols = Vec::new();
        let unresolved = retry_scanner().retry_regions(&image, &mut symbols, vec![region]);
        assert_eq!(symbols.len(), 1);
        assert_eq!(symbols[0].data, b"https://example.com/shadow");
        assert!(unresolved.is_empty());
    }
}
