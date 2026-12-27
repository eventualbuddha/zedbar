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
    /// A code too small to be read with the light of the whole image doesn't
    /// count as found here, since larger ones may still be missing.
    ///
    /// When [`DecoderConfig::retry_smoothed`] is enabled, still no QR or SQ
    /// code has been found, and an undecoded finder region remains, the
    /// image is smoothed with a 3x3 Gaussian and re-scanned once, which
    /// closes the halftone gaps that keep a scanned print from decoding. The
    /// same symbol filter applies.
    pub fn scan(&mut self, image: &mut Image) -> ScanResult {
        let (mut symbols, raw_regions) = self.scanner.scan_image(image.as_mut_image());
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

        // A code read with a local mask leaves its region for the retries.
        finder_regions.retain(|region| {
            !symbols
                .iter()
                .any(|s| is_2d(s.symbol_type()) && covers_middle(s, region))
        });
        ScanResult::new(symbols, finder_regions)
    }

    /// Scan a derived image and add the QR and SQ codes it yields, with
    /// their coordinates carried back to the original frame. Returns whether
    /// it yielded any that is `wanted`.
    ///
    /// The linear decoders are left out: every retry is driven by QR finder
    /// patterns, and a derived image carries no detail they did not already
    /// have at full resolution — only more scan lines across a fragment of
    /// the image, which is how a short read happens. Interleaved 2 of 5 is
    /// the clearest case: any even-length substring of one is itself a valid
    /// symbol.
    fn rescan(
        &mut self,
        derived: &mut Image,
        mapping: Mapping,
        symbols: &mut Vec<Symbol>,
        wanted: impl FnMut(&Symbol) -> bool,
    ) -> bool {
        #[cfg(test)]
        self.rescanned
            .push(u64::from(derived.width()) * u64::from(derived.height()));
        let (mut found, _) = self.scanner.scan_image_2d(derived.as_mut_image());
        for sym in &mut found {
            let components = sym.components.iter_mut().flat_map(|c| &mut c.pts);
            for pt in sym.pts.iter_mut().chain(components) {
                mapping.apply(pt);
            }
        }
        let any_wanted = found.iter().map(wanted).fold(false, |a, b| a | b);
        merge_symbols(symbols, found);
        any_wanted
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
        // A small code read with a local mask says nothing about the others.
        if symbols
            .iter()
            .any(|s| is_2d(s.symbol_type()) && !s.local_mask_only)
        {
            return;
        }
        let before = symbols.len();
        retry(self, image, symbols);
        let recovered: Vec<Bounds> = symbols[before..]
            .iter()
            .flat_map(parts)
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
            let mut decoded = false;
            // The padding may take in a code next to this one, and a code read
            // with a local mask may share the region with another.
            let mut wanted = |s: &Symbol| {
                let in_region = parts(s)
                    .filter_map(Symbol::bounds)
                    .any(|b| intersects(&region, &b));
                decoded |= in_region;
                in_region && !s.local_mask_only
            };
            for scale in SCALES {
                let pixels = crop_area * u64::from(scale * scale);
                if pixels > pixels_left.min(max_rescan_pixels) {
                    break;
                }
                pixels_left -= pixels;
                let mapping = Mapping::upscaled_crop(scale, cx, cy);
                let done = if scale == 1 {
                    self.rescan(&mut crop, mapping, symbols, &mut wanted)
                } else {
                    crop.upscale(scale).is_some_and(|mut enlarged| {
                        self.rescan(&mut enlarged, mapping, symbols, &mut wanted)
                    })
                };
                if done {
                    break;
                }
            }
            if !decoded {
                unresolved.push(region);
            }
        }
        self.scanner.end_qr_regions();

        unresolved
    }

    /// Re-scan the image at half and quarter size, keeping any QR or SQ
    /// codes found. Stops at the first size that decodes one without a local
    /// mask.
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

            let mapping = Mapping::downscaled(scale, offset);
            if self.rescan(&mut smaller, mapping, symbols, |s| !s.local_mask_only) {
                return;
            }
            current = Some(smaller);
        }
    }

    /// Re-scan a smoothed copy of the image, keeping any QR or SQ codes
    /// found. Smoothing keeps the image size, so coordinates carry over.
    fn retry_smoothed(&mut self, image: &Image, symbols: &mut Vec<Symbol>) {
        self.rescan(&mut image.smooth(), Mapping::IDENTITY, symbols, |_| true);
    }
}

/// The symbol and its components. Only the components of a structured-append
/// group have positions.
fn parts(symbol: &Symbol) -> impl Iterator<Item = &Symbol> {
    std::iter::once(symbol).chain(&symbol.components)
}

/// Whether the middle of a finder region is inside a symbol's bounding box.
fn covers_middle(symbol: &Symbol, region: &FinderRegion) -> bool {
    let middle = FinderRegion {
        x: region.x + region.width / 2,
        y: region.y + region.height / 2,
        width: 1,
        height: 1,
    };
    parts(symbol)
        .filter_map(Symbol::bounds)
        .any(|b| intersects(&middle, &b))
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
        match symbols
            .iter_mut()
            .find(|s| s.symbol_type() == sym.symbol_type() && s.data == sym.data)
        {
            Some(known) => known.local_mask_only &= sym.local_mask_only,
            None => symbols.push(sym),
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
        let half = scanner.scan(&mut image.downscale(2).unwrap());
        assert_eq!(half.symbols().len(), 1);
        assert!(half.symbols()[0].local_mask_only);

        // The first scan's reading of the small code changes nothing.
        let mut symbols: Vec<_> = half.into_iter().collect();
        scanner.retry_whole_image(
            &image,
            &mut symbols,
            &mut Vec::new(),
            Scanner::retry_downscaled,
        );
        let mut data: Vec<_> = symbols.into_iter().map(|symbol| symbol.data).collect();
        data.sort();
        assert_eq!(data, [&b"small"[..], b"striped"]);
    }

    #[cfg(feature = "qrcode")]
    #[test]
    fn region_is_enlarged_despite_a_code_in_its_padding() {
        let render = |payload: &[u8], module| {
            qrcode::QrCode::new(payload)
                .unwrap()
                .render::<image::Luma<u8>>()
                .module_dimensions(module, module)
                .build()
        };
        let tiny = image::imageops::resize(
            &render(b"hello world 123", 4),
            48,
            48,
            image::imageops::FilterType::Triangle,
        );
        let mut page = image::GrayImage::from_pixel(800, 800, image::Luma([255]));
        image::imageops::replace(&mut page, &tiny, 300, 300);
        image::imageops::replace(&mut page, &render(b"near", 3), 390, 300);
        let image = Image::from_gray(page.as_raw(), 800, 800).unwrap();
        let region = FinderRegion {
            x: 220,
            y: 270,
            width: 160,
            height: 120,
        };

        let mut symbols = Vec::new();
        let unresolved = retry_scanner().retry_regions(&image, &mut symbols, vec![region]);
        let mut data: Vec<_> = symbols.into_iter().map(|symbol| symbol.data).collect();
        data.sort();
        assert_eq!(data, [&b"hello world 123"[..], b"near"]);
        assert!(unresolved.is_empty());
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

    /// The group's own symbol has no position, only its components do.
    #[cfg(feature = "qrcode")]
    #[test]
    fn region_is_enlarged_despite_a_structured_append_group_in_its_padding() {
        const SIDE: u32 = 3700;
        let group = image::open("examples/test-qr-structured-append.png")
            .unwrap()
            .to_luma8();
        let tiny = qrcode::QrCode::new(b"hello world 123")
            .unwrap()
            .render::<image::Luma<u8>>()
            .module_dimensions(4, 4)
            .build();
        let tiny = image::imageops::resize(&tiny, 48, 48, image::imageops::FilterType::Triangle);
        let (w, h) = (group.width() / 2, group.height() / 2);
        let group = image::imageops::resize(&group, w, h, image::imageops::FilterType::Nearest);
        let mut page = image::GrayImage::from_pixel(SIDE, SIDE, image::Luma([255]));
        image::imageops::replace(&mut page, &group, 0, 0);
        image::imageops::replace(&mut page, &tiny, i64::from(w) + 10, i64::from(h) + 10);
        let image = Image::from_gray(page.as_raw(), SIDE, SIDE).unwrap();
        // The padded crop starts at the top left of the page.
        let region = FinderRegion {
            x: w,
            y: h,
            width: 2 * w,
            height: 2 * h,
        };

        let mut symbols = Vec::new();
        let _ = retry_scanner().retry_regions(&image, &mut symbols, vec![region]);
        assert_eq!(symbols.len(), 2);
        let bounds = symbols[0].components()[0].bounds().unwrap();
        assert!(bounds.x + (bounds.width as i32) < w as i32, "{bounds:?}");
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
