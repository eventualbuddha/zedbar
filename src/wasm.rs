//! WebAssembly bindings for the zedbar barcode scanner.

use wasm_bindgen::prelude::*;

use crate::SymbolType;
use crate::config::DecoderConfig;
use crate::image::Image;
use crate::scanner::Scanner;
use crate::symbol::Symbol;

#[cfg(feature = "image")]
use image;

/// Options for barcode scanning.
///
/// All fields are optional and default to sensible values when omitted.
///
/// This is a class, not a plain object literal: construct it with `new` and
/// assign the properties you want.
///
/// ```js
/// // Use defaults (every supported symbology, retry enabled):
/// const results = scanGrayscale(data, width, height);
///
/// // Disable automatic retry of small QR codes:
/// const options = new ScanOptions();
/// options.retryUndecodedRegions = false;
/// const results = scanGrayscale(data, width, height, options);
///
/// // Restrict to QR codes only:
/// const options = new ScanOptions();
/// options.symbologies = ["QR-Code"];
/// const results = scanGrayscale(data, width, height, options);
/// ```
#[wasm_bindgen]
#[derive(Default)]
pub struct ScanOptions {
    retry_undecoded_regions: Option<bool>,
    retry_downscaled: Option<bool>,
    retry_smoothed: Option<bool>,
    symbologies: Option<Vec<String>>,
}

#[wasm_bindgen]
impl ScanOptions {
    /// Create a new options object with defaults.
    #[wasm_bindgen(constructor)]
    pub fn new() -> Self {
        Self::default()
    }

    /// Whether to automatically retry undecoded QR finder regions by
    /// cropping and upscaling them. Default: `true`.
    #[wasm_bindgen(setter, js_name = "retryUndecodedRegions")]
    pub fn set_retry_undecoded_regions(&mut self, value: bool) {
        self.retry_undecoded_regions = Some(value);
    }

    /// Whether to re-scan a large image at half and quarter size when no
    /// QR code decodes at full resolution, which recovers codes in photos
    /// of screens. Default: `true`.
    #[wasm_bindgen(setter, js_name = "retryDownscaled")]
    pub fn set_retry_downscaled(&mut self, value: bool) {
        self.retry_downscaled = Some(value);
    }

    /// Whether to re-scan a smoothed copy of the image when no QR code
    /// decodes, which recovers codes in scans of halftone prints.
    /// Default: `true`.
    #[wasm_bindgen(setter, js_name = "retrySmoothed")]
    pub fn set_retry_smoothed(&mut self, value: bool) {
        self.retry_smoothed = Some(value);
    }

    /// Restrict scanning to the listed symbologies. When omitted, every
    /// supported symbology is enabled.
    ///
    /// Names match the `symbolType` field on decode results: `"QR-Code"`,
    /// `"SQ-Code"`, `"EAN-13"`, `"EAN-8"`, `"EAN-2"`, `"EAN-5"`,
    /// `"UPC-A"`, `"UPC-E"`, `"ISBN-10"`, `"ISBN-13"`, `"I2/5"`,
    /// `"DataBar"`, `"DataBar-Exp"`, `"Codabar"`, `"CODE-39"`,
    /// `"CODE-93"`, `"CODE-128"`.
    #[wasm_bindgen(setter, js_name = "symbologies")]
    pub fn set_symbologies(&mut self, value: Vec<String>) {
        self.symbologies = Some(value);
    }
}

// Non-wasm helpers
impl ScanOptions {
    const DEFAULT_RETRY: bool = true;

    fn retry(&self) -> bool {
        self.retry_undecoded_regions.unwrap_or(Self::DEFAULT_RETRY)
    }

    fn retry_downscaled(&self) -> bool {
        self.retry_downscaled.unwrap_or(Self::DEFAULT_RETRY)
    }

    fn retry_smoothed(&self) -> bool {
        self.retry_smoothed.unwrap_or(Self::DEFAULT_RETRY)
    }
}

/// A 2D pixel coordinate in image space.
#[wasm_bindgen]
#[derive(Clone, Copy)]
pub struct Point {
    x: i32,
    y: i32,
}

#[wasm_bindgen]
impl Point {
    #[wasm_bindgen(getter)]
    pub fn x(&self) -> i32 {
        self.x
    }

    #[wasm_bindgen(getter)]
    pub fn y(&self) -> i32 {
        self.y
    }
}

/// Axis-aligned bounding rectangle of a decoded symbol in image
/// coordinates. `width` and `height` are reported as `max - min` of the
/// recorded points (i.e. the horizontal and vertical extent between the
/// outermost points), not as a pixel count.
#[wasm_bindgen]
#[derive(Clone, Copy)]
pub struct Bounds {
    x: i32,
    y: i32,
    width: u32,
    height: u32,
}

#[wasm_bindgen]
impl Bounds {
    #[wasm_bindgen(getter)]
    pub fn x(&self) -> i32 {
        self.x
    }

    #[wasm_bindgen(getter)]
    pub fn y(&self) -> i32 {
        self.y
    }

    #[wasm_bindgen(getter)]
    pub fn width(&self) -> u32 {
        self.width
    }

    #[wasm_bindgen(getter)]
    pub fn height(&self) -> u32 {
        self.height
    }
}

/// How a QR code was encoded.
#[wasm_bindgen]
#[derive(Clone)]
pub struct QrMetadata {
    inner: crate::QrMetadata,
}

#[wasm_bindgen]
impl QrMetadata {
    /// The version, 1 to 40. A code is `17 + 4 * version` modules on a side.
    #[wasm_bindgen(getter)]
    pub fn version(&self) -> u8 {
        self.inner.version
    }

    /// The error correction level: `"L"`, `"M"`, `"Q"` or `"H"`.
    #[wasm_bindgen(getter, js_name = "errorCorrection")]
    pub fn error_correction(&self) -> String {
        self.inner.error_correction.to_string()
    }

    /// The data segments, in order.
    #[wasm_bindgen(getter)]
    pub fn segments(&self) -> Vec<QrSegment> {
        self.inner
            .segments
            .iter()
            .map(|segment| QrSegment {
                inner: segment.clone(),
            })
            .collect()
    }
}

/// A run of data in a QR code that uses one input mode.
#[wasm_bindgen]
pub struct QrSegment {
    inner: crate::QrSegment,
}

#[wasm_bindgen]
impl QrSegment {
    /// The input mode: `"numeric"`, `"alphanumeric"`, `"byte"` or `"kanji"`.
    #[wasm_bindgen(getter)]
    pub fn mode(&self) -> String {
        self.inner.mode.to_string()
    }

    /// The ECI designator in force, such as 26 for UTF-8, or `undefined` if
    /// the code declared none. In a structured-append group it carries over
    /// from earlier codes, so a missing one may have changed it unseen.
    #[wasm_bindgen(getter)]
    pub fn eci(&self) -> Option<u32> {
        self.inner.eci
    }

    /// The bytes before any charset conversion: ASCII characters in the
    /// numeric and alphanumeric modes, and Shift-JIS in kanji mode.
    #[wasm_bindgen(getter)]
    pub fn data(&self) -> Vec<u8> {
        self.inner.data.clone()
    }
}

/// A decoded barcode/QR code result.
#[wasm_bindgen]
#[derive(Clone)]
pub struct DecodeResult {
    symbol_type: String,
    data: Vec<u8>,
    text: Option<String>,
    points: Vec<Point>,
    bounds: Option<Bounds>,
    qr_metadata: Option<QrMetadata>,
    components: Vec<DecodeResult>,
}

impl From<&Symbol> for DecodeResult {
    fn from(s: &Symbol) -> Self {
        Self {
            symbol_type: s.symbol_type().to_string(),
            data: s.raw_data().unwrap_or(s.data()).to_vec(),
            text: s.data_string().map(|t| t.to_string()),
            points: s
                .points()
                .iter()
                .map(|p| Point { x: p.x, y: p.y })
                .collect(),
            bounds: s.bounds().map(|b| Bounds {
                x: b.x,
                y: b.y,
                width: b.width,
                height: b.height,
            }),
            qr_metadata: s.qr_metadata().map(|qr| QrMetadata { inner: qr.clone() }),
            components: s.components().iter().map(Self::from).collect(),
        }
    }
}

#[wasm_bindgen]
impl DecodeResult {
    /// The barcode format name (e.g. "QR-Code", "EAN-13").
    ///
    /// `"Partial"` means something was read but not a whole symbol — a
    /// structured-append QR group with at least one of its codes missing from
    /// the image. Its `data` is the parts that were found, joined with a NUL
    /// byte wherever an absent part belongs.
    #[wasm_bindgen(getter, js_name = "symbolType")]
    pub fn symbol_type(&self) -> String {
        self.symbol_type.clone()
    }

    /// Raw decoded bytes.
    ///
    /// For QR codes these are the original bytes as encoded in the barcode,
    /// before any text encoding conversion. For SQ codes they are the sampled
    /// bit matrix, which is all that symbology decodes to.
    #[wasm_bindgen(getter)]
    pub fn data(&self) -> Vec<u8> {
        self.data.clone()
    }

    /// Decoded data as text, or null if not decodable as text.
    ///
    /// For QR codes, the text is produced by detecting the encoding (UTF-8,
    /// Shift-JIS, Windows-1252, etc.) and converting to a UTF-8 string.
    /// For linear barcodes, the data is always ASCII text.
    ///
    /// SQ codes have no data layer, so their payload is arbitrary binary and
    /// this is null unless those bytes happen to be valid UTF-8. Use
    /// [`data`](Self::data) for them, and encode it yourself if you want the
    /// base64 form zbar reports.
    #[wasm_bindgen(getter)]
    pub fn text(&self) -> Option<String> {
        self.text.clone()
    }

    /// The recorded position points of this symbol in image coordinates.
    ///
    /// For QR codes, this is the four corner points of the QR's bounding
    /// rectangle (in implementation-defined order). For linear barcodes,
    /// this is one or more touchpoints accumulated as the symbol was
    /// scanned. Empty if no points were recorded.
    #[wasm_bindgen(getter)]
    pub fn points(&self) -> Vec<Point> {
        self.points.clone()
    }

    /// The axis-aligned bounding rectangle of this symbol's recorded
    /// points, or `null` if no points were recorded.
    #[wasm_bindgen(getter)]
    pub fn bounds(&self) -> Option<Bounds> {
        self.bounds
    }

    /// How a QR code was encoded, or `undefined` for other symbologies and
    /// for a structured-append QR group, whose `components` each have their
    /// own.
    #[wasm_bindgen(getter, js_name = "qrMetadata")]
    pub fn qr_metadata(&self) -> Option<QrMetadata> {
        self.qr_metadata.clone()
    }

    /// The symbols that make up a composite one, such as the codes of a
    /// structured-append QR group in order, with a `"Partial"` placeholder
    /// where codes are missing. Empty for an ordinary symbol.
    ///
    /// The codes of a QR group have no `data` or `text` of their own.
    #[wasm_bindgen(getter)]
    pub fn components(&self) -> Vec<DecodeResult> {
        self.components.clone()
    }
}

fn build_scanner(options: Option<ScanOptions>) -> Result<Scanner, JsValue> {
    let options = options.unwrap_or_default();
    let mut config = match &options.symbologies {
        Some(syms) => {
            let mut cfg = DecoderConfig::new();
            for name in syms {
                let sym: SymbolType =
                    name.parse()
                        .map_err(|e: crate::symbol::ParseSymbolTypeError| {
                            JsValue::from_str(&e.to_string())
                        })?;
                cfg = cfg.enable_type(sym);
            }
            cfg
        }
        None => DecoderConfig::all(),
    };
    config = config
        .retry_undecoded_regions(options.retry())
        .retry_downscaled(options.retry_downscaled())
        .retry_smoothed(options.retry_smoothed());
    Ok(Scanner::with_config(config))
}

/// Scan grayscale image data for barcodes and QR codes.
///
/// `data` must be an array of 8-bit grayscale pixel values,
/// row-major, with dimensions `width` x `height`.
///
/// Returns an array of `DecodeResult` objects.
#[wasm_bindgen(js_name = "scanGrayscale")]
pub fn scan_grayscale(
    data: &[u8],
    width: u32,
    height: u32,
    options: Option<ScanOptions>,
) -> Result<Vec<DecodeResult>, JsValue> {
    let mut image =
        Image::from_gray(data, width, height).map_err(|e| JsValue::from_str(&format!("{e:?}")))?;

    let mut scanner = build_scanner(options)?;
    let symbols = scanner.scan(&mut image);

    Ok(symbols.iter().map(DecodeResult::from).collect())
}

/// Scan an encoded image (PNG, JPEG, BMP, WebP) for barcodes and QR codes.
///
/// `bytes` should contain the raw bytes of an image file in one of the
/// supported formats: PNG, JPEG, BMP, or WebP.
///
/// The image will be automatically decoded and converted to grayscale
/// before scanning.
///
/// Returns an array of `DecodeResult` objects.
#[wasm_bindgen(js_name = "scanImageBytes")]
pub fn scan_image_bytes(
    bytes: &[u8],
    options: Option<ScanOptions>,
) -> Result<Vec<DecodeResult>, JsValue> {
    // Decode the image using the image crate
    let img = image::load_from_memory(bytes)
        .map_err(|e| JsValue::from_str(&format!("Failed to decode image: {}", e)))?;

    // Convert to grayscale, compositing transparency over white so that a
    // barcode drawn on a transparent background is not flattened to black.
    let zedbar_img = Image::from_dynamic(&img)
        .map_err(|e| JsValue::from_str(&format!("Failed to convert image: {e}")))?;

    scan_grayscale(
        zedbar_img.data(),
        zedbar_img.width(),
        zedbar_img.height(),
        options,
    )
}
