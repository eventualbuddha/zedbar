# zedbar

A pure Rust implementation of barcode scanning, based on the [ZBar bar code reader](https://github.com/mchehab/zbar) C library.

This is a port of the ZBar library to Rust, providing barcode detection and decoding capabilities with a type-safe, idiomatic Rust API.

## Features

- **Multiple Barcode Formats**: QR Code, EAN-13, EAN-8, EAN-2, EAN-5, UPC-A, UPC-E, ISBN-10, ISBN-13, Code 128, Code 93, Code 39, Codabar, Interleaved 2 of 5, DataBar (RSS), DataBar Expanded, SQCode
- **Pure Rust**: No C dependencies, fully memory-safe implementation
- **Type-Safe Configuration**: Compile-time validated configuration API
- **Command-line Tool**: `zedbarimg` utility for scanning images from the command line
- **Position Tracking**: Optional tracking of barcode positions in images
- **Inverted Image Support**: Can detect barcodes in inverted images

## Installation

```bash
cargo add zedbar
```

### Cargo Features

By default, all symbologies are enabled. You can selectively enable only the ones you need to reduce compile time and binary size:

```bash
cargo add zedbar --no-default-features --features qrcode,ean
```

#### Symbology Features

- `qrcode` - QR Code 2D barcode
- `sqcode` - SQ Code 2D barcode
- `ean` - EAN-8, EAN-13, EAN-2, EAN-5, UPC-A, UPC-E, ISBN-10, ISBN-13
- `code128` - Code 128
- `code39` - Code 39
- `code93` - Code 93
- `codabar` - Codabar
- `databar` - GS1 DataBar (RSS) and DataBar Expanded
- `i25` - Interleaved 2 of 5

#### Optional Dependencies

**Heavy dependencies (tied to features):**

- `encoding_rs`, `reed-solomon`, `rand`, `rand_chacha` - Required for QR code decoding (enabled with `qrcode` feature)
- `image` - Image format loading (PNG, JPEG, etc.) - needed for tests and the `zedbarimg` binary
- `clap` - Command-line parsing (needed for the `zedbarimg` binary)
- `wasm-bindgen`, `getrandom` - JavaScript bindings (enabled with the `wasm` feature, which is off by default and builds the [npm package](npm/README.md))

**Note:** 1D barcode decoders (EAN, Code39, Code128, etc.) have **zero external dependencies**!

The `default` feature enables all symbologies plus optional dependencies:

```toml
default = ["qrcode", "sqcode", "ean", "code128", "code39", "code93", "codabar", "databar", "i25", "image", "clap"]
```

#### Minimal Library

For the absolute minimal build with zero external dependencies (1D barcodes only):

```bash
cargo add zedbar --no-default-features --features ean
```

For QR codes only (with necessary dependencies):

```bash
cargo add zedbar --no-default-features --features qrcode
```

Note: Disabling a feature at compile-time means that symbology will not be compiled into the binary at all, which is different from disabling it via runtime configuration.

## Usage

### Library

```rust
use zedbar::{Image, Scanner};

// Load an image and convert it for scanning
let img = image::open("barcode.png")?;
let mut img = Image::from_dynamic(&img)?;

// Create scanner and scan image
let mut scanner = Scanner::new();
let symbols = scanner.scan(&mut img);

// Process decoded symbols
for symbol in symbols {
    println!("{:?}: {}", symbol.symbol_type(), symbol.data_string().unwrap_or(""));
}
```

`Image::from_dynamic` (available with the `image` feature) composites any
transparency over white before converting to grayscale. Prefer it over
`img.to_luma8()`: a barcode drawn in black on a transparent background — the
usual shape of one rendered from SVG — loses its alpha in a direct conversion
and becomes black on black. If you already hold grayscale pixels, pass them
straight to `Image::from_gray(data, width, height)`.

### Locating a Symbol in the Image

Each symbol records the image-coordinate points where it was detected,
which lets you draw a box around the decode or crop the source image.

```rust
for symbol in symbols {
    // QR codes record the four corners of their bounding rectangle;
    // linear barcodes record per-scan touchpoints.
    for point in symbol.points() {
        println!("  point at ({}, {})", point.x, point.y);
    }

    // Or, the axis-aligned bounding box of all those points:
    if let Some(b) = symbol.bounds() {
        println!("  bounds: {}×{} at ({}, {})", b.width, b.height, b.x, b.y);
    }
}
```

`bounds()` returns the AABB of `points()`, with `width` and `height`
reported as `max - min` of the recorded points (the extent between the
outermost points), not as a pixel count. Both return empty / `None` for
symbols that did not record any points.

### How a QR Code Was Encoded

`qr_metadata()` reports a QR code's version, error correction level, and
segments, each with its input mode, ECI designator and raw bytes:

```rust
for symbol in symbols {
    if let Some(qr) = symbol.qr_metadata() {
        println!("version {}, level {}", qr.version, qr.error_correction);
        for segment in &qr.segments {
            println!("  {}, ECI {:?}: {:?}", segment.mode, segment.eci, segment.data);
        }
    }
}
```

A byte segment whose `eci` is `None` did not name its charset, so `data()`
holds a guess. For a structured-append group, call `qr_metadata()` on each of
its `components()`.

### Choosing Symbologies

`DecoderConfig::new()` starts **empty** — opt in to each symbology you need:

```rust
use zedbar::config::*;
use zedbar::{DecoderConfig, Scanner};

let config = DecoderConfig::new()
    .enable(QrCode)
    .enable(Ean13);

let mut scanner = Scanner::with_config(config);
```

For exploratory use ("just scan whatever's there"), `DecoderConfig::all()`
or `Scanner::new()` enables every supported symbology in one call.

### Advanced Configuration

```rust
use zedbar::config::*;
use zedbar::{DecoderConfig, Scanner};

let config = DecoderConfig::new()
    .enable(QrCode)
    .enable(Ean13)
    .set_length_limits(Code39, 4, 20)  // also enables Code39
    .test_inverted(true)               // Try inverted image if no symbols found
    .retry_undecoded_regions(true)     // Crop+upscale small QR codes automatically
    .retry_downscaled(true)            // Re-scan large images at half/quarter size
    .retry_smoothed(true)              // Re-scan a smoothed copy of halftone scans
    .scan_density(2, 2);               // Scan every 2nd line (faster)

let mut scanner = Scanner::with_config(config);
```

The per-symbology setters (`set_length_limits`, `set_checksum`,
`set_uncertainty`) auto-enable the symbology they target — if you've
already mentioned a symbology by name, it's on.

### Faster QR-Only Scans

If you only need QR codes, `QrScanMode::FastFirst` looks for them in a
black-and-white copy of the image first, and skips the slower standard scan if
that reads every code it finds:

```rust
use zedbar::config::*;
use zedbar::{DecoderConfig, Scanner};

let config = DecoderConfig::new().qr_scan_mode(QrScanMode::FastFirst);
let mut scanner = Scanner::with_config(config);
```

When that works, a photo typically scans more than three times as fast. Other
photos get the standard scan too and take about as long as before, but a blank or
nearly blank page can take several times longer. A faint code can be missed when a
clearer one is in the same image. Enabling a linear symbology turns the fast
search off, since those need the standard scan anyway.

### Small QR Codes in Large Images

When a QR code is too small relative to the image (e.g. a QR code on a scanned page),
the scanner reports undecoded finder regions. You can handle these manually, or enable
automatic retry:

```rust
use zedbar::config::*;
use zedbar::{DecoderConfig, Scanner, Image};

// Option 1: Automatic retry. Each undecoded region is cropped, upscaled and
// rescanned, and any QR or SQ code recovered from it joins the results with
// its coordinates mapped back to the original image.
let config = DecoderConfig::new()
    .enable(QrCode)
    .retry_undecoded_regions(true);
let mut scanner = Scanner::with_config(config);
let result = scanner.scan(&mut img);

// Option 2: Manual control via finder_regions(), which reports one entry per
// cluster of finder patterns that did not yield a symbol.
let mut scanner = Scanner::new();
let result = scanner.scan(&mut img);
for region in result.finder_regions() {
    let pad = region.width.max(region.height) / 2;
    let x = region.x.saturating_sub(pad);
    let y = region.y.saturating_sub(pad);
    let w = (region.width + 2 * pad).min(img.width() - x);
    let h = (region.height + 2 * pad).min(img.height() - y);
    if let Some(mut upscaled) = img.crop(x, y, w, h).and_then(|c| c.upscale(4)) {
        let retry = scanner.scan(&mut upscaled);
        // process retry.symbols()...
    }
}
```

With automatic retry, the regions left in `finder_regions()` are the ones the
retry could not resolve.

### Photos of Screens

A phone photo of a QR code on a display carries the screen's pixel grid as a
stripe a few pixels wide. At full resolution that stripe breaks every scan line
running across it, so no finder pattern is found even though the code is large
and sharp. Averaging the image down removes the stripe:

```rust
use zedbar::config::*;
use zedbar::{DecoderConfig, Scanner, Image};

// Option 1: Automatic retry. When no QR code decodes, the image is box-filtered
// to half and then quarter size and rescanned, each step as long as the shorter
// side is still at least 1024px, with coordinates mapped back to the original.
let config = DecoderConfig::new()
    .enable(QrCode)
    .retry_downscaled(true);
let mut scanner = Scanner::with_config(config);
let result = scanner.scan(&mut img);

// Option 2: Manual control. `downscale(2)` averages a 4x4 window at every
// other pixel, which a plain 2x2 average would not do well enough.
if let Some(mut half) = img.downscale(2) {
    let retry = scanner.scan(&mut half);
    // Output pixel (x, y) is centered on source pixel (2x + 2, 2y + 2).
}
```

### Scans of Printed Codes

A scan or photocopy of a printed QR code renders each dark module as a
halftone of specks and gaps a pixel or two across. At full resolution those gaps
split every finder-pattern run, so the code is located but never decoded. A
small blur closes the gaps without merging modules:

```rust
use zedbar::config::*;
use zedbar::{DecoderConfig, Scanner, Image};

// Option 1: Automatic retry. When finder patterns were found but no QR code
// decodes, the image is smoothed with a 3x3 Gaussian and rescanned once. The
// size is unchanged, so coordinates need no mapping.
let config = DecoderConfig::new()
    .enable(QrCode)
    .retry_smoothed(true);
let mut scanner = Scanner::with_config(config);
let result = scanner.scan(&mut img);

// Option 2: Manual control.
let mut smoothed = img.smooth();
let retry = scanner.scan(&mut smoothed);
```

### Command-line Tool

`zedbarimg` scans one or more image files and prints what it finds, in the
manner of ZBar's `zbarimg`:

```bash
cargo install zedbar
zedbarimg barcode.png qrcode.jpg
```

`--quiet` prints only the decoded data, `--raw` leaves it unconverted by any
charset, `--metadata` adds how each QR code was encoded, and `--disable-all` plus the `--enable-*` flags narrow the scan to
chosen symbologies. `zedbarimg --help` lists them all.

From a checkout of this repository, where the test images live:

```bash
# Install the binary from the working tree
cargo install --path .
zedbarimg examples/test-qr.png

# Or run it without installing. Use --release: a debug build carries
# overflow checks and no optimization, and scans far slower.
cargo run --release --bin zedbarimg -- examples/test-ean13.png
```

### JavaScript

The same scanner is published to npm as [`zedbar`](https://www.npmjs.com/package/zedbar),
compiled to WebAssembly, with its own `zedbarimg` command. See
[npm/README.md](npm/README.md).

## Testing

```bash
cargo test
```

## Benchmarks

Comprehensive benchmarks comparing this library with rqrr, rxing, and the original C zbar library are available:

```bash
# Compare with rqrr (default)
cargo bench

# Compare with all libraries (requires optional dependencies)
cargo bench --features bench_zbar_c,bench_rxing
```

See [benches/README.md](benches/README.md) for detailed benchmark documentation and results.

## Credits

### Original ZBar Library

This project is based on the [ZBar bar code reader](https://github.com/mchehab/zbar) library:

- Original C implementation: Copyright (C) 2007-2010 Jeff Brown <spadix@users.sourceforge.net>
- QR code decoder components: Copyright (C) 2008-2009 Timothy B. Terriberry (<tterribe@xiph.org>)
- SQCode decoder: Copyright (C) 2018 Javier Serrano Polo <javier@jasp.net>
- Current C library maintenance: Mauro Carvalho Chehab and contributors

The original ZBar library is licensed under LGPL 2.1 or later.

### Rust Port

This Rust implementation preserves the algorithms and structure of the original C library while providing a safe, idiomatic Rust API.

## Alternatives

If this library doesn't meet your needs, consider these alternatives:

### Rust Libraries

- **[rqrr](https://crates.io/crates/rqrr)** - Pure Rust QR code reader with a different algorithm. Fast and reliable for QR codes specifically, but only supports QR codes.
- **[bardecoder](https://crates.io/crates/bardecoder)** - Another Rust barcode decoder supporting various 1D formats.
- **[rxing](https://crates.io/crates/rxing)** - Rust port of ZXing (Zebra Crossing) library, supports many formats.
- **[quircs](https://crates.io/crates/quircs)** - Pure Rust port of the quirc QR code library.

### C/C++ Libraries (via FFI)

- **[ZBar](https://github.com/mchehab/zbar)** - The original C library this project is based on. Mature and well-tested.
- **[ZXing](https://github.com/zxing/zxing)** - Popular Java library with C++ port available.
- **[ZBar-lite](https://github.com/xantares/zbar-lite)** - Lightweight fork of ZBar.

### Choosing an Alternative

- **For QR codes only**: Consider `rqrr` - it's fast, pure Rust, and has a simpler API.
- **For maximum format support**: The original ZBar C library or ZXing are very mature.
- **For pure Rust with broad format support**: This library (`zedbar`) or `rxing`.
- **For C bindings to ZBar**: Use `zbar-rust` which provides FFI bindings to the original C library.

## License

LGPL 3.0 or later - See [LICENSE](LICENSE) for details.

This library is licensed under the GNU Lesser General Public License v3.0 or later, consistent with the original ZBar library's licensing.
