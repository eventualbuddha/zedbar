//! Instruction counts for whole scans, measured under Valgrind with gungraun.
//!
//! The `setup` functions load and convert the images, which gungraun leaves
//! out of the counts.

use std::hint::black_box;

use gungraun::prelude::*;
use zedbar::config::QrCode;
use zedbar::{DecoderConfig, Image, Scanner};

/// Set by `scripts/bench-compare.sh`, so that both revisions scan the same files.
const EXAMPLES: &str = match option_env!("BENCH_EXAMPLES_DIR") {
    Some(dir) => dir,
    None => concat!(env!("CARGO_MANIFEST_DIR"), "/../../examples"),
};

fn load(name: &str) -> Image {
    let img = image::open(format!("{EXAMPLES}/{name}"))
        .unwrap()
        .to_luma8();
    Image::from_gray(img.as_raw(), img.width(), img.height()).unwrap()
}

fn all(name: &str) -> (Scanner, Image) {
    (Scanner::new(), load(name))
}

fn qr_only(name: &str) -> (Scanner, Image) {
    let config = DecoderConfig::new().enable(QrCode);
    (Scanner::with_config(config), load(name))
}

fn with_retries(config: DecoderConfig, name: &str) -> (Scanner, Image) {
    let config = config
        .retry_undecoded_regions(true)
        .retry_downscaled(true)
        .retry_smoothed(true);
    (Scanner::with_config(config), load(name))
}

fn qr_retries(name: &str) -> (Scanner, Image) {
    with_retries(DecoderConfig::new().enable(QrCode), name)
}

fn all_retries(name: &str) -> (Scanner, Image) {
    with_retries(DecoderConfig::all(), name)
}

/// Finder patterns that never form a code, tiled `side` by `side` at one pixel
/// per module, so that nearly all the work is failed decode attempts. The
/// search is cubic in the number of patterns, so keep `side` small.
fn tiled_finders(side: usize) -> (Scanner, Image) {
    let dim = side * 9;
    let data: Vec<u8> = (0..dim * dim)
        .map(|i| {
            let (x, y) = (i % dim % 9, i / dim % 9);
            let ring = x.abs_diff(4).max(y.abs_diff(4));
            if ring < 2 || ring == 3 { 0 } else { 255 }
        })
        .collect();
    let config = DecoderConfig::new().enable(QrCode);
    let image = Image::from_gray(&data, dim as u32, dim as u32).unwrap();
    (Scanner::with_config(config), image)
}

#[library_benchmark]
#[bench::all_qr(args = ("test-qr.png"), setup = all)]
#[bench::all_ean13(args = ("test-ean13.png"), setup = all)]
#[bench::all_code128(args = ("test-code128.png"), setup = all)]
#[bench::all_databar(args = ("test-databar-exp.png"), setup = all)]
#[bench::qr_large(args = ("pixel-wifi-sharing-qr-code.png"), setup = qr_only)]
#[bench::qr_low_contrast(args = ("qr-code-low-contrast.png"), setup = qr_only)]
#[bench::qr_140_codes(args = ("qr-code-140-grid02.jpg"), setup = qr_only)]
#[bench::qr_version_40(args = ("test-qr-version40.png"), setup = qr_only)]
#[bench::retry_tiny_modules(args = ("qr-code-tiny-modules.png"), setup = qr_retries)]
#[bench::retry_halftone(args = ("qr-code-halftone-print-small.jpg"), setup = qr_retries)]
#[bench::retry_all_symbologies(args = ("qr-code-halftone-print-small.jpg"), setup = all_retries)]
#[bench::qr_tiled_finders(args = (5), setup = tiled_finders)]
fn scan((mut scanner, mut image): (Scanner, Image)) -> usize {
    black_box(scanner.scan(black_box(&mut image))).len()
}

library_benchmark_group!(name = scans, benchmarks = [scan]);

main!(library_benchmark_groups = scans);
