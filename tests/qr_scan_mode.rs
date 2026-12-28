#![cfg(all(feature = "qrcode", feature = "image"))]

use image::{GrayImage, Luma, imageops};
use zedbar::config::*;
use zedbar::{DecoderConfig, Image, Scanner, SymbolType};

fn code(payload: &str, module: u32, light: u8) -> GrayImage {
    qrcode::QrCode::with_error_correction_level(payload, qrcode::EcLevel::Q)
        .unwrap()
        .render::<Luma<u8>>()
        .module_dimensions(module, module)
        .dark_color(Luma([25]))
        .light_color(Luma([light]))
        .build()
}

fn scan(config: DecoderConfig, page: &GrayImage) -> Vec<String> {
    let mut image = Image::from_gray(page.as_raw(), page.width(), page.height()).unwrap();
    let mut data: Vec<_> = Scanner::with_config(config)
        .scan(&mut image)
        .symbols()
        .iter()
        .map(|symbol| symbol.data_string().unwrap().to_owned())
        .collect();
    data.sort();
    data
}

/// Reads no code from scan lines, since there are too few of them.
fn without_lines() -> DecoderConfig {
    DecoderConfig::new()
        .enable(QrCode)
        .scan_density(10_000, 10_000)
}

#[test]
fn a_clear_code_is_read_without_scan_lines() {
    let page = code("clear", 6, 235);
    assert!(scan(without_lines(), &page).is_empty());
    assert_eq!(
        scan(without_lines().qr_scan_mode(QrScanMode::FastFirst), &page),
        ["clear"]
    );
}

#[test]
fn an_inverted_code_is_read_without_scan_lines() {
    let mut page = code("inverted", 6, 235);
    imageops::invert(&mut page);
    let config = without_lines()
        .test_inverted(true)
        .qr_scan_mode(QrScanMode::FastFirst);
    assert_eq!(scan(config, &page), ["inverted"]);
}

#[test]
fn linear_symbologies_turn_the_fast_search_off() {
    let page = code("clear", 6, 235);
    let config = without_lines()
        .enable(Code128)
        .qr_scan_mode(QrScanMode::FastFirst);
    assert!(scan(config, &page).is_empty());
}

#[cfg(feature = "sqcode")]
#[test]
fn an_sq_code_is_read_next_to_a_qr_code_without_scan_lines() {
    let sq = image::open("examples/test-sqcode.png").unwrap().to_luma8();
    let qr = code("clear", 6, 255);
    let size = (sq.width() + qr.width(), sq.height() + qr.height());
    let mut page = GrayImage::from_pixel(size.0, size.1, Luma([255]));
    imageops::replace(&mut page, &sq, 0, 0);
    imageops::replace(&mut page, &qr, 0, i64::from(sq.height()));
    let config = without_lines().enable(SqCode);
    let types = |config| {
        let mut image = Image::from_gray(page.as_raw(), size.0, size.1).unwrap();
        let result = Scanner::with_config(config).scan(&mut image);
        let types: Vec<_> = result.symbols().iter().map(|s| s.symbol_type()).collect();
        types
    };
    assert_eq!(types(config.clone()), [SymbolType::SqCode]);
    let fast = config.qr_scan_mode(QrScanMode::FastFirst);
    assert_eq!(types(fast), [SymbolType::QrCode, SymbolType::SqCode]);
}

#[test]
fn the_full_scan_reads_what_the_fast_search_leaves() {
    let fast = DecoderConfig::new().qr_scan_mode(QrScanMode::FastFirst);
    // The page is too light for a mask of it to show this code.
    let mut page = GrayImage::from_pixel(1920, 1080, Luma([235]));
    imageops::replace(
        &mut page,
        &code("https://example.com/page", 3, 212),
        700,
        200,
    );
    let alone = scan(without_lines().qr_scan_mode(QrScanMode::FastFirst), &page);
    assert!(alone.is_empty(), "{alone:?}");
    assert_eq!(scan(fast, &page), ["https://example.com/page"]);
}

/// A code with a sixth of its pixels flipped, except around its finders. The
/// fast search locates it but does not read it.
fn noisy_code(payload: &str) -> GrayImage {
    const MODULE: u32 = 6;
    let mut noisy = code(payload, MODULE, 235);
    let modules = noisy.width() / MODULE - 8;
    let mut state = 1u32;
    for (x, y, pixel) in noisy.enumerate_pixels_mut() {
        let [u, v] = [x, y].map(|p| (p / MODULE).wrapping_sub(4));
        state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        let near_finder = (u < 9 || u >= modules - 8) && v < 9 || u < 9 && v >= modules - 8;
        if !near_finder && u < modules && v < modules && state >> 16 < 0x2AAA {
            pixel[0] ^= 0xFF;
        }
    }
    noisy
}

#[test]
fn a_leftover_finder_brings_on_the_full_scan() {
    const MODULE: u32 = 3;
    let mut shaded = code("shaded", MODULE, 235);
    let side = shaded.width();
    for (x, y, pixel) in shaded.enumerate_pixels_mut() {
        // Too dark around two of the finders for a mask of the page to show them.
        let [near, far] = [x.min(y), x.max(y)];
        if near < 12 * MODULE && far >= side - 12 * MODULE && pixel[0] == 235 {
            pixel[0] = 205;
        }
    }
    let mut page = GrayImage::from_pixel(1920, 1080, Luma([235]));
    imageops::replace(&mut page, &shaded, 700, 200);
    imageops::replace(&mut page, &code("clear", 6, 235), 100, 100);
    let fast = DecoderConfig::new().qr_scan_mode(QrScanMode::FastFirst);
    assert_eq!(scan(fast, &page), ["clear", "shaded"]);
}

#[test]
fn the_full_scan_keeps_what_the_fast_search_read() {
    let mut page = GrayImage::from_pixel(1000, 500, Luma([235]));
    imageops::replace(&mut page, &noisy_code("noisy"), 100, 100);
    imageops::replace(&mut page, &code("clear", 6, 235), 600, 100);
    let fast = without_lines().qr_scan_mode(QrScanMode::FastFirst);
    assert_eq!(scan(fast, &page), ["clear", "noisy"]);
}

#[test]
fn an_unread_code_inside_another_brings_on_the_full_scan() {
    let mut page =
        qrcode::QrCode::with_version("outer", qrcode::Version::Normal(6), qrcode::EcLevel::H)
            .unwrap()
            .render::<Luma<u8>>()
            .module_dimensions(16, 16)
            .build();
    let inner = noisy_code("inner");
    let at = i64::from((page.width() - inner.width()) / 2);
    imageops::replace(&mut page, &inner, at, at);
    let fast = DecoderConfig::new().qr_scan_mode(QrScanMode::FastFirst);
    assert_eq!(scan(fast, &page), ["inner", "outer"]);
}

#[test]
fn a_missing_part_of_a_group_brings_on_the_full_scan() {
    let group = image::open("examples/test-qr-structured-append.png")
        .unwrap()
        .to_luma8();
    let mut page = GrayImage::from_pixel(1920, 1080, Luma([235]));
    let (width, height) = group.dimensions();
    let clear = imageops::crop_imm(&group, 0, 0, width * 2 / 3, height).to_image();
    imageops::replace(&mut page, &clear, 100, 100);
    // Too faint for a mask of the page to show.
    let last = imageops::crop_imm(&group, width * 2 / 3, 0, width / 3, height).to_image();
    let mut last = imageops::resize(&last, width / 9, height / 3, imageops::FilterType::Triangle);
    for pixel in last.pixels_mut() {
        pixel[0] = 25 + (u32::from(pixel[0]) * 187 / 255) as u8;
    }
    imageops::replace(&mut page, &last, 1300, 600);

    let fast = DecoderConfig::new().qr_scan_mode(QrScanMode::FastFirst);
    let mut image = Image::from_gray(page.as_raw(), 1920, 1080).unwrap();
    let result = Scanner::with_config(fast).scan(&mut image);
    let types: Vec<_> = result.symbols().iter().map(|s| s.symbol_type()).collect();
    assert_eq!(types, [SymbolType::QrCode]);
    assert_eq!(result.symbols()[0].components().len(), 3);
}

#[test]
fn nothing_is_read_with_qr_codes_disabled() {
    let page = code("clear", 6, 235);
    let config = without_lines()
        .qr_scan_mode(QrScanMode::FastFirst)
        .disable(QrCode);
    assert!(scan(config, &page).is_empty());
}

#[test]
fn a_fast_search_carries_nothing_over_to_the_next() {
    let mut scanner =
        Scanner::with_config(DecoderConfig::new().qr_scan_mode(QrScanMode::FastFirst));
    let mut unreadable = code("clear", 6, 235);
    imageops::replace(
        &mut unreadable,
        &GrayImage::from_pixel(80, 80, Luma([235])),
        80,
        80,
    );
    let clear = code("clear", 6, 235);
    for (page, reads) in [(&unreadable, 0), (&clear, 1), (&unreadable, 0), (&clear, 1)] {
        let mut image = Image::from_gray(page.as_raw(), page.width(), page.height()).unwrap();
        let result = scanner.scan(&mut image);
        assert_eq!(result.symbols().len(), reads);
        assert_eq!(result.finder_regions().is_empty(), reads == 1);
    }
}

#[test]
fn an_image_without_codes_is_scanned() {
    let fast = DecoderConfig::new().qr_scan_mode(QrScanMode::FastFirst);
    for (width, height) in [
        (0, 0),
        (0, 50),
        (50, 0),
        (1, 1),
        (1, 50),
        (50, 1),
        (300, 200),
    ] {
        let page = GrayImage::from_pixel(width, height, Luma([128]));
        assert!(scan(fast.clone(), &page).is_empty());
    }
}
