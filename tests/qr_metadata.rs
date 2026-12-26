//! `Symbol::qr_metadata` reports how a QR code was encoded.

#![cfg(all(feature = "qrcode", feature = "image"))]

use qrcode::bits::Bits;
use qrcode::{Color, EcLevel, QrCode, Version};
use zedbar::config::QrCode as Qr;
use zedbar::symbol::Symbol;
use zedbar::{DecoderConfig, Image, QrErrorCorrection, QrMode, Scanner, SymbolType};

fn scan(mut image: Image) -> Vec<Symbol> {
    let config = DecoderConfig::new().enable(Qr);
    Scanner::with_config(config).scan(&mut image).into_symbols()
}

fn scan_code(code: &QrCode) -> Symbol {
    const SCALE: usize = 4;
    const QUIET: usize = 4;
    let modules = code.width();
    let side = (modules + 2 * QUIET) * SCALE;
    let pixels: Vec<u8> = (0..side * side)
        .map(|i| {
            let x = (i % side / SCALE).wrapping_sub(QUIET);
            let y = (i / side / SCALE).wrapping_sub(QUIET);
            let dark = x < modules && y < modules && code[(x, y)] == Color::Dark;
            if dark { 0 } else { 255 }
        })
        .collect();
    let image = Image::from_gray(&pixels, side as u32, side as u32).unwrap();
    let mut symbols = scan(image);
    assert_eq!(symbols.len(), 1);
    symbols.remove(0)
}

fn load(path: &str) -> Image {
    Image::from_dynamic(&image::open(path).unwrap()).unwrap()
}

#[test]
fn reports_version_and_error_correction() {
    for (level, expected) in [
        (EcLevel::L, QrErrorCorrection::L),
        (EcLevel::M, QrErrorCorrection::M),
        (EcLevel::Q, QrErrorCorrection::Q),
        (EcLevel::H, QrErrorCorrection::H),
    ] {
        for version in [1, 7, 27, 40] {
            let code = QrCode::with_version(b"123", Version::Normal(version), level).unwrap();
            let symbol = scan_code(&code);
            let qr = symbol.qr_metadata().unwrap();
            assert_eq!(i16::from(qr.version), version);
            assert_eq!(qr.error_correction, expected);
        }
    }
}

#[test]
fn reports_each_segment_with_the_eci_in_force() {
    let mut bits = Bits::new(Version::Normal(5));
    bits.push_numeric_data(b"0123").unwrap();
    bits.push_byte_data(b"plain").unwrap();
    bits.push_eci_designator(26).unwrap();
    bits.push_byte_data("é".as_bytes()).unwrap();
    bits.push_alphanumeric_data(b"A-1").unwrap();
    // A designator without a known charset.
    bits.push_eci_designator(899).unwrap();
    bits.push_byte_data(b"x").unwrap();
    bits.push_eci_designator(20).unwrap();
    bits.push_kanji_data(b"\x93\x5f").unwrap();
    bits.push_terminator(EcLevel::M).unwrap();
    let symbol = scan_code(&QrCode::with_bits(bits, EcLevel::M).unwrap());

    let segments: Vec<_> = symbol
        .qr_metadata()
        .unwrap()
        .segments
        .iter()
        .map(|s| (s.mode, s.eci, s.data.as_slice()))
        .collect();
    assert_eq!(
        segments,
        [
            (QrMode::Numeric, None, b"0123".as_slice()),
            (QrMode::Byte, None, b"plain"),
            (QrMode::Byte, Some(26), "é".as_bytes()),
            (QrMode::Alphanumeric, Some(26), b"A-1"),
            (QrMode::Byte, Some(899), b"x"),
            (QrMode::Kanji, Some(20), b"\x93\x5f"),
        ]
    );
}

#[test]
fn structured_append_codes_have_their_own() {
    let symbols = scan(load("examples/test-qr-structured-append-gap.png"));
    let [group] = symbols.as_slice() else {
        panic!("expected one group");
    };
    assert_eq!(group.qr_metadata(), None);
    for part in group.components() {
        let missing = part.symbol_type() == SymbolType::Partial;
        assert_eq!(part.qr_metadata().is_none(), missing);
    }
}
