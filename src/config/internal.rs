//! Internal optimized configuration storage
//!
//! This module provides an efficient, idiomatic Rust representation of configuration
//! optimized for fast runtime access without C compatibility constraints.

use super::DecoderConfig;
#[cfg(feature = "qrcode")]
use super::QrScanMode;
use crate::SymbolType;

/// One slot per possible `SymbolType` discriminant, of which `Code128` is the largest.
const SYMBOLOGY_SLOTS: usize = SymbolType::Code128 as usize + 1;

/// Optimized internal storage for decoder configuration
///
/// Uses idiomatic Rust data structures for clarity and maintainability.
/// The configuration is immutable after creation for thread-safety.
#[derive(Debug, Clone)]
pub(crate) struct DecoderState {
    /// Per-symbology configuration indexed by `SymbolType` discriminant. A flat
    /// table because `is_enabled` runs several times per scanned edge.
    symbologies: [SymbologyConfig; SYMBOLOGY_SLOTS],

    /// Scanner-level configuration
    pub(crate) scanner: ScannerConfig,
}

/// Configuration for a single symbology
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct SymbologyConfig {
    /// Is this symbology enabled?
    pub(crate) enabled: bool,

    /// Checksum configuration
    pub(crate) checksum: ChecksumConfig,

    /// Length limits (None if not applicable)
    pub(crate) length_limits: Option<LengthLimits>,
}

/// Checksum configuration options
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct ChecksumConfig {
    /// Validate checksum during decoding
    pub(crate) add_check: bool,

    /// Include checksum digit in decoded output
    pub(crate) emit_check: bool,
}

/// Length limit constraints for variable-length symbologies
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct LengthLimits {
    pub(crate) min: u32,
    pub(crate) max: u32,
}

/// Scanner-level configuration
#[derive(Debug, Clone, Copy)]
pub(crate) struct ScannerConfig {
    /// Enable position tracking
    pub(crate) position_tracking: bool,

    /// Test inverted images
    pub(crate) test_inverted: bool,

    /// Horizontal scan density
    pub(crate) x_density: u32,

    /// Vertical scan density
    pub(crate) y_density: u32,

    /// The QR scan mode in effect: `Standard` if any symbology needs the scan lines
    #[cfg(feature = "qrcode")]
    pub(crate) qr_scan_mode: QrScanMode,
}

impl Default for ScannerConfig {
    fn default() -> Self {
        Self {
            position_tracking: true,
            test_inverted: false,
            x_density: 1,
            y_density: 1,
            #[cfg(feature = "qrcode")]
            qr_scan_mode: QrScanMode::Standard,
        }
    }
}

impl Default for DecoderState {
    /// Internal default: kitchen-sink configuration. Used as the
    /// `..Default::default()` placeholder in [`ImageScanner::with_config`];
    /// the `config` field is always overwritten before the scanner is used.
    fn default() -> Self {
        (&DecoderConfig::all()).into()
    }
}

impl From<&DecoderConfig> for DecoderState {
    fn from(config: &DecoderConfig) -> Self {
        let mut symbologies = [SymbologyConfig::default(); SYMBOLOGY_SLOTS];

        for &sym in &config.enabled {
            symbologies[sym as usize].enabled = true;
        }
        for (&sym, &(add_check, emit_check)) in &config.checksum_flags {
            symbologies[sym as usize].checksum = ChecksumConfig {
                add_check,
                emit_check,
            };
        }
        for (&sym, &(min, max)) in &config.length_limits {
            symbologies[sym as usize].length_limits = Some(LengthLimits { min, max });
        }

        Self {
            symbologies,
            scanner: ScannerConfig {
                position_tracking: config.position_tracking,
                test_inverted: config.test_inverted,
                x_density: config.x_density,
                y_density: config.y_density,
                #[cfg(feature = "qrcode")]
                qr_scan_mode: if config.can_scan_fast_first() {
                    config.qr_scan_mode
                } else {
                    QrScanMode::Standard
                },
            },
        }
    }
}

impl DecoderState {
    /// Check if a symbology is enabled
    pub(crate) fn is_enabled(&self, sym: SymbolType) -> bool {
        self.get(sym).enabled
    }

    /// Get configuration for a symbology
    pub(crate) fn get(&self, sym: SymbolType) -> &SymbologyConfig {
        &self.symbologies[sym as usize]
    }

    /// Check if any EAN/UPC symbology is enabled
    pub(crate) fn ean_enabled(&self) -> bool {
        [
            SymbolType::Ean2,
            SymbolType::Ean5,
            SymbolType::Ean8,
            SymbolType::Ean13,
            SymbolType::Upca,
            SymbolType::Upce,
            SymbolType::Isbn10,
            SymbolType::Isbn13,
        ]
        .iter()
        .any(|&sym| self.is_enabled(sym))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_default_state() {
        let state = DecoderState::default();
        assert!(state.is_enabled(SymbolType::Ean13));
        assert!(state.is_enabled(SymbolType::Code39));
        assert!(state.scanner.position_tracking);
        assert_eq!(state.scanner.x_density, 1);
        assert_eq!(state.scanner.y_density, 1);
    }

    #[test]
    fn test_symbology_config() {
        use crate::config::{Code39, DecoderConfig};

        let config = DecoderConfig::new()
            .enable(Code39)
            .set_length_limits(Code39, 4, 20)
            .set_checksum(Code39, true, false);

        let state: DecoderState = (&config).into();

        let code39_config = state.get(SymbolType::Code39);
        assert!(code39_config.enabled);
        assert_eq!(
            code39_config.length_limits,
            Some(LengthLimits { min: 4, max: 20 })
        );
        assert!(code39_config.checksum.add_check);
        assert!(!code39_config.checksum.emit_check);
    }

    #[test]
    fn test_ean_enabled() {
        use crate::config::{Code39, Code128, Ean13};

        // Default config has EAN enabled
        let state = DecoderState::default();
        assert!(state.ean_enabled());

        let state: DecoderState = (&DecoderConfig::new().enable(Code39).enable(Code128)).into();
        assert!(!state.ean_enabled());

        let state: DecoderState = (&DecoderConfig::new().enable(Ean13)).into();
        assert!(state.ean_enabled());
    }

    #[test]
    fn test_scanner_config() {
        let config = DecoderConfig::new()
            .position_tracking(false)
            .test_inverted(true)
            .scan_density(2, 3);

        let state: DecoderState = (&config).into();

        assert!(!state.scanner.position_tracking);
        assert!(state.scanner.test_inverted);
        assert_eq!(state.scanner.x_density, 2);
        assert_eq!(state.scanner.y_density, 3);
    }
}
