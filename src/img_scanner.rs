use std::mem::swap;

use crate::{
    Result, SymbolType,
    color::Color,
    config::{DecoderConfig, internal::DecoderState},
    decoder::DECODE_WINDOW,
    image_data::ImageData,
    img_scanner_config::ImageScannerConfig,
    symbol::{Orientation, Symbol},
};

#[cfg(feature = "codabar")]
use crate::decoder::CodabarDecoder;
#[cfg(feature = "code39")]
use crate::decoder::Code39Decoder;
#[cfg(feature = "code93")]
use crate::decoder::Code93Decoder;
#[cfg(feature = "code128")]
use crate::decoder::Code128Decoder;
#[cfg(feature = "databar")]
use crate::decoder::DatabarDecoder;
#[cfg(feature = "i25")]
use crate::decoder::I25Decoder;
#[cfg(feature = "qrcode")]
use crate::{config::QrScanMode, decoder::QrFinder};

#[cfg(feature = "qrcode")]
use crate::finder::find_qr;
#[cfg(feature = "qrcode")]
use crate::qrcode::qrdec::QrReader;
#[cfg(feature = "sqcode")]
use crate::sqcode::SqReader;

#[cfg(feature = "codabar")]
use crate::decoders::codabar::decode_codabar;
#[cfg(feature = "code39")]
use crate::decoders::code39::decode_code39;
#[cfg(feature = "code93")]
use crate::decoders::code93::decode_code93;
#[cfg(feature = "code128")]
use crate::decoders::code128::decode_code128;
#[cfg(feature = "databar")]
use crate::decoders::databar::decode_databar;
#[cfg(feature = "ean")]
use crate::decoders::ean::{EanDecoder, decode_ean};
#[cfg(feature = "i25")]
use crate::decoders::i25::decode_i25;

// QR Code finder precision constant
const QR_FINDER_SUBPREC: i32 = 2;

use crate::decoder::BBox;

// QR_FIXED macro: ((((v) << 1) + (rnd)) << (QR_FINDER_SUBPREC - 1))
fn qr_fixed(v: i32, rnd: i32) -> u32 {
    (((v as u32) << 1) + (rnd as u32)) << (QR_FINDER_SUBPREC - 1)
}

/// Whether the 2nd differential crosses zero between the two samples, which is
/// the first local min/max of the intensity signal and so a candidate edge.
///
/// The test is deliberately asymmetric: a zero at the *current* sample counts,
/// but a zero at the *previous* one does not. That is not an oversight — when
/// `y2_2` is zero the crossing was already reported one sample earlier, where
/// it was the current sample and matched the `y2_1 == 0` arm. Accepting it
/// again here would fire twice for a single crossing.
///
/// zbar writes this as `!y2_1 || ((y2_1 > 0) ? y2_2 < 0 : y2_2 > 0)`.
fn is_second_differential_crossing(y2_1: i32, y2_2: i32) -> bool {
    if y2_1 == 0 {
        true
    } else if y2_1 > 0 {
        y2_2 < 0
    } else {
        y2_2 > 0
    }
}

/// Counts the pixels at the start of `line` that equal `pixel`.
fn run_length(line: &[u8], pixel: u8) -> usize {
    let (chunks, _) = line.as_chunks::<16>();
    let whole = 16 * chunks.iter().take_while(|&&c| c == [pixel; 16]).count();
    whole + line[whole..].iter().take_while(|&&p| p == pixel).count()
}

/// How many columns the vertical pass copies out of the image at a time.
const COLUMN_BATCH: usize = 16;

/// Copies every `step`th column from `x` on into `columns`, one after another.
///
/// Reading a batch of columns row by row, in square blocks, touches far fewer
/// cache lines than walking down each column in turn.
fn read_columns(data: &[u8], width: usize, x: usize, step: usize, columns: &mut [u8]) {
    let height = data.len() / width;
    let remaining = (width - x).div_ceil(step);
    let mut block = [[0u8; COLUMN_BATCH]; COLUMN_BATCH];
    for (rows, y) in data
        .chunks(width * COLUMN_BATCH)
        .zip((0..).step_by(COLUMN_BATCH))
    {
        for (row, out) in rows.chunks_exact(width).zip(&mut block) {
            if step == 1 && x + COLUMN_BATCH <= width {
                out.copy_from_slice(&row[x..x + COLUMN_BATCH]);
            } else {
                for (pixel, out) in row[x..].iter().step_by(step).zip(out) {
                    *out = *pixel;
                }
            }
        }
        let filled = rows.len() / width;
        for (i, column) in columns.chunks_exact_mut(height).take(remaining).enumerate() {
            for (row, out) in block.iter().zip(&mut column[y..y + filled]) {
                *out = row[i];
            }
        }
    }
}

// Scanner constants from line_scanner.rs
const ZBAR_FIXED: i32 = 5;
const ROUND: u32 = 1 << (ZBAR_FIXED - 1); // 16
const ZBAR_SCANNER_THRESH_FADE: u32 = 8;
const ZBAR_SCANNER_THRESH_MIN: u32 = 4;
const EWMA_WEIGHT: u32 = 25;
const THRESH_INIT: u32 = 14;

// Decoder constants from decoder.rs
pub(crate) const BUFFER_MIN: usize = 0x20;
pub(crate) const BUFFER_MAX: usize = 0x100;

/// image scanner state
pub(crate) struct ImageScanner {
    /// Scanner state fields (formerly zbar_scanner_t)
    y1_min_thresh: u32,
    x: u32,
    y1_sign: i32,
    y1_thresh: u32,
    cur_edge: u32,
    last_edge: u32,
    width: u32,

    /// Decoder state fields (formerly zbar_decoder_t)
    pub(crate) idx: u8,
    pub(crate) w: [u32; DECODE_WINDOW],
    pub(crate) type_: SymbolType,
    pub(crate) lock: SymbolType,
    pub(crate) modifiers: u32,
    pub(crate) direction: i32,
    pub(crate) s6: u32,

    // Buffer management
    buffer: Vec<u8>,

    // Decoder configuration
    pub(crate) config: DecoderState,

    // Symbology-specific decoders
    #[cfg(feature = "ean")]
    pub(crate) ean: EanDecoder,
    #[cfg(feature = "i25")]
    pub(crate) i25: I25Decoder,
    #[cfg(feature = "databar")]
    pub(crate) databar: DatabarDecoder,
    #[cfg(feature = "codabar")]
    pub(crate) codabar: CodabarDecoder,
    #[cfg(feature = "code39")]
    pub(crate) code39: Code39Decoder,
    #[cfg(feature = "code93")]
    pub(crate) code93: Code93Decoder,
    #[cfg(feature = "code128")]
    pub(crate) code128: Code128Decoder,
    #[cfg(feature = "qrcode")]
    pub(crate) qrf: QrFinder,

    /// QR Code 2D reader
    #[cfg(feature = "qrcode")]
    pub(crate) qr: QrReader,
    /// SQ Code 2D reader
    #[cfg(feature = "sqcode")]
    sq: SqReader,

    /// current scan direction
    dx: i32,
    dy: i32,
    du: i32,
    umin: i32,
    v: i32,

    /// previous decode results
    syms: Vec<Symbol>,

    /// Bounding box of QR finder lines from the last scan (x, y, w, h) in
    /// pixel coordinates. Computed before decode consumes the lines.
    #[cfg(feature = "qrcode")]
    last_qr_finder_regions: Vec<BBox>,

    /// Whether the linear decoders see the edges, as they do except in retries.
    decode_linear: bool,

    /// Type-safe scanner configuration
    scanner_config: ImageScannerConfig,
}

impl Default for ImageScanner {
    /// Create a new image scanner
    ///
    /// Allocates and initializes a new image scanner instance with default configuration.
    ///
    /// # Returns
    /// Pointer to new scanner or null on allocation failure
    fn default() -> Self {
        let mut scanner = Self {
            // Scanner fields
            y1_min_thresh: ZBAR_SCANNER_THRESH_MIN,
            x: 0,
            y1_sign: 0,
            y1_thresh: 0,
            cur_edge: 0,
            last_edge: 0,
            width: 0,

            // Decoder fields
            idx: 0,
            w: Default::default(),
            type_: SymbolType::default(),
            lock: SymbolType::default(),
            modifiers: 0,
            direction: 0,
            s6: 0,
            buffer: Vec::with_capacity(BUFFER_MIN),
            config: DecoderState::default(),
            #[cfg(feature = "ean")]
            ean: EanDecoder::default(),
            #[cfg(feature = "i25")]
            i25: I25Decoder::default(),
            #[cfg(feature = "databar")]
            databar: DatabarDecoder::default(),
            #[cfg(feature = "codabar")]
            codabar: CodabarDecoder::default(),
            #[cfg(feature = "code39")]
            code39: Code39Decoder::default(),
            #[cfg(feature = "code93")]
            code93: Code93Decoder::default(),
            #[cfg(feature = "code128")]
            code128: Code128Decoder::default(),
            #[cfg(feature = "qrcode")]
            qrf: QrFinder::default(),

            // Scanner-specific fields
            #[cfg(feature = "qrcode")]
            qr: QrReader::default(),
            #[cfg(feature = "sqcode")]
            sq: SqReader::default(),
            dx: 0,
            dy: 0,
            du: 0,
            umin: 0,
            v: 0,
            syms: vec![],
            #[cfg(feature = "qrcode")]
            last_qr_finder_regions: Vec::new(),
            decode_linear: true,
            scanner_config: ImageScannerConfig::default(),
        };

        scanner.sync_config_to_decoders();
        scanner.decoder_reset();

        scanner
    }
}

impl ImageScanner {
    /// Create a new image scanner with custom configuration
    ///
    /// This constructor accepts a type-safe `DecoderConfig` and creates a scanner
    /// configured according to those settings.
    ///
    /// # Arguments
    /// * `config` - The decoder configuration to use
    ///
    /// # Returns
    /// A new image scanner instance configured as specified
    pub(crate) fn with_config(config: DecoderConfig) -> Self {
        let decoder_state: DecoderState = (&config).into();

        let scanner_config = ImageScannerConfig {
            position_tracking: decoder_state.scanner.position_tracking,
            test_inverted: decoder_state.scanner.test_inverted,
            x_density: decoder_state.scanner.x_density,
            y_density: decoder_state.scanner.y_density,
            ean_composite: decoder_state.is_enabled(SymbolType::Composite),
        };

        let mut scanner = Self {
            config: decoder_state,
            scanner_config,
            ..Default::default()
        };

        scanner.sync_config_to_decoders();
        scanner.decoder_reset();

        scanner
    }

    /// Add a symbol to the scanner's symbol set
    ///
    /// # Arguments
    /// * `sym` - The symbol to add
    pub(crate) fn add_symbol(&mut self, sym: Symbol) {
        self.syms.push(sym);
    }

    pub(crate) fn find_duplicate_symbol(
        &mut self,
        symbol_type: SymbolType,
        data: &[u8],
    ) -> Option<&mut Symbol> {
        self.syms
            .iter_mut()
            .find(|sym| sym.symbol_type() == symbol_type && sym.data == data)
    }

    /// Get the width of the most recent bar or space
    pub(crate) fn width(&self) -> u32 {
        self.width
    }

    /// Calculate the current threshold for edge detection
    ///
    /// Implements adaptive threshold calculation that slowly fades back to minimum.
    /// This helps with noise rejection while maintaining sensitivity.
    pub(crate) fn calc_thresh(&mut self) -> u32 {
        // threshold 1st to improve noise rejection
        let thresh = self.y1_thresh;

        if thresh <= self.y1_min_thresh || self.width == 0 {
            return self.y1_min_thresh;
        }

        // slowly return threshold to min
        let dx = (self.x << ZBAR_FIXED) - self.last_edge;
        let mut t = thresh as u64 * dx as u64;
        t /= self.width as u64;
        t /= ZBAR_SCANNER_THRESH_FADE as u64;

        if thresh > t as u32 {
            let new_thresh = thresh - t as u32;
            if new_thresh > self.y1_min_thresh {
                return new_thresh;
            }
        }

        self.y1_thresh = self.y1_min_thresh;
        self.y1_min_thresh
    }

    /// Flush the scanner state
    pub(crate) fn scanner_flush(&mut self) -> SymbolType {
        if self.y1_sign == 0 {
            return SymbolType::None;
        }

        let x = (self.x << ZBAR_FIXED) + ROUND;

        if self.cur_edge != x || self.y1_sign > 0 {
            let edge = self.process_edge();
            self.cur_edge = x;
            self.y1_sign = -self.y1_sign;
            return edge;
        }

        self.y1_sign = 0;
        self.width = 0;
        self.decode_width(0)
    }

    /// Start a new scan
    pub(crate) fn new_scan(&mut self) -> SymbolType {
        let mut edge = SymbolType::None;

        while self.y1_sign != 0 {
            let tmp = self.scanner_flush();
            if tmp > edge {
                edge = tmp;
            }
        }

        // reset scanner and associated decoder
        self.x = 0;
        self.y1_sign = 0;
        self.y1_thresh = self.y1_min_thresh;
        self.cur_edge = 0;
        self.last_edge = 0;
        self.width = 0;

        self.decoder_new_scan();
        edge
    }

    /// Scans one line of pixels for edges, passing each to the decoders.
    fn scan_line(&mut self, line: &[u8]) {
        let Some(&first) = line.first() else {
            return;
        };

        // The moving average at the last three pixels, most recent first.
        let mut y0_1 = i32::from(first);
        let mut y0_2 = y0_1;
        let mut y0_3 = y0_1;

        let mut x = 0;
        while x < line.len() {
            let y0_0 = y0_1 + (((i32::from(line[x]) - y0_1) * EWMA_WEIGHT as i32) >> ZBAR_FIXED);

            // Once the average has settled, more of the same pixel leaves it
            // where it is and cannot make an edge.
            if y0_0 == y0_1 && y0_1 == y0_2 && y0_2 == y0_3 {
                x += run_length(&line[x..], line[x]);
                continue;
            }

            // 1st differential @ x-1
            let mut y1_1 = y0_1 - y0_2;
            let y1_2 = y0_2 - y0_3;
            if y1_1.abs() < y1_2.abs() && ((y1_1 >= 0) == (y1_2 >= 0)) {
                y1_1 = y1_2;
            }

            // 2nd differentials @ x-1 & x-2
            let y2_1 = y0_0 - (y0_1 * 2) + y0_2;
            let y2_2 = y0_1 - (y0_2 * 2) + y0_3;

            // 2nd zero-crossing is 1st local min/max - could be edge. The
            // adaptive threshold is never below the minimum, so the cheap
            // comparison settles most pixels without computing it.
            if y1_1.unsigned_abs() >= self.y1_min_thresh
                && is_second_differential_crossing(y2_1, y2_2)
            {
                self.x = x as u32;
                self.process_crossing(y1_1, y2_1, y2_2);
            }

            (y0_1, y0_2, y0_3) = (y0_0, y0_1, y0_2);
            x += 1;
        }
        self.x = line.len() as u32;
    }

    /// Handles a possible edge at the current position.
    fn process_crossing(&mut self, y1_1: i32, y2_1: i32, y2_2: i32) {
        if self.calc_thresh() > y1_1.unsigned_abs() {
            return;
        }

        // check for 1st sign change
        let y1_rev = if self.y1_sign > 0 { y1_1 < 0 } else { y1_1 > 0 };

        if y1_rev {
            // intensity change reversal - finalize previous edge
            self.process_edge();
        }

        if y1_rev || (self.y1_sign.abs() < y1_1.abs()) {
            self.y1_sign = y1_1;

            // adaptive thresholding
            // start at multiple of new min/max
            self.y1_thresh = (y1_1.unsigned_abs() * THRESH_INIT + ROUND) >> ZBAR_FIXED;
            if self.y1_thresh < self.y1_min_thresh {
                self.y1_thresh = self.y1_min_thresh;
            }

            // update current edge
            let d = y2_1 - y2_2;
            self.cur_edge = 1 << ZBAR_FIXED;
            if d == 0 {
                self.cur_edge >>= 1;
            } else if y2_1 != 0 {
                // interpolate zero crossing
                self.cur_edge -= (((y2_1 << ZBAR_FIXED) + 1) / d) as u32;
            }
            self.cur_edge += self.x << ZBAR_FIXED;
        }
    }

    /// Flush scanner pipeline and start new scan
    ///
    /// This function flushes the scanner pipeline twice and then starts a new scan.
    /// It's typically called at quiet borders to reset the scanner state.
    pub(crate) fn quiet_border(&mut self) {
        // Flush scanner pipeline twice
        self.scanner_flush();
        self.scanner_flush();

        // Start new scan
        self.new_scan();
    }

    /// Get the interpolated position of the last edge
    pub(crate) fn get_edge(&self, offset: u32, prec: i32) -> u32 {
        let edge = self
            .last_edge
            .wrapping_sub(offset)
            .wrapping_sub(1 << ZBAR_FIXED)
            .wrapping_sub(ROUND);
        let prec = ZBAR_FIXED - prec;

        match prec {
            1.. => edge >> prec,
            0 => edge,
            _ => edge << (-prec),
        }
    }

    /// Process an edge and pass the width to the decoder
    ///
    /// This function is called when an edge (transition) is detected.
    /// It calculates the width of the element and passes it to the decoder.
    fn process_edge(&mut self) -> SymbolType {
        if self.y1_sign == 0 {
            self.last_edge = (1 << ZBAR_FIXED) + ROUND;
            self.cur_edge = (1 << ZBAR_FIXED) + ROUND;
        } else if self.last_edge == 0 {
            self.last_edge = self.cur_edge;
        }

        self.width = self.cur_edge - self.last_edge;
        self.last_edge = self.cur_edge;

        // pass to decoder
        let width = self.width;
        self.decode_width(width)
    }

    // ========================================================================
    // Decoder methods (formerly zbar_decoder_t)
    // ========================================================================

    /// Sync EAN enable flag from configuration
    fn sync_config_to_decoders(&mut self) {
        #[cfg(feature = "ean")]
        {
            self.ean.enable = self.config.ean_enabled();
        }
    }

    pub(crate) fn color(&self) -> Color {
        self.idx.into()
    }

    /// Get width of a specific element from the decoder's history window
    pub(crate) fn get_width(&self, offset: u8) -> u32 {
        self.w[((self.idx as usize).wrapping_sub(offset as usize)) & (DECODE_WINDOW - 1)]
    }

    /// Get the combined width of two consecutive elements
    pub(crate) fn pair_width(&self, offset: u8) -> u32 {
        self.get_width(offset) + self.get_width(offset + 1)
    }

    /// Calculate sum of n consecutive element widths
    pub(crate) fn calc_s(&self, mut offset: u8, mut n: u8) -> u32 {
        let mut s = 0;
        while n > 0 {
            s += self.get_width(offset);
            offset += 1;
            n -= 1;
        }
        s
    }

    /// Resize the decoder's data buffer if needed
    pub(crate) fn set_buffer_capacity(&mut self, len: usize) -> Result<(), ()> {
        if len <= BUFFER_MIN {
            return Ok(());
        }
        let current_alloc = self.buffer_capacity();
        if len < current_alloc {
            return Ok(());
        }
        if len > BUFFER_MAX {
            return Err(());
        }

        self.buffer.reserve_exact(len - current_alloc);
        Ok(())
    }

    pub(crate) fn buffer_capacity(&self) -> usize {
        self.buffer.capacity()
    }

    pub(crate) fn set_buffer_len(&mut self, len: usize) {
        debug_assert!(len <= self.buffer_capacity());
        self.buffer.resize(len, 0);
    }

    pub(crate) fn buffer_mut_slice(&mut self, len: usize) -> Result<&mut [u8], ()> {
        if len > BUFFER_MAX {
            return Err(());
        }

        self.buffer.resize(len, 0);
        Ok(&mut self.buffer[..len])
    }

    pub(crate) fn buffer_slice(&self) -> &[u8] {
        &self.buffer
    }

    /// Take ownership of the decode buffer, leaving an empty one behind.
    ///
    /// For decoders that need to grow the buffer while post-processing:
    /// [`Self::buffer_mut_slice`] resizes on every call, so it would truncate
    /// away that growth. Pair with [`Self::put_buffer`].
    pub(crate) fn take_buffer(&mut self) -> Vec<u8> {
        std::mem::take(&mut self.buffer)
    }

    /// Restore a buffer taken with [`Self::take_buffer`].
    pub(crate) fn put_buffer(&mut self, buffer: Vec<u8>) {
        self.buffer = buffer;
    }

    pub(crate) fn write_buffer_byte(&mut self, pos: usize, value: u8) -> Result<(), ()> {
        self.buffer_mut_slice(pos + 1)?[pos] = value;
        Ok(())
    }

    pub(crate) fn truncate_buffer(&mut self, len: usize) {
        self.buffer.truncate(len);
    }

    pub(crate) fn is_enabled(&self, sym: SymbolType) -> bool {
        self.config.is_enabled(sym)
    }

    pub(crate) fn should_emit_checksum(&self, sym: SymbolType) -> bool {
        self.config.get(sym).checksum.emit_check
    }

    pub(crate) fn should_validate_checksum(&self, sym: SymbolType) -> bool {
        self.config.get(sym).checksum.add_check
    }

    pub(crate) fn get_length_limits(&self, sym: SymbolType) -> Option<(u32, u32)> {
        self.config.get(sym).length_limits.map(|l| (l.min, l.max))
    }

    /// Reset decoder to initial state
    pub(crate) fn decoder_reset(&mut self) {
        self.idx = 0;
        self.w.fill(0);
        self.type_ = SymbolType::None;
        self.lock = SymbolType::None;
        self.modifiers = 0;
        self.direction = 0;
        self.s6 = 0;
        self.set_buffer_len(0);

        #[cfg(feature = "ean")]
        self.ean.reset();
        #[cfg(feature = "i25")]
        self.i25.reset();
        #[cfg(feature = "databar")]
        self.databar.reset();
        #[cfg(feature = "codabar")]
        self.codabar.reset();
        #[cfg(feature = "code39")]
        self.code39.reset();
        #[cfg(feature = "code93")]
        self.code93.reset();
        #[cfg(feature = "code128")]
        self.code128.reset();
        #[cfg(feature = "qrcode")]
        self.qrf.reset();
    }

    /// Mark start of a new scan pass (decoder-specific)
    pub(crate) fn decoder_new_scan(&mut self) {
        self.w.fill(0);
        self.lock = SymbolType::None;
        self.idx = 0;
        self.s6 = 0;

        #[cfg(feature = "ean")]
        self.ean.new_scan();
        #[cfg(feature = "i25")]
        self.i25.reset();
        // Only a soft reset: DataBar accumulates complete segments across scan
        // lines, so a full `reset()` here would throw away the halves already
        // found and prevent any multi-line symbol from ever pairing up.
        #[cfg(feature = "databar")]
        self.databar.new_scan();
        #[cfg(feature = "codabar")]
        self.codabar.reset();
        #[cfg(feature = "code39")]
        self.code39.reset();
        #[cfg(feature = "code93")]
        self.code93.reset();
        #[cfg(feature = "code128")]
        self.code128.reset();
        #[cfg(feature = "qrcode")]
        self.qrf.reset();
    }

    pub(crate) fn acquire_lock(&mut self, req: SymbolType) -> bool {
        if self.lock != SymbolType::None {
            return false;
        }
        self.lock = req;
        true
    }

    pub(crate) fn release_lock(&mut self, req: SymbolType) -> bool {
        if self.lock != req {
            return false;
        }
        self.lock = SymbolType::None;
        true
    }

    /// Process next bar/space width from input stream
    pub(crate) fn decode_width(&mut self, w: u32) -> SymbolType {
        let mut sym = SymbolType::None;

        // Store width in circular buffer
        self.w[(self.idx & (DECODE_WINDOW - 1) as u8) as usize] = w;

        // Update shared character width
        self.s6 = self.s6.wrapping_sub(self.get_width(7));
        self.s6 = self.s6.wrapping_add(self.get_width(1));

        // Each decoder processes width stream in parallel
        #[cfg(feature = "qrcode")]
        if self.is_enabled(SymbolType::QrCode) {
            let tmp = find_qr(self);
            if tmp > SymbolType::Partial {
                sym = tmp;
            }
        }

        if self.decode_linear {
            sym = self.decode_linear_width(sym);
        }

        self.idx = self.idx.wrapping_add(1);
        self.type_ = sym;

        if sym != SymbolType::None {
            if self.lock != SymbolType::None
                && sym > SymbolType::Partial
                && sym != SymbolType::QrCode
            {
                // Only the holder can drop the lock: a completed symbol from
                // one symbology must not release a lock another one holds.
                self.release_lock(sym);
            }

            if sym > SymbolType::Partial {
                self.symbol_handler();
            }
        }

        sym
    }

    /// Runs the linear decoders on the newest width. Returns the last result
    /// among them, or `sym` if there was none.
    #[allow(unused_mut, reason = "no linear decoder may be compiled in")]
    fn decode_linear_width(&mut self, mut sym: SymbolType) -> SymbolType {
        #[cfg(feature = "ean")]
        if self.ean.enable {
            let tmp = decode_ean(&mut *self);
            if tmp != SymbolType::None {
                sym = tmp;
            }
        }

        #[cfg(feature = "code39")]
        if self.is_enabled(SymbolType::Code39) {
            let tmp = decode_code39(&mut *self);
            if tmp > SymbolType::Partial {
                sym = tmp;
            }
        }

        #[cfg(feature = "code93")]
        if self.is_enabled(SymbolType::Code93) {
            let tmp = decode_code93(&mut *self);
            if tmp > SymbolType::Partial {
                sym = tmp;
            }
        }

        #[cfg(feature = "code128")]
        if self.is_enabled(SymbolType::Code128) {
            let tmp = decode_code128(&mut *self);
            if tmp > SymbolType::Partial {
                sym = tmp;
            }
        }

        #[cfg(feature = "databar")]
        if self.is_enabled(SymbolType::Databar) || self.is_enabled(SymbolType::DatabarExp) {
            let tmp = decode_databar(&mut *self);
            if tmp > SymbolType::Partial {
                sym = tmp;
            }
        }

        #[cfg(feature = "codabar")]
        if self.is_enabled(SymbolType::Codabar) {
            let tmp = decode_codabar(&mut *self);
            if tmp > SymbolType::Partial {
                sym = tmp;
            }
        }

        #[cfg(feature = "i25")]
        if self.is_enabled(SymbolType::I25) {
            let tmp = decode_i25(self);
            if tmp > SymbolType::Partial {
                sym = tmp;
            }
        }

        sym
    }

    pub(crate) fn get_type(&self) -> SymbolType {
        self.type_
    }

    pub(crate) fn get_modifiers(&self) -> u32 {
        self.modifiers
    }

    /// Makes the images scanned until `end_qr_regions` share one QR search budget.
    pub(crate) fn begin_qr_regions(&mut self) {
        #[cfg(feature = "qrcode")]
        self.qr.begin_regions();
    }

    /// Ends the sharing started by `begin_qr_regions`.
    pub(crate) fn end_qr_regions(&mut self) {
        #[cfg(feature = "qrcode")]
        self.qr.end_regions();
    }

    /// Moves on to the next region. Returns `false` if the shared budget is
    /// used up.
    pub(crate) fn next_qr_region(&mut self) -> bool {
        #[cfg(feature = "qrcode")]
        return self.qr.next_region();
        #[cfg(not(feature = "qrcode"))]
        true
    }

    /// Scans an image for barcodes, with optional inverted image retry.
    ///
    /// Returns decoded symbols and any QR finder regions that were detected
    /// but could not be decoded (e.g. because the QR code was too small).
    ///
    pub(crate) fn scan_image(&mut self, img: &mut ImageData) -> (Vec<Symbol>, Vec<BBox>) {
        let symbols = self.scan_image_internal(img);

        #[cfg(feature = "qrcode")]
        let finder_regions = std::mem::take(&mut self.last_qr_finder_regions);
        #[cfg(not(feature = "qrcode"))]
        let finder_regions: Vec<BBox> = Vec::new();

        // Try inverted image if no symbols found and TEST_INVERTED is enabled
        if symbols.is_empty() && self.scanner_config.test_inverted {
            let mut inv = img.copy(true);
            let inverted_symbols = self.scan_image_internal(&mut inv);
            if !inverted_symbols.is_empty() {
                return (inverted_symbols, finder_regions);
            }
        }

        (symbols, finder_regions)
    }

    /// Takes the symbols of the scans since the last call that read a QR code
    /// with a local mask. Those scans returned only what they read without.
    pub(crate) fn take_local_symbols(&mut self) -> Vec<Symbol> {
        #[cfg(feature = "qrcode")]
        return std::mem::take(&mut self.qr.local_symbols);
        #[cfg(not(feature = "qrcode"))]
        Vec::new()
    }

    /// Like `scan_image`, but looks only for 2D codes.
    pub(crate) fn scan_image_2d(&mut self, img: &mut ImageData) -> (Vec<Symbol>, Vec<BBox>) {
        self.decode_linear = false;
        let result = self.scan_image(img);
        self.decode_linear = true;
        result
    }

    /// Handle QR code finder line detection
    ///
    /// Processes a QR code finder line from the decoder and forwards it to the QR reader.
    /// Adjusts edge positions based on scanner state and transforms coordinates.
    #[cfg(feature = "qrcode")]
    pub(crate) fn qr_handler(&mut self) {
        let line = &mut self.qrf.line;

        // Extract values we need before calling get_edge
        let pos0 = line.pos[0] as u32;
        let boffs_in = line.boffs as u32;
        let len_in = line.len as u32;
        let eoffs_in = line.eoffs as u32;

        // Now we can safely call get_edge
        let mut u = self.get_edge(pos0, QR_FINDER_SUBPREC);
        let boffs_edge = self.get_edge(boffs_in, QR_FINDER_SUBPREC);
        let len_edge = self.get_edge(len_in, QR_FINDER_SUBPREC);
        let eoffs_edge = self.get_edge(eoffs_in, QR_FINDER_SUBPREC);

        // Get line again to modify it
        let line = &mut self.qrf.line;
        line.boffs = (u as i32) - boffs_edge as i32;
        line.len = len_edge as i32;
        line.eoffs = eoffs_edge as i32 - line.len;
        line.len -= u as i32;

        u = (qr_fixed(self.umin, 0) as i64 + (self.du as i64) * (u as i64)) as u32;
        if self.du < 0 {
            std::mem::swap(&mut line.boffs, &mut line.eoffs);
            u = u.wrapping_sub(line.len as u32);
        }

        let vert: i32 = if self.dx != 0 { 0 } else { 1 };
        line.pos[vert as usize] = u as i32;
        line.pos[(1 - vert) as usize] = qr_fixed(self.v, 1) as i32;

        self.qr.found_line(vert, line);
    }

    /// Reads an SQ code, if those are enabled.
    #[cfg_attr(not(feature = "sqcode"), allow(clippy::unused_self))]
    fn decode_sq(&mut self, _img: &mut ImageData) -> Option<Symbol> {
        #[cfg(feature = "sqcode")]
        {
            self.sq.set_enabled(self.is_enabled(SymbolType::SqCode));
            self.sq.decode(_img).ok().flatten()
        }
        #[cfg(not(feature = "sqcode"))]
        None
    }

    /// Internal image scanning implementation
    ///
    /// Performs the actual barcode scanning on an image with horizontal and vertical passes.
    ///
    /// # Arguments
    /// * `iscn` - Image scanner instance
    /// * `img` - Image to scan
    ///
    /// # Returns
    /// Pointer to symbol set on success, null on error
    fn scan_image_internal(&mut self, img: &mut ImageData) -> Vec<Symbol> {
        #[cfg(feature = "qrcode")]
        self.qr.reset();
        #[cfg(feature = "sqcode")]
        self.sq.reset();

        // Start each image from a clean decoder. `new_scan` below is only a
        // soft reset — by design, since DataBar pairs segments and EAN pairs
        // halves across the scan lines of one image — so on its own it would
        // let a half found in one image pair with a half from the next and
        // report a symbol present in neither. zbar can leave this open because
        // it scans video frames behind an inter-frame cache; `Scanner::scan`
        // takes one image at a time, so a result must not depend on what the
        // scanner saw before it.
        self.decoder_reset();

        // Clear previous symbols for new scan
        self.syms.clear();

        // Share the symbol set with the image (we'll clone it at the end)
        // For now, we'll handle this differently - the image will get a clone of the results

        #[cfg(feature = "qrcode")]
        let searched =
            if self.config.scanner.qr_scan_mode == QrScanMode::FastFirst && self.decode_linear {
                match self.qr.decode_quickly(img) {
                    Ok(mut symbols) => {
                        self.last_qr_finder_regions.clear();
                        symbols.extend(self.decode_sq(img));
                        return symbols;
                    }
                    Err(searched) => Some(searched),
                }
            } else {
                None
            };

        let w = img.width;
        let h = img.height;
        let data = img.data.as_slice();
        self.new_scan();

        // Lines run in alternating directions, starting forward. An empty image
        // has no scan lines at all; the border calculation subtracts from the
        // dimension, so it has to be skipped rather than clamped.
        let border = |len: u32, density: u32| ((len - 1) % density).div_ceil(2).min(len / 2);
        let (width, height) = (w as usize, h as usize);

        // Horizontal scanning pass
        let density = self.scanner_config.y_density;
        if density > 0 && w > 0 && h > 0 {
            self.dy = 0;
            let mut reversed = Vec::with_capacity(width);
            let mut forward = true;
            for y in (border(h, density)..h).step_by(density as usize) {
                let row = &data[y as usize * width..][..width];
                self.v = y as i32;
                if forward {
                    (self.dx, self.du, self.umin) = (1, 1, 0);
                    self.scan_line(row);
                } else {
                    (self.dx, self.du, self.umin) = (-1, -1, w as i32);
                    reversed.clear();
                    reversed.extend(row.iter().rev());
                    self.scan_line(&reversed);
                }
                self.quiet_border();
                forward = !forward;
            }
        }
        self.dx = 0;

        // Vertical scanning pass
        let density = self.scanner_config.x_density;
        if density > 0 && w > 0 && h > 0 {
            let mut columns = vec![0; height * COLUMN_BATCH];
            let mut forward = true;
            let mut xs = (border(w, density)..w).step_by(density as usize).peekable();
            while let Some(&first) = xs.peek() {
                read_columns(
                    &data[..width * height],
                    width,
                    first as usize,
                    density as usize,
                    &mut columns,
                );
                for (column, x) in columns.chunks_exact_mut(height).zip(&mut xs) {
                    self.v = x as i32;
                    if forward {
                        (self.dy, self.du, self.umin) = (1, 1, 0);
                    } else {
                        (self.dy, self.du, self.umin) = (-1, -1, h as i32);
                        column.reverse();
                    }
                    self.scan_line(column);
                    self.quiet_border();
                    forward = !forward;
                }
            }
        }
        self.dy = 0;

        // Decode QR and SQ codes
        #[cfg(feature = "qrcode")]
        {
            let (qr_symbols, regions) = self.qr.decode(img, searched);
            for sym in qr_symbols {
                self.add_symbol(sym);
            }
            self.last_qr_finder_regions = regions;
        }

        if let Some(symbol) = self.decode_sq(img) {
            self.add_symbol(symbol);
        }

        // Filter and merge EAN composite results
        let filter = density == 1 || self.scanner_config.y_density == 1;
        let scanner = &mut *self;

        // Filter low-quality symbols
        scanner.syms.retain(|sym| {
            let sym_type = sym.symbol_type();
            if (sym_type < SymbolType::Composite && sym_type > SymbolType::Partial)
                || sym_type == SymbolType::Databar
                || sym_type == SymbolType::DatabarExp
                || sym_type == SymbolType::Codabar
            {
                // Keep if quality >= 4 OR if not Codabar and not filtered
                !((sym_type == SymbolType::Codabar || filter) && sym.quality < 4)
            } else {
                true
            }
        });

        // Count EAN and add-on symbols for potential merging
        let mut nean = 0;
        let mut naddon = 0;
        for sym in &scanner.syms {
            let sym_type = sym.symbol_type();
            if sym_type < SymbolType::Composite && sym_type != SymbolType::Isbn10 {
                if sym_type > SymbolType::Ean5 {
                    nean += 1;
                } else if sym_type > SymbolType::Partial {
                    naddon += 1;
                }
            }
        }

        // Merge EAN composite if we have exactly one EAN and one add-on
        if nean == 1 && naddon == 1 && scanner.scanner_config.ean_composite {
            // Extract EAN and add-on symbols
            let mut ean_sym: Option<Symbol> = None;
            let mut addon_sym: Option<Symbol> = None;
            let mut other_syms = Vec::new();

            for sym in scanner.syms.drain(..) {
                let sym_type = sym.symbol_type();
                if sym_type < SymbolType::Composite && sym_type > SymbolType::Partial {
                    if sym_type <= SymbolType::Ean5 {
                        addon_sym = Some(sym);
                    } else {
                        ean_sym = Some(sym);
                    }
                } else {
                    other_syms.push(sym);
                }
            }

            if let (Some(ean), Some(addon)) = (ean_sym, addon_sym) {
                other_syms.push(Symbol::composite(ean, addon));
            }

            scanner.syms = other_syms;
        }

        let mut symbols = vec![];
        swap(&mut symbols, &mut scanner.syms);
        symbols
    }

    /// Symbol handler callback for 1D barcode decoding
    ///
    /// This function is called by the decoder when a barcode is successfully decoded.
    /// It manages symbol deduplication, position tracking, and adds symbols to the result set.
    ///
    /// # Arguments
    /// * `dcode` - The decoder that found the symbol
    pub(crate) fn symbol_handler(&mut self) {
        let symbol_type = self.get_type();
        let mut x = 0;
        let mut y = 0;

        // QR codes are handled separately
        #[cfg(feature = "qrcode")]
        if symbol_type == SymbolType::QrCode {
            self.qr_handler();
            return;
        }

        #[cfg(not(feature = "qrcode"))]
        if symbol_type == SymbolType::QrCode {
            return;
        }

        // Calculate position if position tracking is enabled
        let position_tracking = self.scanner_config.position_tracking;
        if position_tracking {
            let w = self.width();
            let u = self.umin + self.du * self.get_edge(w, 0) as i32;
            if self.dx != 0 {
                x = u;
                y = self.v;
            } else {
                x = self.v;
                y = u;
            }
        }

        // Ignore partial results
        if symbol_type <= SymbolType::Partial {
            return;
        }

        // Check for duplicate - we need to copy the data first to avoid borrowing issues
        let data_vec = self.buffer_slice().to_vec();

        if let Some(sym) = self.find_duplicate_symbol(symbol_type, &data_vec) {
            sym.quality += 1;
            if position_tracking {
                sym.add_point(x, y);
            }
            return;
        }

        // Allocate new symbol
        let mut sym = Symbol::new(symbol_type);
        sym.modifiers = self.get_modifiers();

        // Copy data
        sym.data.extend_from_slice(&data_vec);

        // Initialize position
        if position_tracking {
            sym.add_point(x, y);
        }

        // Set orientation
        let dir = self.direction;
        if dir != 0 {
            let base = if self.dy != 0 { 1 } else { 0 };
            let offset = (self.du ^ dir) & 2;
            // Bit 0 is the scan axis (set for the vertical pass), bit 1 is
            // the scan sense, which together index UP/RIGHT/DOWN/LEFT.
            sym.orientation = match base + offset {
                0 => Orientation::Up,
                1 => Orientation::Right,
                2 => Orientation::Down,
                3 => Orientation::Left,
                _ => Orientation::Unknown,
            };
        }

        self.add_symbol(sym);
    }
}

#[cfg(test)]
mod tests {
    use rand::{RngExt, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    use super::*;

    /// zbar's scanner, which does the full calculation at every pixel.
    fn scan_line_by_pixel(scanner: &mut ImageScanner, line: &[u8]) {
        let mut y0 = [i32::from(line[0]); 4];
        for (x, &pixel) in line.iter().enumerate() {
            y0.rotate_right(1);
            y0[0] = y0[1] + (((i32::from(pixel) - y0[1]) * EWMA_WEIGHT as i32) >> ZBAR_FIXED);
            let mut y1_1 = y0[1] - y0[2];
            let y1_2 = y0[2] - y0[3];
            if y1_1.abs() < y1_2.abs() && ((y1_1 >= 0) == (y1_2 >= 0)) {
                y1_1 = y1_2;
            }
            let y2_1 = y0[0] - (y0[1] * 2) + y0[2];
            let y2_2 = y0[1] - (y0[2] * 2) + y0[3];
            scanner.x = x as u32;
            if is_second_differential_crossing(y2_1, y2_2) {
                scanner.process_crossing(y1_1, y2_1, y2_2);
            }
        }
        scanner.x = line.len() as u32;
    }

    #[test]
    fn scan_line_finds_the_same_edges_as_scanning_by_pixel() {
        let new_scanner = || ImageScanner::with_config(DecoderConfig::new());
        let mut rng = ChaCha8Rng::seed_from_u64(0);
        let mut edges = 0;
        for _ in 0..2_000 {
            // Flat runs, some of them noisy, of random lengths and levels.
            let mut line = vec![];
            for _ in 0..rng.random_range(1..12) {
                let level = rng.random_range(0..=255u8);
                let noise = [0, 0, 3, 30][rng.random_range(0..4)];
                for _ in 0..rng.random_range(1..60) {
                    line.push(level.saturating_add(rng.random_range(0..=noise)));
                }
            }

            let (mut fast, mut slow) = (new_scanner(), new_scanner());
            fast.scan_line(&line);
            scan_line_by_pixel(&mut slow, &line);
            let state = |s: &ImageScanner| (s.x, s.y1_sign, s.cur_edge, s.last_edge, s.idx, s.w);
            assert_eq!(state(&fast), state(&slow), "{line:?}");
            edges += usize::from(fast.last_edge != 0);
        }
        assert!(edges > 1_000, "only {edges} lines had an edge");
    }

    #[test]
    fn read_columns_copies_every_step_th_column() {
        for (width, height) in [(1, 1), (16, 16), (17, 33), (40, 15)] {
            let data: Vec<u8> = (0..width * height).map(|i| (i % 251) as u8).collect();
            for step in [1, 2, 7] {
                for x in 0..width {
                    let mut columns = vec![0; height * COLUMN_BATCH];
                    read_columns(&data, width, x, step, &mut columns);
                    for (column, x) in columns.chunks(height).zip((x..width).step_by(step)) {
                        let expected: Vec<u8> = (0..height).map(|y| data[y * width + x]).collect();
                        assert_eq!(column, expected, "{width}x{height} x={x} step={step}");
                    }
                }
            }
        }
    }

    /// The crossing test must fire exactly once per zero crossing of the 2nd
    /// differential, which is why a zero at the previous sample does not
    /// count — it was already reported when it was the current sample.
    #[test]
    fn second_differential_crossing_matches_zbar() {
        // A zero at the current sample is always a crossing.
        for y2_2 in [-5, -1, 0, 1, 5] {
            assert!(is_second_differential_crossing(0, y2_2), "y2_2={y2_2}");
        }

        // Rising through zero.
        assert!(is_second_differential_crossing(5, -5));
        assert!(!is_second_differential_crossing(5, 0));
        assert!(!is_second_differential_crossing(5, 5));

        // Falling through zero: the mirror image, including the flat case.
        assert!(is_second_differential_crossing(-5, 5));
        assert!(
            !is_second_differential_crossing(-5, 0),
            "a flat previous sample is not a fresh crossing"
        );
        assert!(!is_second_differential_crossing(-5, -5));
    }

    /// Every sign combination, stated as the C expression evaluates it.
    #[test]
    fn second_differential_crossing_is_asymmetric_about_zero() {
        for y2_1 in -3i32..=3 {
            for y2_2 in -3i32..=3 {
                let expected = if y2_1 == 0 {
                    true
                } else if y2_1 > 0 {
                    y2_2 < 0
                } else {
                    y2_2 > 0
                };
                assert_eq!(
                    is_second_differential_crossing(y2_1, y2_2),
                    expected,
                    "y2_1={y2_1} y2_2={y2_2}"
                );
            }
        }

        // The symmetric reading `(y2_1 > 0) == (y2_2 < 0)` differs on exactly
        // one quadrant boundary; pin it so the simplification is not
        // reintroduced.
        assert_ne!(
            is_second_differential_crossing(-1, 0),
            (-1 > 0) == (0 < 0),
            "the symmetric form wrongly accepts a falling-then-flat run"
        );
    }

    /// Scans a Code 128 above a QR code with `scan_image`, `scan_image_2d` and
    /// `scan_image` again, and returns the types each one found.
    #[cfg(all(feature = "qrcode", feature = "code128"))]
    fn scan_linear_above_qr(config: DecoderConfig, invert_qr: bool) -> [Vec<SymbolType>; 3] {
        let open = |path| image::open(path).unwrap().into_luma8();
        let linear = open("examples/test-code128-mixed.png");
        let mut qr = open("examples/test-qr.png");
        if invert_qr {
            image::imageops::invert(&mut qr);
        }
        let width = linear.width().max(qr.width());
        let height = linear.height() + qr.height();
        let mut page = image::GrayImage::from_pixel(width, height, image::Luma([255]));
        image::imageops::replace(&mut page, &linear, 0, 0);
        image::imageops::replace(&mut page, &qr, 0, linear.height().into());
        let mut page = crate::Image::from_gray(&page, width, height).unwrap();

        let mut scanner = ImageScanner::with_config(config);
        [false, true, false].map(|only_2d| {
            let (symbols, _) = if only_2d {
                scanner.scan_image_2d(page.as_mut_image())
            } else {
                scanner.scan_image(page.as_mut_image())
            };
            symbols.iter().map(Symbol::symbol_type).collect()
        })
    }

    #[cfg(all(feature = "qrcode", feature = "code128"))]
    #[test]
    fn scan_image_2d_skips_linear_codes_for_that_scan_only() {
        let both = vec![SymbolType::Code128, SymbolType::QrCode];
        assert_eq!(
            scan_linear_above_qr(DecoderConfig::all(), false),
            [both.clone(), vec![SymbolType::QrCode], both]
        );
    }

    /// The inverted image is only tried when nothing was found, so a linear
    /// code hides an inverted QR code from `scan_image` but not from
    /// `scan_image_2d`.
    #[cfg(all(feature = "qrcode", feature = "code128"))]
    #[test]
    fn scan_image_2d_finds_an_inverted_code_beside_a_linear_one() {
        let linear = vec![SymbolType::Code128];
        assert_eq!(
            scan_linear_above_qr(DecoderConfig::all().test_inverted(true), true),
            [linear.clone(), vec![SymbolType::QrCode], linear]
        );
    }
}
