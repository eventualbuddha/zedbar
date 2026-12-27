//! Image Module
//!
//! This module provides image handling and barcode scanning functionality.

#[derive(Default)]
pub struct ImageData {
    pub width: u32,
    pub height: u32,
    pub data: Vec<u8>,
}

impl ImageData {
    /// Copy the image, optionally inverting every pixel.
    pub(crate) fn copy(&self, inverted: bool) -> Self {
        let data = if inverted {
            self.data.iter().map(|p| !p).collect()
        } else {
            self.data.clone()
        };

        Self {
            width: self.width,
            height: self.height,
            data,
        }
    }

    /// Crops a rectangular region from the image.
    ///
    /// Returns None if the crop region is out of bounds or empty.
    pub(crate) fn crop(&self, x: u32, y: u32, w: u32, h: u32) -> Option<Self> {
        if w == 0 || h == 0 || x.checked_add(w)? > self.width || y.checked_add(h)? > self.height {
            return None;
        }

        let mut data = vec![0u8; (w as usize) * (h as usize)];
        for row in 0..h {
            let src_start = ((y + row) * self.width + x) as usize;
            let dst_start = (row * w) as usize;
            data[dst_start..dst_start + w as usize]
                .copy_from_slice(&self.data[src_start..src_start + w as usize]);
        }

        Some(Self {
            width: w,
            height: h,
            data,
        })
    }

    /// Upscales the image using bilinear interpolation.
    ///
    /// Returns None if the image is empty, scale factor is invalid, or
    /// dimensions would overflow.
    pub(crate) fn upscale(&self, scale: u32) -> Option<Self> {
        if scale < 2 || self.width == 0 || self.height == 0 {
            return None;
        }

        // Use checked arithmetic to prevent overflow
        let new_width = self.width.checked_mul(scale)?;
        let new_height = self.height.checked_mul(scale)?;
        let total_pixels = new_width.checked_mul(new_height)?;
        let mut data = vec![0u8; total_pixels as usize];

        // Constant factors let the compiler replace the division by the area.
        match scale {
            2 => self.interpolate(2, &mut data),
            3 => self.interpolate(3, &mut data),
            4 => self.interpolate(4, &mut data),
            6 => self.interpolate(6, &mut data),
            _ => self.interpolate(scale as usize, &mut data),
        }

        Some(Self {
            width: new_width,
            height: new_height,
            data,
        })
    }

    /// Fills `data` with the image enlarged by `scale`, rounding to nearest.
    #[inline(always)]
    fn interpolate(&self, scale: usize, data: &mut [u8]) {
        let w = self.width as usize;
        let h = self.height as usize;

        // Pixel centers line up, so output pixel `n` lies at
        // `(2n + 1 - scale) / one` in the source. Returns the source pixels on
        // either side and the weight of the second, out of `one`.
        let one = 2 * scale;
        let position = |n: usize, len: usize| {
            let p = (2 * n + 1).saturating_sub(scale);
            (p / one, (p / one + 1).min(len - 1), (p % one) as u64)
        };
        let one_weight = one as u64;
        let area = one_weight * one_weight;

        let columns: Vec<_> = (0..w * scale).map(|x| position(x, w)).collect();
        let stretch = |y: usize, out: &mut Vec<u64>| {
            let row = &self.data[y * w..(y + 1) * w];
            out.clear();
            out.extend(columns.iter().map(|&(left, right, weight)| {
                row[left] as u64 * (one_weight - weight) + row[right] as u64 * weight
            }));
        };

        // The source rows around the current output row, stretched to full width.
        let (mut above, mut below) = (Vec::new(), Vec::new());
        stretch(0, &mut above);
        stretch(1.min(h - 1), &mut below);
        let mut current = 0;

        for (y, out) in data.chunks_exact_mut(w * scale).enumerate() {
            let (top, bottom, weight) = position(y, h);
            if top != current {
                std::mem::swap(&mut above, &mut below);
                stretch(bottom, &mut below);
                current = top;
            }
            for ((o, &a), &b) in out.iter_mut().zip(&above).zip(&below) {
                *o = ((a * (one_weight - weight) + b * weight + area / 2) / area) as u8;
            }
        }
    }

    /// Downscales the image by an integer factor with a box filter twice
    /// the size of the step, so each output pixel averages a `2f x 2f`
    /// window and adjacent windows overlap by half.
    ///
    /// Output pixel `(ox, oy)` is centered on source pixel
    /// `(ox * f + f, oy * f + f)`.
    ///
    /// Returns None if `factor` < 2 or either side is shorter than one
    /// window, `2 * factor`.
    pub(crate) fn downscale(&self, factor: u32) -> Option<Self> {
        if factor < 2 {
            return None;
        }
        let f = factor as usize;
        let w = self.width as usize;
        let h = self.height as usize;
        let new_width = (w / f).checked_sub(1)?;
        let new_height = (h / f).checked_sub(1)?;
        if new_width == 0 || new_height == 0 {
            return None;
        }

        let window = 2 * f;
        let area = (window * window) as u64;
        let half = area / 2;

        // Sum each row over a sliding horizontal window first, then sum
        // those over the vertical window: O(f) per output pixel instead of
        // O(f^2).
        let mut row_sums = vec![0u64; h * new_width];
        for y in 0..h {
            let row = &self.data[y * w..(y + 1) * w];
            let sums = &mut row_sums[y * new_width..(y + 1) * new_width];
            for (ox, sum) in sums.iter_mut().enumerate() {
                *sum = row[ox * f..ox * f + window].iter().map(|&p| p as u64).sum();
            }
        }

        let mut data = vec![0u8; new_width * new_height];
        let mut acc = vec![0u64; new_width];
        for oy in 0..new_height {
            acc.fill(0);
            for sy in oy * f..oy * f + window {
                let sums = &row_sums[sy * new_width..(sy + 1) * new_width];
                acc.iter_mut().zip(sums).for_each(|(a, &s)| *a += s);
            }
            let out = &mut data[oy * new_width..(oy + 1) * new_width];
            for (o, a) in out.iter_mut().zip(&acc) {
                *o = ((a + half) / area) as u8;
            }
        }

        Some(Self {
            width: new_width as u32,
            height: new_height as u32,
            data,
        })
    }

    /// Smooths the image with a 3x3 Gaussian kernel (`[1, 2, 1]` in each
    /// direction, weights summing to 16), clamping at the borders.
    pub(crate) fn smooth(&self) -> Self {
        let w = self.width as usize;
        let h = self.height as usize;
        if w == 0 || h == 0 {
            return self.copy(false);
        }

        let mut rows = vec![0u16; w * h];
        for y in 0..h {
            let src = &self.data[y * w..(y + 1) * w];
            let dst = &mut rows[y * w..(y + 1) * w];
            for x in 0..w {
                let l = src[x.saturating_sub(1)] as u16;
                let c = src[x] as u16;
                let r = src[(x + 1).min(w - 1)] as u16;
                dst[x] = l + 2 * c + r;
            }
        }

        let mut data = vec![0u8; w * h];
        for y in 0..h {
            let up = &rows[y.saturating_sub(1) * w..];
            let mid = &rows[y * w..];
            let down = &rows[(y + 1).min(h - 1) * w..];
            let out = &mut data[y * w..(y + 1) * w];
            for x in 0..w {
                let sum = up[x] + 2 * mid[x] + down[x];
                out[x] = ((sum + 8) / 16) as u8;
            }
        }

        Self {
            width: self.width,
            height: self.height,
            data,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn upscale_interpolates_and_clamps_at_the_edges() {
        let image = ImageData {
            width: 2,
            height: 2,
            data: vec![10, 20, 30, 40],
        };
        let upscaled = image.upscale(2).unwrap();
        assert_eq!((upscaled.width, upscaled.height), (4, 4));
        #[rustfmt::skip]
        assert_eq!(upscaled.data, [
            10, 13, 18, 20,
            15, 18, 23, 25,
            25, 28, 33, 35,
            30, 33, 38, 40,
        ]);
    }
}
