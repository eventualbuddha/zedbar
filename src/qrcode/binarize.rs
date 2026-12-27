//! QR Code Image Binarization
//!
//! This module implements adaptive thresholding for converting grayscale images
//! to binary (black and white) for QR code detection.
//!
//! The algorithm compares each pixel value to the mean value of a large window
//! surrounding it. This simple approach works better than more complex methods
//! like Sauvola or Gatos for QR codes, as it doesn't over-shrink isolated black
//! dots inside the code.
//!
//! Rust port based on C code from the ZBar library.
//! Original C code copyright (C) 2008-2009 Timothy B. Terriberry (tterribe@xiph.org)
//! Licensed under LGPL 3.0 or later

use std::{
    cmp::{max, min},
    ops::Range,
};

/// Binarizes a grayscale image using adaptive thresholding
///
/// This compares each pixel value to the mean value of a large window surrounding it.
/// The window size is chosen to be large enough that it doesn't fit completely inside
/// the center of a finder pattern of a version 1 QR code at full resolution.
///
/// # Arguments
/// * `img` - The input grayscale image data (row-major order)
/// * `width` - Width of the image in pixels
/// * `height` - Height of the image in pixels
/// * `window_shift` - How many times to halve the window, down to its minimum
///
/// # Returns
/// A binary mask where 0xFF represents foreground (black) and 0x00 represents background (white).
/// Returns an empty vector if width or height is <= 0.
pub fn binarize(img: &[u8], width: usize, height: usize, window_shift: u32) -> Vec<u8> {
    // Handle empty images
    if width == 0 || height == 0 {
        return Vec::new();
    }

    let (logwindw, logwindh) = window_logs(width, height, window_shift);
    binarize_with_window(img, width, height, logwindw, logwindh)
}

/// Binarizes a grayscale image against the mean of a window of
/// `1 << logwindw` by `1 << logwindh` pixels around each pixel.
pub(crate) fn binarize_with_window(
    img: &[u8],
    width: usize,
    height: usize,
    logwindw: u32,
    logwindh: u32,
) -> Vec<u8> {
    let mut mask = vec![0u8; width * height];

    let windw = 1 << logwindw;
    let windh = 1 << logwindh;

    // Column sums for efficient window sum calculation
    let mut col_sums = vec![0u32; width];

    // Initialize sums down each column
    for x in 0..width {
        let g = img[x] as u32;
        col_sums[x] = (g << (logwindh - 1)) + g;
    }

    // Add initial rows to column sums
    for y in 1..(windh >> 1) {
        let y1offs = min(y, height - 1) * width;
        for x in 0..width {
            let g = img[y1offs + x] as u32;
            col_sums[x] += g;
        }
    }

    // Process each row
    for y in 0..height {
        // Initialize the sum over the window for this row
        let mut m = (col_sums[0] << (logwindw - 1)) + col_sums[0];
        for x in 1..(windw >> 1) {
            let x1 = min(x, width - 1);
            m += col_sums[x1];
        }

        // Process each pixel in the row
        for x in 0..width {
            // Perform the test against the threshold T = (m/n) - D,
            // where n = windw * windh and D = 3
            let g = img[y * width + x] as u32;
            mask[y * width + x] = if ((g + 3) << (logwindw + logwindh)) < m {
                0xFF
            } else {
                0x00
            };

            // Update the window sum
            if x + 1 < width {
                let x0 = max(0, x as i32 - (windw as i32 >> 1)) as usize;
                let x1 = min(x + (windw >> 1), width - 1);
                m += col_sums[x1];
                m -= col_sums[x0];
            }
        }

        // Update the column sums for next row
        if y + 1 < height {
            let y0offs = max(0, y as i32 - (windh as i32 >> 1)) as usize * width;
            let y1offs = min(y + (windh >> 1), height - 1) * width;
            for x in 0..width {
                col_sums[x] -= img[y0offs + x] as u32;
                col_sums[x] += img[y1offs + x] as u32;
            }
        }
    }

    mask
}

/// Binarizes the pixels of `img` at `xs` and `ys` into the same pixels of
/// `mask`, as `binarize_with_window` would with the window `(logwindw,
/// logwindh)`.
pub(crate) fn binarize_region(
    img: &[u8],
    width: usize,
    height: usize,
    xs: Range<usize>,
    ys: Range<usize>,
    (logwindw, logwindh): (u32, u32),
    mask: &mut [u8],
) {
    // A pixel's threshold depends on no more than half a window around it.
    let (padw, padh) = (1 << (logwindw - 1), 1 << (logwindh - 1));
    let crop_xs = xs.start.saturating_sub(padw)..min(xs.end + padw, width);
    let crop_ys = ys.start.saturating_sub(padh)..min(ys.end + padh, height);
    let mut crop = Vec::with_capacity(crop_xs.len() * crop_ys.len());
    for y in crop_ys.clone() {
        crop.extend_from_slice(&img[y * width..][crop_xs.clone()]);
    }
    let crop_mask = binarize_with_window(&crop, crop_xs.len(), crop_ys.len(), logwindw, logwindh);
    for y in ys {
        let row = &crop_mask[(y - crop_ys.start) * crop_xs.len()..][..crop_xs.len()];
        mask[y * width..][xs.clone()]
            .copy_from_slice(&row[xs.start - crop_xs.start..xs.end - crop_xs.start]);
    }
}

/// Returns the base-2 logarithms of the window's width and height: about 1/8
/// of the image's, halved `window_shift` times, and between 16 and 256 pixels.
pub(crate) fn window_logs(width: usize, height: usize, window_shift: u32) -> (u32, u32) {
    let log = |side: usize| {
        side.div_ceil(8)
            .next_power_of_two()
            .ilog2()
            .clamp(4, 8)
            .saturating_sub(window_shift)
            .max(4)
    };
    (log(width), log(height))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_binarize_empty() {
        let img = vec![0u8; 0];
        let mask = binarize(&img, 0, 0, 0);
        assert_eq!(mask.len(), 0);
    }

    #[test]
    fn test_binarize_uniform() {
        // Uniform gray image - all pixels should be background (0x00)
        let img = vec![128u8; 100 * 100];
        let mask = binarize(&img, 100, 100, 0);
        assert_eq!(mask.len(), 100 * 100);

        // All pixels should be the same (either all foreground or all background)
        let first = mask[0];
        assert!(mask.iter().all(|&p| p == first));
    }

    #[test]
    fn test_binarize_simple_pattern() {
        // Create a simple pattern: black square in white background
        let width = 50;
        let height = 50;
        let mut img = vec![255u8; width * height]; // White background

        // Add a black square in the center (20x20 to 30x30)
        for y in 20..30 {
            for x in 20..30 {
                img[y * width + x] = 0;
            }
        }

        let mask = binarize(&img, width, height, 0);
        assert_eq!(mask.len(), width * height);

        // The black square should be detected as foreground (0xFF)
        // Check center of the black square
        assert_eq!(mask[25 * width + 25], 0xFF);
    }

    #[test]
    fn test_binarize_gradient() {
        // Test with a gradient image
        let width = 64;
        let height = 64;
        let mut img = vec![0u8; width * height];

        for y in 0..height {
            for x in 0..width {
                img[y * width + x] = ((x * 255) / (width - 1)) as u8;
            }
        }

        let mask = binarize(&img, width, height, 0);
        assert_eq!(mask.len(), width * height);

        // Left side (dark) should be foreground, right side (light) should be background
        assert_eq!(mask[32 * width], 0xFF); // Left edge
        assert_eq!(mask[32 * width + 63], 0x00); // Right edge
    }

    #[test]
    fn test_binarize_small_image() {
        // Test with very small image
        let img = vec![0, 255, 255, 0]; // 2x2 checkerboard
        let mask = binarize(&img, 2, 2, 0);
        assert_eq!(mask.len(), 4);
    }

    #[test]
    fn test_binarize_region_matches_whole_image() {
        let (width, height) = (150, 90);
        let img: Vec<u8> = (0..width * height)
            .map(|i| (i * 7919 % 251 / 2 + i % width % 100) as u8)
            .collect();
        for window in [(4, 4), (5, 4), (6, 6)] {
            let whole = binarize_with_window(&img, width, height, window.0, window.1);
            for (xs, ys) in [
                (0..150, 0..90),
                (40..97, 30..61),
                (0..20, 70..90),
                (130..150, 0..9),
            ] {
                let mut mask = vec![0x55; width * height];
                binarize_region(
                    &img,
                    width,
                    height,
                    xs.clone(),
                    ys.clone(),
                    window,
                    &mut mask,
                );
                for (i, (&region, &whole)) in mask.iter().zip(&whole).enumerate() {
                    let inside = xs.contains(&(i % width)) && ys.contains(&(i / width));
                    assert_eq!(
                        region,
                        if inside { whole } else { 0x55 },
                        "{window:?} at {i}"
                    );
                }
            }
        }
    }

    #[test]
    fn test_window_logs() {
        assert_eq!(window_logs(128, 128, 0), (4, 4));
        assert_eq!(window_logs(128, 128, 1), (4, 4));
        assert_eq!(window_logs(256, 256, 0), (5, 5));
        assert_eq!(window_logs(256, 256, 1), (4, 4));
        assert_eq!(window_logs(256, 256, 2), (4, 4));
        assert_eq!(window_logs(1024, 512, 0), (7, 6));
        assert_eq!(window_logs(1024, 512, 2), (5, 4));
        assert_eq!(window_logs(4096, 4096, 0), (8, 8));
        assert_eq!(window_logs(4096, 4096, 2), (6, 6));
    }
}
