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

use std::{cmp::min, ops::Range};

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
    if width == 0 || height == 0 {
        return Vec::new();
    }
    let mut mask = vec![0u8; width * height];

    let (halfw, halfh) = (1usize << (logwindw - 1), 1usize << (logwindh - 1));
    let shift = logwindw + logwindh;
    let row = |y: usize| &img[min(y, height - 1) * width..][..width];

    // The sum of each column over the rows of the window. At the borders, the
    // window repeats the edge pixels. 256 rows of 255 still fit in a `u16`.
    let mut col_sums = vec![0u16; width];
    for y in 0..2 * halfh {
        for (sum, &g) in col_sums.iter_mut().zip(row(y.saturating_sub(halfh))) {
            *sum += u16::from(g);
        }
    }

    // `prefix[i]` is the sum of the first `i` columns, counting from half a
    // window left of the image. It may wrap, but the difference between two a
    // window apart is still right.
    let mut prefix = vec![0i32; width + 2 * halfw + 1];
    for (y, mask_row) in mask.chunks_exact_mut(width).enumerate() {
        let mut total = 0i32;
        let mut add = |prefix: &mut i32, sum: u16| {
            total = total.wrapping_add(i32::from(sum));
            *prefix = total;
        };
        let (left, rest) = prefix[1..].split_at_mut(halfw);
        let (middle, right) = rest.split_at_mut(width);
        left.iter_mut().for_each(|p| add(p, col_sums[0]));
        middle
            .iter_mut()
            .zip(&col_sums)
            .for_each(|(p, &c)| add(p, c));
        right.iter_mut().for_each(|p| add(p, col_sums[width - 1]));

        // The threshold is T = (m/n) - D, where m is the sum and n the number
        // of the pixels in the window, and D = 3.
        let ends = prefix.iter().zip(&prefix[2 * halfw..]);
        for ((out, &g), (&start, &end)) in mask_row.iter_mut().zip(row(y)).zip(ends) {
            let m = end.wrapping_sub(start);
            *out = if ((i32::from(g) + 3) << shift) < m {
                0xFF
            } else {
                0x00
            };
        }

        let (old, new) = (row(y.saturating_sub(halfh)), row(y + halfh));
        for ((sum, &old), &new) in col_sums.iter_mut().zip(old).zip(new) {
            *sum = *sum - u16::from(old) + u16::from(new);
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
    fn test_binarize_compares_with_mean_of_window() {
        for (width, height) in [(1, 1), (1, 40), (40, 1), (7, 5), (16, 17), (70, 33)] {
            let img: Vec<u8> = (0..width * height)
                .map(|i| (i * 7919 % 256) as u8)
                .collect();
            for (logwindw, logwindh) in [(4, 4), (5, 4), (4, 6)] {
                let (halfw, halfh) = (1usize << (logwindw - 1), 1usize << (logwindh - 1));
                let mask = binarize_with_window(&img, width, height, logwindw, logwindh);
                for (i, &out) in mask.iter().enumerate() {
                    let near = |at: usize, half: usize, side: usize| {
                        (at..at + 2 * half).map(move |p| p.saturating_sub(half).min(side - 1))
                    };
                    let sum: u32 = near(i / width, halfh, height)
                        .flat_map(|y| near(i % width, halfw, width).map(move |x| y * width + x))
                        .map(|at| u32::from(img[at]))
                        .sum();
                    let dark = (u32::from(img[i]) + 3) << (logwindw + logwindh) < sum;
                    assert_eq!(
                        out,
                        if dark { 0xFF } else { 0 },
                        "{width}x{height}, pixel {i}"
                    );
                }
            }
        }
    }

    #[test]
    fn test_binarize_sums_do_not_overflow() {
        // Wide enough for the sum of its columns to wrap.
        let (width, height) = (40_000, 2);
        let mut img = vec![255; width * height];
        let dark = [0, 32_895, width - 1, 2 * width - 1];
        for i in dark {
            img[i] = 0;
        }
        let mask = binarize_with_window(&img, width, height, 8, 8);
        for (i, &out) in mask.iter().enumerate() {
            let expected = if dark.contains(&i) { 0xFF } else { 0 };
            assert_eq!(out, expected, "pixel {i}");
        }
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
