//! SQCode decoder module
//!
//! Rust port based on C code from the ZBar library.
//! Original C code copyright (C) 2018 Javier Serrano Polo <javier@jasp.net>
//! Licensed under LGPL 3.0 or later

use std::ops::Range;

use crate::{SymbolType, image_data::ImageData, symbol::Symbol};

#[derive(Debug, Copy, Clone, PartialEq)]
enum Shape {
    Dot,
    Corner,
    #[allow(dead_code)]
    Other,
    Void,
}

#[derive(Debug, Copy, Clone)]
struct Point {
    x: f32,
    y: f32,
}

#[derive(Debug, Copy, Clone)]
struct Dot {
    shape_type: Shape,
    x0: u32,
    y0: u32,
    width: u32,
    height: u32,
    center: Point,
}

#[derive(Default)]
pub struct SqReader {
    enabled: bool,
}

impl SqReader {
    pub(crate) fn set_enabled(&mut self, enabled: bool) {
        self.enabled = enabled
    }

    pub(crate) fn reset(&mut self) {
        self.enabled = true
    }

    /// Main SQCode decoding function
    ///
    /// # Safety
    ///
    /// All pointers must be valid and properly initialized. The caller must ensure:
    /// - `reader` points to a valid `SqReader` instance
    /// - `iscn` points to a valid `ImageScanner` instance
    /// - `img` points to a valid `ImageData` with properly initialized image data
    pub(crate) fn decode(&mut self, img: &mut ImageData) -> Result<Option<Symbol>, ()> {
        if !self.enabled {
            return Ok(None);
        }

        // Find starting pixel
        let (width, height) = (img.width as usize, img.height as usize);
        let Some(start) = first_black(&img.data[..width * height]) else {
            return Err(());
        };
        let mut scan_x = (start % width) as u32;
        let mut scan_y = (start / width) as u32;

        // Scan starting dot
        let mut start_dot = Dot {
            shape_type: Shape::Void,
            x0: 0,
            y0: 0,
            width: 0,
            height: 0,
            center: Point { x: 0.0, y: 0.0 },
        };
        sq_scan_shape(img, &mut start_dot, scan_x as i32, scan_y as i32);

        let start_corner = start_dot.shape_type == Shape::Corner;

        let mut top_border: Vec<Point>;
        let mut left_border: Vec<Point>;
        let mut right_border: Vec<Point>;
        let mut bottom_border: Vec<Point>;

        let mut border_len;
        if start_corner {
            border_len = 0;
            top_border = Vec::new();
        } else {
            border_len = 1;
            top_border = vec![start_dot.center];
        }

        // Scan left from starting dot
        let mut top_left_dot = start_dot;
        while find_left_dot(img, &top_left_dot, &mut scan_x, &mut scan_y) {
            sq_scan_shape(img, &mut top_left_dot, scan_x as i32, scan_y as i32);
            if top_left_dot.shape_type != Shape::Dot {
                return Err(());
            }
            if border_len > 0 {
                border_len += 2;
                top_border.reserve(2);
                top_border.insert(0, top_left_dot.center);
                top_border.insert(1, Point { x: 0.0, y: 0.0 });
                let middle = Point {
                    x: (top_border[0].x + top_border[2].x) / 2.0,
                    y: (top_border[0].y + top_border[2].y) / 2.0,
                };
                top_border[1] = middle;
            } else {
                border_len = 1;
                top_border = vec![top_left_dot.center];
            }
        }
        if top_left_dot.shape_type != Shape::Dot {
            return Err(());
        }

        // Scan right from starting dot
        let mut top_right_dot = start_dot;
        if !start_corner {
            while find_right_dot(img, &top_right_dot, &mut scan_x, &mut scan_y) {
                sq_scan_shape(img, &mut top_right_dot, scan_x as i32, scan_y as i32);
                if top_right_dot.shape_type == Shape::Corner {
                    break;
                }
                if top_right_dot.shape_type != Shape::Dot {
                    return Err(());
                }
                border_len += 2;
                top_border.push(top_right_dot.center);
                let len = top_border.len();
                top_border.insert(len - 1, Point { x: 0.0, y: 0.0 });
                let len = top_border.len();
                let middle = Point {
                    x: (top_border[len - 3].x + top_border[len - 1].x) / 2.0,
                    y: (top_border[len - 3].y + top_border[len - 1].y) / 2.0,
                };
                top_border[len - 2] = middle;
            }
        }

        if border_len < 3 {
            return Err(());
        }

        let inc_x = top_border[border_len - 1].x - top_border[border_len - 3].x;
        let inc_y = top_border[border_len - 1].y - top_border[border_len - 3].y;
        border_len += 3;
        top_border.resize(border_len, Point { x: 0.0, y: 0.0 });
        top_border[border_len - 3].x = top_border[border_len - 4].x + 0.5 * inc_x;
        top_border[border_len - 3].y = top_border[border_len - 4].y + 0.5 * inc_y;
        top_border[border_len - 2].x = top_border[border_len - 4].x + inc_x;
        top_border[border_len - 2].y = top_border[border_len - 4].y + inc_y;
        top_border[border_len - 1].x = top_border[border_len - 4].x + 1.5 * inc_x;
        top_border[border_len - 1].y = top_border[border_len - 4].y + 1.5 * inc_y;

        // Scan left border
        left_border = vec![Point { x: 0.0, y: 0.0 }; border_len];
        left_border[0] = top_border[0];

        let mut bottom_left_dot = top_left_dot;
        let mut cur_len = 1;
        while find_bottom_dot(img, &bottom_left_dot, &mut scan_x, &mut scan_y) {
            sq_scan_shape(img, &mut bottom_left_dot, scan_x as i32, scan_y as i32);
            if bottom_left_dot.shape_type == Shape::Corner {
                break;
            }
            if bottom_left_dot.shape_type != Shape::Dot {
                return Err(());
            }
            cur_len += 2;
            if cur_len > border_len {
                return Err(());
            }
            left_border[cur_len - 1] = bottom_left_dot.center;
            let middle = Point {
                x: (left_border[cur_len - 3].x + left_border[cur_len - 1].x) / 2.0,
                y: (left_border[cur_len - 3].y + left_border[cur_len - 1].y) / 2.0,
            };
            left_border[cur_len - 2] = middle;
        }

        if cur_len != border_len - 3 || bottom_left_dot.shape_type != Shape::Corner {
            return Err(());
        }

        let inc_x = left_border[cur_len - 1].x - left_border[cur_len - 3].x;
        let inc_y = left_border[cur_len - 1].y - left_border[cur_len - 3].y;
        left_border[border_len - 3].x = left_border[border_len - 4].x + 0.5 * inc_x;
        left_border[border_len - 3].y = left_border[border_len - 4].y + 0.5 * inc_y;
        left_border[border_len - 2].x = left_border[border_len - 4].x + inc_x;
        left_border[border_len - 2].y = left_border[border_len - 4].y + inc_y;
        left_border[border_len - 1].x = left_border[border_len - 4].x + 1.5 * inc_x;
        left_border[border_len - 1].y = left_border[border_len - 4].y + 1.5 * inc_y;

        // Scan right border
        right_border = vec![Point { x: 0.0, y: 0.0 }; border_len];

        let mut bottom_right_dot = top_right_dot;
        let mut cur_len = 3;
        while find_bottom_dot(img, &bottom_right_dot, &mut scan_x, &mut scan_y) {
            sq_scan_shape(img, &mut bottom_right_dot, scan_x as i32, scan_y as i32);
            if bottom_right_dot.shape_type != Shape::Dot {
                return Err(());
            }
            if cur_len == 3 {
                cur_len += 1;
                if cur_len > border_len {
                    return Err(());
                }
                right_border[cur_len - 1] = bottom_right_dot.center;
            } else {
                cur_len += 2;
                if cur_len > border_len {
                    return Err(());
                }
                right_border[cur_len - 1] = bottom_right_dot.center;
                let middle = Point {
                    x: (right_border[cur_len - 3].x + right_border[cur_len - 1].x) / 2.0,
                    y: (right_border[cur_len - 3].y + right_border[cur_len - 1].y) / 2.0,
                };
                right_border[cur_len - 2] = middle;
            }
        }

        if cur_len != border_len || border_len < 6 {
            return Err(());
        }

        let inc_x = right_border[5].x - right_border[3].x;
        let inc_y = right_border[5].y - right_border[3].y;
        right_border[2].x = right_border[3].x - 0.5 * inc_x;
        right_border[2].y = right_border[3].y - 0.5 * inc_y;
        right_border[1].x = right_border[3].x - inc_x;
        right_border[1].y = right_border[3].y - inc_y;
        right_border[0].x = right_border[3].x - 1.5 * inc_x;
        right_border[0].y = right_border[3].y - 1.5 * inc_y;

        // Scan bottom border
        bottom_border = vec![Point { x: 0.0, y: 0.0 }; border_len];
        bottom_border[border_len - 1] = right_border[border_len - 1];

        let mut bottom_left2_dot = bottom_right_dot;
        let mut offset = border_len - 1;
        while find_left_dot(img, &bottom_left2_dot, &mut scan_x, &mut scan_y) {
            sq_scan_shape(img, &mut bottom_left2_dot, scan_x as i32, scan_y as i32);
            if bottom_left2_dot.shape_type == Shape::Corner {
                break;
            }
            if bottom_left2_dot.shape_type != Shape::Dot {
                return Err(());
            }
            if offset < 2 {
                return Err(());
            }
            offset -= 2;
            bottom_border[offset] = bottom_left2_dot.center;
            let middle = Point {
                x: (bottom_border[offset].x + bottom_border[offset + 2].x) / 2.0,
                y: (bottom_border[offset].y + bottom_border[offset + 2].y) / 2.0,
            };
            bottom_border[offset + 1] = middle;
        }

        if offset != 3 || bottom_left2_dot.shape_type != Shape::Corner {
            return Err(());
        }

        let inc_x = bottom_border[5].x - bottom_border[3].x;
        let inc_y = bottom_border[5].y - bottom_border[3].y;
        bottom_border[2].x = bottom_border[3].x - 0.5 * inc_x;
        bottom_border[2].y = bottom_border[3].y - 0.5 * inc_y;
        bottom_border[1].x = bottom_border[3].x - inc_x;
        bottom_border[1].y = bottom_border[3].y - inc_y;
        bottom_border[0].x = bottom_border[3].x - 1.5 * inc_x;
        bottom_border[0].y = bottom_border[3].y - 1.5 * inc_y;

        // Size check
        if !(8 + 2 * (1 + 2)..=65535).contains(&border_len) {
            return Err(());
        }

        let bit_side_len = border_len - 2 * (1 + 2);
        let bit_len = bit_side_len * bit_side_len;
        if bit_len % 8 != 0 {
            return Err(());
        }

        let byte_len = bit_len / 8;
        let mut buf = vec![0u8; byte_len];

        let mut idx = 0;
        for y in 3..=border_len - 4 {
            for x in 3..=border_len - 4 {
                let bottom_weight = y as f32 / (border_len - 1) as f32;
                let top_weight = 1.0 - bottom_weight;
                let right_weight = x as f32 / (border_len - 1) as f32;
                let left_weight = 1.0 - right_weight;

                let top_left_source_x = top_border[x].x + left_border[y].x - left_border[0].x;
                let top_left_source_y = top_border[x].y + left_border[y].y - left_border[0].y;

                let bottom_right_source_x =
                    bottom_border[x].x + right_border[y].x - right_border[border_len - 1].x;
                let bottom_right_source_y =
                    bottom_border[x].y + right_border[y].y - right_border[border_len - 1].y;

                let top_left_color =
                    sample_pixel(img, top_left_source_x, top_left_source_y).ok_or(())?;
                let bottom_right_color =
                    sample_pixel(img, bottom_right_source_x, bottom_right_source_y).ok_or(())?;

                let mixed_color = ((top_weight + left_weight) * top_left_color as f32
                    + (bottom_weight + right_weight) * bottom_right_color as f32)
                    / 2.0;

                if is_black_color(mixed_color as u8) {
                    buf[idx / 8] |= 1 << (7 - (idx % 8));
                }
                idx += 1;
            }
        }

        sq_extract_text(&buf, byte_len).map(Some)
    }
}

/// Build the symbol from the sampled bit matrix.
///
/// zbar base64-encodes this before reporting it, because `zbar_symbol_get_data`
/// hands back a NUL-terminated `const char *` and the payload is arbitrary
/// binary: the SQ Code decoder implements no data layer at all — no error
/// correction, no encoding mode, no de-masking — so what comes out is the raw
/// sampled bits. That constraint does not exist here, where symbol data is a
/// length-delimited byte slice, so the bits are reported as they are and any
/// caller wanting base64 can encode them.
fn sq_extract_text(buf: &[u8], len: usize) -> Result<Symbol, ()> {
    let mut sym = Symbol::new(SymbolType::SqCode);
    sym.data = buf[..len].to_vec();
    Ok(sym)
}

fn is_black_color(c: u8) -> bool {
    c <= 0x7f
}

/// The position of the first black pixel.
fn first_black(pixels: &[u8]) -> Option<usize> {
    let (chunks, _) = pixels.as_chunks();
    let white = 16 * chunks.iter().take_while(|c| !any_black(c)).count();
    let found = pixels[white..].iter().position(|&p| is_black_color(p))?;
    Some(white + found)
}

/// The position of the last black pixel.
fn last_black(pixels: &[u8]) -> Option<usize> {
    let (_, chunks) = pixels.as_rchunks();
    let white = 16 * chunks.iter().rev().take_while(|c| !any_black(c)).count();
    let rest = &pixels[..pixels.len() - white];
    rest.iter().rposition(|&p| is_black_color(p))
}

/// Checks every pixel without stopping early, which compiles to SIMD.
fn any_black(pixels: &[u8; 16]) -> bool {
    pixels.iter().fold(false, |any, &p| any | is_black_color(p))
}

/// The part of row `y` in `xs` that is inside the image, and where it starts.
fn clamped_row(img: &ImageData, y: i32, xs: Range<i32>) -> (usize, &[u8]) {
    let width = img.width as i32;
    let (start, end) = (xs.start.clamp(0, width), xs.end.clamp(0, width));
    if y < 0 || y >= img.height as i32 || start >= end {
        return (0, &[]);
    }
    let row = &img.data[y as usize * width as usize..][..width as usize];
    (start as usize, &row[start as usize..end as usize])
}

fn first_black_in_row(img: &ImageData, y: i32, xs: Range<i32>) -> Option<u32> {
    let (start, row) = clamped_row(img, y, xs);
    first_black(row).map(|i| (start + i) as u32)
}

fn last_black_in_row(img: &ImageData, y: i32, xs: Range<i32>) -> Option<u32> {
    let (start, row) = clamped_row(img, y, xs);
    last_black(row).map(|i| (start + i) as u32)
}

fn is_black(img: &ImageData, x: i32, y: i32) -> bool {
    if x < 0 || x >= img.width as i32 || y < 0 || y >= img.height as i32 {
        return false;
    }
    let data = &img.data;
    let idx = y as usize * img.width as usize + x as usize;
    is_black_color(data[idx])
}

fn sample_pixel(img: &ImageData, x: f32, y: f32) -> Option<u8> {
    if !x.is_finite() || !y.is_finite() || x < 0.0 || y < 0.0 {
        return None;
    }
    let sx = x as usize;
    let sy = y as usize;
    let width = img.width as usize;
    let height = img.height as usize;
    if sx >= width || sy >= height {
        return None;
    }
    img.data.get(sy * width + sx).copied()
}

fn set_dot_center(dot: &mut Dot, x: f32, y: f32) {
    dot.center.x = x;
    dot.center.y = y;
}

fn sq_scan_shape(img: &ImageData, dot: &mut Dot, start_x: i32, start_y: i32) {
    if !is_black(img, start_x, start_y) {
        dot.shape_type = Shape::Void;
        dot.x0 = start_x as u32;
        dot.y0 = start_y as u32;
        dot.width = 0;
        dot.height = 0;
        set_dot_center(dot, start_x as f32, start_y as f32);
        return;
    }

    let mut x0 = start_x as u32;
    let mut y0 = start_y as u32;
    let mut width = 1u32;
    let mut height = 1u32;

    // Expand the shape to find all connected black pixels: move each side out
    // while there is black just past it, until no side can move.
    loop {
        let before = (width, height);
        let (left, right) = (x0 as i32 - 1, (x0 + width) as i32);
        while first_black_in_row(img, y0 as i32 - 1, left..right + 1).is_some() {
            y0 -= 1;
            height += 1;
        }
        while first_black_in_row(img, (y0 + height) as i32, left..right + 1).is_some() {
            height += 1;
        }
        let (top, bottom) = (y0 as i32, (y0 + height) as i32);
        while (top..bottom).any(|y| is_black(img, x0 as i32 - 1, y)) {
            x0 -= 1;
            width += 1;
        }
        while (top..bottom).any(|y| is_black(img, (x0 + width) as i32, y)) {
            width += 1;
        }
        if (width, height) == before {
            break;
        }
    }

    dot.x0 = x0;
    dot.y0 = y0;
    dot.width = width;
    dot.height = height;

    // Check if it's a corner shape
    if is_black(
        img,
        (x0 as f32 + 0.25 * width as f32) as i32,
        (y0 as f32 + 0.25 * height as f32) as i32,
    ) && !is_black(
        img,
        (x0 as f32 + 0.75 * width as f32) as i32,
        (y0 as f32 + 0.25 * height as f32) as i32,
    ) && !is_black(
        img,
        (x0 as f32 + 0.25 * width as f32) as i32,
        (y0 as f32 + 0.75 * height as f32) as i32,
    ) && is_black(
        img,
        (x0 as f32 + 0.75 * width as f32) as i32,
        (y0 as f32 + 0.75 * height as f32) as i32,
    ) {
        dot.shape_type = Shape::Corner;
        set_dot_center(
            dot,
            x0 as f32 + 0.5 * width as f32,
            y0 as f32 + 0.5 * height as f32,
        );
        return;
    }

    // Calculate weighted center for dot
    let mut x_sum = 0u64;
    let mut y_sum = 0u64;
    let mut total_weight = 0u64;

    for y in y0..y0 + height {
        let (_, row) = clamped_row(img, y as i32, x0 as i32..(x0 + width) as i32);
        let mut row_weight = 0;
        for (x, &pixel) in (u64::from(x0)..).zip(row) {
            let weight = if is_black_color(pixel) {
                u64::from(0xff - pixel)
            } else {
                0
            };
            row_weight += weight;
            x_sum += weight * x;
        }
        y_sum += row_weight * u64::from(y);
        total_weight += row_weight;
    }

    dot.shape_type = Shape::Dot;
    set_dot_center(
        dot,
        x_sum as f32 / total_weight as f32 + 0.5,
        y_sum as f32 / total_weight as f32 + 0.5,
    );
}

fn find_left_dot(img: &ImageData, dot: &Dot, found_x: &mut u32, found_y: &mut u32) -> bool {
    let y_end = dot.y0.saturating_add(dot.height);
    for y in dot.y0..y_end {
        let x_end = dot.x0 as i32;
        if let Some(x) = last_black_in_row(img, y as i32, x_end - 2 * dot.width as i32..x_end) {
            *found_x = x;
            *found_y = y;
            return true;
        }
    }
    false
}

fn find_right_dot(img: &ImageData, dot: &Dot, found_x: &mut u32, found_y: &mut u32) -> bool {
    let y_end = dot.y0.saturating_add(dot.height);
    let x_start = dot.x0.saturating_add(dot.width);
    let x_end = dot.x0.saturating_add(3 * dot.width);

    for y in dot.y0..y_end {
        if let Some(x) = first_black_in_row(img, y as i32, x_start as i32..x_end as i32) {
            *found_x = x;
            *found_y = y;
            return true;
        }
    }
    false
}

fn find_bottom_dot(img: &ImageData, dot: &Dot, found_x: &mut u32, found_y: &mut u32) -> bool {
    let x_end = dot
        .x0
        .checked_add(dot.width)
        .and_then(|v| v.checked_sub(1))
        .unwrap_or(0);
    let y_start = dot.y0.saturating_add(dot.height);
    let y_end = dot.y0.saturating_add(3 * dot.height).min(img.height);

    for x in (dot.x0..=x_end).rev() {
        for y in y_start..y_end {
            if is_black(img, x as i32, y as i32) {
                *found_x = x;
                *found_y = y;
                return true;
            }
        }
    }
    false
}

#[cfg(test)]
mod tests {
    use rand::{RngExt, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    use super::*;

    /// zbar's shape growth, which starts over after every pixel it adds.
    /// Returns the left, top, width and height.
    fn grow_by_pixel(img: &ImageData, start_x: i32, start_y: i32) -> (u32, u32, u32, u32) {
        let mut x0 = start_x as u32;
        let mut y0 = start_y as u32;
        let mut width = 1u32;
        let mut height = 1u32;

        loop {
            let mut found_new = false;

            for x in (x0 as i32 - 1)..=(x0 as i32 + width as i32) {
                if is_black(img, x, y0 as i32 - 1) {
                    y0 -= 1;
                    height += 1;
                    found_new = true;
                    break;
                }
                if is_black(img, x, y0 as i32 + height as i32) {
                    height += 1;
                    found_new = true;
                    break;
                }
            }

            if found_new {
                continue;
            }

            let y_end = y0.saturating_add(height);
            for y in y0..y_end {
                if is_black(img, x0 as i32 - 1, y as i32) {
                    x0 -= 1;
                    width += 1;
                    found_new = true;
                    break;
                }
                if is_black(img, x0 as i32 + width as i32, y as i32) {
                    width += 1;
                    found_new = true;
                    break;
                }
            }

            if !found_new {
                break;
            }
        }

        (x0, y0, width, height)
    }

    fn center_by_pixel(img: &ImageData, (x0, y0, width, height): (u32, u32, u32, u32)) -> Point {
        let (mut x_sum, mut y_sum, mut total) = (0, 0, 0);
        for y in y0..y0 + height {
            for x in x0..x0 + width {
                if is_black(img, x as i32, y as i32) {
                    let weight = 0xff - u64::from(img.data[(y * img.width + x) as usize]);
                    x_sum += weight * u64::from(x);
                    y_sum += weight * u64::from(y);
                    total += weight;
                }
            }
        }
        Point {
            x: x_sum as f32 / total as f32 + 0.5,
            y: y_sum as f32 / total as f32 + 0.5,
        }
    }

    /// The first black pixel among `points`, checking each in turn.
    fn first_by_pixel(
        img: &ImageData,
        mut points: impl Iterator<Item = (i32, i32)>,
    ) -> Option<(u32, u32)> {
        points
            .find(|&(x, y)| is_black(img, x, y))
            .map(|(x, y)| (x as u32, y as u32))
    }

    /// Gray rectangles, some overlapping, with a little noise on top.
    fn random_image(rng: &mut ChaCha8Rng) -> ImageData {
        let (width, height) = (rng.random_range(1..90u32), rng.random_range(1..60u32));
        let mut data = vec![255; (width * height) as usize];
        for _ in 0..rng.random_range(0..12) {
            let (x0, y0) = (rng.random_range(0..width), rng.random_range(0..height));
            let (w, h) = (rng.random_range(1..25), rng.random_range(1..25));
            let level = rng.random_range(0..=255);
            for y in y0..(y0 + h).min(height) {
                for x in x0..(x0 + w).min(width) {
                    data[(y * width + x) as usize] = level;
                }
            }
        }
        for _ in 0..rng.random_range(0..20) {
            let i = rng.random_range(0..data.len());
            data[i] = rng.random();
        }
        ImageData {
            width,
            height,
            data,
        }
    }

    #[test]
    fn searches_match_checking_each_pixel() {
        let mut rng = ChaCha8Rng::seed_from_u64(0);
        let (mut shapes, mut found) = (0, 0);
        for _ in 0..3_000 {
            let img = random_image(&mut rng);
            let (w, h) = (img.width as i32, img.height as i32);
            let all = (0..h).flat_map(|y| (0..w).map(move |x| (x, y)));
            let first =
                first_black(&img.data).map(|i| (i as u32 % img.width, i as u32 / img.width));
            assert_eq!(first, first_by_pixel(&img, all));

            let (x, y) = (rng.random_range(0..w), rng.random_range(0..h));
            if !is_black(&img, x, y) {
                continue;
            }
            shapes += 1;
            let mut dot = Dot {
                shape_type: Shape::Void,
                x0: 0,
                y0: 0,
                width: 0,
                height: 0,
                center: Point { x: 0.0, y: 0.0 },
            };
            sq_scan_shape(&img, &mut dot, x, y);
            let bounds = (dot.x0, dot.y0, dot.width, dot.height);
            assert_eq!(bounds, grow_by_pixel(&img, x, y));
            if dot.shape_type == Shape::Dot {
                let center = center_by_pixel(&img, bounds);
                assert_eq!((dot.center.x, dot.center.y), (center.x, center.y));
            }

            let (x0, y0) = (dot.x0 as i32, dot.y0 as i32);
            let (x1, y1) = (x0 + dot.width as i32, y0 + dot.height as i32);
            let (reach_x, reach_y) = (2 * dot.width as i32, 2 * dot.height as i32);
            let left = (y0..y1).flat_map(|y| (x0 - reach_x..x0).rev().map(move |x| (x, y)));
            let right = (y0..y1).flat_map(|y| (x1..x1 + reach_x).map(move |x| (x, y)));
            let bottom = (x0..x1)
                .rev()
                .flat_map(|x| (y1..y1 + reach_y).map(move |y| (x, y)));
            type Find = fn(&ImageData, &Dot, &mut u32, &mut u32) -> bool;
            for (find, expected) in [
                (find_left_dot as Find, first_by_pixel(&img, left)),
                (find_right_dot, first_by_pixel(&img, right)),
                (find_bottom_dot, first_by_pixel(&img, bottom)),
            ] {
                let (mut x, mut y) = (0, 0);
                let actual = find(&img, &dot, &mut x, &mut y).then_some((x, y));
                assert_eq!(actual, expected);
                found += usize::from(actual.is_some());
            }
        }
        assert!(
            shapes > 500 && found > 200,
            "{shapes} shapes, {found} found"
        );
    }

    #[test]
    fn sample_pixel_rejects_out_of_bounds_and_non_finite_coords() {
        let img = ImageData {
            width: 4,
            height: 3,
            data: (0..12u8).collect(),
        };
        assert_eq!(sample_pixel(&img, 0.0, 0.0), Some(0));
        assert_eq!(sample_pixel(&img, 3.9, 2.9), Some(11));
        assert_eq!(sample_pixel(&img, -0.1, 0.0), None);
        assert_eq!(sample_pixel(&img, 0.0, -1.0), None);
        assert_eq!(sample_pixel(&img, 4.0, 0.0), None);
        assert_eq!(sample_pixel(&img, 0.0, 3.0), None);
        assert_eq!(sample_pixel(&img, f32::NAN, 0.0), None);
        assert_eq!(sample_pixel(&img, f32::INFINITY, 0.0), None);
    }

    #[test]
    fn decode_rejects_slanted_border_whose_samples_leave_image() {
        // Sloping top border + tight bottom margin causes extrapolated interior
        // sample coordinates to exceed image height; decode must return Err
        // rather than panic.
        let (w, h) = (76u32, 59u32);
        let mut data = vec![255u8; (w * h) as usize];
        let mut fill_rect = |x0: u32, y0: u32, rw: u32, rh: u32| {
            for y in y0..(y0 + rh).min(h) {
                for x in x0..(x0 + rw).min(w) {
                    data[(y * w + x) as usize] = 0;
                }
            }
        };
        // Top border: 6 dots sloping downward, then top-right corner.
        for i in 0..6u32 {
            fill_rect(4 + i * 8, 2 + i * 3, 4, 4);
        }
        fill_rect(52, 20, 4, 4);
        fill_rect(56, 24, 4, 4);

        // Left border: 5 dots below top-left dot, then bottom-left corner.
        for i in 1..=5u32 {
            fill_rect(4, 2 + i * 8, 4, 4);
        }
        fill_rect(4, 50, 4, 4);
        fill_rect(8, 54, 4, 4);

        // Right border: 6 dots below top-right corner at tighter pitch.
        for i in 0..6u32 {
            fill_rect(54, 30 + i * 5, 4, 4);
        }

        // Bottom border: 5 dots going left from bottom-right dot to bottom-left corner.
        for i in 1..=5u32 {
            fill_rect(54 - i * 8, 55, 4, 4);
        }

        let mut img = ImageData {
            width: w,
            height: h,
            data,
        };
        let mut reader = SqReader::default();
        reader.set_enabled(true);
        assert!(reader.decode(&mut img).is_err());
    }
}
