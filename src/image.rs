//! Image handling and format support
//!
//! This module provides the [`Image`] type for holding barcode image data.
//! Images must be in grayscale format (8-bit luminance).
//!
//! # Example
//!
//! ```
//! use zedbar::{Image, Scanner};
//!
//! // Create image from grayscale data
//! let width = 640;
//! let height = 480;
//! let data = vec![0u8; (width * height) as usize];
//! let mut image = Image::from_gray(&data, width, height).unwrap();
//!
//! // Scan the image
//! let mut scanner = Scanner::new();
//! let symbols = scanner.scan(&mut image);
//! ```

use crate::image_data::ImageData;
use crate::{Error, Result};

/// An image containing barcode data
#[derive(Default)]
pub struct Image {
    image: ImageData,
}

impl Image {
    pub(crate) fn as_mut_image(&mut self) -> &mut ImageData {
        &mut self.image
    }

    /// Create an image from grayscale data
    pub fn from_gray(data: &[u8], width: u32, height: u32) -> Result<Self> {
        if (data.len() as u64) != (width as u64) * (height as u64) {
            return Err(Error::Invalid);
        }

        let mut image = Self::default();
        image.image.width = width;
        image.image.height = height;
        image.image.data.extend_from_slice(data);
        Ok(image)
    }

    /// Get the image width
    pub fn width(&self) -> u32 {
        self.image.width
    }

    /// Get the image height  
    pub fn height(&self) -> u32 {
        self.image.height
    }

    /// Get access to the raw image data
    pub fn data(&self) -> &[u8] {
        &self.image.data
    }

    /// Crop a rectangular region from the image.
    ///
    /// Returns `None` if the region is out of bounds or empty.
    pub fn crop(&self, x: u32, y: u32, width: u32, height: u32) -> Option<Self> {
        self.image
            .crop(x, y, width, height)
            .map(|image| Image { image })
    }

    /// Upscale the image by an integer factor using bilinear interpolation.
    ///
    /// Returns `None` if `scale` < 2, the image is empty, or the new
    /// dimensions would overflow.
    pub fn upscale(&self, scale: u32) -> Option<Self> {
        self.image.upscale(scale).map(|image| Image { image })
    }

    /// Downscale the image by an integer factor using a box filter twice
    /// the size of the step.
    ///
    /// The overlapping window suppresses periodic texture up to twice the
    /// step, such as the pixel grid in a photo of a screen, which a plain
    /// `factor x factor` average would alias rather than remove. Output
    /// pixel `(x, y)` is centered on source pixel
    /// `(x * factor + factor, y * factor + factor)`.
    ///
    /// Returns `None` if `factor` < 2 or either side is shorter than one
    /// window, `2 * factor`.
    pub fn downscale(&self, factor: u32) -> Option<Self> {
        self.image.downscale(factor).map(|image| Image { image })
    }

    /// Smooth the image with a 3x3 Gaussian kernel.
    ///
    /// The kernel is `[1, 2, 1]` in each direction, so it removes texture
    /// one or two pixels across, such as the halftone speckle of a scanned
    /// print, while leaving modules of four pixels or more intact. Borders
    /// are clamped. The dimensions are unchanged.
    pub fn smooth(&self) -> Self {
        Image {
            image: self.image.smooth(),
        }
    }
}

#[cfg(feature = "image")]
impl Image {
    /// Create an image from a decoded [`image::DynamicImage`], compositing
    /// any transparency over a white background.
    ///
    /// Prefer this over `img.to_luma8()`: converting an image with an alpha
    /// channel straight to grayscale discards the alpha, so a barcode drawn
    /// in black on a transparent background — the usual shape of one
    /// rendered from SVG — becomes black on black and cannot be found.
    /// Compositing over white first treats transparent areas as the quiet
    /// zone they are meant to represent.
    ///
    /// Images without an alpha channel take the direct conversion, so this
    /// is equivalent to `to_luma8()` for them.
    ///
    /// # Example
    ///
    /// ```no_run
    /// use zedbar::{Image, Scanner};
    ///
    /// let img = image::open("barcode.png").unwrap();
    /// let mut img = Image::from_dynamic(&img).unwrap();
    /// let symbols = Scanner::new().scan(&mut img);
    /// ```
    pub fn from_dynamic(img: &::image::DynamicImage) -> Result<Self> {
        let gray = to_luma_over_white(img);
        let (width, height) = gray.dimensions();
        let data = gray.into_raw();
        if (data.len() as u64) != (width as u64) * (height as u64) {
            return Err(Error::Invalid);
        }
        Ok(Self {
            image: ImageData {
                width,
                height,
                data,
            },
        })
    }
}

/// Composite an 8-bit channel over white using `a` in `[0, 255]`.
#[cfg(feature = "image")]
#[inline]
fn over_white(c: u8, a: u8) -> u8 {
    ((c as u32 * a as u32 + 255 * (255 - a as u32) + 127) / 255).min(255) as u8
}

/// Convert to grayscale, compositing any alpha channel over white.
#[cfg(feature = "image")]
fn to_luma_over_white(img: &::image::DynamicImage) -> ::image::GrayImage {
    use ::image::{DynamicImage, GrayImage, Luma};
    use std::borrow::Cow;

    if !img.color().has_alpha() {
        return img.to_luma8();
    }

    if let DynamicImage::ImageLumaA8(la) = img {
        let mut gray = GrayImage::new(la.width(), la.height());
        for (dst, src) in gray.pixels_mut().zip(la.pixels()) {
            let [l, a] = src.0;
            *dst = Luma([over_white(l, a)]);
        }
        return gray;
    }

    let rgba = match img {
        DynamicImage::ImageRgba8(buf) => Cow::Borrowed(buf),
        _ => Cow::Owned(img.to_rgba8()),
    };
    let mut gray = GrayImage::new(rgba.width(), rgba.height());
    for (dst, src) in gray.pixels_mut().zip(rgba.pixels()) {
        let [r, g, b, a] = src.0;
        let r = u32::from(over_white(r, a));
        let g = u32::from(over_white(g, a));
        let b = u32::from(over_white(b, a));
        // Matches `image`'s rounded BT.709 luminance conversion in `to_luma8()`.
        *dst = Luma([((2126 * r + 7152 * g + 722 * b + 5000) / 10000) as u8]);
    }
    gray
}

#[cfg(all(test, feature = "image"))]
mod tests {
    use super::*;
    use ::image::{DynamicImage, GrayAlphaImage, LumaA, Rgb, RgbImage, Rgba, RgbaImage};

    #[test]
    fn from_dynamic_rgba8_matches_rgb_compositing() {
        let mut rgba = RgbaImage::new(8, 8);
        let mut expected_rgb = RgbImage::new(8, 8);
        for (i, (src, dst)) in rgba.pixels_mut().zip(expected_rgb.pixels_mut()).enumerate() {
            let r = (i * 17) as u8;
            let g = (i * 31) as u8;
            let b = (i * 53) as u8;
            let a = match i % 4 {
                0 => 0,
                1 => 85,
                2 => 170,
                _ => 255,
            };
            *src = Rgba([r, g, b, a]);
            *dst = Rgb([over_white(r, a), over_white(g, a), over_white(b, a)]);
        }

        let actual = Image::from_dynamic(&DynamicImage::ImageRgba8(rgba)).expect("convert");
        let expected = DynamicImage::ImageRgb8(expected_rgb).to_luma8();
        assert_eq!(actual.data(), expected.as_raw());
    }

    #[test]
    fn from_dynamic_luma_alpha8_composites_over_white() {
        let mut la = GrayAlphaImage::new(4, 1);
        la.put_pixel(0, 0, LumaA([0, 0])); // fully transparent black -> white
        la.put_pixel(1, 0, LumaA([0, 255])); // opaque black -> black
        la.put_pixel(2, 0, LumaA([0, 128])); // ~50% black over white
        la.put_pixel(3, 0, LumaA([100, 255])); // opaque gray -> unchanged

        let img = Image::from_dynamic(&DynamicImage::ImageLumaA8(la)).expect("convert");
        assert_eq!(img.data(), &[255, 0, over_white(0, 128), 100]);
    }
}
