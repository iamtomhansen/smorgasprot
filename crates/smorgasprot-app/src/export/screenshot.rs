//! Viewport screenshot encoding.

/// Writes `image` cropped to `viewport_rect` (in points) as an RGBA PNG.
pub fn write_viewport_png(
    path: &std::path::Path,
    image: &egui::ColorImage,
    viewport_rect: Option<egui::Rect>,
    pixels_per_point: f32,
) -> Result<(), String> {
    let cropped;
    let src = if let Some(rect) = viewport_rect {
        cropped = image.region(&rect, Some(pixels_per_point));
        &cropped
    } else {
        image
    };
    let [w, h] = src.size;
    if w == 0 || h == 0 {
        return Err("Viewport has zero area.".into());
    }
    let file = std::fs::File::create(path).map_err(|e| format!("Failed to create {}: {e}", path.display()))?;
    let mut encoder = png::Encoder::new(std::io::BufWriter::new(file), w as u32, h as u32);
    encoder.set_color(png::ColorType::Rgba);
    encoder.set_depth(png::BitDepth::Eight);
    let mut writer = encoder.write_header().map_err(|e| format!("PNG header error: {e}"))?;
    // egui's pixels are premultiplied; PNG stores straight alpha (identical for opaque pixels).
    let bytes: Vec<u8> = src.pixels.iter().flat_map(|c| c.to_srgba_unmultiplied()).collect();
    writer.write_image_data(&bytes).map_err(|e| format!("PNG write error: {e}"))?;
    Ok(())
}
