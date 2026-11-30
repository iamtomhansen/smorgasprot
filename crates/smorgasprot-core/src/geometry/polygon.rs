//! Planar polygon utilities.

use glam::Vec2;

/// Signed area of a closed polygon (positive when counter-clockwise).
pub fn signed_area(poly: &[Vec2]) -> f32 {
    let n = poly.len();
    0.5 * (0..n).map(|i| poly[i].perp_dot(poly[(i + 1) % n])).sum::<f32>()
}

/// Sutherland–Hodgman clip of a convex polygon to `x · normal ≤ offset`. `tags[k]` labels the edge
/// starting at `vertices[k]`; edges created along the clip line get `clip_tag`.
pub fn clip_half_plane<T: Copy>(
    vertices: &[Vec2],
    tags: &[T],
    normal: Vec2,
    offset: f32,
    clip_tag: T,
) -> (Vec<Vec2>, Vec<T>) {
    let m = vertices.len();
    let mut out_vertices = Vec::with_capacity(m + 1);
    let mut out_tags = Vec::with_capacity(m + 1);
    for k in 0..m {
        let (a, b) = (vertices[k], vertices[(k + 1) % m]);
        let (da, db) = (a.dot(normal) - offset, b.dot(normal) - offset);
        let crossing = || a.lerp(b, da / (da - db));
        match (da <= 0.0, db <= 0.0) {
            (true, true) => {
                out_vertices.push(a);
                out_tags.push(tags[k]);
            }
            (true, false) => {
                out_vertices.push(a);
                out_tags.push(tags[k]);
                out_vertices.push(crossing());
                out_tags.push(clip_tag);
            }
            (false, true) => {
                out_vertices.push(crossing());
                out_tags.push(tags[k]);
            }
            (false, false) => {}
        }
    }
    (out_vertices, out_tags)
}

/// Douglas–Peucker simplification of a closed polygon: drops vertices within `tolerance` of the
/// simplified outline.
pub fn simplify_closed(poly: &[Vec2], tolerance: f32) -> Vec<Vec2> {
    let n = poly.len();
    if n <= 4 {
        return poly.to_vec();
    }
    // Split the loop at vertex 0 and the vertex farthest from it, then simplify both chains.
    let far = (1..n).max_by(|&a, &b| poly[0].distance_squared(poly[a]).total_cmp(&poly[0].distance_squared(poly[b])));
    let far = far.unwrap_or(n / 2);
    let mut keep = vec![false; n];
    keep[0] = true;
    keep[far] = true;
    let closed: Vec<Vec2> = poly.iter().copied().chain(std::iter::once(poly[0])).collect();
    let mut stack = vec![(0, far), (far, n)];
    while let Some((a, b)) = stack.pop() {
        let (pa, pb) = (closed[a], closed[b]);
        let farthest = (a + 1..b)
            .map(|k| (k, distance_to_segment(closed[k], pa, pb)))
            .max_by(|x, y| x.1.total_cmp(&y.1));
        if let Some((k, d)) = farthest
            && d > tolerance
        {
            keep[k % n] = true;
            stack.push((a, k));
            stack.push((k, b));
        }
    }
    poly.iter().zip(keep).filter_map(|(&p, k)| k.then_some(p)).collect()
}

fn distance_to_segment(p: Vec2, a: Vec2, b: Vec2) -> f32 {
    let ab = b - a;
    let t = if ab.length_squared() > 0.0 { ((p - a).dot(ab) / ab.length_squared()).clamp(0.0, 1.0) } else { 0.0 };
    p.distance(a + t * ab)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn clipping_a_square_in_half() {
        let square = [Vec2::new(0.0, 0.0), Vec2::new(2.0, 0.0), Vec2::new(2.0, 2.0), Vec2::new(0.0, 2.0)];
        let (half, tags) = clip_half_plane(&square, &[0, 1, 2, 3], Vec2::X, 1.0, 9);
        assert!((signed_area(&half) - 2.0).abs() < 1e-6);
        assert!(tags.contains(&9));
    }

    #[test]
    fn simplification_keeps_corners_and_drops_collinear_points() {
        let mut square = Vec::new();
        for k in 0..40 {
            let t = k as f32 / 10.0;
            square.push(match k / 10 {
                0 => Vec2::new(t, 0.0),
                1 => Vec2::new(1.0, t - 1.0),
                2 => Vec2::new(3.0 - t, 1.0),
                _ => Vec2::new(0.0, 4.0 - t),
            });
        }
        let simple = simplify_closed(&square, 1e-3);
        assert_eq!(simple.len(), 4);
        assert!((signed_area(&simple) - 1.0).abs() < 1e-5);
    }
}
