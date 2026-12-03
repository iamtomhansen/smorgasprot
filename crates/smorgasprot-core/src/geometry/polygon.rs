//! Planar polygon utilities.
//! 
//! ## Summary
//! Utilities for planar polygons. Normals are oriented using CCW winding (the right-hand rule).

use glam::Vec2;

/// Signed area of a closed polygon. Positive when counter-clockwise. Holes are clockwise.
/// Does not allow self-intersecting polygons (behaviour is undefined in that case).
/// https://en.wikipedia.org/wiki/Shoelace_formula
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

/// Splits polygon edges at their midpoints until none is longer than `max_edge` and no vertex or
/// point of `points` lies inside any edge's diametral circle. A Delaunay triangulation of all the
/// vertices then contains every edge (a conforming boundary); the outline's shape is unchanged.
pub fn split_encroached_edges(loops: &[Vec<Vec2>], points: &[Vec2], max_edge: f32) -> Vec<Vec<Vec2>> {
    // Splitting stops here, so acute corners, where midpoints keep encroaching, terminate.
    const MIN_EDGE: f32 = 1e-3;
    let obstacles: Vec<Vec2> = loops.iter().flatten().chain(points).copied().collect();
    let encroached = |a: Vec2, b: Vec2| {
        let (center, r_sq) = (0.5 * (a + b), 0.25 * a.distance_squared(b));
        obstacles.iter().any(|&p| p != a && p != b && p.distance_squared(center) < r_sq)
    };
    loops
        .iter()
        .map(|ring| {
            let mut out = Vec::with_capacity(ring.len());
            for k in 0..ring.len() {
                let (a, b) = (ring[k], ring[(k + 1) % ring.len()]);
                out.push(a);
                // Depth-first over sub-edges, emitting interior split points in order.
                let mut stack = vec![(a, b)];
                let mut pending = Vec::new();
                while let Some((p, q)) = stack.pop() {
                    let length = p.distance(q);
                    if length > MIN_EDGE && (length > max_edge || encroached(p, q)) {
                        let m = 0.5 * (p + q);
                        stack.push((m, q));
                        stack.push((p, m));
                    } else {
                        pending.push(q);
                    }
                }
                pending.pop(); // `b` itself starts the next edge.
                out.extend(pending);
            }
            out
        })
        .collect()
}

/// Simple distance from a point (`p`) to the nearest point on a line segment (`a`,`b`).
fn distance_to_segment(p: Vec2, a: Vec2, b: Vec2) -> f32 {
    let ab = b - a;
    let t = if ab.length_squared() > 0.0 { ((p - a).dot(ab) / ab.length_squared()).clamp(0.0, 1.0) } else { 0.0 };
    p.distance(a + t * ab)
}

/// Applies Chaikin's corner-cutting algorithm to smooth a closed polygon `poly`.
pub fn chaikin_smooth(poly: &[Vec2]) -> Vec<Vec2> {
    let n = poly.len();
    if n < 3 {
        return poly.to_vec();
    }
    let mut out = Vec::with_capacity(n * 2);
    for i in 0..n {
        let p0 = poly[i];
        let p1 = poly[(i + 1) % n];
        out.push(0.75 * p0 + 0.25 * p1);
        out.push(0.25 * p0 + 0.75 * p1);
    }
    out
}

/// Ear-clipping triangulation of a simple (non-self-intersecting) polygon, convex or concave.
pub fn triangulate_polygon(points: &[Vec2]) -> Vec<[u32; 3]> {
    let n = points.len();
    if n < 3 {
        return Vec::new();
    }

    // Area's sign gives the polygon's winding; ear-clipping needs it to tell convex corners from reflex ones.
    let signed_area_x2: f32 =
        (0..n).map(|i| { let (a, b) = (points[i], points[(i + 1) % n]); a.x * b.y - b.x * a.y }).sum();
    let ccw = signed_area_x2 > 0.0;
    let cross = |o: Vec2, a: Vec2, b: Vec2| (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x);
    let is_convex_corner = |prev: Vec2, cur: Vec2, next: Vec2| {
        let c = cross(prev, cur, next);
        if ccw { c > 0.0 } else { c < 0.0 }
    };
    let point_in_triangle = |p: Vec2, a: Vec2, b: Vec2, c: Vec2| {
        let (d1, d2, d3) = (cross(a, b, p), cross(b, c, p), cross(c, a, p));
        let (has_neg, has_pos) = (d1 < 0.0 || d2 < 0.0 || d3 < 0.0, d1 > 0.0 || d2 > 0.0 || d3 > 0.0);
        !(has_neg && has_pos)
    };

    let mut indices: Vec<u32> = (0..n as u32).collect();
    let mut triangles = Vec::with_capacity(n.saturating_sub(2));
    // Each successful clip removes one vertex; bail rather than loop forever on degenerate input.
    let mut remaining_attempts = n * n;
    while indices.len() > 3 && remaining_attempts > 0 {
        remaining_attempts -= 1;
        let m = indices.len();
        let mut clipped = false;
        for i in 0..m {
            let (ip, ic, inx) = (indices[(i + m - 1) % m], indices[i], indices[(i + 1) % m]);
            let (a, b, c) = (points[ip as usize], points[ic as usize], points[inx as usize]);
            if !is_convex_corner(a, b, c) {
                continue;
            }
            let is_ear = !indices
                .iter()
                .any(|&k| k != ip && k != ic && k != inx && point_in_triangle(points[k as usize], a, b, c));
            if is_ear {
                triangles.push([ip, ic, inx]);
                indices.remove(i);
                clipped = true;
                break;
            }
        }
        if !clipped {
            break;
        }
    }
    if indices.len() == 3 {
        triangles.push([indices[0], indices[1], indices[2]]);
    }
    triangles
}

/// Even-odd inside test across all loops, so separate pieces count as inside and holes do not.
pub fn point_in_loops(p: Vec2, loops: &[Vec<Vec2>]) -> bool {
    loops.iter().filter(|ring| point_in_polygon(p, ring)).count() % 2 == 1
}

/// Ear-clips each counter-clockwise loop independently, indexing into all loops concatenated.
/// Holes are not cut out; this is only the fallback when Delaunay triangulation fails.
pub fn triangulate_outer_loops(loops: &[Vec<Vec2>]) -> Vec<[u32; 3]> {
    let mut triangles = Vec::new();
    let mut offset = 0u32;
    for ring in loops {
        if signed_area(ring) > 0.0 {
            triangles.extend(triangulate_polygon(ring).into_iter().map(|t| t.map(|i| i + offset)));
        }
        offset += ring.len() as u32;
    }
    triangles
}

/// Ray-casting point-in-polygon test in 2D.
pub fn point_in_polygon(p: Vec2, poly: &[Vec2]) -> bool {
    let n = poly.len();
    if n < 3 {
        return false;
    }
    let mut inside = false;
    let mut j = n - 1;
    for i in 0..n {
        let pi = poly[i];
        let pj = poly[j];
        if ((pi.y > p.y) != (pj.y > p.y))
            && (p.x < (pj.x - pi.x) * (p.y - pi.y) / (pj.y - pi.y) + pi.x)
        {
            inside = !inside;
        }
        j = i;
    }
    inside
}

/// Returns true if `p` lies strictly inside the circumcircle of CCW triangle `(a, b, c)`.
fn in_circumcircle(p: Vec2, a: Vec2, b: Vec2, c: Vec2) -> bool {
    let (ax, ay) = ((a.x - p.x) as f64, (a.y - p.y) as f64);
    let (bx, by) = ((b.x - p.x) as f64, (b.y - p.y) as f64);
    let (cx, cy) = ((c.x - p.x) as f64, (c.y - p.y) as f64);
    let orient = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
    let det = (ax * ax + ay * ay) * (bx * cy - cx * by)
        - (bx * bx + by * by) * (ax * cy - cx * ay)
        + (cx * cx + cy * cy) * (ax * by - bx * ay);
    if orient >= 0.0 { det > 1e-10 } else { det < -1e-10 }
}

/// Bowyer–Watson 2D Delaunay triangulation of `points` (every `loops` vertex + interior Steiner
/// vertices), filtered to triangles whose centroid lies inside `loops`.
pub fn triangulate_delaunay_interior(loops: &[Vec<Vec2>], points: &[Vec2]) -> Vec<[u32; 3]> {
    let n = points.len();
    if n < 3 || loops.iter().all(|ring| ring.len() < 3) {
        return Vec::new();
    }

    let mut min_p = Vec2::splat(f32::INFINITY);
    let mut max_p = Vec2::splat(f32::NEG_INFINITY);
    for &p in points {
        min_p = min_p.min(p);
        max_p = max_p.max(p);
    }
    let span = (max_p.x - min_p.x).max(max_p.y - min_p.y).max(1.0);
    let mid = 0.5 * (min_p + max_p);

    // Super-triangle containing all points.
    let mut pts = Vec::with_capacity(n + 3);
    pts.extend_from_slice(points);
    let s0 = n;
    let s1 = n + 1;
    let s2 = n + 2;
    pts.push(Vec2::new(mid.x - 20.0 * span, mid.y - span));
    pts.push(Vec2::new(mid.x, mid.y + 20.0 * span));
    pts.push(Vec2::new(mid.x + 20.0 * span, mid.y - span));

    let mut tris: Vec<[usize; 3]> = vec![[s0, s1, s2]];

    for p_idx in 0..n {
        let p = pts[p_idx];
        let mut bad = Vec::new();
        for (ti, &[a, b, c]) in tris.iter().enumerate() {
            if in_circumcircle(p, pts[a], pts[b], pts[c]) {
                bad.push(ti);
            }
        }
        if bad.is_empty() {
            continue;
        }

        // Collect boundary edges of the polygonal hole (edges belonging to only 1 bad triangle).
        let mut edges: Vec<(usize, usize)> = Vec::with_capacity(bad.len() * 3);
        for &ti in &bad {
            let [a, b, c] = tris[ti];
            edges.push((a, b));
            edges.push((b, c));
            edges.push((c, a));
        }

        let mut poly_edges = Vec::new();
        for (ei, &(u, v)) in edges.iter().enumerate() {
            let shared = edges
                .iter()
                .enumerate()
                .any(|(ej, &(a, b))| ej != ei && ((a == u && b == v) || (a == v && b == u)));
            if !shared {
                poly_edges.push((u, v));
            }
        }

        // Remove bad triangles (in reverse index order).
        for &ti in bad.iter().rev() {
            tris.swap_remove(ti);
        }

        for (u, v) in poly_edges {
            tris.push([u, v, p_idx]);
        }
    }

    // Drop super-triangle vertices and keep only triangles inside the outline.
    let mut out = Vec::with_capacity(tris.len());
    for [a, b, c] in tris {
        if a >= n || b >= n || c >= n {
            continue;
        }
        let centroid = (pts[a] + pts[b] + pts[c]) / 3.0;
        if point_in_loops(centroid, loops) {
            // Ensure CCW winding.
            let cross = (pts[b] - pts[a]).perp_dot(pts[c] - pts[a]);
            if cross >= 0.0 {
                out.push([a as u32, b as u32, c as u32]);
            } else {
                out.push([a as u32, c as u32, b as u32]);
            }
        }
    }
    out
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
    fn encroached_edges_split_without_changing_shape() {
        let square = vec![vec![Vec2::new(0.0, 0.0), Vec2::new(4.0, 0.0), Vec2::new(4.0, 4.0), Vec2::new(0.0, 4.0)]];
        // A point just inside the bottom edge's diametral circle.
        let split = split_encroached_edges(&square, &[Vec2::new(2.0, 1.5)], 10.0);
        assert!(split[0].len() > 4);
        assert!((signed_area(&split[0]) - 16.0).abs() < 1e-5);
        assert!(split[0].iter().all(|p| p.y == 0.0 || p.x == 4.0 || p.y == 4.0 || p.x == 0.0));
        let short = split_encroached_edges(&square, &[], 1.0);
        assert_eq!(short[0].len(), 16);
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
