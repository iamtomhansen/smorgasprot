//! 2D power diagrams restricted to each site's own disc, with radii fitted to target areas.
//!
//! ## Summary
//! A Voronoi diagram to partition a plane into regions with straight edges. Uses a power function
//! to push the boundaries into each other, so larger sites claim more area when up against smaller
//! sites. The main function if [`fit_power_radii`] which takes a set of coordinates and target
//! areas and returns a [`PowerFit`], which contains the [`FittedRegion`]s, allowing both aggregate
//! and granular statistical analysis.
//! 
//! A site with center `c` and radius `ρ` claims every point `x` with power `|x − c|² − ρ² ≤ 0`.
//! Radii are then iteratively adjusted until every region has its target area.
//!
//! ## Considerations
//! - **Region geometry**: each region is a regular polygon, scaled to the disc's exact area, clipped
//!   by the radical axis of every overlapping site.
//! - **Fitting**: damped Newton on the concave dual in the weights `w = ρ²`. The Hessian couples
//!   neighbors through their shared radical edges (raising every weight in a crowd moves no
//!   interior boundary, so per-site steps cannot converge there); it is solved by preconditioned
//!   conjugate gradients. Newton needs every region non-empty (an empty region's area does not
//!   respond to its weight), so fitting starts from equal weights, where each region contains its
//!   own site, and the backtracking line search rejects any step that shrinks a region below a
//!   floor.

use std::collections::BTreeMap;
use std::f32::consts::PI;

use glam::Vec2;

use super::{SpatialGrid2D, clip_half_plane};

/// Polygon resolution of each disc.
const DISC_SEGMENTS: usize = 64;
/// Smallest Newton step fraction the line search tries before giving up.
const MIN_STEP_FRACTION: f32 = 1.0 / 64.0;

/// A single site's fitted region.
#[derive(Clone, Debug)]
pub struct FittedRegion {
    /// Fitted power radius `ρ` of the site.
    pub fitted_radius: f32,
    /// Target radius `√(target_area / π)` of the site.
    pub target_radius: f32,
    /// Area of the site's clipped region at `fitted_radius`.
    pub fitted_area: f32,
}

impl FittedRegion {
    /// Returns the signed relative error `(fitted_area − target_area) / target_area`.
    pub fn relative_area_error(&self) -> f32 {
        let target_area = self.target_radius * self.target_radius * PI;
        if target_area > 0.0 {
            (self.fitted_area - target_area) / target_area
        } else {
            0.0
        }
    }
}

/// Result of [`fit_power_radii`]: Contains the fitted reginos for the power diagram and a number
/// of methods for aggregate statistics from them.
#[derive(Clone, Debug)]
pub struct PowerFit {
    /// Per-site fitted radius, area, and target area, in input site order.
    pub regions: Vec<FittedRegion>,
    /// Newton iterations used to fit the power radii.
    pub iterations: usize,
    /// Relative area error tolerance requested by the caller.
    pub tolerance: f32,
}

impl PowerFit {
    /// Fitted radius `ρ` of each site, in input site order.
    pub fn radii(&self) -> Vec<f32> {
        self.regions.iter().map(|r| r.fitted_radius).collect()
    }

    /// Largest `|area − target| / target` across all sites.
    pub fn max_relative_area_error(&self) -> f32 {
        self.regions.iter().map(|r| r.relative_area_error().abs()).fold(0.0, f32::max)
    }

    /// Mean `|area − target| / target` across all sites.
    pub fn mean_relative_area_error(&self) -> f32 {
        if self.regions.is_empty() {
            return 0.0;
        }
        let sum: f32 = self.regions.iter().map(|r| r.relative_area_error().abs()).sum();
        sum / self.regions.len() as f32
    }

    /// Sum of fitted region areas across all sites.
    pub fn total_area(&self) -> f32 {
        self.regions.iter().map(|r| r.fitted_area).sum()
    }

    /// True if every site reached its target area within `tolerance`.
    pub fn converged(&self) -> bool {
        self.max_relative_area_error() <= self.tolerance
    }
}

/// Fits radii so each site's region has `target_areas[i]`, stopping once every relative error is
/// within `tolerance` or after `max_iterations` Newton steps.
pub fn fit_power_radii(
    centers: &[Vec2],
    target_areas: &[f32],
    tolerance: f32,
    max_iterations: usize,
) -> PowerFit {
    let targets: Vec<f32> = target_areas.iter().map(|&t| t.max(0.0)).collect();
    let mean_target = targets.iter().sum::<f32>() / targets.len().max(1) as f32;
    let mut weights = vec![mean_target / PI; targets.len()];
    let mut state = Regions::evaluate(centers, &weights);
    let mut iterations = 0;

    // Regions with a positive target must stay at least this large for Newton to stay valid.
    let area_floor = 0.5
        * targets
            .iter()
            .zip(&state.areas)
            .filter(|&(&t, _)| t > 0.0)
            .map(|(&t, &a)| t.min(a))
            .fold(f32::INFINITY, f32::min);
    let keeps_regions =
        |areas: &[f32]| targets.iter().zip(areas).all(|(&t, &a)| t <= 0.0 || a >= area_floor);

    while iterations < max_iterations {
        let residual: Vec<f32> = targets.iter().zip(&state.areas).map(|(t, a)| t - a).collect();
        if max_relative_error(&residual, &targets) <= tolerance {
            break;
        }
        iterations += 1;

        // 1. Newton direction: (∂A/∂w) Δw = target − area.
        let direction = state.solve(&residual);

        // 2. Backtrack until the residual shrinks enough without emptying any region.
        let norm = l2(&residual);
        let mut fraction = 1.0;
        let accepted = loop {
            let trial: Vec<f32> =
                weights.iter().zip(&direction).map(|(w, d)| (w + fraction * d).max(0.0)).collect();
            let trial_state = Regions::evaluate(centers, &trial);
            let trial_norm = l2(&targets.iter().zip(&trial_state.areas).map(|(t, a)| t - a).collect::<Vec<_>>());
            if trial_norm <= (1.0 - 0.5 * fraction) * norm && keeps_regions(&trial_state.areas) {
                break Some((trial, trial_state));
            }
            fraction *= 0.5;
            if fraction < MIN_STEP_FRACTION {
                break None;
            }
        };
        match accepted {
            Some((trial, trial_state)) => (weights, state) = (trial, trial_state),
            None => break,
        }
    }

    let regions = weights
        .into_iter()
        .zip(state.areas)
        .zip(targets)
        .map(|((w, fitted_area), target_area)| FittedRegion {
            fitted_radius: w.sqrt(),
            fitted_area,
            target_radius: (target_area / PI).sqrt(),
        })
        .collect();
    PowerFit { regions, iterations, tolerance }
}

/// On-the-fly check of the current maximum relative error. Used to check for convergence.
fn max_relative_error(residual: &[f32], targets: &[f32]) -> f32 {
    residual.iter().zip(targets).map(|(r, t)| r.abs() / t.max(1e-3)).fold(0.0, f32::max)
}

fn l2(v: &[f32]) -> f32 {
    v.iter().map(|x| x * x).sum::<f32>().sqrt()
}

/// Transient, internal data for on-the-fly evaluation of the area Jacobian.
/// Area Jacobian: `∂A/∂w` (symmetric, diagonally dominant).
struct Regions {
    areas: Vec<f32>,
    /// `∂A_i/∂w_i`.
    diagonal: Vec<f32>,
    /// `−∂A_i/∂w_j` for each neighbor `j` sharing a radical edge.
    coupling: Vec<Vec<(usize, f32)>>,
}

impl Regions {
    fn evaluate(centers: &[Vec2], weights: &[f32]) -> Self {
        let n = centers.len();
        let radii: Vec<f32> = weights.iter().map(|w| w.sqrt()).collect();
        let neighbors = overlapping_sites(centers, &radii);

        let mut areas = vec![0.0; n];
        let mut disc_terms = vec![0.0; n];
        // Each shared edge is measured from both sides; average them so the Jacobian is symmetric.
        // Ordered, so the sums below and hence the fit are the same on every run.
        let mut edges: BTreeMap<(usize, usize), (f32, f32)> = BTreeMap::new();
        // Regions are independent; the accumulation below stays sequential, in site order.
        let regions = crate::parallel::map_indices(n, |i| Region::build(i, centers, &radii, &neighbors[i]));
        for (i, region) in regions.into_iter().enumerate() {
            areas[i] = region.area;
            disc_terms[i] = region.disc_term;
            for (j, c) in region.radical_terms {
                let entry = edges.entry((i.min(j), i.max(j))).or_insert((0.0, 0.0));
                entry.0 += c;
                entry.1 += 1.0;
            }
        }

        let mut diagonal = disc_terms;
        let mut coupling = vec![Vec::new(); n];
        for ((i, j), (sum, count)) in edges {
            let c = sum / count;
            diagonal[i] += c;
            diagonal[j] += c;
            coupling[i].push((j, c));
            coupling[j].push((i, c));
        }
        // An empty region has no boundary to move; treat it as a free disc so it can regrow.
        for d in &mut diagonal {
            if *d < 1e-3 {
                *d = PI;
            }
        }
        Self { areas, diagonal, coupling }
    }

    /// `(∂A/∂w) x`.
    fn apply(&self, x: &[f32]) -> Vec<f32> {
        (0..x.len())
            .map(|i| self.diagonal[i] * x[i] - self.coupling[i].iter().map(|&(j, c)| c * x[j]).sum::<f32>())
            .collect()
    }

    /// Solves `(∂A/∂w) x = b` by Jacobi-preconditioned conjugate gradients.
    fn solve(&self, b: &[f32]) -> Vec<f32> {
        let n = b.len();
        let mut x = vec![0.0; n];
        let mut r = b.to_vec();
        let mut z: Vec<f32> = r.iter().zip(&self.diagonal).map(|(r, d)| r / d).collect();
        let mut p = z.clone();
        let mut rz: f32 = r.iter().zip(&z).map(|(a, b)| a * b).sum();
        let tolerance = 1e-6 * l2(b);
        for _ in 0..(2 * n).max(50) {
            if l2(&r) <= tolerance {
                break;
            }
            let ap = self.apply(&p);
            let p_ap: f32 = p.iter().zip(&ap).map(|(a, b)| a * b).sum();
            if p_ap <= 0.0 {
                break;
            }
            let alpha = rz / p_ap;
            for i in 0..n {
                x[i] += alpha * p[i];
                r[i] -= alpha * ap[i];
            }
            z = r.iter().zip(&self.diagonal).map(|(r, d)| r / d).collect();
            let rz_next: f32 = r.iter().zip(&z).map(|(a, b)| a * b).sum();
            let beta = rz_next / rz;
            rz = rz_next;
            for i in 0..n {
                p[i] = z[i] + beta * p[i];
            }
        }
        x
    }
}

/// For each site, the other sites whose discs overlap its own.
fn overlapping_sites(centers: &[Vec2], radii: &[f32]) -> Vec<Vec<usize>> {
    let max_r = radii.iter().copied().fold(0.0_f32, f32::max);
    let mut grid = SpatialGrid2D::new((2.0 * max_r).max(1e-3));
    for (i, &c) in centers.iter().enumerate() {
        grid.insert(i, c);
    }
    (0..centers.len())
        .map(|i| {
            let mut found = Vec::new();
            grid.query_radius(centers[i], radii[i] + max_r, |j, c, _| {
                if j != i && centers[i].distance(c) < radii[i] + radii[j] {
                    found.push(j);
                }
            });
            found
        })
        .collect()
}

/// Clipping a polygon by a half-plane, returning the new vertices and tags.
#[derive(Clone, Copy)]
enum EdgeSource {
    /// Simple radial edge from the site's own disc.
    Disc,
    /// Radical axis with site `j` (perpendicular to `self`-`j`) at distance `dist`.
    Radical { j: usize, dist: f32 },
}

/// One site's region and the boundary terms of its area derivative.
struct Region {
    area: f32,
    /// `∂A/∂w` from the disc arc: arc length / 2ρ.
    disc_term: f32,
    /// `∂A/∂w` from each radical edge: edge length / 2|d|.
    radical_terms: Vec<(usize, f32)>,
}

impl Region {
    fn build(i: usize, centers: &[Vec2], radii: &[f32], neighbors: &[usize]) -> Self {
        let empty = Self { area: 0.0, disc_term: 0.0, radical_terms: Vec::new() };
        let rho = radii[i];
        if rho <= 0.0 {
            return empty;
        }

        // Local coordinates around site i; vertex k starts the edge tagged `sources[k]`.
        let segments = DISC_SEGMENTS as f32;
        let polygon_radius = rho * (2.0 * PI / (segments * (2.0 * PI / segments).sin())).sqrt();
        let mut vertices: Vec<Vec2> = (0..DISC_SEGMENTS)
            .map(|k| Vec2::from_angle(2.0 * PI * k as f32 / segments) * polygon_radius)
            .collect();
        let mut sources = vec![EdgeSource::Disc; DISC_SEGMENTS];

        for &j in neighbors {
            let d = centers[j] - centers[i];
            let dist = d.length();
            if dist <= 1e-6 {
                continue;
            }
            // Keep `x` where site i's power is lower: `x · d̂ ≤ (|d|² + ρ_i² − ρ_j²) / 2|d|`.
            let offset = (dist * dist + rho * rho - radii[j] * radii[j]) / (2.0 * dist);
            (vertices, sources) =
                clip_half_plane(&vertices, &sources, d / dist, offset, EdgeSource::Radical { j, dist });
            if vertices.len() < 3 {
                return empty;
            }
        }

        let m = vertices.len();
        let mut twice_area = 0.0;
        let mut disc_term = 0.0;
        let mut radical_terms: Vec<(usize, f32)> = Vec::new();
        for k in 0..m {
            let (a, b) = (vertices[k], vertices[(k + 1) % m]);
            twice_area += a.perp_dot(b);
            // Raising w moves a disc edge out by dw / 2ρ and a radical edge by dw / 2|d|.
            let length = a.distance(b);
            match sources[k] {
                EdgeSource::Disc => disc_term += length / (2.0 * rho),
                EdgeSource::Radical { j, dist } => match radical_terms.iter_mut().find(|(n, _)| *n == j) {
                    Some((_, c)) => *c += length / (2.0 * dist),
                    None => radical_terms.push((j, length / (2.0 * dist))),
                },
            }
        }
        Self { area: 0.5 * twice_area, disc_term, radical_terms }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn isolated_sites_keep_their_discs() {
        let centers = [Vec2::ZERO, Vec2::new(10.0, 0.0)];
        let fit = fit_power_radii(&centers, &[PI * 4.0, PI], 1e-3, 50);
        assert!(
            (fit.regions[0].fitted_radius - 2.0).abs() < 1e-3
                && (fit.regions[1].fitted_radius - 1.0).abs() < 1e-3
        );
    }

    #[test]
    fn overlapping_sites_reach_their_targets() {
        let centers = [Vec2::ZERO, Vec2::new(1.5, 0.0), Vec2::new(0.7, 1.2)];
        let targets = [30.0, 12.0, 20.0];
        let fit = fit_power_radii(&centers, &targets, 1e-3, 50);
        assert!(fit.max_relative_area_error() <= 1e-3, "error {}", fit.max_relative_area_error());
    }

    #[test]
    fn small_site_inside_large_disc_is_not_silenced() {
        let centers = [Vec2::ZERO, Vec2::new(0.8, 0.0)];
        let fit = fit_power_radii(&centers, &[50.0, 2.0], 1e-3, 50);
        assert!(
            (fit.regions[1].fitted_area - 2.0).abs() / 2.0 < 2e-3,
            "small site area {}",
            fit.regions[1].fitted_area
        );
    }

    #[test]
    fn dense_crowd_converges() {
        // A jittered 2.5 Å lattice whose target discs (r = 1–3.4 Å) overlap many neighbors.
        let mut centers = Vec::new();
        let mut targets = Vec::new();
        for i in 0..30 {
            for j in 0..30 {
                let jitter = Vec2::new(((i * 7 + j * 13) % 11) as f32, ((i * 3 + j * 5) % 7) as f32) * 0.08;
                centers.push(Vec2::new(i as f32, j as f32) * 2.5 + jitter);
                targets.push(PI * (1.0 + ((i * j) % 5) as f32 * 0.6).powi(2));
            }
        }
        let fit = fit_power_radii(&centers, &targets, 1e-3, 50);
        assert!(
            fit.max_relative_area_error() <= 1e-3,
            "error {} after {} it",
            fit.max_relative_area_error(),
            fit.iterations
        );
    }
}
