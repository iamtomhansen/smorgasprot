//! Rigid-body superimposition (Kabsch–Umeyama) and exact Euclidean frame/plane alignment.
//!
//! ## Summary
//! Provides opinion-free 3D geometric alignment and measurement primitives for docking, MD scene
//! preparation, and interactive pose manipulation:
//! - [`kabsch_transform`] and [`superimpose_atoms`]: optimal proper rigid-body superimposition
//!   (`R ∈ SO(3)`, `det R = +1`) minimizing root-mean-square deviation ([`rmsd`]), backed by
//!   an exact pure-Rust 3 × 3 symmetric Jacobi eigensolver with zero external linear-algebra
//!   dependencies.
//! - [`align_frame_transform`]: exact rigid-body transform snapping a 3-point local frame
//!   `(p1, p2, p3)` onto `(q1, q2, q3)` (`p1 → q1`, ray `p1→p2 → q1→q2`, and matching plane
//!   normal).
//! - [`make_coplanar_transform`]: minimal-angle rotation around a caller-chosen `pivot` making
//!   plane `(p1, p2, p3)` parallel to—or optionally strictly coplanar with—plane `(q1, q2, q3)`.
//! - [`plane_normal`], [`bond_angle`], [`dihedral_angle`], and [`rotate_around_axis`]: pure
//!   Euclidean geometry helpers for orienting rings, glycans, and torsion angles.
//!
//! ## Considerations
//! - **Rank-deficient & enantiomer safety**: [`kabsch_transform`] always returns a proper rotation
//!   (`det R = +1`, never a chirality-inverting reflection) and handles rank-2 coplanar point
//!   sets (e.g. 3-atom rings), rank-1 collinear sets, and 1-point translations without NaN or
//!   division by zero.
//! - **Exact `f64` math**: All eigensolves, cross products, and transforms run in double precision
//!   matching [`crate::model::Frame::coords`].
//!
//! ## References
//! - Kabsch, W. (1976). A solution for the best rotation to relate two sets of vectors.
//!   *Acta Cryst.* A32, 922–923. https://doi.org/10.1107/S0567739476001873
//! - Kabsch, W. (1978). A discussion of the solution for the best rotation to relate two sets of
//!   vectors. *Acta Cryst.* A34, 827–828. https://doi.org/10.1107/S0567739478001680

use glam::{DMat3, DMat4, DQuat, DVec3};

use crate::error::{Result, StructureError};
use crate::model::{AtomIdx, FrameIdx, Structure};

/// Threshold below which a vector length or singular value is treated as degenerate / collinear.
const DEGENERATE_EPS: f64 = 1e-12;

/// Maximum cyclic Jacobi sweeps for 3 × 3 symmetric eigendecomposition (typically converges in 4–6).
const MAX_JACOBI_SWEEPS: usize = 50;

/// Result of a Kabsch rigid-body superimposition ([`kabsch_transform`] / [`superimpose_atoms`]).
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct AlignmentResult {
    /// Combined 4 × 4 rigid-body transform mapping mobile coordinates onto target coordinates:
    /// `p' = rotation * p + translation`.
    pub matrix: DMat4,
    /// Optimal proper rotation (`det == +1`).
    pub rotation: DQuat,
    /// Optimal translation vector (Å).
    pub translation: DVec3,
    /// Post-alignment root-mean-square deviation (Å) between the matched point sets.
    pub rmsd_a: f64,
}

/// Computes the direct (un-superimposed) root-mean-square deviation (Å) between two equal-length
/// coordinate slices.
pub fn rmsd(a: &[DVec3], b: &[DVec3]) -> Result<f64> {
    if a.is_empty() || a.len() != b.len() {
        return Err(StructureError::InvalidValue {
            name: "alignment".to_owned(),
            category: "edit".to_owned(),
            field: "point_count".to_owned(),
            value: format!("{} vs {}", a.len(), b.len()),
            span: None,
        });
    }
    let sum_sq: f64 = a.iter().zip(b).map(|(&p, &q)| (p - q).length_squared()).sum();
    Ok((sum_sq / a.len() as f64).sqrt())
}

/// Computes the optimal proper rigid-body transform (`R ∈ SO(3)`, `det R = +1`) mapping
/// `mobile` onto `target` to minimize RMSD (Kabsch 1976, 1978).
///
/// Handles general 3D point sets (rank 3), coplanar point sets such as aromatic/glycan rings
/// (rank 2), collinear sets (rank 1), and single points (rank 0) without reflection or NaN.
pub fn kabsch_transform(mobile: &[DVec3], target: &[DVec3]) -> Result<AlignmentResult> {
    let n = mobile.len();
    if n == 0 || n != target.len() {
        return Err(StructureError::InvalidValue {
            name: "kabsch".to_owned(),
            category: "edit".to_owned(),
            field: "point_count".to_owned(),
            value: format!("{n} vs {}", target.len()),
            span: None,
        });
    }

    // 1. Centroids of mobile and target point sets.
    let inv_n = 1.0 / n as f64;
    let c_mobile = mobile.iter().copied().sum::<DVec3>() * inv_n;
    let c_target = target.iter().copied().sum::<DVec3>() * inv_n;

    // 2. Cross-covariance matrix H = Σ (p_i - c_m)(q_i - c_t)^T, where H[r][c] = Σ p_r q_c.
    let mut h = [[0.0f64; 3]; 3];
    for (&p, &q) in mobile.iter().zip(target) {
        let pm = (p - c_mobile).to_array();
        let qt = (q - c_target).to_array();
        for r in 0..3 {
            for c in 0..3 {
                h[r][c] += pm[r] * qt[c];
            }
        }
    }

    // 3. Eigendecomposition of symmetric H^T H = V Σ² V^T with right-handed V (det V = +1).
    let mut hth = [[0.0f64; 3]; 3];
    for r in 0..3 {
        for c in 0..3 {
            hth[r][c] = h[0][r] * h[0][c] + h[1][r] * h[1][c] + h[2][r] * h[2][c];
        }
    }
    let (_evals, v_cols) = jacobi_eigen_3x3(hth);
    let v0 = v_cols[0];
    let v1 = v_cols[1];
    let v2 = v0.cross(v1); // Right-handed V (det V = +1).

    // 4. Construct optimal proper rotation R = V [u0, u1, u0 × u1]^T (automatically flips the
    //    smallest singular value's sign if H is improper and never divides by σ_3 = 0).
    let w0 = mat3_mul_vec(&h, v0);
    let len0 = w0.length();
    let rot_mat = if len0 <= DEGENERATE_EPS {
        // Rank 0: all points coincide; pure translation suffices.
        DMat3::IDENTITY
    } else {
        let u0 = w0 / len0;
        let w1 = mat3_mul_vec(&h, v1);
        let w1_perp = w1 - u0 * w1.dot(u0);
        let len1 = w1_perp.length();
        if len1 <= DEGENERATE_EPS {
            // Rank 1: collinear points; minimal-angle rotation aligning u0 → v0.
            DMat3::from_quat(DQuat::from_rotation_arc(u0, v0))
        } else {
            let u1 = w1_perp / len1;
            let u2 = u0.cross(u1); // Right-handed U (det U = +1), guaranteeing det(V U^T) = +1.
            let v_mat = DMat3::from_cols(v0, v1, v2);
            let u_mat = DMat3::from_cols(u0, u1, u2);
            v_mat * u_mat.transpose()
        }
    };

    let rotation = DQuat::from_mat3(&rot_mat).normalize();
    let translation = c_target - rotation * c_mobile;
    let matrix = DMat4::from_rotation_translation(rotation, translation);

    // 5. Compute post-alignment RMSD.
    let sum_sq: f64 = mobile
        .iter()
        .zip(target)
        .map(|(&p, &q)| (matrix.transform_point3(p) - q).length_squared())
        .sum();
    let rmsd_a = (sum_sq * inv_n).sqrt();

    Ok(AlignmentResult { matrix, rotation, translation, rmsd_a })
}

/// Superimposes `mobile_structure` onto `target_structure` by minimizing RMSD between
/// `mobile_atoms` and `target_atoms`, then applies the resulting rigid-body transform to either
/// `apply_to` (if `Some`, e.g. one chain or ligand inside a composed scene) or all atoms of
/// `mobile_structure` (if `None`) in `mobile_frame`.
pub fn superimpose_atoms(
    mobile_structure: &mut Structure,
    mobile_frame: FrameIdx,
    mobile_atoms: &[AtomIdx],
    target_structure: &Structure,
    target_frame: FrameIdx,
    target_atoms: &[AtomIdx],
    apply_to: Option<&[AtomIdx]>,
) -> Result<AlignmentResult> {
    let mobile_pts: Vec<DVec3> =
        mobile_atoms.iter().map(|&idx| mobile_structure.position(mobile_frame, idx)).collect();
    let target_pts: Vec<DVec3> =
        target_atoms.iter().map(|&idx| target_structure.position(target_frame, idx)).collect();
    let result = kabsch_transform(&mobile_pts, &target_pts)?;

    match apply_to {
        Some(subset) => {
            let coords = &mut mobile_structure.frame_mut(mobile_frame).coords;
            for &idx in subset {
                coords[idx.0 as usize] = result.matrix.transform_point3(coords[idx.0 as usize]);
            }
        }
        None => {
            crate::edit::transform(mobile_structure, mobile_frame, result.matrix);
        }
    }
    Ok(result)
}

// --- Local Frame & Plane Alignment --------------------------------------------------------------

/// Returns the unit normal vector of the plane defined by three non-collinear points `(p1, p2, p3)`
/// via `(p2 - p1) × (p3 - p1)`.
pub fn plane_normal(p1: DVec3, p2: DVec3, p3: DVec3) -> Result<DVec3> {
    let cross = (p2 - p1).cross(p3 - p1);
    let len = cross.length();
    if len <= DEGENERATE_EPS {
        return Err(StructureError::InvalidValue {
            name: "plane".to_owned(),
            category: "edit".to_owned(),
            field: "plane_normal".to_owned(),
            value: "collinear or coincident points".to_owned(),
            span: None,
        });
    }
    Ok(cross / len)
}

/// Builds a right-handed orthonormal local frame `(e1, e2, n)` from three non-collinear points
/// `(p1, p2, p3)`: `e1` along `p1 → p2`, `n` perpendicular to the plane, and `e2 = n × e1`.
fn local_frame(p1: DVec3, p2: DVec3, p3: DVec3) -> Result<DMat3> {
    let v12 = p2 - p1;
    let len12 = v12.length();
    if len12 <= DEGENERATE_EPS {
        return Err(StructureError::InvalidValue {
            name: "frame".to_owned(),
            category: "edit".to_owned(),
            field: "primary_axis".to_owned(),
            value: "coincident origin and second point".to_owned(),
            span: None,
        });
    }
    let e1 = v12 / len12;
    let n = plane_normal(p1, p2, p3)?;
    let e2 = n.cross(e1);
    Ok(DMat3::from_cols(e1, e2, n))
}

/// Computes the exact rigid-body transform mapping the 3-point local frame
/// `(mobile[0], mobile[1], mobile[2])` onto `(target[0], target[1], target[2])`:
/// - `mobile[0]` maps exactly to `target[0]`,
/// - ray `mobile[0] → mobile[1]` maps onto ray `target[0] → target[1]`,
/// - the plane `(mobile[0], mobile[1], mobile[2])` becomes strictly coplanar with
///   `(target[0], target[1], target[2])` with matching normal orientation.
///
/// Useful for snapping rings, glycans, or functional groups into a target coordinate frame.
pub fn align_frame_transform(mobile: [DVec3; 3], target: [DVec3; 3]) -> Result<DMat4> {
    let f_mobile = local_frame(mobile[0], mobile[1], mobile[2])?;
    let f_target = local_frame(target[0], target[1], target[2])?;
    let rot_mat = f_target * f_mobile.transpose();
    let rotation = DQuat::from_mat3(&rot_mat).normalize();
    let translation = target[0] - rotation * mobile[0];
    Ok(DMat4::from_rotation_translation(rotation, translation))
}

/// Computes a rigid-body transform making the plane `(mobile[0], mobile[1], mobile[2])` parallel
/// to—or strictly coplanar with—the plane `(target[0], target[1], target[2])` using a minimal-angle
/// rotation around `pivot`.
///
/// - When `snap_to_plane` is `false`: rotates around `pivot` (leaving `pivot` fixed in space) so
///   the two plane normals align (`n_mobile → n_target`).
/// - When `snap_to_plane` is `true`: additionally translates along `n_target` by the signed
///   plane-to-plane offset so the transformed `mobile` triple lies strictly inside the target
///   plane.
///
/// To flip which face of the ring aligns (anti-parallel normal), swap `target[1]` and `target[2]`.
pub fn make_coplanar_transform(
    mobile: [DVec3; 3],
    target: [DVec3; 3],
    pivot: DVec3,
    snap_to_plane: bool,
) -> Result<DMat4> {
    let n_mobile = plane_normal(mobile[0], mobile[1], mobile[2])?;
    let n_target = plane_normal(target[0], target[1], target[2])?;

    // Minimal-angle rotation aligning n_mobile → n_target (handles anti-parallel 180° safely).
    let rotation = if n_mobile.dot(n_target) < -1.0 + 1e-12 {
        // Choose an axis in the mobile plane (`mobile[1] - mobile[0]`) for a deterministic 180° flip.
        let flip_axis = (mobile[1] - mobile[0]).normalize();
        DQuat::from_axis_angle(flip_axis, std::f64::consts::PI)
    } else {
        DQuat::from_rotation_arc(n_mobile, n_target)
    };

    // Rotate around `pivot`: x' = pivot + R * (x - pivot) = R * x + (pivot - R * pivot).
    let mut translation = pivot - rotation * pivot;
    if snap_to_plane {
        let rotated_p0 = rotation * mobile[0] + translation;
        let signed_dist = (target[0] - rotated_p0).dot(n_target);
        translation += n_target * signed_dist;
    }
    Ok(DMat4::from_rotation_translation(rotation, translation))
}

// --- Pure Euclidean Measurements & Axis Rotation ------------------------------------------------

/// Bond angle (radians, in `[0, π]`) formed by `a — b — c` with vertex at `b`.
pub fn bond_angle(a: DVec3, b: DVec3, c: DVec3) -> Result<f64> {
    let ba = a - b;
    let bc = c - b;
    let denom = ba.length() * bc.length();
    if denom <= DEGENERATE_EPS {
        return Err(StructureError::InvalidValue {
            name: "geometry".to_owned(),
            category: "edit".to_owned(),
            field: "bond_angle".to_owned(),
            value: "zero-length bond vector".to_owned(),
            span: None,
        });
    }
    Ok((ba.dot(bc) / denom).clamp(-1.0, 1.0).acos())
}

/// Signed dihedral / torsion angle (radians, in `(-π, π]`) for four points `a — b — c — d`
/// following the IUPAC right-handed sign convention.
pub fn dihedral_angle(a: DVec3, b: DVec3, c: DVec3, d: DVec3) -> Result<f64> {
    let b0 = a - b;
    let b1 = c - b;
    let b2 = d - c;
    let b1_len = b1.length();
    if b1_len <= DEGENERATE_EPS {
        return Err(StructureError::InvalidValue {
            name: "geometry".to_owned(),
            category: "edit".to_owned(),
            field: "dihedral_angle".to_owned(),
            value: "coincident central bond atoms".to_owned(),
            span: None,
        });
    }
    let b1_hat = b1 / b1_len;
    let v = b0 - b1_hat * b0.dot(b1_hat);
    let w = b2 - b1_hat * b2.dot(b1_hat);
    if v.length() <= DEGENERATE_EPS || w.length() <= DEGENERATE_EPS {
        return Err(StructureError::InvalidValue {
            name: "geometry".to_owned(),
            category: "edit".to_owned(),
            field: "dihedral_angle".to_owned(),
            value: "collinear dihedral points".to_owned(),
            span: None,
        });
    }
    let x = v.dot(w);
    let y = b1_hat.cross(v).dot(w);
    Ok(y.atan2(x))
}

/// Builds a rigid-body rotation matrix around the directed axis `axis_start → axis_end` by
/// `angle_rad` radians (right-hand rule), useful for adjusting glycosidic or sidechain torsions.
pub fn rotate_around_axis(axis_start: DVec3, axis_end: DVec3, angle_rad: f64) -> Result<DMat4> {
    let axis = axis_end - axis_start;
    let len = axis.length();
    if len <= DEGENERATE_EPS {
        return Err(StructureError::InvalidValue {
            name: "geometry".to_owned(),
            category: "edit".to_owned(),
            field: "rotation_axis".to_owned(),
            value: "coincident axis endpoints".to_owned(),
            span: None,
        });
    }
    let q = DQuat::from_axis_angle(axis / len, angle_rad);
    let translation = axis_start - q * axis_start;
    Ok(DMat4::from_rotation_translation(q, translation))
}

// --- 3 × 3 Symmetric Jacobi Eigensolver ---------------------------------------------------------

/// Multiplies a row-major 3 × 3 array `m` by column vector `v`.
#[inline]
fn mat3_mul_vec(m: &[[f64; 3]; 3], v: DVec3) -> DVec3 {
    DVec3::new(
        m[0][0] * v.x + m[0][1] * v.y + m[0][2] * v.z,
        m[1][0] * v.x + m[1][1] * v.y + m[1][2] * v.z,
        m[2][0] * v.x + m[2][1] * v.y + m[2][2] * v.z,
    )
}

/// Computes eigenvalues (sorted descending) and corresponding unit eigenvector columns of a real
/// symmetric 3 × 3 matrix using cyclic Jacobi rotations.
fn jacobi_eigen_3x3(mut a: [[f64; 3]; 3]) -> ([f64; 3], [DVec3; 3]) {
    let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

    for _ in 0..MAX_JACOBI_SWEEPS {
        let off = a[0][1].abs() + a[0][2].abs() + a[1][2].abs();
        let diag = a[0][0].abs() + a[1][1].abs() + a[2][2].abs();
        if off <= 1e-15 * diag.max(1.0) {
            break;
        }
        for (p, q) in [(0, 1), (0, 2), (1, 2)] {
            let apq = a[p][q];
            if apq.abs() <= 1e-15 * (a[p][p].abs() + a[q][q].abs()).max(1.0) {
                continue;
            }
            let tau = (a[q][q] - a[p][p]) / (2.0 * apq);
            let t = if tau >= 0.0 {
                1.0 / (tau + (1.0 + tau * tau).sqrt())
            } else {
                -1.0 / (-tau + (1.0 + tau * tau).sqrt())
            };
            let c = 1.0 / (1.0 + t * t).sqrt();
            let s = t * c;

            // Rotate matrix A ← J^T A J.
            let app = a[p][p];
            let aqq = a[q][q];
            a[p][p] = app - t * apq;
            a[q][q] = aqq + t * apq;
            a[p][q] = 0.0;
            a[q][p] = 0.0;

            let r = 3 - p - q;
            let arp = a[r][p];
            let arq = a[r][q];
            a[r][p] = c * arp - s * arq;
            a[p][r] = a[r][p];
            a[r][q] = s * arp + c * arq;
            a[q][r] = a[r][q];

            // Accumulate eigenvectors V ← V J.
            for row in &mut v {
                let vp = row[p];
                let vq = row[q];
                row[p] = c * vp - s * vq;
                row[q] = s * vp + c * vq;
            }
        }
    }

    // Extract `(eigenvalue, eigenvector)` pairs and sort descending by eigenvalue.
    let mut pairs = [
        (a[0][0], DVec3::new(v[0][0], v[1][0], v[2][0]).normalize()),
        (a[1][1], DVec3::new(v[0][1], v[1][1], v[2][1]).normalize()),
        (a[2][2], DVec3::new(v[0][2], v[1][2], v[2][2]).normalize()),
    ];
    if pairs[0].0 < pairs[1].0 {
        pairs.swap(0, 1);
    }
    if pairs[1].0 < pairs[2].0 {
        pairs.swap(1, 2);
    }
    if pairs[0].0 < pairs[1].0 {
        pairs.swap(0, 1);
    }
    ([pairs[0].0, pairs[1].0, pairs[2].0], [pairs[0].1, pairs[1].1, pairs[2].1])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kabsch_recovers_exact_3d_rigid_transform() {
        let mobile = [
            DVec3::new(1.0, 2.0, -0.5),
            DVec3::new(3.2, -1.1, 0.8),
            DVec3::new(-0.4, 4.5, 2.3),
            DVec3::new(2.7, 0.9, -3.1),
            DVec3::new(-2.1, -1.8, 1.4),
        ];
        let true_rot = DQuat::from_euler(glam::EulerRot::XYZ, 0.7, -1.2, 2.1);
        let true_trans = DVec3::new(12.5, -7.3, 4.1);
        let target: Vec<DVec3> = mobile.iter().map(|&p| true_rot * p + true_trans).collect();

        let res = kabsch_transform(&mobile, &target).unwrap();
        assert!(res.rmsd_a < 1e-12, "expected ~0 RMSD, got {}", res.rmsd_a);
        for (&p, &q) in mobile.iter().zip(&target) {
            assert!((res.matrix.transform_point3(p) - q).length() < 1e-11);
        }
    }

    #[test]
    fn kabsch_handles_coplanar_points_and_rejects_reflections() {
        // Coplanar 3-point triangle (rank 2).
        let mobile = [
            DVec3::new(0.0, 0.0, 0.0),
            DVec3::new(1.5, 0.0, 0.0),
            DVec3::new(0.5, 1.3, 0.0),
        ];
        let q = DQuat::from_axis_angle(DVec3::new(1.0, 2.0, 3.0).normalize(), 1.1);
        let t = DVec3::new(-4.0, 6.0, 2.0);
        let target: Vec<DVec3> = mobile.iter().map(|&p| q * p + t).collect();

        let res = kabsch_transform(&mobile, &target).unwrap();
        assert!(res.rmsd_a < 1e-12);
        assert!(DMat3::from_quat(res.rotation).determinant() > 0.999);

        // Chiral tetrahedron reflected to its mirror enantiomer: Kabsch MUST stay proper (det +1).
        let chiral = [
            DVec3::new(0.0, 0.0, 0.0),
            DVec3::new(1.5, 0.0, 0.0),
            DVec3::new(0.0, 1.4, 0.0),
            DVec3::new(0.0, 0.0, 1.3),
        ];
        let mirror: Vec<DVec3> = chiral.iter().map(|p| DVec3::new(p.x, p.y, -p.z)).collect();
        let res_mirror = kabsch_transform(&chiral, &mirror).unwrap();
        assert!(
            DMat3::from_quat(res_mirror.rotation).determinant() > 0.999,
            "Kabsch must never produce an improper reflection"
        );
        assert!(res_mirror.rmsd_a > 0.1, "enantiomers cannot superimpose with 0 RMSD");
    }

    #[test]
    fn align_frame_and_make_coplanar_orient_planes_exactly() {
        let ring_a = [
            DVec3::new(10.0, 2.0, -3.0),
            DVec3::new(11.4, 2.5, -2.1),
            DVec3::new(10.6, 3.7, -2.4),
        ];
        let ring_b = [
            DVec3::new(-2.0, 5.0, 8.0),
            DVec3::new(-2.0, 6.4, 8.0),
            DVec3::new(-2.0, 5.7, 9.2),
        ];

        // 1. Full local-frame alignment snaps ring_a[0] -> ring_b[0] and aligns plane + ray.
        let m_frame = align_frame_transform(ring_a, ring_b).unwrap();
        let a_aligned = ring_a.map(|p| m_frame.transform_point3(p));
        assert!((a_aligned[0] - ring_b[0]).length() < 1e-12);
        let n_b = plane_normal(ring_b[0], ring_b[1], ring_b[2]).unwrap();
        for p in a_aligned {
            assert!((p - ring_b[0]).dot(n_b).abs() < 1e-12);
        }

        // 2. make_coplanar with snap_to_plane = false keeps pivot = ring_a[0] fixed in space.
        let m_parallel = make_coplanar_transform(ring_a, ring_b, ring_a[0], false).unwrap();
        let a_par = ring_a.map(|p| m_parallel.transform_point3(p));
        assert!((a_par[0] - ring_a[0]).length() < 1e-12, "origin pivot must stay fixed");
        let n_par = plane_normal(a_par[0], a_par[1], a_par[2]).unwrap();
        assert!((n_par - n_b).length() < 1e-12, "plane normals must match");

        // 3. make_coplanar with snap_to_plane = true places all three atoms onto plane B.
        let m_coplanar = make_coplanar_transform(ring_a, ring_b, ring_a[0], true).unwrap();
        let a_cop = ring_a.map(|p| m_coplanar.transform_point3(p));
        for p in a_cop {
            assert!((p - ring_b[0]).dot(n_b).abs() < 1e-12, "point must lie in target plane");
        }
    }

    #[test]
    fn bond_angle_dihedral_and_axis_rotation_are_exact() {
        let a = DVec3::new(1.0, 0.0, 0.0);
        let b = DVec3::new(0.0, 0.0, 0.0);
        let c = DVec3::new(0.0, 1.0, 0.0);
        let d = DVec3::new(0.0, 1.0, 1.0);
        assert!((bond_angle(a, b, c).unwrap() - std::f64::consts::FRAC_PI_2).abs() < 1e-12);
        assert!((dihedral_angle(a, b, c, d).unwrap() - (-std::f64::consts::FRAC_PI_2)).abs() < 1e-12);

        // Rotate `d` around b→c by +90°: dihedral moves from -90° to 0° (cis).
        let rot = rotate_around_axis(b, c, std::f64::consts::FRAC_PI_2).unwrap();
        let d_rot = rot.transform_point3(d);
        assert!(dihedral_angle(a, b, c, d_rot).unwrap().abs() < 1e-12);
    }
}
