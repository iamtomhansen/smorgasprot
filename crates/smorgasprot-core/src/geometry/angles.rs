//! Math for calculating angles in 3D space.
//! 
//! ## Summary
//! Calculates angles and dihedrals from 3D coordinates, returning `None` for degenerate cases
//! (e.g. collinear points), leaving it up to callers to decide how to handle those cases.

use glam::Vec3;

/// Returns the angle (in degrees) at vertex `b` for points `a–b–c`, or `None` if degenerate.
pub fn angle_deg(a: Vec3, b: Vec3, c: Vec3) -> Option<f32> {
    let ba = (a - b).try_normalize()?;
    let bc = (c - b).try_normalize()?;
    Some(ba.angle_between(bc).to_degrees())
}

/// Calculates the signed dihedral angle (in degrees, `[-180, 180]`) defined by four 3D points.
pub fn dihedral_deg(p0: Vec3, p1: Vec3, p2: Vec3, p3: Vec3) -> Option<f32> {
    let b0 = p0 - p1;
    let b1 = (p2 - p1).try_normalize()?;
    let b2 = p3 - p2;

    let v = (b0 - b0.dot(b1) * b1).try_normalize()?;
    let w = (b2 - b2.dot(b1) * b1).try_normalize()?;

    let x = v.dot(w);
    let y = b1.cross(v).dot(w);

    Some(y.atan2(x).to_degrees())
}
