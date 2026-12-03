//! GPU rendering backend (`wgpu`) for 3D molecular geometry, decoupled from `viewport` scenes.
//!
//! Layout:
//! - [`types`] — public draw commands (`GpuMeshDraw`, `GpuLineDraw`, `GpuPolyTri`, `GpuDiscDraw`) and GPU POD layouts
//! - [`pipelines`] — WGSL shader modules (`render/shaders/*.wgsl`), bind group layouts, and render pipelines
//! - [`targets`] — offscreen color/depth, WBOIT, depth-peeling, and silhouette outline targets
//! - [`buffers`] — dynamic per-frame instance buffers and cached mesh vertex/style buffers
//! - [`surface`] — [`GpuSurfaceRenderer`] frame orchestration

mod buffers;
mod pipelines;
pub mod surface;
mod targets;
mod types;

pub use surface::GpuSurfaceRenderer;
pub use types::{GpuDiscDraw, GpuLineDraw, GpuMeshDraw, GpuMeshKey, GpuPolyTri};
