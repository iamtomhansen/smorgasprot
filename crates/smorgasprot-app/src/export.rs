//! Export edges: viewport PNG capture, the standalone HTML report, and the optional live
//! recompute server.

pub mod html;
#[cfg(not(target_arch = "wasm32"))]
mod screenshot;
#[cfg(not(target_arch = "wasm32"))]
pub mod server;

pub use html::generate_viewer_html;

use crate::action::ExportAction;
use crate::console::Console;
use crate::workspace::Workspace;

/// Output path for the HTML report on native targets.
#[cfg(not(target_arch = "wasm32"))]
const HTML_EXPORT_PATH: &str = "viewer.html";

/// Export state that spans frames: a PNG capture waits for egui's screenshot event.
#[derive(Default)]
pub struct Exporter {
    /// Viewport area to crop captures to, recorded as the central panel is laid out.
    pub viewport_rect: Option<egui::Rect>,
    #[cfg(not(target_arch = "wasm32"))]
    pending_png: Option<PngCapture>,
}

/// A PNG export in progress.
#[cfg(not(target_arch = "wasm32"))]
struct PngCapture {
    path: std::path::PathBuf,
    transparent: bool,
    /// The screenshot has been requested; a transparent capture waits one frame first, since the
    /// frame that asked was already drawn with a background.
    requested: bool,
}

impl Exporter {
    pub fn apply(&mut self, action: ExportAction, ctx: &egui::Context, workspace: &Workspace, console: &mut Console) {
        match action {
            ExportAction::Png { transparent } => self.start_png(ctx, workspace, transparent, console),
            ExportAction::Html => export_html(workspace, console),
        }
    }

    /// Writes a requested PNG once its screenshot arrives; call every frame.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn poll(&mut self, ctx: &egui::Context, console: &mut Console) {
        if self.pending_png.is_none() {
            return;
        }
        let shot = ctx.input(|i| {
            i.events.iter().find_map(|ev| match ev {
                egui::Event::Screenshot { image, .. } => Some(image.clone()),
                _ => None,
            })
        });
        if let Some(image) = shot
            && let Some(capture) = self.pending_png.take()
        {
            let path = capture.path;
            match screenshot::write_viewport_png(&path, &image, self.viewport_rect, ctx.pixels_per_point()) {
                Ok(()) => console.success(format!("Exported viewport PNG to {}", path.display())),
                Err(e) => console.error(e),
            }
        }
    }

    /// Whether this frame is drawn for a transparent capture; call after [`Self::poll`] and before
    /// drawing. Requests a waiting transparent capture's screenshot of this frame.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn begin_frame(&mut self, ctx: &egui::Context) -> bool {
        let Some(capture) = self.pending_png.as_mut().filter(|c| c.transparent) else { return false };
        if !capture.requested {
            capture.requested = true;
            ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot(egui::UserData::default()));
        }
        // Stay transparent until the screenshot arrives, whichever frame it captures.
        ctx.request_repaint();
        true
    }

    #[cfg(target_arch = "wasm32")]
    pub fn begin_frame(&mut self, _ctx: &egui::Context) -> bool {
        false
    }

    #[cfg(target_arch = "wasm32")]
    pub fn poll(&mut self, _ctx: &egui::Context, _console: &mut Console) {}

    #[cfg(not(target_arch = "wasm32"))]
    fn start_png(&mut self, ctx: &egui::Context, workspace: &Workspace, transparent: bool, _console: &mut Console) {
        let default_name = workspace.active().map_or_else(|| "viewport.png".to_owned(), |ds| format!("{}.png", ds.id));
        if let Some(path) = crate::files::dialogs::pick_png_save(&default_name) {
            if !transparent {
                ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot(egui::UserData::default()));
            }
            self.pending_png = Some(PngCapture { path, transparent, requested: !transparent });
            ctx.request_repaint();
        }
    }

    #[cfg(target_arch = "wasm32")]
    fn start_png(&mut self, _ctx: &egui::Context, _workspace: &Workspace, _transparent: bool, console: &mut Console) {
        console.error("PNG export is not yet available in the browser build.");
    }
}

#[cfg(not(target_arch = "wasm32"))]
fn export_html(workspace: &Workspace, console: &mut Console) {
    let written = generate_viewer_html(workspace.datasets()).and_then(|html| {
        std::fs::write(HTML_EXPORT_PATH, html).map_err(|e| format!("Failed to write {HTML_EXPORT_PATH}: {e}"))
    });
    match written {
        Ok(()) => {
            let path = std::fs::canonicalize(HTML_EXPORT_PATH).unwrap_or_else(|_| HTML_EXPORT_PATH.into());
            console.success(format!("Exported self-contained report to {}", path.display()));
        }
        Err(e) => console.error(e),
    }
}

/// Browser builds have no filesystem; a download-based export is future work.
#[cfg(target_arch = "wasm32")]
fn export_html(_workspace: &Workspace, console: &mut Console) {
    console.error("HTML export is not yet available in the browser build.");
}
