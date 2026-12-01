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
    pending_png: Option<std::path::PathBuf>,
}

impl Exporter {
    pub fn apply(&mut self, action: ExportAction, ctx: &egui::Context, workspace: &Workspace, console: &mut Console) {
        match action {
            ExportAction::Png => self.start_png(ctx, workspace, console),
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
            && let Some(path) = self.pending_png.take()
        {
            match screenshot::write_viewport_png(&path, &image, self.viewport_rect, ctx.pixels_per_point()) {
                Ok(()) => console.success(format!("Exported viewport PNG to {}", path.display())),
                Err(e) => console.error(e),
            }
        }
    }

    #[cfg(target_arch = "wasm32")]
    pub fn poll(&mut self, _ctx: &egui::Context, _console: &mut Console) {}

    #[cfg(not(target_arch = "wasm32"))]
    fn start_png(&mut self, ctx: &egui::Context, workspace: &Workspace, _console: &mut Console) {
        let default_name = workspace.active().map_or_else(|| "viewport.png".to_owned(), |ds| format!("{}.png", ds.id));
        if let Some(path) = crate::files::dialogs::pick_png_save(&default_name) {
            self.pending_png = Some(path);
            ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot(egui::UserData::default()));
            ctx.request_repaint();
        }
    }

    #[cfg(target_arch = "wasm32")]
    fn start_png(&mut self, _ctx: &egui::Context, _workspace: &Workspace, console: &mut Console) {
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
