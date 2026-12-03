//! Export edges: viewport PNG capture.

#[cfg(not(target_arch = "wasm32"))]
mod screenshot;

use crate::action::ExportAction;
use crate::console::Console;
use crate::workspace::Workspace;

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
        if let Some(path) = crate::platform::files::dialogs::pick_png_save(&default_name) {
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
