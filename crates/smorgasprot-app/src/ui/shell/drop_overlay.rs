//! Full-window hint shown while files are dragged over the app.

use crate::platform::files;
use crate::state::UiState;
use egui::{Align2, Context, FontId, Id, LayerId, Order};

pub fn show(ctx: &Context, state: &UiState) {
    if !files::is_hovering_files(ctx) {
        return;
    }
    let chrome = &state.palette.chrome;
    let painter = ctx.layer_painter(LayerId::new(Order::Foreground, Id::new("drop_overlay")));
    let screen = ctx.screen_rect();
    painter.rect_filled(screen, 0.0, chrome.viewport_bg.gamma_multiply(0.85));
    painter.text(screen.center(), Align2::CENTER_CENTER, "Drop a structure or session file to open it", FontId::proportional(22.0), chrome.ink);
}
