//! Embeds the multi-resolution Windows `.ico` resource into `smorgasprot-app.exe`
//! so Windows Explorer, shortcuts, and the taskbar display the SmörgåsProt icon.

fn main() {
    println!("cargo:rerun-if-changed=../../assets/icon.ico");
    #[cfg(windows)]
    {
        if std::env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("windows") {
            let mut res = winresource::WindowsResource::new();
            res.set_icon("../../assets/icon.ico");
            if let Err(err) = res.compile() {
                panic!("failed to embed Windows icon resource: {err}");
            }
        }
    }
}
