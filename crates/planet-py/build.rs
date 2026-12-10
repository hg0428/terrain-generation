// Lets `cargo build` link the extension module on macOS (symbols resolve at import time).
fn main() {
    pyo3_build_config::add_extension_module_link_args();
}
