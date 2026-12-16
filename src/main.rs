#[cfg(not(target_family = "wasm"))]
fn main() -> Result<(), anyhow::Error> {
    sketchlib::main()
}

#[cfg(target_family = "wasm")]
fn main() {
    panic!("You've compiled sketchlib.rust for WebAssembly support, you cannot use it as a normal binary anymore!");
}
