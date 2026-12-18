# GPU development

Start with the [CUDA build instructions](../README.md#build-from-source-cuda).

## Editor setup

To check GPU code with rust-analyzer, enable the `gpu` feature and select
Rust 1.99.1. In VS Code, add the following to `.vscode/settings.json`.

```json
{
  "rust-analyzer.cargo.features": ["gpu"],
  "rust-analyzer.cargo.extraEnv": {
    "RUSTUP_TOOLCHAIN": "1.99.1",
    "CUDA_TOOLKIT_PATH": "/usr/local/cuda-13.5",
    "RUSTC_BOOTSTRAP": "1"
  }
}
```

Use your CUDA toolkit path. The CUDA Oxide macros need `RUSTC_BOOTSTRAP=1`
for plain Cargo checks with the `gpu` feature. Use `cargo oxide build` to
compile and validate the GPU kernels.

For CPU-only work, set `rust-analyzer.cargo.features` to `[]` and remove the
environment entries above. The `"all"` setting enables GPU dependencies.
Check-on-save inherits the Cargo feature list unless you set
`rust-analyzer.check.features` separately. Reload the rust-analyzer workspace
after changing settings. For other editors, see the
[rust-analyzer configuration reference](https://rust-analyzer.github.io/book/configuration).

## Build targets

CUDA Oxide selects the Rust kernel target from `--arch`, then
`CUDA_OXIDE_TARGET`, then `default-arch` in
[`.cargo/cuda-oxide.toml`](../.cargo/cuda-oxide.toml). A higher target can exclude
older GPUs even when the CUB wrapper includes code for them.

[The build script](../build.rs) compiles the CUB kNN wrapper with `nvcc` and
links the CUDA runtime statically. The wrapper includes native code for
`sm_75`, `sm_80` and `sm_120`, plus PTX for `sm_75` and `sm_80`. A different
Rust target adds matching native CUB code when needed. Plain Cargo checks
without `CUDA_OXIDE_TARGET` use the fixed set of CUB targets.

The driver can compile the CUB PTX for compatible newer GPUs if it understands
the toolkit's PTX version. The native `sm_120` code can also run on compatible
drivers that cannot compile that PTX.

## Distance scheduling

Selected devices share the sketches in pinned host memory and must support
unified addressing. Each GPU has four streams and takes a new tile when it has
a free slot. A tile holds its slot until the host finishes consuming its output.
Each GPU selects kNN candidates for its tiles, and the host merges candidates
across tiles. Dense output goes through one formatter and writer. Adding GPUs
can increase pinned host memory use. A device error stops the run.

For multi-GPU runs, the planner budgets 80% of each GPU's free memory for
tiles. It reduces the common block size if needed so each device can fit at
least one tile, then caps the number of in-flight tiles on each device.

## Hardware regression test

The CUDA context regression test is ignored by default. It requires three
visible GPUs (devices 0–2) compatible with the compiled kernels.

```bash
RUSTUP_TOOLCHAIN=1.99.1 CUDA_TOOLKIT_PATH=/usr/local/cuda-13.5 cargo oxide test -- \
  --release --features gpu --lib \
  cub_and_raw_operations_bind_their_own_context \
  -- --ignored --test-threads=1
```

The test switches contexts and checks that workspace preparation, stream
operations, candidate transfers and pinned-buffer cleanup use the correct
context. See the [CUB wrapper audit](../plan.md) for the selection boundary cases.
