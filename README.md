# sketchlib.rust <img src='sketchlib.rust_logo.png' align="right" height="139" />

<!-- badges: start -->
[![Cargo Build & Test](https://github.com/bacpop/sketchlib.rust/actions/workflows/ci.yml/badge.svg)](https://github.com/bacpop/sketchlib.rust/actions/workflows/ci.yml)
[![Clippy check](https://github.com/bacpop/sketchlib.rust/actions/workflows/clippy.yml/badge.svg)](https://github.com/bacpop/sketchlib.rust/actions/workflows/clippy.yml)
[![docs.rs](https://img.shields.io/docsrs/sketchlib)](https://docs.rs/sketchlib)
[![codecov](https://codecov.io/gh/bacpop/sketchlib.rust/graph/badge.svg?token=IBYPTT4J3F)](https://codecov.io/gh/bacpop/sketchlib.rust)
[![Crates.io](https://img.shields.io/crates/v/sketchlib)](https://crates.io/crates/sketchlib)
[![GitHub release (latest SemVer)](https://img.shields.io/github/v/release/bacpop/sketchlib.rust)](https://github.com/bacpop/sketchlib.rust/releases)
<!-- badges: end -->

## Description

This is a reimplementation and extension of [pp-sketchlib](https://github.com/bacpop/pp-sketchlib)
in the Rust language. This version is optimised for larger sample numbers, particularly
allowing subsets of samples to be compared.

### News

- **Data format changed in v0.4.0**. If you have an older database (see `sketchlib info <db_prefix> | grep "sketch_version"`)
you should resketch samples with >v0.4 if possible. Otherwise you will need to use an older release available on crates.io.
- v0.2.0 was the first stable release.

## Documentation

See https://docs.rs/sketchlib

## Installation

Choose from:

1. Download a binary from the releases.
2. Use `cargo install sketchlib` or `cargo add sketchlib`.
3. Use conda install -c bioconda sketchlib.
4. Build from source

For 2) or 4) you must have the Rust toolchain installed. Building from source with GPU support enabled requires additional dependencies - see below.

### OS X users

If you have an M1-4 (arm64) Mac, we aren't currently automatically building binaries, so would recommend either option 2) or 3) for best performance.

If you get a message saying the binary isn't signed by Apple and can't be run, use the following command to bypass this:

```
xattr -d "com.apple.quarantine" ./sketchlib
```

### Build from source (CPU)

1. Clone the repository with git clone.
2. Run `cargo install --path .` or `RUSTFLAGS="-C target-cpu=native" cargo install --path .` to optimise for your machine.

### Build from source (CUDA)

Follow the [CUDA Oxide installation guide](https://nvidia.github.io/cuda-rust/cuda-oxide/getting-started/installation.html)
to set up CUDA, LLVM and Clang. Sketchlib requires CUDA Toolkit 13.5 or newer,
including `nvcc` and CCCL/CUB 3.5 or newer. See the [GPU CI workflow](.github/workflows/ci_gpu_cuda.yml)
for the setup used on Ubuntu 24.04.

Install Rust 1.99.1 and the version of `cargo-oxide` that matches this checkout.

```bash
rustup toolchain install 1.99.1
rustup component add rust-src rustc-dev rust-analyzer clippy rustfmt llvm-tools --toolchain 1.99.1
cargo +1.99.1 install --git https://github.com/NVIDIA/cuda-rust.git \
  --rev 4f3dfdba4514887e426c9bf89567133adbf9452c cargo-oxide
```

`rust-analyzer`, `clippy` and `rustfmt` are optional for building.

From the repository root, select Rust 1.99.1 with `RUSTUP_TOOLCHAIN` and enable
the `gpu` feature. Use `--arch` to choose a target for your GPUs, such as `sm_80`.

```bash
RUSTUP_TOOLCHAIN=1.99.1 CUDA_TOOLKIT_PATH=/usr/local/cuda-13.5 \
  cargo oxide build --features gpu --arch sm_80
```

See [GPU all-vs-all distances](https://docs.rs/sketchlib/latest/sketchlib/#gpu-all-vs-all-distances)
for examples of GPU distance runs.

The executable is `target/release/sketchlib`. Replace the toolkit path with
your own installation path. `CUDA_TOOLKIT_PATH` takes precedence over `CUDA_HOME`
when both are set. The default target is `sm_75` for Turing and newer GPUs, but
this is overridden by `--arch`. For a multi-GPU run, choose a target compatible
with every selected GPU.

For editor setup, hardware tests and more on build targets, see the
[GPU development guide](docs/gpu-development.md).

## Citation

Please cite:

von Wachsmann J, Lorenz LJ, Russell MJ, Gurbich TA, Rodríguez-Bouza V, Horsfield ST, Lees JA, Finn RD (2026).\
Rapid and consistent clustering of millions of genomes highlights the diversity of prokaryotic life.\
*bioRxiv*. 

https://doi.org/10.64898/2025.12.30.695181

Lees JA, Tonkin-Hill G, Yang Z, Corander J.\
Mandrake: visualizing microbial population structure by embedding millions of genomes into a low-dimensional representation.\
*Philosophical Transactions of The Royal Society B*. 2022;377: 20210237.

https://doi.org/10.1098/rstb.2021.0237

We rely on algorithms from:

*bindash* (written by XiaoFei Zhao):\
Zhao, X. BinDash, software for fast genome distance estimation on a typical personal laptop.\
*Bioinformatics* **35**:671–673 (2019).\
doi:[10.1093/bioinformatics/bty651](https://dx.doi.org/10.1093/bioinformatics/bty651)

*ntHash* (written by Hamid Mohamadi):\
Mohamadi, H., Chu, J., Vandervalk, B. P. & Birol, I. ntHash: recursive nucleotide hashing.\
*Bioinformatics* **32**:3492–3494 (2016).\
doi:[10.1093/bioinformatics/btw397](https://dx.doi.org/10.1093/bioinformatics/btw397)
