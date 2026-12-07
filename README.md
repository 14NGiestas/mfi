# MFI

## Modern Fortran interfaces to BLAS and LAPACK

MFI provides generic, type-agnostic wrappers around BLAS and LAPACK routines.
Instead of writing type-specific calls with dozens of arguments, you write one
call that works for `real32`, `real64`, `complex(real32)`, and `complex(real64)`.

### Example: $C = A \cdot B$

```fortran
program main
    use mfi_blas, only: mfi_gemm
    implicit none
    real :: A(4,4), B(4,4), C(4,4)
    ! ... fill A and B ...
    call mfi_gemm(A, B, C)   ! That's it. No leading dims, no m/n/k, no alpha/beta.
end program
```

---

## Quick Start

### Recommended: Nix Flake (zero config)

```sh
git clone https://github.com/14NGiestas/mfi.git
cd mfi
nix develop          # cpu-only shell with gfortran, fpm, fypp, BLAS, LAPACK
nix develop .#gpu-modern   # with CUDA 12.3
nix develop .#gpu-legacy   # with CUDA 11.8
nix develop .#gpu-zluda    # AMD GPU via ZLUDA (pkgs.zluda from nixpkgs)
make              # generates .f90 from .fpp/.fypp templates
fpm test          # runs the test suite
```

Requires [Nix](https://nixos.org/download/) with flakes enabled.

### Manual setup

| Tool | Minimum version |
|------|-----------------|
| fpm | ≥ 0.13.0 |
| fypp | any |
| Fortran compiler | gfortran 12+ (recommended) |

```sh
pip install fypp
```

Install BLAS and LAPACK from your package manager:

| Distro | Package |
|--------|---------|
| Arch | `openblas-lapack-static` (AUR) |
| Ubuntu/Debian | `libblas-dev liblapack-dev` |
| Fedora | `openblas-devel lapack-devel` |

### Build & Test

```sh
git clone https://github.com/14NGiestas/mfi.git
cd mfi
make              # generates .f90 from .fpp/.fypp templates
fpm test          # runs the test suite
```

---

## Using MFI as a Dependency

Add to your project's `fpm.toml`:

```toml
# CPU-only (stable)
[dependencies]
mfi = { git = "https://github.com/14NGiestas/mfi.git", branch = "mfi-fpm" }
```

That's all — fpm handles the rest. No `make` needed in your own project.

---

## GPU Acceleration (optional)

MFI can dispatch BLAS calls to cuBLAS (NVIDIA) or ZLUDA (AMD) with no code
changes: build with the `cublas` feature and control it at runtime with
`MFI_USE_CUBLAS=1`. See [docs/GPU.md](docs/GPU.md) for build instructions,
runtime switching and ZLUDA setup, or try the
[Colab notebook](https://colab.research.google.com/github/14NGiestas/mfi/blob/main/gpu_test.ipynb).

---

## Interface Levels

MFI exposes four interface levels for BLAS, from bare-metal to fully modern:

| Level | Example | Arguments |
|-------|---------|-----------|
| Raw F77 | `call cgemm('N','N', N, N, N, alpha, A, N, B, N, beta, C, N)` | 13 |
| Improved F77 | `call f77_gemm('N','N', N, N, N, alpha, A, N, B, N, beta, C, N)` | 13 (no `c`/`d`/`s`/`z` prefix) |
| MFI typed | `call mfi_sgemm(A, B, C)` | 3 (type-specific) |
| MFI generic | `call mfi_gemm(A, B, C)` | 3 (type-agnostic) |

For full API documentation, see the [generated reference](https://14ngiestas.github.io/mfi/).

---

## Supported Routines

MFI wraps a growing subset of BLAS and LAPACK. The full matrix lives in
[docs/COVERAGE.md](docs/COVERAGE.md); what is still missing is tracked in
[docs/ROADMAP.md](docs/ROADMAP.md).

---

## Documentation

| Document | Contents |
|----------|----------|
| [docs/GPU.md](docs/GPU.md) | cuBLAS / ZLUDA builds, runtime CPU/GPU switching |
| [docs/COVERAGE.md](docs/COVERAGE.md) | Full BLAS and LAPACK coverage matrix |
| [docs/ROADMAP.md](docs/ROADMAP.md) | LAPACK gaps and planned work |
| [docs/TROUBLESHOOTING.md](docs/TROUBLESHOOTING.md) | Common build and runtime problems |
| [CONTRIBUTING.md](CONTRIBUTING.md) | Development setup, code generation, tests, CI and branch model |

For the generated API reference, see <https://14ngiestas.github.io/mfi/>.
