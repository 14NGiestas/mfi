# GPU Support

MFI's GPU backend is optional and selected at build time. This page covers
CUDA/cuBLAS and ZLUDA (AMD) builds, runtime switching and consumer usage.

## CUDA / cuBLAS

MFI can transparently dispatch BLAS calls to cuBLAS when compiled with the
`cublas` feature. The same `mfi_gemm`, `mfi_gemv`, etc. calls run on the GPU
without code changes.

Try it in your browser:

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/14NGiestas/mfi/blob/main/gpu_test.ipynb)

### Local build with cuBLAS

```sh
make
fpm build --profile cublas
fpm test --profile cublas
```

### Runtime CPU / GPU switching

MFI uses lazy initialization — no setup code is needed. When compiled with the
`cublas` feature, GPU dispatching is controlled entirely by the
`MFI_USE_CUBLAS` environment variable:

```sh
# CPU (default)
./build/app/app

# GPU
MFI_USE_CUBLAS=1 ./build/app/app
```

The same `call mfi_gemm(A, B, C)` runs on CPU or GPU without any code changes.

For OpenMP-parallel programs, also set `OMP_NUM_THREADS` to pre-allocate
per-thread cuBLAS handles:

```sh
MFI_USE_CUBLAS=1 OMP_NUM_THREADS=8 ./build/app/app
```

#### Manual CPU/GPU switching (advanced)

If you need fine-grained control within a single program (e.g., run most
computations on GPU but force a specific call to CPU), use
`mfi_force_gpu` / `mfi_force_cpu`:

```fortran
call mfi_gemm(A, B, C)       ! CPU (default)

call mfi_force_gpu
call mfi_gemm(D, E, F)       ! GPU
call mfi_force_cpu

call mfi_gemm(G, H, I)       ! CPU again
```

> **Note:** When compiled **without** the `cublas` feature, `mfi_force_gpu` and
> `mfi_force_cpu` are no-op stubs — your code compiles and runs normally on CPU
> without any `#ifdef` changes. Simply recompile with `--profile cublas` to
> activate GPU acceleration.

#### Clean shutdown (optional)

Call `mfi_cublas_finalize()` at program end to release GPU resources.
The OS cleans up on exit anyway.

---

### AMD GPU support via ZLUDA

[ZLUDA](https://github.com/vosen/ZLUDA) is a drop-in replacement for the CUDA
runtime that runs on AMD GPUs using the HIP SDK. Because MFI's GPU backend
only uses standard CUDA/cuBLAS APIs (`cuda_runtime.h`, `cublas_v2.h`,
`-lcublas`, `-lcudart`), the existing `cublas` build works on AMD hardware
without any source changes — you just redirect the linker and runtime to
ZLUDA's libraries.

#### Prerequisites

**With Nix**: the ROCm/HIP userspace stack (`rocmPackages.clr` for the HIP runtime,
`rocmPackages.rocm-runtime` for the HSA runtime) and CUDA compile-time headers are all
provided by the `gpu-zluda` devShell. You still need to download ZLUDA itself — it is a
pre-built binary that cannot currently be built from nixpkgs 24.11 — and point
`ZLUDA_PATH` at its directory before entering the shell. The only host requirement beyond
that is the [AMD GPU kernel driver](https://wiki.archlinux.org/title/AMDGPU) (the
`amdgpu` kernel module and firmware), which Nix cannot provide.

**Without Nix**: install the full [ROCm/HIP SDK](https://rocm.docs.amd.com/en/latest/)
and download ZLUDA from its [releases page](https://github.com/vosen/ZLUDA/releases).

#### Linux

**With Nix** (recommended): ROCm/HIP and CUDA headers are provided automatically.
Download ZLUDA from its [releases page](https://github.com/vosen/ZLUDA/releases), then:

```sh
ZLUDA_PATH=/path/to/zluda nix develop .#gpu-zluda
make
fpm build --profile zluda
MFI_USE_CUBLAS=1 ./build/gfortran_*/app/app
```

The shell prints a warning and usage hint if `ZLUDA_PATH` is unset.

**Without Nix**: after installing the ROCm/HIP SDK and ZLUDA (see Prerequisites above),
set the env vars manually:

```sh
export CPATH="/path/to/zluda/include:$CPATH"
export LIBRARY_PATH="/path/to/zluda/lib:$LIBRARY_PATH"
export LD_LIBRARY_PATH="/path/to/zluda/lib:$LD_LIBRARY_PATH"

make
fpm build --profile zluda
MFI_USE_CUBLAS=1 ./build/gfortran_*/app/app
```

#### Windows

Install AMD Software: Adrenalin Edition and the HIP SDK, then use the ZLUDA
launcher (recommended) or manually prepend the ZLUDA DLL directory to `PATH`:

```bat
REM recommended: zluda launcher
zluda -- fpm build --profile zluda

REM or manually
set PATH=C:\path\to\zluda;%PATH%
fpm build --profile zluda
```

#### Consumer projects on AMD

```toml
# AMD GPU via ZLUDA (set env vars before building, LD_LIBRARY_PATH before running)
mfi = { git="https://github.com/14NGiestas/mfi.git", branch="mfi-fpm", features = ["zluda"] }
```

The `zluda` and `cublas` fpm features are identical in `fpm.toml`; both compile
the same C/Fortran source. Use whichever name makes intent clearer in your
project. Note that `features = ["cublas"]` also works — only the label differs.
