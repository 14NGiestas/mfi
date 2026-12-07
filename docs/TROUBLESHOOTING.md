# Troubleshooting

| Problem | Solution |
|---------|----------|
| `CUBLAS_STATUS_NOT_INITIALIZED` | cuBLAS handle not created. Set `MFI_USE_CUBLAS=1` or call `mfi_force_gpu` before the first BLAS call. |
| `cuda_runtime.h not found` | CUDA Toolkit (or ZLUDA headers) not in include path. See [gpu_test.ipynb](../gpu_test.ipynb) for a Colab setup, or set `CPATH` to ZLUDA's `include/` directory. |
| `libcublas.so not found` at runtime | `LD_LIBRARY_PATH` does not include CUDA/ZLUDA libs. Also ensure `CPATH` and `LIBRARY_PATH` were set at build time. |
| ZLUDA: `HIP_VISIBLE_DEVICES` not set | On multi-GPU systems set `HIP_VISIBLE_DEVICES=0` (or the desired device index). |
| ZLUDA: silent wrong results | Check `MFI_DEBUG=1` output and ensure ZLUDA version ≥ the latest pre-release. |
| `i?amin` symbols missing | Your BLAS provider lacks extensions. Use the default profile (without `MFI_LINK_EXTERNAL`) or switch to OpenBLAS. |
| Tests fail on CPU build | Known pre-existing failures: `cunmrq`, `sorg2r`, `sorgr2`, `cungr2`, `cung2r`, `sormrq`, `heevx` (segfault). |
