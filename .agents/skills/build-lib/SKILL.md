---
name: build-lib
description: Build the Fortran core with fpm and refresh the platform-specific shared library under drift/ so the Python ctypes wrapper loads current code. Use after changing src/**/*.f90, fpm.toml, Makefile, install.sh, or the Python package build path.
---

# Build Library

Use this skill when Fortran changes must be reflected in the Python wrapper's
shared library.

## Workflow

1. Check build inputs:
   ```bash
   git status --short
   fpm --version
   ```
2. Build the Fortran project with position-independent code:
   ```bash
   fpm build --flag "-fPIC"
   ```
3. Refresh the Python package library:
   ```bash
   make
   ```
4. Confirm that the expected OS-specific library exists:
   ```bash
   ls -l drift/libdrift.*
   ```
5. Run the import smoke test:
   ```bash
   python -c "from drift import Particle, advance_uniform; print('ok')"
   ```

## Notes

- Linux expects `drift/libdrift.so`; macOS expects `.dylib`; Windows expects
  `.dll`.
- `setup.py` shells out to `make`, so Python package builds require the Fortran
  toolchain too.

