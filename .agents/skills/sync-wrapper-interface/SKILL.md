---
name: sync-wrapper-interface
description: Audit and update the Python ctypes wrapper in drift/wrapper.py against Fortran bind(c) entry points in src/api/*.f90. Use whenever a C-facing Fortran argument, type, value/reference convention, array shape, return buffer, or public wrapper function changes.
---

# Sync Wrapper Interface

Use this skill to keep the Python-to-Fortran ABI coherent. A mismatch here can
compile cleanly but crash at runtime.

## Scope

- Python: `drift/wrapper.py`
  - `dll.<symbol>.argtypes`
  - `dll.<symbol>.restype`
  - the actual `dll.<symbol>(...)` call
  - numpy buffer dtype, ndim, shape, and ordering
- Fortran: `src/api/*.f90`
  - `bind(c)` routine argument lists
  - `iso_c_binding` scalar kinds
  - `value` versus reference arguments
  - array shape declarations

## Workflow

1. List C-facing entry points and wrapper signatures:
   ```bash
   rg -n "bind\\(c|argtypes|restype|dll\\." src/api drift/wrapper.py
   ```
2. For every `bind(c)` symbol, build a quick table with argument order, Fortran
   declaration, Python `ctypes` type, and the object passed at the call site.
3. Check scalar and array conventions:
   - `c_double` by value maps to `real(c_double), value`.
   - numpy `float64` contiguous buffers map to `real(c_double) :: array(3)`.
   - `restype` is set on the same symbol being called.
4. After any edit, run:
   ```bash
   fpm test --target test_public_api
   make
   python -c "from drift import Particle, advance_uniform; print('ok')"
   ```

