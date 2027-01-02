---
name: Windows toolchain target
description: Windows installs must work with any MinGW-w64 gcc + cmake + ninja on PATH
---
The user wants no dependence on a particular Windows toolchain (not MSYS2, not w64devkit specifically).
**Why:** their own install failed with a compiler the MSYS2 UCRT64 CI did not represent; C runtime maths differs.
**How to apply:** make results independent of the C library rather than pinning a toolchain or loosening tests. Git Bash's GNU tar breaks zef extraction (not a module bug); TAR_OPTIONS=--no-unquote works around it.

## Check the Windows compile before pushing

`windows.h` defines `near` and `far` as empty macros, so C code using them as names builds on Linux and macOS but fails on Windows.
**How to apply:** cross-compile before a push that touches the C sources: run CMake with `-DCMAKE_SYSTEM_NAME=Windows -DCMAKE_C_COMPILER=x86_64-w64-mingw32-gcc` inside `nix-shell -p pkgsCross.mingwW64.stdenv.cc`, into a scratch build directory. The DLL lands in `resources/libraries/`; delete it afterwards. This checks compilation and linking only, not numerics.
