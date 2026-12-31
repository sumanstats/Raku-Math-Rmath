---
name: Windows toolchain target
description: Windows installs must work with any MinGW-w64 gcc + cmake + ninja on PATH
---
The user wants no dependence on a particular Windows toolchain (not MSYS2, not w64devkit specifically).
**Why:** their own install failed with a compiler the MSYS2 UCRT64 CI did not represent; C runtime maths differs.
**How to apply:** make results independent of the C library rather than pinning a toolchain or loosening tests. Git Bash's GNU tar breaks zef extraction (not a module bug); TAR_OPTIONS=--no-unquote works around it.
