---
name: Raku native build toolchain
description: Which C compiler to use so Rakudo can load the built library
---

Build the native bridge with the Nix `gcc` system dependency, not the preinstalled Replit runtime gcc.

**Why:** the runtime gcc links against a newer glibc than the Nix Rakudo uses, so the library fails to load with a `GLIBC_x.y not found` error.

**How to apply:** if that error appears, check `which gcc`, delete `build/` and the built library, and rebuild.
