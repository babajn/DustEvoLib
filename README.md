# DustLib

DustLib is a standalone C99 library for interstellar dust accretion, supernova destruction, and condensation in stellar ejecta. It implements the legacy models of ASURA `8afe6947db51c49fcabd562813521967f19c2a10` and `dust_one_zone` `c5955e5de2b2ab92e8c9d1918a217bc1790b309f`.

## Build and check

```sh
make
make check
```

Include `include/dustlib.h`, then link `build/libdustlib.a` and `-lm`. The library uses the C standard library and libm. The Makefile accepts `CC`, `AR`, `CPPFLAGS`, `CFLAGS`, and `BUILD_DIR`. One build invocation at a time may use a given `BUILD_DIR`. Changing the compiler command or flags rebuilds the archive.

Use the arithmetic mode corresponding to the host used for the frozen comparisons.

| `ARITHMETIC` | Evaluation order |
| --- | --- |
| `portable` (default) | Source expressions evaluated without floating-point reassociation or contraction |
| `asura-intel` | ASURA with Intel oneAPI 2025.2 `-O2`. Keeps the order of multiplications and divisions in the accretion and SN factors and the oxygen sum used by that build |
| `one-zone-gcc` | one-zone with GCC 12.3 `-O3 -ffast-math`. Keeps the grouping of the oxygen sum and the growth and destruction products used by its Euler loop |

The arithmetic mode selects rounding order for the named legacy profile. The other profile uses the portable order. The library compiles its formulas and validation with strict floating-point flags to preserve the selected arithmetic and reliably reject nonfinite values.

```sh
make check BUILD_DIR=build/one-zone ARITHMETIC=one-zone-gcc CC=gcc CFLAGS='-O3 -ffast-math'
make check BUILD_DIR=build/asura ARITHMETIC=asura-intel CC=icx CFLAGS='-O2'
```

## Model setup

Zero-initialize `DustLibRunParams`, select a legacy profile, and give it the host's element count, role-to-index mapping, atomic weights, and solar metallicity. Optionally override the ASURA parameters or disable dust. `DustLibInitialize` copies the needed inputs. The resulting model and its element-property table are read-only. Call `DustLibFree` when finished.

Each calculation returns a status and writes its output only on success. Timescales can return `DBL_MAX` for an inactive process or positive infinity from a vanishing rate. Finite signed ejecta, solid masses, and metallicities are accepted where the legacy expression handles them. ASURA takes the raw metallicity and reports a fraction per equivalent SN. The one-zone calls take metallicity relative to solar and report continuous growth and destruction rates. The C/O classification, weighting of ejecta, SN event statistics, and time integration belong to the caller. `DUSTLIB_STANDARD` is reserved.
