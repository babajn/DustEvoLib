# DustEvoLib

DustEvoLib is a standalone C99 library for interstellar dust accretion, supernova destruction, thermal sputtering, and condensation in stellar ejecta. It implements the legacy models of ASURA `8afe6947db51c49fcabd562813521967f19c2a10` and `dust_one_zone` `c5955e5de2b2ab92e8c9d1918a217bc1790b309f`.

## Build and check

```sh
make
make check
```

Include `include/dustlib.h`, then link `build/libdustlib.a` and `-lm`. The library uses the C standard library and libm. The Makefile accepts `CC`, `AR`, `CPPFLAGS`, `CFLAGS`, and `BUILD_DIR`. One build invocation at a time may use a given `BUILD_DIR`. Changing the compiler command or flags rebuilds the archive.

The library evaluates the source expressions without floating-point reassociation or contraction. Its compile and test commands append `-fno-fast-math -ffp-contract=off` with GCC or `-fp-model=strict` with Intel oneAPI. Library objects are built without LTO. The library runs in the caller's floating-point environment.

```sh
make check BUILD_DIR=build/gcc CC=gcc
make check BUILD_DIR=build/icx CC=icx
build/gcc/test_dustlib --trace >build/gcc/results.tsv
build/icx/test_dustlib --trace >build/icx/results.tsv
cmp build/gcc/results.tsv build/icx/results.tsv
```

## Model setup

Zero-initialize `DustLibRunParams`, select a profile, and give it the host's element count, role-to-index mapping, atomic weights, and solar metallicity. Optionally override the local model parameters or disable dust. `DustLibInitialize` copies the needed inputs. The resulting model and its element-property table are read-only. Call `DustLibFree` when finished.

Each calculation returns a status and writes its output only on success. Timescales can return `DBL_MAX` for an inactive process or positive infinity from a vanishing rate. Finite signed ejecta, solid masses, and metallicities are accepted where the legacy expression handles them. The local profiles take the raw metallicity and report a fraction per equivalent SN. The one-zone calls take metallicity relative to solar and report continuous growth and destruction rates. Weighting of ejecta, SN event statistics, and time integration belong to the caller.

`DUSTLIB_STANDARD` defaults to the local growth calculation with density and temperature thresholds. Supply the number density of hydrogen nuclei in `DustLibAccretionInput.density_cm3`. In cgs units this is `n_H = ρ X_H / m_H`, where `ρ` is the total gas mass density, `X_H` the hydrogen mass fraction, and `m_H` the hydrogen atom mass. The metallicity-dependent timescale is `τ₀ × (Z_ref / Z) × (100 cm⁻³ / n_H) × sqrt(50 K / T)`, with `τ₀ = accretion_timescale_yr` and `Z` the absolute metal mass fraction. The hydrogen density and default reference metal mass fraction `Z_ref = 0.02` follow Asano et al. (2013). [Asano et al. (2013), §2.3 and Eq. (20)](https://arxiv.org/pdf/1206.0817#page=4)

To use a cold-gas fraction, select `DUSTLIB_GROWTH_COLD_FRACTION` in `DustLibLocalParams.growth_mode`. The fraction defaults to 0.1 and accepts values in [0, 1]. This mode evaluates the timescale at `n_H = 100 cm⁻³` and `T = 50 K`. It multiplies `DustLibAccretionInput.metallicity_over_solar` by the element layout's solar metal mass fraction to obtain the absolute `Z` in `τ₀ × (Z_ref / Z)`. The two standard modes limit `1 - solid / total` to nonnegative values.

Set `DustLibLocalParams.accretion_reference_metal_mass_fraction` to override `Z_ref` for either standard metallicity-dependent mode. The reference must be finite and in (0, 1]. At zero gas metallicity an otherwise eligible calculation returns an infinite accretion timescale and zero growth. Negative and nonfinite metallicity inputs are invalid in these modes. The metallicity-independent model uses the configured fixed timescale after the applicable thresholds. The ASURA legacy profile uses the configured solar mass fraction in its local timescale, and the one-zone legacy profile retains `2.0e7 yr / (Z / Z_sun)`.

`DustLibTryAccretionIncrements` returns the standard profile's coupled growth over a finite step in years. Total masses, solid masses, and increments follow the configured element layout and share a mass unit. The refractory Euler increments for Mg, Si, S, Ca, and Fe are each limited by the corresponding gas inventory. Oxygen demand is `16 × sum(Δ_j / A_j)` in that element order, where `A_j` is the configured atomic weight. When oxygen is scarce, all contributing refractory increments receive the same scale. Oxygen can join the solids with zero initial solid oxygen. The growth entry point uses explicit Euler increments with caps on the increments, so the calling models can keep their existing time integrators and evaluate gains and losses from the same state.

Carbon grows independently using depletion `max(0, 1 - solid_C / (carbon_max_fraction × total_C))` and the same growth timescale. Jenkins (2009), Table 4 gives `δ_C(F*=1) = -0.213` dex. The corresponding gas fraction is `10^δ_C`, so the default maximum solid fraction is `1 - 10^(-0.213) = 0.38764960827522654`. [Jenkins (2009), Table 4](https://arxiv.org/pdf/0905.3173#page=43) Use `DustLibLocalParams.carbon_max_fraction` to set it between zero and one. A carbon inventory already above its own ceiling receives zero growth. For each physically valid starting inventory, the finite increment respects its bound when added to the solid mass in binary64. Optional diagnostics report individual caps and oxygen scaling by element role. They count overtotal inventories even at zero time step. Legacy profiles and existing scalar growth calculations use their original scalar entry points.

For metal-dependent supernova destruction, `DUSTLIB_STANDARD` uses the Asano et al. (2013) swept mass for both the local event and the continuous rate. The swept mass in solar masses is `1535 * n_SN^(-0.202) * (Z/Z_sun + 0.039)^(-0.289)`. The standard profile reads `n_SN` from `DustLibLocalParams.sn_ambient_density_cm3`, which defaults to `1.0` and must be positive and finite when used. The one-zone legacy model uses the same expression at its existing fixed density of `1.0`. The ASURA legacy model retains its `+0.39` expression.

The host calls `DustLibTryClassifyAGBEjecta` with the unweighted AGB ejecta in its mass unit. DustEvoLib converts the C and O masses using the configured atomic weights and applies the ASURA number-count floor of `1e-20`. A C/O ratio greater than one is carbon-rich. Other ratios, including NaN, are oxygen-rich.

For carbon-rich AGB ejecta, `DUSTLIB_STANDARD` applies the carbon condensation efficiency to the excess carbon mass `ejecta[C] - 0.75 * ejecta[O]` and floors the resulting finite mass at zero. Ejecta and condensation use the same mass unit.

## Thermal sputtering

`DustLibTryThermalSputteringFraction` takes gas mass density in g cm⁻³, gas temperature in K, representative grain radius in µm, and the step duration in years. It returns the fraction of solid mass lost. For gas density `ρ`, temperature `T`, and radius `a`, the radius timescale is `τₐ = 1.7e8 yr × (a / 0.1 µm) × (1e-27 g cm⁻³ / ρ) × [1 + (2e6 K / T)^2.5]`. The corresponding mass timescale is `τₐ / 3`. For fixed conditions and representative radius, the fraction lost in a duration `Δt` is `-expm1(-3 Δt / τₐ)`. [McKinnon et al. (2017), Eqs. (2)–(3)](https://arxiv.org/abs/1606.02714)

The function takes only these inputs and the output pointer. A zero density, temperature, or duration gives zero loss with a positive radius. Negative or nonfinite inputs and a zero radius return `DUSTLIB_INVALID_INPUT`. The caller sets which gas conditions and duration to use, and applies the returned fraction to its solid inventories.

## Open questions about the growth model

- Sulfur currently contributes to the oxygen demand. Observed sulfur depletion varies across sight lines, and growth in oxygen-free grains would change its contribution to the oxygen budget. [Jenkins (2009), §9](https://arxiv.org/pdf/0905.3173)
- Iron remains less depleted in the Baba2023 calculation than in the Jenkins comparison. The use of a common accretion timescale for all elements is one possible contributor. The effects of stellar iron injection and supernova destruction need to be distinguished from the effects of the accretion timescale.

## References

The local `reference/` directory contains the literature index and PDFs for the implemented prescriptions, ASURA integration, and validation. Git ignores this directory.
