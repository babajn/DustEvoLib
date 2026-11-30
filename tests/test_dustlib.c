#include "dustlib.h"
#include "legacy_oracle.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { H, HE, C, N, O, NE, NA, MG, SI, P, S, CA, FE, NI, ZN, SR, BA, EU, ELEMENTS };
static const double solar = 0.0134;
static const double weights[ELEMENTS] = {
    1.0000200, 3.999834, 12.011062, 14.002290, 16.004379, 20.138910, 23.0, 24.3202,
    28.108604, 31.0, 32.0942, 40.11563, 55.909930, 58.759575, 65.4682, 87.711363,
    137.42162, 152.0438,
};
static const size_t roles[DUSTLIB_ROLE_COUNT] = {C, O, MG, SI, S, CA, FE};
static size_t bit_checks;
static bool trace_results;
static const char *test_suite;

#define LENGTH(array) (sizeof(array) / sizeof((array)[0]))

static void RequireStatus(DustLibStatus actual, DustLibStatus expected, const char *context)
{
    if (trace_results)
        printf("%s\t%s\tstatus\t%d\n", test_suite, context, actual);
    if (actual != expected) {
        fprintf(stderr, "%s: status %d, expected %d\n", context, actual, expected);
        exit(EXIT_FAILURE);
    }
}

static void RequireBits(double actual, double expected, const char *context)
{
    if (trace_results)
        printf("%s\t%s\tvalue\t%a\n", test_suite, context, actual);
    if (memcmp(&actual, &expected, sizeof(actual)) != 0) {
        fprintf(stderr, "%s: got %a, expected %a\n", context, actual, expected);
        exit(EXIT_FAILURE);
    }
    ++bit_checks;
}

static void RequireReferenceRatio(double actual, double expected, const char *context)
{
    if (trace_results)
        printf("%s\t%s\tratio\t%a\n", test_suite, context, actual);
    if (!isfinite(actual) || fabs(actual - expected) > 4.0 * DBL_EPSILON * fabs(expected)) {
        fprintf(stderr, "%s: got %a, expected %a within floating-point roundoff\n", context, actual, expected);
        exit(EXIT_FAILURE);
    }
}

static DustLibRunParams MakeParameters(DustLibProfile profile, bool enabled, bool dependent)
{
    DustLibRunParams params = {0};
    DustLibElementLayout elements = {
        .element_count = ELEMENTS,
        .index_by_role = {C, O, MG, SI, S, CA, FE},
        .atomic_weights = weights,
        .solar_metal_mass_fraction = solar,
    };
    RequireStatus(DustLibSetRunParamProfile(&params, profile), DUSTLIB_OK, "profile");
    RequireStatus(DustLibSetRunParamEnabled(&params, enabled), DUSTLIB_OK, "enabled");
    RequireStatus(DustLibSetRunParamElements(&params, &elements), DUSTLIB_OK, "layout");
    if (profile != DUSTLIB_ONE_ZONE_LEGACY && !dependent) {
        DustLibLocalParams local = params.local;
        local.metal_dependent_accretion = false;
        local.metal_dependent_sn_destruction = false;
        local.accretion_timescale_yr = 5.0e7;
        RequireStatus(DustLibSetRunParamLocal(&params, &local), DUSTLIB_OK, "fixed local parameters");
    }
    return params;
}

static void CheckLocal(DustLibProfile profile, bool dependent)
{
    DustLibRunParams params = MakeParameters(profile, true, dependent);
    DustLibModel *model;
    RequireStatus(DustLibInitialize(&params, &model), DUSTLIB_OK, "initialize local");
    const double densities[] = {0.0, 9.5, 10.0, 19.31, 34.27, 100.0, 1073.91};
    const double temperatures[] = {0.0, 0.063, 1.37, 53.61, 123.45, 500.0, 1000.0, 1000.2};
    const double metallicities[] = {-1.0e-18, 0.0, 0.0001293, 0.0013433, 0.0056789, 0.0134, 0.0371};
    for (size_t n = 0; n < LENGTH(densities); ++n) {
        for (size_t t = 0; t < LENGTH(temperatures); ++t) {
            for (size_t z = 0; z < LENGTH(metallicities); ++z) {
                DustLibAccretionInput input = {densities[n], temperatures[t], metallicities[z], NAN};
                double time = 17.0;
                const double expected = OracleLocalAccretion(densities[n], temperatures[t], metallicities[z], solar, dependent);
                const DustLibStatus status = DustLibTryAccretionTimescale(model, &input, &time);
                if (expected == -INFINITY) {
                    RequireStatus(status, DUSTLIB_INVALID_RESULT, "undefined local time");
                    RequireBits(time, 17.0, "preserved undefined local time destination");
                    continue;
                }
                RequireStatus(status, DUSTLIB_OK, "local time");
                RequireBits(time, expected, "local time bits");
            }
        }
    }

    const double masses[] = {0.0, 5.5, 1025.1, 1496.7, 3000.0, 718123.1};
    const double equivalents[] = {0.0, 0.314, 0.999999, 1.0, 1.75, 5.0, 123.46};
    for (size_t m = 0; m < LENGTH(masses); ++m) {
        for (size_t z = 0; z < LENGTH(metallicities); ++z) {
            double fraction;
            RequireStatus(DustLibTryDestructionFractionPerEvent(model, masses[m], metallicities[z], &fraction),
                DUSTLIB_OK, "local destruction fraction");
            RequireBits(fraction, OracleLocalFraction(masses[m], metallicities[z], solar, dependent),
                "local destruction fraction bits");
            for (size_t event = 0; event < LENGTH(equivalents); ++event) {
                double time;
                RequireStatus(DustLibTryDestructionTimescaleDiagnostic(model, masses[m], metallicities[z], equivalents[event], &time),
                    DUSTLIB_OK, "local destruction diagnostic");
                RequireBits(time, OracleLocalDiagnostic(masses[m], metallicities[z], solar, equivalents[event], dependent),
                    "local destruction diagnostic bits");
            }
        }
    }

    const DustLibAccretionInput reference = {100.0, 50.0, 0.0134, NAN};
    double rate;
    RequireStatus(DustLibTryAccretionGrowthRate(model, &reference, 2.0, 1.0, &rate), DUSTLIB_OK, "local growth");
    RequireBits(rate, 0.5 / (dependent ? 2.0e7 : 5.0e7), "local growth bits");
    RequireStatus(DustLibTryAccretionGrowthRate(model, &reference, 1.0, 2.0, &rate), DUSTLIB_OK, "local depleted growth");
    RequireBits(rate, 0.0, "local depleted growth is clamped");
    DustLibFree(model);
}

static void CheckOneZone(void)
{
    DustLibRunParams params = MakeParameters(DUSTLIB_ONE_ZONE_LEGACY, true, true);
    DustLibModel *model;
    RequireStatus(DustLibInitialize(&params, &model), DUSTLIB_OK, "initialize one-zone");
    const double metal[] = {-1.0e-17, 0.0, 0.117, 0.9731, 1.0, 2.17};
    const double total[] = {0.0, 0.013752, 0.7188, 53.12};
    const double solid[] = {-0.133, -0.0, 0.0, 0.01124, 0.9817};
    const double ism[] = {0.0172, 37.23, 1987.3};
    const double sn_rate[] = {0.0, 2.3e-11, 1.623e-9};
    for (size_t z = 0; z < LENGTH(metal); ++z) {
        DustLibAccretionInput input = {NAN, NAN, NAN, metal[z]};
        double time;
        RequireStatus(DustLibTryAccretionTimescale(model, &input, &time), DUSTLIB_OK, "one-zone time");
        RequireBits(time, 2.0e7 / metal[z], "one-zone time bits");
        for (size_t s = 0; s < LENGTH(solid); ++s) {
            for (size_t t = 0; t < LENGTH(total); ++t) {
                double rate;
                RequireStatus(DustLibTryAccretionGrowthRate(model, &input, total[t], solid[s], &rate),
                    DUSTLIB_OK, "one-zone growth");
                RequireBits(rate, OracleOneZoneGrowth(total[t], solid[s], metal[z]), "one-zone growth bits");
            }
            for (size_t mass = 0; mass < LENGTH(ism); ++mass) {
                for (size_t event = 0; event < LENGTH(sn_rate); ++event) {
                    double rate;
                    RequireStatus(DustLibTryDestructionRate(model, solid[s], ism[mass], sn_rate[event], metal[z], &rate),
                        DUSTLIB_OK, "one-zone destruction");
                    RequireBits(rate, OracleOneZoneDestruction(solid[s], ism[mass], sn_rate[event], metal[z]),
                        "one-zone destruction bits");
                }
            }
        }
    }
    DustLibFree(model);
}

static void CheckCondensation(DustLibProfile profile)
{
    DustLibModel *model;
    DustLibRunParams params = MakeParameters(profile, true, true);
    RequireStatus(DustLibInitialize(&params, &model), DUSTLIB_OK, "initialize condensation");
    const bool one_zone = profile == DUSTLIB_ONE_ZONE_LEGACY;
    const DustLibElementProperties *property = DustLibGetDustProperties(model);
    RequireBits(property[O].condensation_efficiency[DUSTLIB_SNII], one_zone ? 0.0 : 0.8, "nominal oxygen efficiency");
    RequireBits(property[C].condensation_efficiency[DUSTLIB_AGB_C_RICH], 1.0, "nominal AGB C efficiency");
    for (int sample = 0; sample < 64; ++sample) {
        double ejecta[ELEMENTS] = {0};
        ejecta[H] = -1.7;
        for (size_t role = 0; role < LENGTH(roles); ++role) {
            double amplitude = (sample + 1.0) / (role + 7.2);
            ejecta[roles[role]] = sample % 2 == 0 ? (role % 2 == 0 ? amplitude : -amplitude) :
                ldexp(amplitude, (int)((role * (sample + 3)) % 48));
        }
        const double refractory[] = {ejecta[MG], ejecta[SI], ejecta[S], ejecta[CA], ejecta[FE]};
        const double refractory_weights[] = {weights[MG], weights[SI], weights[S], weights[CA], weights[FE]};
        for (int source = DUSTLIB_SNII; source < DUSTLIB_SOURCE_COUNT; ++source) {
            for (size_t element = 0; element < ELEMENTS; ++element) {
                double expected;
                const bool refractory_element = element == MG || element == SI || element == S || element == CA || element == FE;
                if (property[element].enabled != (element == C || element == O || refractory_element)) {
                    fputs("incorrect property flags\n", stderr);
                    exit(EXIT_FAILURE);
                }
                if (source == DUSTLIB_AGB_C_RICH) {
                    expected = element == C ? (one_zone ? 0.5 : 1.0) * (ejecta[C] - 0.75 * ejecta[O]) : 0.0;
                    if (profile == DUSTLIB_STANDARD && expected <= 0.0)
                        expected = 0.0;
                } else if (source == DUSTLIB_AGB_O_RICH && element == C) {
                    expected = 0.0;
                } else if (element == O) {
                    expected = OracleOxygen(refractory, refractory_weights);
                } else {
                    const double efficiency = element == C ? 0.5 : (refractory_element ? 0.8 : 0.0);
                    expected = efficiency * ejecta[element];
                }
                double actual;
                RequireStatus(DustLibTryCondense(model, (DustLibSource)source, element, ejecta, &actual),
                    DUSTLIB_OK, "condensation");
                RequireBits(actual, expected, "condensation bits");
            }
        }
    }
    DustLibFree(model);
}

static void CheckValidation(void)
{
    DustLibRunParams params = MakeParameters(DUSTLIB_ASURA_LEGACY, false, true);
    DustLibElementLayout invalid = params.elements;
    invalid.index_by_role[DUSTLIB_ROLE_O] = C;
    RequireStatus(DustLibSetRunParamElements(&params, &invalid), DUSTLIB_INVALID_INPUT, "duplicate element role");
    RequireStatus(DustLibSetRunParamProfile(&params, (DustLibProfile)-1), DUSTLIB_INVALID_INPUT, "unrecognized profile");

    double local_weights[ELEMENTS];
    memcpy(local_weights, weights, sizeof(weights));
    params.elements.atomic_weights = local_weights;
    DustLibModel *model;
    RequireStatus(DustLibInitialize(&params, &model), DUSTLIB_OK, "disabled initialization");
    for (size_t i = 0; i < ELEMENTS; ++i) {
        if (DustLibGetDustProperties(model)[i].enabled) {
            fputs("disabled property enabled\n", stderr);
            exit(EXIT_FAILURE);
        }
    }
    RequireStatus(DustLibSetRunParamEnabled(&params, true), DUSTLIB_OK, "enable next model");
    DustLibModel *enabled;
    RequireStatus(DustLibInitialize(&params, &enabled), DUSTLIB_OK, "enabled initialization");
    local_weights[MG] = NAN;
    double ejecta[ELEMENTS] = {0.0};
    ejecta[MG] = 1.0;
    double output = 73.1;
    RequireStatus(DustLibTryCondense(enabled, DUSTLIB_SNII, O, ejecta, &output), DUSTLIB_OK, "owned atomic weights");
    RequireBits(output, 16.0 * (0.8 / weights[MG]), "owned weight result");
    ejecta[MG] = NAN;
    RequireStatus(DustLibTryCondense(enabled, DUSTLIB_SNII, O, ejecta, &output), DUSTLIB_INVALID_INPUT, "nonfinite ejecta");
    RequireBits(output, 16.0 * (0.8 / weights[MG]), "nonfinite ejecta preserves result");
    RequireStatus(DustLibTryDestructionFractionPerEvent(enabled, 3000.0, -1.0, &output), DUSTLIB_INVALID_RESULT, "undefined fit");
    RequireBits(output, 16.0 * (0.8 / weights[MG]), "undefined fit preserves result");
    const DustLibAccretionInput bad_input = {100.0, INFINITY, 0.0134, NAN};
    RequireStatus(DustLibTryAccretionTimescale(enabled, &bad_input, &output), DUSTLIB_INVALID_INPUT, "nonfinite temperature");
    RequireBits(output, 16.0 * (0.8 / weights[MG]), "nonfinite temperature preserves result");
    const DustLibAccretionInput good_input = {100.0, 50.0, 0.0134, NAN};
    RequireStatus(DustLibTryAccretionTimescale(model, &good_input, &output), DUSTLIB_OK, "disabled time");
    RequireBits(output, DBL_MAX, "disabled time bits");
    RequireStatus(DustLibTryAccretionGrowthRate(model, &good_input, 1.0, 0.2, &output), DUSTLIB_OK, "disabled rate");
    RequireBits(output, 0.0, "disabled rate bits");
    ejecta[H] = -1.0;
    RequireStatus(DustLibTryCondense(model, DUSTLIB_SNII, H, ejecta, &output), DUSTLIB_OK, "disabled element");
    RequireBits(output, -0.0, "disabled element retains signed zero");
    DustLibFree(enabled);
    DustLibFree(model);
}

static void CheckStandardSweptMass(void)
{
    DustLibRunParams params = MakeParameters(DUSTLIB_STANDARD, true, true);
    RequireBits(params.local.sn_ambient_density_cm3, 1.0, "standard ambient density default");
    DustLibLocalParams local = params.local;
    local.sn_destruction_efficiency = 1.0;
    RequireStatus(DustLibSetRunParamLocal(&params, &local), DUSTLIB_OK, "standard local settings");
    DustLibModel *standard;
    RequireStatus(DustLibInitialize(&params, &standard), DUSTLIB_OK, "initialize standard");

    DustLibRunParams one_zone_params = MakeParameters(DUSTLIB_ONE_ZONE_LEGACY, true, true);
    DustLibModel *one_zone;
    RequireStatus(DustLibInitialize(&one_zone_params, &one_zone), DUSTLIB_OK, "initialize one-zone");
    const double metallicities[] = {0.0, 0.1, 1.0};
    const double rounded_masses[] = {3920.04, 2715.05, 1518.12};
    // An unsaturated power-of-two gas mass and unit efficiency let us recover
    // the swept mass from the per-event coefficient with no rounding.
    const double gas_mass = 8192.0;
    const double solid_density = 0.7;
    const double gas_density = 37.23;
    const double sn_rate = 2.3e-11;
    const double sn_equivalent = 2.0;
    for (size_t i = 0; i < LENGTH(metallicities); ++i) {
        const double z_solar = metallicities[i];
        double fraction;
        RequireStatus(DustLibTryDestructionFractionPerEvent(standard, gas_mass, z_solar * solar, &fraction),
            DUSTLIB_OK, "standard per-event destruction");
        const double swept_mass = gas_mass * fraction;
        const double expected_mass = 1535.0 * pow(z_solar + 0.039, -0.289);
        RequireBits(swept_mass, expected_mass, "standard n=1 swept mass bits");
        RequireBits(round(swept_mass * 100.0) / 100.0, rounded_masses[i], "standard swept mass rounded");

        double rate;
        RequireStatus(DustLibTryDestructionRate(one_zone, solid_density, gas_density, sn_rate, z_solar, &rate),
            DUSTLIB_OK, "one-zone rate at n=1");
        RequireBits(rate, solid_density / (gas_density / (0.1 * swept_mass * sn_rate)),
            "one-zone rate uses the standard n=1 mass bits");

        double time;
        RequireStatus(DustLibTryDestructionTimescaleDiagnostic(standard, gas_mass, z_solar * solar, sn_equivalent, &time),
            DUSTLIB_OK, "standard destruction diagnostic");
        RequireBits(time, gas_mass / (fraction * swept_mass * sn_equivalent), "standard diagnostic uses swept mass");
    }
    DustLibFree(one_zone);
    DustLibFree(standard);

    const double invalid_densities[] = {0.0, -1.0, INFINITY, NAN};
    for (size_t i = 0; i < LENGTH(invalid_densities); ++i) {
        local.sn_ambient_density_cm3 = invalid_densities[i];
        RequireStatus(DustLibSetRunParamLocal(&params, &local), DUSTLIB_INVALID_INPUT,
            "standard rejects invalid ambient density");
    }
    local.sn_ambient_density_cm3 = 0.25;
    RequireStatus(DustLibSetRunParamLocal(&params, &local), DUSTLIB_OK, "standard ambient density override");
    RequireStatus(DustLibInitialize(&params, &standard), DUSTLIB_OK, "initialize with ambient density override");
    double fraction;
    RequireStatus(DustLibTryDestructionFractionPerEvent(standard, gas_mass, solar, &fraction), DUSTLIB_OK,
        "standard destruction with ambient density override");
    RequireBits(gas_mass * fraction, 1535.0 * pow(0.25, -0.202) * pow(1.039, -0.289),
        "standard non-unit density swept mass");

    const DustLibAccretionInput input = {100.0, 50.0, 0.02, NAN};
    double time;
    RequireStatus(DustLibTryAccretionTimescale(standard, &input, &time), DUSTLIB_OK, "standard local accretion time");
    RequireBits(time, 2.0e7, "standard accretion time at reference conditions");
    double rate;
    RequireStatus(DustLibTryAccretionGrowthRate(standard, &input, 2.0, 1.0, &rate), DUSTLIB_OK,
        "standard local growth");
    RequireBits(rate, 0.5 / 2.0e7, "standard growth at reference conditions");
    DustLibFree(standard);
}

static void CheckStandardGrowth(void)
{
    DustLibRunParams params = MakeParameters(DUSTLIB_STANDARD, true, true);
    DustLibLocalParams local = params.local;
    if (local.growth_mode != DUSTLIB_GROWTH_LOCAL_THRESHOLDS) {
        fputs("standard growth must default to local thresholds\n", stderr);
        exit(EXIT_FAILURE);
    }
    RequireBits(local.cold_gas_fraction, 0.1, "default cold-gas fraction");
    local.growth_mode = DUSTLIB_GROWTH_COLD_FRACTION;
    const double invalid_fractions[] = {-0.1, 1.1, INFINITY, NAN};
    for (size_t i = 0; i < LENGTH(invalid_fractions); ++i) {
        local.cold_gas_fraction = invalid_fractions[i];
        RequireStatus(DustLibSetRunParamLocal(&params, &local), DUSTLIB_INVALID_INPUT,
            "standard rejects invalid cold-gas fraction");
    }

    const double fractions[] = {0.0, 0.1, 1.0};
    const double metallicities[] = {0.0, 0.117, 1.0};
    for (size_t f = 0; f < LENGTH(fractions); ++f) {
        local.cold_gas_fraction = fractions[f];
        RequireStatus(DustLibSetRunParamLocal(&params, &local), DUSTLIB_OK, "standard cold-gas settings");
        DustLibModel *model;
        RequireStatus(DustLibInitialize(&params, &model), DUSTLIB_OK, "initialize cold-gas model");
        for (size_t z = 0; z < LENGTH(metallicities); ++z) {
            const DustLibAccretionInput input = {NAN, NAN, NAN, metallicities[z]};
            double time;
            RequireStatus(DustLibTryAccretionTimescale(model, &input, &time), DUSTLIB_OK, "cold-gas time");
            RequireBits(time, 2.0e7 * (0.02 / (metallicities[z] * solar)), "cold-gas reference time");
            double rate;
            RequireStatus(DustLibTryAccretionGrowthRate(model, &input, 1.0, 0.23, &rate), DUSTLIB_OK,
                "standard cold-gas rate");
            RequireBits(rate, fractions[f] * (1.0 - 0.23 / 1.0) * 0.23 / time, "cold-gas rate bits");
            RequireStatus(DustLibTryAccretionGrowthRate(model, &input, 1.0, 2.0, &rate), DUSTLIB_OK,
                "standard cold-gas growth after depletion");
            RequireBits(rate, 0.0, "cold-gas growth is clamped after depletion");
            RequireStatus(DustLibTryAccretionGrowthRate(model, &input, 0.0, 2.0, &rate), DUSTLIB_OK,
                "standard cold-gas growth with zero total");
            RequireBits(rate, 0.0, "cold-gas growth with zero total is zero");
        }
        DustLibFree(model);
    }
}

static void CheckStandardAccretionNormalization(void)
{
    DustLibRunParams params = MakeParameters(DUSTLIB_STANDARD, true, true);
    RequireBits(params.local.accretion_reference_metal_mass_fraction, 0.02, "default reference metallicity");
    const double invalid_reference[] = {0.0, -0.02, NAN, INFINITY, nextafter(1.0, INFINITY)};
    for (size_t i = 0; i < LENGTH(invalid_reference); ++i) {
        DustLibLocalParams local = params.local;
        local.accretion_reference_metal_mass_fraction = invalid_reference[i];
        RequireStatus(DustLibSetRunParamLocal(&params, &local), DUSTLIB_INVALID_INPUT,
            "reject invalid reference metallicity");
    }
    RequireBits(params.local.accretion_reference_metal_mass_fraction, 0.02, "preserve valid reference after error");

    const double total[ELEMENTS] = {[MG] = 1.0, [O] = 1.0};
    const double solid[ELEMENTS] = {[MG] = 0.2};
    for (int mode = DUSTLIB_GROWTH_LOCAL_THRESHOLDS; mode <= DUSTLIB_GROWTH_COLD_FRACTION; ++mode) {
        const bool cold = mode == DUSTLIB_GROWTH_COLD_FRACTION;
        DustLibRunParams run = params;
        DustLibLocalParams local = run.local;
        local.growth_mode = (DustLibGrowthMode)mode;
        RequireStatus(DustLibSetRunParamLocal(&run, &local), DUSTLIB_OK, "set normalized growth mode");
        DustLibModel *model;
        RequireStatus(DustLibInitialize(&run, &model), DUSTLIB_OK, "initialize normalized growth mode");

        const double Z_solar_ratios[] = {0.117, 1.0, 2.17};
        for (size_t i = 0; i < LENGTH(Z_solar_ratios); ++i) {
            const double relative = Z_solar_ratios[i];
            const double metallicity = relative * solar;
            const DustLibAccretionInput input = {37.5, 75.0, metallicity, relative};
            const double previous_time = cold ? 2.0e7 / relative :
                OracleLocalAccretion(input.density_cm3, input.temperature_K, metallicity, solar, true);
            double time;
            RequireStatus(DustLibTryAccretionTimescale(model, &input, &time), DUSTLIB_OK, "normalized accretion time");
            RequireReferenceRatio(time / previous_time, 0.02 / 0.0134, "timescale factor from Eq. (20)");
        }

        const double inputs[] = {0.0, -0.0, -0.01, NAN, INFINITY};
        for (size_t i = 0; i < LENGTH(inputs); ++i) {
            const DustLibAccretionInput input = {100.0, 50.0, cold ? NAN : inputs[i], cold ? inputs[i] : NAN};
            const bool zero = inputs[i] == 0.0;
            const DustLibStatus expected = zero ? DUSTLIB_OK : DUSTLIB_INVALID_INPUT;
            double time = 17.0, rate = 17.0;
            double step[ELEMENTS] = {[MG] = 17.0};
            RequireStatus(DustLibTryAccretionTimescale(model, &input, &time), expected, "standard metallicity time status");
            RequireStatus(DustLibTryAccretionGrowthRate(model, &input, total[MG], solid[MG], &rate),
                expected, "standard metallicity rate status");
            RequireStatus(DustLibTryAccretionIncrements(model, &input, 100.0, total, solid, step, NULL),
                expected, "standard metallicity increment status");
            RequireBits(time, zero ? INFINITY : 17.0, "zero metallicity timescale or preserved destination");
            RequireBits(rate, zero ? 0.0 : 17.0, "zero metallicity rate or preserved destination");
            RequireBits(step[MG], zero ? 0.0 : 17.0, "zero metallicity increment or preserved destination");
        }

        if (!cold) {
            DustLibAccretionInput input = {10.0, 1000.0, 0.02, NAN};
            double time;
            RequireStatus(DustLibTryAccretionTimescale(model, &input, &time), DUSTLIB_OK, "exact thresholds");
            RequireBits(time, 2.0e7 * (100.0 / 10.0) * sqrt(50.0 / 1000.0),
                "local accretion at the inclusive thresholds");
            input.density_cm3 = nextafter(10.0, 0.0);
            RequireStatus(DustLibTryAccretionTimescale(model, &input, &time), DUSTLIB_OK, "just below density threshold");
            RequireBits(time, DBL_MAX, "density threshold prevents accretion");
            input.density_cm3 = 10.0;
            input.temperature_K = nextafter(1000.0, INFINITY);
            RequireStatus(DustLibTryAccretionTimescale(model, &input, &time), DUSTLIB_OK, "just above temperature threshold");
            RequireBits(time, DBL_MAX, "temperature threshold prevents accretion");
        }
        DustLibFree(model);

        local.accretion_reference_metal_mass_fraction = 1.0;
        DustLibElementLayout elements = run.elements;
        elements.solar_metal_mass_fraction = 0.03125;
        RequireStatus(DustLibSetRunParamElements(&run, &elements), DUSTLIB_OK, "set different solar mass fraction");
        RequireStatus(DustLibSetRunParamLocal(&run, &local), DUSTLIB_OK, "upper bound for reference mass fraction");
        RequireStatus(DustLibInitialize(&run, &model), DUSTLIB_OK, "initialize with reference override");
        const DustLibAccretionInput input = {100.0, 50.0, 0.0625, 2.0};
        double time;
        RequireStatus(DustLibTryAccretionTimescale(model, &input, &time), DUSTLIB_OK, "accretion time at overridden reference");
        RequireBits(time, 2.0e7 * 16.0, "standard uses overridden reference and physical metallicity");
        DustLibFree(model);
    }
}

static void CheckStandardContinuousDestruction(void)
{
    DustLibRunParams params = MakeParameters(DUSTLIB_STANDARD, true, true);
    DustLibModel *model;
    RequireStatus(DustLibInitialize(&params, &model), DUSTLIB_OK, "initialize standard continuous destruction");
    const double solid = 0.7, ism = 37.23, sn_rate = 2.3e-11;
    const double metallicities[] = {0.0, 0.1, 1.0};
    for (size_t z = 0; z < LENGTH(metallicities); ++z) {
        double rate;
        RequireStatus(DustLibTryDestructionRate(model, solid, ism, sn_rate, metallicities[z], &rate),
            DUSTLIB_OK, "standard continuous destruction");
        RequireBits(rate, OracleOneZoneDestruction(solid, ism, sn_rate, metallicities[z]),
            "standard continuous destruction matches one-zone at default settings");
    }
    DustLibFree(model);

    DustLibLocalParams local = params.local;
    local.sn_ambient_density_cm3 = 0.25;
    local.sn_destruction_efficiency = 0.3;
    RequireStatus(DustLibSetRunParamLocal(&params, &local), DUSTLIB_OK, "standard continuous destruction settings");
    RequireStatus(DustLibInitialize(&params, &model), DUSTLIB_OK,
        "initialize with continuous destruction settings");
    const double swept_mass = 1535.0 * pow(0.25, -0.202) * pow(1.039, -0.289);
    double rate;
    RequireStatus(DustLibTryDestructionRate(model, solid, ism, sn_rate, 1.0, &rate),
        DUSTLIB_OK, "standard continuous destruction with local settings");
    RequireBits(rate, solid / (ism / (0.3 * swept_mass * sn_rate)),
        "standard continuous destruction honors ambient density and efficiency");
    DustLibFree(model);
}

static void CheckCarbonRichCondensation(void)
{
    const DustLibProfile profiles[] = {DUSTLIB_STANDARD, DUSTLIB_ASURA_LEGACY, DUSTLIB_ONE_ZONE_LEGACY};
    const double carbon[] = {1.0, 0.75, 0.5, -0.0};
    const double oxygen[] = {1.0, 1.0, 1.0, 0.0};
    for (size_t p = 0; p < LENGTH(profiles); ++p) {
        DustLibRunParams params = MakeParameters(profiles[p], true, true);
        DustLibModel *model;
        RequireStatus(DustLibInitialize(&params, &model), DUSTLIB_OK, "initialize carbon-rich model");
        for (size_t i = 0; i < LENGTH(carbon); ++i) {
            double ejecta[ELEMENTS] = {[C] = carbon[i], [O] = oxygen[i]};
            const double excess = carbon[i] - 0.75 * oxygen[i];
            const double expected = profiles[p] == DUSTLIB_STANDARD ? (excess > 0.0 ? excess : 0.0) :
                (profiles[p] == DUSTLIB_ONE_ZONE_LEGACY ? 0.5 : 1.0) * excess;
            double mass;
            RequireStatus(DustLibTryCondense(model, DUSTLIB_AGB_C_RICH, C, ejecta, &mass),
                DUSTLIB_OK, "carbon-rich carbon condensation");
            RequireBits(mass, expected, "standard-only carbon floor");
        }
        double ejecta[ELEMENTS] = {[C] = -DBL_MAX, [O] = DBL_MAX};
        double mass = 17.0;
        RequireStatus(DustLibTryCondense(model, DUSTLIB_AGB_C_RICH, C, ejecta, &mass),
            DUSTLIB_INVALID_RESULT, "carbon-rich carbon overflow");
        RequireBits(mass, 17.0, "overflow leaves result untouched");
        DustLibFree(model);
    }
}

static void CheckAsuraClassifiedEjecta(void)
{
    DustLibRunParams params = MakeParameters(DUSTLIB_STANDARD, true, true);
    DustLibModel *model;
    RequireStatus(DustLibInitialize(&params, &model), DUSTLIB_OK, "initialize standard for ASURA ejecta");
    const double carbon[] = {1.0, (weights[C] / weights[O]) * (1.0 + 1.0e-12), weights[C] * 1.01e-20};
    const double oxygen[] = {0.5, 1.0, 0.0};
    const double recipient_weights[] = {0.0, 0.125, 0.2, 1.0};
    for (size_t i = 0; i < LENGTH(carbon); ++i) {
        // ASURA classifies the ejecta by count before weighting them for a recipient.
        const double carbon_count = fmax(1.0e-20, carbon[i] / weights[C]);
        const double oxygen_count = fmax(1.0e-20, oxygen[i] / weights[O]);
        if (!(carbon_count / oxygen_count > 1.0)) {
            fputs("expected ASURA to classify ejecta as carbon-rich\n", stderr);
            exit(EXIT_FAILURE);
        }
        for (size_t j = 0; j < LENGTH(recipient_weights); ++j) {
            double ejecta[ELEMENTS] = {
                [C] = carbon[i] * recipient_weights[j],
                [O] = oxygen[i] * recipient_weights[j],
            };
            double mass;
            RequireStatus(DustLibTryCondense(model, DUSTLIB_AGB_C_RICH, C, ejecta, &mass),
                DUSTLIB_OK, "ASURA-classified carbon condensation");
            RequireBits(mass, ejecta[C] - 0.75 * ejecta[O], "ASURA-classified ejecta unchanged");
        }
    }
    DustLibFree(model);
}

static void CheckAgbEjectaClassifier(void)
{
    DustLibRunParams params = MakeParameters(DUSTLIB_STANDARD, true, true);
    double mapped_weights[ELEMENTS];
    memcpy(mapped_weights, weights, sizeof(mapped_weights));
    mapped_weights[N] = 2.0;
    mapped_weights[NE] = 8.0;
    params.elements.index_by_role[DUSTLIB_ROLE_C] = N;
    params.elements.index_by_role[DUSTLIB_ROLE_O] = NE;
    params.elements.atomic_weights = mapped_weights;
    DustLibModel *model;
    RequireStatus(DustLibInitialize(&params, &model), DUSTLIB_OK, "initialize mapped AGB classifier");

    const struct {
        const char *name;
        double carbon;
        double oxygen;
        DustLibSource expected;
    } cases[] = {
        {"zero ejecta", 0.0, 0.0, DUSTLIB_AGB_O_RICH},
        {"negative zero ejecta", -0.0, -0.0, DUSTLIB_AGB_O_RICH},
        {"equal floored counts", 2.0e-20, 0.0, DUSTLIB_AGB_O_RICH},
        {"nextafter above count floor", nextafter(2.0e-20, INFINITY), 0.0, DUSTLIB_AGB_C_RICH},
        {"finite carbon and zero oxygen", 2.0, 0.0, DUSTLIB_AGB_C_RICH},
        {"finite carbon and negative oxygen", 2.0, -8.0, DUSTLIB_AGB_C_RICH},
        {"negative carbon and zero oxygen", -2.0, 0.0, DUSTLIB_AGB_O_RICH},
        {"nextafter below equal counts", nextafter(2.0, -INFINITY), 8.0, DUSTLIB_AGB_O_RICH},
        {"equal counts", 2.0, 8.0, DUSTLIB_AGB_O_RICH},
        {"nextafter above equal counts", nextafter(2.0, INFINITY), 8.0, DUSTLIB_AGB_C_RICH},
        {"NaN carbon", NAN, 0.0, DUSTLIB_AGB_O_RICH},
        {"NaN oxygen", 2.0, NAN, DUSTLIB_AGB_O_RICH},
        {"positive infinite carbon", INFINITY, 8.0, DUSTLIB_AGB_C_RICH},
        {"positive infinite oxygen", 2.0, INFINITY, DUSTLIB_AGB_O_RICH},
        {"two positive infinite counts", INFINITY, INFINITY, DUSTLIB_AGB_O_RICH},
        {"negative infinite oxygen", 2.0, -INFINITY, DUSTLIB_AGB_C_RICH},
    };
    for (size_t i = 0; i < LENGTH(cases); ++i) {
        double ejecta[ELEMENTS] = {[C] = 1024.0, [N] = cases[i].carbon, [NE] = cases[i].oxygen};
        DustLibSource source = DUSTLIB_SNII;
        RequireStatus(DustLibTryClassifyAGBEjecta(model, ejecta, &source), DUSTLIB_OK, cases[i].name);
        RequireBits(source, cases[i].expected, cases[i].name);
    }

    const double ejecta[ELEMENTS] = {0};
    DustLibSource source = DUSTLIB_SNII;
    RequireStatus(DustLibTryClassifyAGBEjecta(NULL, ejecta, &source), DUSTLIB_INVALID_INPUT, "missing model");
    RequireStatus(DustLibTryClassifyAGBEjecta(model, NULL, &source), DUSTLIB_INVALID_INPUT, "missing ejecta");
    RequireStatus(DustLibTryClassifyAGBEjecta(model, ejecta, NULL), DUSTLIB_INVALID_INPUT, "missing source");
    RequireBits(source, DUSTLIB_SNII, "AGB classification errors leave source untouched");
    DustLibFree(model);
}

static double TestOxygenDemand(const double *increment)
{
    return 16.0 * (0.0 + increment[MG] / weights[MG] + increment[SI] / weights[SI] +
        increment[S] / weights[S] + increment[CA] / weights[CA] + increment[FE] / weights[FE]);
}

static void RequireBoundedIncrements(const double *total, const double *solid, const double *increment)
{
    for (size_t i = 0; i < ELEMENTS; ++i) {
        if (!isfinite(increment[i]) || increment[i] < 0.0 ||
            (solid[i] <= total[i] ? solid[i] + increment[i] > total[i] : increment[i] != 0.0)) {
            fprintf(stderr, "increment at %zu violates mass bound: %a + %a, total %a\n",
                i, solid[i], increment[i], total[i]);
            exit(EXIT_FAILURE);
        }
    }
}

static void CheckOxygenCoupling(void)
{
    DustLibRunParams params = MakeParameters(DUSTLIB_STANDARD, true, true);
    RequireBits(params.local.carbon_max_fraction, 0x1.8cf404d765b14p-2, "reference carbon maximum");
    const DustLibAccretionInput local_input = {100.0, 50.0, 0.02, NAN};
    const DustLibAccretionInput cold_input = {NAN, NAN, NAN, 0.02 / solar};
    const double dt = 1.0e6;
    const unsigned all_refractory = (1u << DUSTLIB_ROLE_MG) | (1u << DUSTLIB_ROLE_SI) |
        (1u << DUSTLIB_ROLE_S) | (1u << DUSTLIB_ROLE_CA) | (1u << DUSTLIB_ROLE_FE);
    const double solid[ELEMENTS] = {[C] = 0.1, [MG] = 0.15, [SI] = 0.2, [S] = 0.25, [CA] = 0.3, [FE] = 0.35};
    for (int mode = DUSTLIB_GROWTH_LOCAL_THRESHOLDS; mode <= DUSTLIB_GROWTH_COLD_FRACTION; ++mode) {
        DustLibLocalParams local = params.local;
        local.growth_mode = (DustLibGrowthMode)mode;
        RequireStatus(DustLibSetRunParamLocal(&params, &local), DUSTLIB_OK, "set coupled growth mode");
        DustLibModel *model;
        RequireStatus(DustLibInitialize(&params, &model), DUSTLIB_OK, "initialize coupled growth");
        const bool cold = mode == DUSTLIB_GROWTH_COLD_FRACTION;
        const DustLibAccretionInput *input = cold ? &cold_input : &local_input;
        double total[ELEMENTS] = {[C] = 1.0, [O] = 5.0, [MG] = 1.0, [SI] = 1.0, [S] = 1.0, [CA] = 1.0, [FE] = 1.0};
        double unlimited[ELEMENTS], increment[ELEMENTS];
        DustLibAccretionDiagnostics diagnostics;
        RequireStatus(DustLibTryAccretionIncrements(model, input, dt, total, solid, unlimited, &diagnostics),
            DUSTLIB_OK, "ample oxygen growth");
        RequireBoundedIncrements(total, solid, unlimited);
        RequireBits(diagnostics.individual_cap_roles | diagnostics.oxygen_limited_roles | diagnostics.overtotal_roles,
            0.0, "ample oxygen has no diagnostics");
        for (size_t role = DUSTLIB_ROLE_MG; role <= DUSTLIB_ROLE_FE; ++role) {
            const size_t index = roles[role];
            double rate;
            RequireStatus(DustLibTryAccretionGrowthRate(model, input, total[index], solid[index], &rate),
                DUSTLIB_OK, "refractory scalar oracle");
            RequireBits(unlimited[index], rate * dt, "refractory Euler proposals");
        }
        RequireBits(unlimited[O], TestOxygenDemand(unlimited), "oxygen grows from zero seed");
        const double carbon_depletion = 1.0 - solid[C] / (local.carbon_max_fraction * total[C]);
        const double carbon_rate = cold ? 0.1 * carbon_depletion * solid[C] / 2.0e7 :
            solid[C] * (carbon_depletion / 2.0e7);
        RequireBits(unlimited[C], carbon_rate * dt, "carbon uses its own bound for depletion");

        total[O] = 0.5 * unlimited[O];
        RequireStatus(DustLibTryAccretionIncrements(model, input, dt, total, solid, increment, &diagnostics),
            DUSTLIB_OK, "half oxygen inventory");
        RequireBoundedIncrements(total, solid, increment);
        RequireBits(diagnostics.oxygen_limited_roles, all_refractory, "all refractory roles are oxygen limited");
        for (size_t role = DUSTLIB_ROLE_MG; role <= DUSTLIB_ROLE_FE; ++role)
            RequireBits(increment[roles[role]], 0.5 * unlimited[roles[role]], "shared half-oxygen factor");
        RequireBits(increment[O], TestOxygenDemand(increment), "scaled stoichiometric demand");
        RequireBits(increment[C], unlimited[C], "carbon is independent of oxygen");

        total[O] = 0.0;
        RequireStatus(DustLibTryAccretionIncrements(model, input, dt, total, solid, increment, &diagnostics),
            DUSTLIB_OK, "no available oxygen");
        RequireBits(diagnostics.oxygen_limited_roles, all_refractory, "no oxygen suppresses all refractory growth");
        for (size_t role = DUSTLIB_ROLE_MG; role <= DUSTLIB_ROLE_FE; ++role)
            RequireBits(increment[roles[role]], 0.0, "no oxygen refractory increment");
        RequireBits(increment[O], 0.0, "no oxygen increment");
        RequireBits(increment[C], unlimited[C], "carbon grows independently with zero oxygen");
        DustLibFree(model);
    }
}

static void CheckCoupledBounds(void)
{
    DustLibRunParams params = MakeParameters(DUSTLIB_STANDARD, true, true);
    DustLibModel *model;
    RequireStatus(DustLibInitialize(&params, &model), DUSTLIB_OK, "initialize coupled growth bounds");
    const DustLibAccretionInput input = {100.0, 50.0, 0.02, NAN};
    double total[ELEMENTS] = {[C] = 1.0, [O] = 10.0, [MG] = 0x1.7f5e9fe46d36bp+0, [SI] = 1.0};
    double solid[ELEMENTS] = {[C] = 0.3, [MG] = 0x1.86ac7ed98dbdep-2};
    double step[ELEMENTS];
    DustLibAccretionDiagnostics diagnostics;
    RequireStatus(DustLibTryAccretionIncrements(model, &input, 1.0e8, total, solid, step, &diagnostics),
        DUSTLIB_OK, "100 Myr step growth");
    RequireBoundedIncrements(total, solid, step);
    RequireBits(step[MG], 0x1.1db3802e09c73p+0, "Mg rounded residual corrected by one ULP");
    RequireBits(solid[C] + step[C], DUSTLIB_DEFAULT_CARBON_MAX_FRACTION, "100 Myr step reaches carbon bound");
    RequireBits(step[SI], 0.0, "unseeded refractory has zero growth");
    RequireBits(step[S], 0.0, "zero total has zero growth");
    RequireBits(diagnostics.individual_cap_roles,
        (1u << DUSTLIB_ROLE_C) | (1u << DUSTLIB_ROLE_MG), "carbon and Mg individually capped");

    solid[C] = 0.5;
    solid[MG] = total[MG] * 2.0;
    solid[H] = 1.0;
    RequireStatus(DustLibTryAccretionIncrements(model, &input, 1.0e8, total, solid, step, &diagnostics),
        DUSTLIB_OK, "above carbon bound and overtotal inputs");
    RequireBits(step[C], 0.0, "already above carbon bound does not lose mass");
    RequireBits(step[MG], 0.0, "overtotal Mg has zero growth");
    RequireBits(diagnostics.individual_cap_roles, 1u << DUSTLIB_ROLE_C, "above carbon bound is an individual cap");
    RequireBits(diagnostics.overtotal_roles, 1u << DUSTLIB_ROLE_MG, "overtotal tracked role mask");
    RequireBits(diagnostics.overtotal_count, 2.0, "overtotal count includes untracked species");

    RequireStatus(DustLibTryAccretionIncrements(model, &input, 0.0, total, solid, step, &diagnostics),
        DUSTLIB_OK, "zero time step");
    RequireBits(step[C], 0.0, "zero time step increment");
    RequireBits(diagnostics.individual_cap_roles, 0.0, "zero time step has no accretion cap");
    RequireBits(diagnostics.overtotal_count, 2.0, "zero time step still reports overtotal input");

    const DustLibAccretionInput inactive = {5.0, 50.0, solar, NAN};
    solid[MG] = 0.5;
    RequireStatus(DustLibTryAccretionIncrements(model, &inactive, DBL_MAX, total, solid, step, NULL),
        DUSTLIB_OK, "subthreshold finite step");
    RequireBits(step[MG], 0.0, "threshold disables growth even at huge dt");

    step[C] = 15.0;
    diagnostics.overtotal_count = 7;
    RequireStatus(DustLibTryAccretionIncrements(model, &input, -1.0, total, solid, step, &diagnostics),
        DUSTLIB_INVALID_INPUT, "reject negative dt");
    RequireStatus(DustLibTryAccretionIncrements(model, &input, NAN, total, solid, step, &diagnostics),
        DUSTLIB_INVALID_INPUT, "reject NaN dt");
    solid[SI] = -0.1;
    RequireStatus(DustLibTryAccretionIncrements(model, &input, 1.0, total, solid, step, &diagnostics),
        DUSTLIB_INVALID_INPUT, "reject negative solid mass");
    solid[SI] = 0.0;
    total[H] = NAN;
    RequireStatus(DustLibTryAccretionIncrements(model, &input, 1.0, total, solid, step, &diagnostics),
        DUSTLIB_INVALID_INPUT, "reject NaN untracked total mass");
    RequireBits(step[C], 15.0, "invalid input leaves increments untouched");
    RequireBits(diagnostics.overtotal_count, 7.0, "invalid input leaves diagnostics untouched");
    DustLibFree(model);
}

static void CheckLargeCoupledIncrements(void)
{
    DustLibRunParams params = MakeParameters(DUSTLIB_STANDARD, true, false);
    DustLibModel *model;
    RequireStatus(DustLibInitialize(&params, &model), DUSTLIB_OK, "initialize huge-step case");
    const DustLibAccretionInput input = {100.0, 50.0, NAN, NAN};
    double total[ELEMENTS] = {[O] = DBL_MAX, [MG] = DBL_MAX, [SI] = DBL_MAX,
        [S] = DBL_MAX, [CA] = DBL_MAX, [FE] = DBL_MAX};
    double solid[ELEMENTS] = {[MG] = DBL_MAX / 4, [SI] = DBL_MAX / 4,
        [S] = DBL_MAX / 4, [CA] = DBL_MAX / 4, [FE] = DBL_MAX / 4};
    double step[ELEMENTS];
    DustLibAccretionDiagnostics diagnostics;
    RequireStatus(DustLibTryAccretionIncrements(model, &input, DBL_MAX, total, solid, step, &diagnostics),
        DUSTLIB_OK, "overflowing oxygen demand and Euler proposals");
    RequireBoundedIncrements(total, solid, step);
    long double demand = 0.0L;
    for (size_t role = DUSTLIB_ROLE_MG; role <= DUSTLIB_ROLE_FE; ++role) {
        const size_t index = roles[role];
        RequireBits(step[index], step[MG], "overflow branch shares oxygen scale");
        demand += (long double)step[index] / weights[index];
    }
    if (step[O] <= 0.0 || step[MG] <= 0.0 || fabsl(demand * 16.0L / step[O] - 1.0L) > 8.0L * DBL_EPSILON) {
        fputs("overflow branch violated stoichiometry\n", stderr);
        exit(EXIT_FAILURE);
    }
    DustLibFree(model);

    DustLibLocalParams local = params.local;
    local.accretion_timescale_yr = 0x1p-100;
    RequireStatus(DustLibSetRunParamLocal(&params, &local), DUSTLIB_OK, "set short accretion time");
    RequireStatus(DustLibInitialize(&params, &model), DUSTLIB_OK, "initialize short-time case");
    for (size_t role = DUSTLIB_ROLE_SI; role <= DUSTLIB_ROLE_FE; ++role)
        solid[roles[role]] = 0.0;
    RequireStatus(DustLibTryAccretionIncrements(model, &input, 0x1p-100, total, solid, step, NULL),
        DUSTLIB_OK, "overflowing rate with representable Euler proposal");
    RequireBits(step[MG], solid[MG] * 0.75, "scale an overflowing rate before the time step");
    DustLibFree(model);
}

static void CheckSubnormalOxygenBudget(void)
{
    const double unit = nextafter(0.0, 1.0);
    const double dt = DBL_MAX;
    const DustLibAccretionInput input = {100.0, 50.0, NAN, NAN};
    DustLibRunParams params = MakeParameters(DUSTLIB_STANDARD, true, false);
    double total[ELEMENTS] = {0}, solid[ELEMENTS] = {0};
    unsigned all_refractory = 0;
    for (size_t role = DUSTLIB_ROLE_MG; role <= DUSTLIB_ROLE_FE; ++role) {
        total[roles[role]] = 2.0 * unit;
        solid[roles[role]] = unit;
        all_refractory |= 1u << role;
    }

    for (int mode = DUSTLIB_GROWTH_LOCAL_THRESHOLDS; mode <= DUSTLIB_GROWTH_COLD_FRACTION; ++mode) {
        DustLibLocalParams local = params.local;
        local.growth_mode = (DustLibGrowthMode)mode;
        RequireStatus(DustLibSetRunParamLocal(&params, &local), DUSTLIB_OK, "set subnormal growth mode");
        DustLibModel *model;
        RequireStatus(DustLibInitialize(&params, &model), DUSTLIB_OK, "initialize subnormal oxygen test");
        for (int units = 1; units <= 3; ++units) {
            total[O] = units * unit;
            double step[ELEMENTS];
            DustLibAccretionDiagnostics diagnostics;
            RequireStatus(DustLibTryAccretionIncrements(model, &input, dt, total, solid, step, &diagnostics),
                DUSTLIB_OK, "subnormal oxygen demand");
            RequireBoundedIncrements(total, solid, step);
            /* Five proposed increments of one unit require about 2.41 units of oxygen. */
            const bool limited = units < 3;
            RequireBits(diagnostics.oxygen_limited_roles, limited ? all_refractory : 0u,
                "compare oxygen demand to inventory before subnormal rounding");
            for (size_t role = DUSTLIB_ROLE_MG; role <= DUSTLIB_ROLE_FE; ++role)
                RequireBits(step[roles[role]], limited ? 0.0 : unit, "subnormal common-scale product");
            RequireBits(step[O], limited ? 0.0 : 2.0 * unit, "representable combined subnormal oxygen demand");
        }
        DustLibFree(model);
    }
}

static void CheckThermalSputtering(void)
{
    const double density = 1.0e-27;
    const double temperature = 2.0e6;
    const double radius = 0.1;
    const double mass_timescale = 3.4e8 / 3.0;
    const struct {
        double density, temperature, radius, dt, exposure;
        const char *label;
    } checks[] = {
        {density, temperature, radius, mass_timescale, 1.0, "one mass timescale"},
        {2.0 * density, temperature, radius, mass_timescale, 2.0, "double density"},
        {density, temperature, 2.0 * radius, mass_timescale, 0.5, "double radius"},
        {density, 4.0 * temperature, radius, mass_timescale, 64.0/33.0, "hot gas suppression"},
        {density, temperature / 4.0, radius, mass_timescale, 2.0/33.0, "cold gas suppression"},
        {density, temperature, radius, 1.0e-25 * mass_timescale, 1.0e-25, "small exposure"},
    };
    for (size_t i = 0; i < LENGTH(checks); ++i) {
        double loss = 17.0;
        RequireStatus(DustLibTryThermalSputteringFraction(checks[i].density, checks[i].temperature,
            checks[i].radius, checks[i].dt, &loss), DUSTLIB_OK, checks[i].label);
        RequireReferenceRatio(loss, -expm1(-checks[i].exposure), checks[i].label);
    }

    double first, second, full;
    RequireStatus(DustLibTryThermalSputteringFraction(density, temperature, radius,
        mass_timescale / 3.0, &first), DUSTLIB_OK, "first constant-state step");
    RequireStatus(DustLibTryThermalSputteringFraction(density, temperature, radius,
        2.0 * mass_timescale / 3.0, &second), DUSTLIB_OK, "second constant-state step");
    RequireStatus(DustLibTryThermalSputteringFraction(density, temperature, radius,
        mass_timescale, &full), DUSTLIB_OK, "full constant-state step");
    RequireReferenceRatio(first + (1.0 - first) * second, full, "loss agrees under step subdivision");

    const double extreme_small = nextafter(0.0, 1.0);
    double loss = 17.0;
    RequireStatus(DustLibTryThermalSputteringFraction(DBL_MAX, DBL_MAX, extreme_small,
        DBL_MAX, &loss), DUSTLIB_OK, "overflowing exposure");
    RequireBits(loss, 1.0, "large exposure saturates");
    RequireStatus(DustLibTryThermalSputteringFraction(extreme_small, extreme_small, DBL_MAX,
        extreme_small, &loss), DUSTLIB_OK, "underflowing exposure");
    RequireBits(loss, 0.0, "vanishing exposure saturates");
    /* The density factor is about 1e327 and the temperature factor about 1e300.
     * With the chosen step they still give an exposure near one. */
    RequireStatus(DustLibTryThermalSputteringFraction(1.0e300, 2.0e-114, radius,
        1.7e-19 / 3.0, &loss), DUSTLIB_OK, "extreme ratios with finite combined exposure");
    if (fabs(loss - full) > 1.0e-12) {
        fprintf(stderr, "extreme ratios: got %a, expected %a within 1e-12\n", loss, full);
        exit(EXIT_FAILURE);
    }

    const double zeros[][4] = {
        {0.0, temperature, radius, mass_timescale},
        {density, 0.0, radius, mass_timescale},
        {density, temperature, radius, 0.0},
    };
    for (size_t i = 0; i < LENGTH(zeros); ++i) {
        RequireStatus(DustLibTryThermalSputteringFraction(zeros[i][0], zeros[i][1], zeros[i][2],
            zeros[i][3], &loss), DUSTLIB_OK, "zero sputtering input");
        RequireBits(loss, 0.0, "zero input gives zero loss");
    }

    const double invalid[][4] = {
        {-density, temperature, radius, mass_timescale},
        {density, -temperature, radius, mass_timescale},
        {density, temperature, -radius, mass_timescale},
        {density, temperature, 0.0, mass_timescale},
        {density, temperature, radius, -mass_timescale},
        {NAN, temperature, radius, mass_timescale},
        {0.0, NAN, radius, mass_timescale},
        {density, temperature, INFINITY, mass_timescale},
        {density, temperature, radius, INFINITY},
    };
    for (size_t i = 0; i < LENGTH(invalid); ++i) {
        loss = 17.0;
        RequireStatus(DustLibTryThermalSputteringFraction(invalid[i][0], invalid[i][1], invalid[i][2],
            invalid[i][3], &loss), DUSTLIB_INVALID_INPUT, "invalid sputtering input");
        RequireBits(loss, 17.0, "preserve sputtering destination on error");
    }
    RequireStatus(DustLibTryThermalSputteringFraction(density, temperature, radius,
        mass_timescale, NULL), DUSTLIB_INVALID_INPUT, "missing sputtering destination");
}

int main(int argc, char *argv[])
{
    if (argc > 2 || (argc == 2 && strcmp(argv[1], "--trace") != 0)) {
        fprintf(stderr, "Usage: %s [--trace]\n", argv[0]);
        return EXIT_FAILURE;
    }
    trace_results = argc == 2;
    if (trace_results)
        puts("suite\tcheck\ttype\tresult");

    test_suite = "asura-metal-dependent";
    CheckLocal(DUSTLIB_ASURA_LEGACY, true);
    test_suite = "asura-metal-independent";
    CheckLocal(DUSTLIB_ASURA_LEGACY, false);
    test_suite = "one-zone";
    CheckOneZone();
    test_suite = "asura-condensation";
    CheckCondensation(DUSTLIB_ASURA_LEGACY);
    test_suite = "one-zone-condensation";
    CheckCondensation(DUSTLIB_ONE_ZONE_LEGACY);
    test_suite = "validation";
    CheckValidation();
    test_suite = "standard-swept-mass";
    CheckStandardSweptMass();
    test_suite = "standard-metal-independent";
    CheckLocal(DUSTLIB_STANDARD, false);
    test_suite = "standard-condensation";
    CheckCondensation(DUSTLIB_STANDARD);
    test_suite = "standard-growth-modes";
    CheckStandardGrowth();
    test_suite = "standard-accretion-normalization";
    CheckStandardAccretionNormalization();
    test_suite = "standard-continuous-destruction";
    CheckStandardContinuousDestruction();
    test_suite = "carbon-rich-condensation-floor";
    CheckCarbonRichCondensation();
    test_suite = "asura-classified-ejecta";
    CheckAsuraClassifiedEjecta();
    test_suite = "agb-ejecta-classifier";
    CheckAgbEjectaClassifier();
    test_suite = "oxygen-coupled-growth";
    CheckOxygenCoupling();
    test_suite = "coupled-growth-bounds";
    CheckCoupledBounds();
    test_suite = "large-coupled-growth";
    CheckLargeCoupledIncrements();
    test_suite = "subnormal-oxygen-budget";
    CheckSubnormalOxygenBudget();
    test_suite = "thermal-sputtering";
    CheckThermalSputtering();
    if (!trace_results)
        printf("%zu exact numerical comparisons passed\n", bit_checks);
    return EXIT_SUCCESS;
}
