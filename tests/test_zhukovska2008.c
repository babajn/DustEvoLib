/* Keep test checks and the calls they exercise active in release builds. */
#undef NDEBUG

#include "dustlib_species.h"

#include <assert.h>
#include <math.h>
#include <stdio.h>

static void Near(double actual, double expected)
{
    assert(fabs(actual - expected) <= 2.0e-13 * fabs(expected));
}

static double TotalDust(const DustLibZhukovska2008State *state)
{
    double total = 0.0;
    for (size_t i = 0; i < DUSTLIB_ZHUKOVSKA_COMPONENTS; ++i)
        total += state->mass[i];
    return total;
}

static double ConstantIMF(double mass)
{
    (void)mass;
    return 1.0;
}

static double InvalidIMF(double mass)
{
    (void)mass;
    return NAN;
}

static void TestStellarYields(const DustLibModel *model)
{
    const DustLibZhukovska2008Elements ejecta = {.h = 10.0, .c = 2.0, .o = 6.0,
        .mg = 1.0, .si = 3.0, .fe = 5.0};
    DustLibZhukovska2008State state;
    assert(DustLibTrySpeciesSNYield(model, DUSTLIB_SNII, &ejecta, &state) == DUSTLIB_OK);
    Near(state.mass[DUSTLIB_Z08_SNII_CARBON], 0.3);
    Near(state.mass[DUSTLIB_Z08_SNII_SILICATE], 0.00035 * 3.0 * 121.41 / 28.085);
    Near(state.mass[DUSTLIB_Z08_SNII_SIC], 0.0003 * 3.0 * (12.01 + 28.085) / 28.085);
    Near(state.mass[DUSTLIB_Z08_SNII_IRON], 0.005);
    const DustLibZhukovska2008Elements projected = DustLibSpeciesProject(&state);
    Near(projected.c + projected.o + projected.mg + projected.si + projected.fe, TotalDust(&state));
    assert(projected.h == 0.0);

    assert(DustLibTrySpeciesSNYield(model, DUSTLIB_SNIA, &ejecta, &state) == DUSTLIB_OK);
    Near(state.mass[DUSTLIB_Z08_SNIA_IRON], 0.025);
    Near(TotalDust(&state), 0.025);
    assert(DustLibTrySpeciesSNYield(model, DUSTLIB_AGB_C_RICH, &ejecta, &state) == DUSTLIB_INVALID_INPUT);
    Near(TotalDust(&state), 0.025);

    assert(DustLibTrySpeciesAGBYield(model, 1.8, 0.001, &state) == DUSTLIB_OK);
    Near(state.mass[DUSTLIB_Z08_AGB_CARBON], 3.827e-3);
    Near(state.mass[DUSTLIB_Z08_AGB_SIC], 1.122e-9);
    assert(state.mass[DUSTLIB_Z08_AGB_SILICATE] == 0.0);
    assert(DustLibTrySpeciesAGBYield(model, 1.85, 0.0015, &state) == DUSTLIB_OK);
    Near(state.mass[DUSTLIB_Z08_AGB_CARBON], (3.827e-3 + 4.209e-3 + 3.188e-3 + 3.674e-3) / 4.0);
    assert(DustLibTrySpeciesAGBYield(model, 9.0, 0.02, &state) == DUSTLIB_OK);
    assert(TotalDust(&state) == 0.0);

    /* Integrate across the narrow 4.0–4.01 Msun interval as well as the
     * following wider segment. The yield is linear within each segment. */
    assert(DustLibTrySpeciesAGBIntegratedYield(model, 4.0, 4.5, 0.001, ConstantIMF, &state) == DUSTLIB_OK);
    Near(state.mass[DUSTLIB_Z08_AGB_CARBON], (4.01 - 4.0) * (1.283e-2 + 1.286e-2) / 2.0
        + (4.5 - 4.01) * (1.286e-2 + 5.789e-4) / 2.0);
    assert(DustLibTrySpeciesAGBIntegratedYield(model, 0.1, 0.7, 0.001, ConstantIMF, &state) == DUSTLIB_OK);
    assert(TotalDust(&state) == 0.0);
}

static void TestCloudGrowth(const DustLibModel *model)
{
    const DustLibZhukovska2008Params params = DustLibSpeciesDefaultParams();
    const DustLibZhukovska2008Elements total = {.h = 1.0, .c = 0.002};
    DustLibZhukovska2008State state = {0};
    assert(DustLibTrySpeciesGrow(model, &params, NULL, &total, 1e7, &state) == DUSTLIB_OK);
    assert(TotalDust(&state) == 0.0);

    /* Eqs. (31), (42), (45) with a carbon-only seed and a fixed cloud target. */
    const double carbon_max = 0.8 * total.c;
    const double seed = 0.3 * carbon_max;
    const double growth_years = 46.0e6 * sqrt(12.01) / 12.01 * 0.75 * 3.5e-5 / (carbon_max / 12.01);
    const double condensation = 0.3 * (1.0 + 1.0e7 / growth_years);
    const double returned = 1.0 / sqrt(1.0 + 1.0 / (condensation * condensation));
    const double gain = (returned * carbon_max - seed) * (1.0 - exp(-0.25));
    state.mass[DUSTLIB_Z08_SNII_CARBON] = seed;
    assert(DustLibTrySpeciesGrow(model, &params, NULL, &total, 1e7, &state) == DUSTLIB_OK);
    Near(state.mass[DUSTLIB_Z08_SNII_CARBON], seed);
    Near(state.mass[DUSTLIB_Z08_CLOUD_CARBON], gain);
    const DustLibZhukovska2008State previous = state;
    assert(DustLibTrySpeciesGrow(model, &params, NULL, &total, -1.0, &state) == DUSTLIB_INVALID_INPUT);
    Near(TotalDust(&state), TotalDust(&previous));
}

static void TestTabulatedSNIaComponents(const DustLibModel *model)
{
    DustLibZhukovska2008State state = {.mass = {
        [DUSTLIB_Z08_SNIA_SILICATE] = 0.02,
        [DUSTLIB_Z08_SNIA_CARBON] = 0.01,
        [DUSTLIB_Z08_SNIA_SIC] = 0.01,
        [DUSTLIB_Z08_SNIA_IRON] = 0.01,
    }};
    const DustLibZhukovska2008Elements total = {
        .c = 0.002, .o = 0.02, .mg = 0.02, .si = 0.005, .fe = 0.02,
    };
    DustLibSpeciesLimitISM(&total, &state);
    const DustLibZhukovska2008Elements solid = DustLibSpeciesProject(&state);
    assert(solid.c <= total.c && solid.si <= total.si);
    Near(solid.c + solid.o + solid.mg + solid.si + solid.fe, TotalDust(&state));
    const DustLibZhukovska2008State limited = state;
    const DustLibZhukovska2008Params params = DustLibSpeciesDefaultParams();
    assert(DustLibTrySpeciesDestroy(model, &params, NULL, 0.001, &state) == DUSTLIB_OK);
    for (int component = DUSTLIB_Z08_SNIA_SILICATE; component <= DUSTLIB_Z08_SNIA_SIC; ++component)
        assert(state.mass[component] > 0.0 && state.mass[component] < limited.mass[component]);
}

static void TestFullCloudFraction(const DustLibModel *model)
{
    DustLibZhukovska2008Params params = DustLibSpeciesDefaultParams();
    const DustLibZhukovska2008Elements total = {.h = 1.0, .c = 0.02};
    const DustLibZhukovska2008State seed = {.mass = {[DUSTLIB_Z08_AGB_CARBON] = 0.001}};
    DustLibZhukovska2008State near_full = seed;
    params.cloud_fraction = nextafter(1.0, 0.0);
    assert(DustLibTrySpeciesGrow(model, &params, NULL, &total, 1e7, &near_full) == DUSTLIB_OK);

    DustLibZhukovska2008State full = seed;
    params.cloud_fraction = 1.0;
    assert(DustLibTrySpeciesGrow(model, &params, NULL, &total, 0.0, &full) == DUSTLIB_OK);
    assert(full.mass[DUSTLIB_Z08_CLOUD_CARBON] == 0.0);
    assert(DustLibTrySpeciesGrow(model, &params, NULL, &total, 1e7, &full) == DUSTLIB_OK);
    assert(full.mass[DUSTLIB_Z08_CLOUD_CARBON] > 0.0);
    assert(full.mass[DUSTLIB_Z08_CLOUD_CARBON] == near_full.mass[DUSTLIB_Z08_CLOUD_CARBON]);

    DustLibZhukovskaISMParams ism = DustLibSpeciesDefaultISMParams();
    ism.use_cnm_silicate = true;
    assert(DustLibTrySpeciesGrow(model, &params, &ism, &total, 1e7, &full) == DUSTLIB_INVALID_INPUT);
    ism.cnm_fraction = 0.0;
    full = seed;
    assert(DustLibTrySpeciesGrow(model, &params, &ism, &total, 1e7, &full) == DUSTLIB_OK);
    assert(full.mass[DUSTLIB_Z08_CLOUD_CARBON] == near_full.mass[DUSTLIB_Z08_CLOUD_CARBON]);

    params.cloud_fraction = nextafter(1.0, 2.0);
    assert(DustLibTrySpeciesGrow(model, &params, NULL, &total, 1e7, &full) == DUSTLIB_INVALID_INPUT);
}

static void TestBudgetAndDestruction(const DustLibModel *model)
{
    const DustLibZhukovska2008Params params = DustLibSpeciesDefaultParams();
    const DustLibZhukovska2008Elements total = {.h = 1.0, .c = 0.002, .o = 0.02,
        .mg = 0.002, .si = 0.003, .fe = 0.001};
    DustLibZhukovska2008State state = {.mass = {
        [DUSTLIB_Z08_AGB_SIC] = 0.001, [DUSTLIB_Z08_AGB_CARBON] = 0.001,
        [DUSTLIB_Z08_SNII_SILICATE] = 0.001, [DUSTLIB_Z08_SNIA_IRON] = 0.004,
    }};
    DustLibSpeciesLimit(&total, &state);
    assert(DustLibTrySpeciesGrow(model, &params, NULL, &total, 1e10, &state) == DUSTLIB_OK);
    const DustLibZhukovska2008Elements projected = DustLibSpeciesProject(&state);
    assert(projected.c <= total.c && projected.o <= total.o && projected.mg <= total.mg &&
        projected.si <= total.si && projected.fe <= total.fe);

    const double silicate = state.mass[DUSTLIB_Z08_SNII_SILICATE];
    const double iron = state.mass[DUSTLIB_Z08_SNIA_IRON];
    const double exposure = params.reference_sn_pc2_yr / params.reference_ism_msun_pc2 * 4e8;
    assert(DustLibTrySpeciesDestroy(model, &params, NULL, exposure, &state) == DUSTLIB_OK);
    Near(state.mass[DUSTLIB_Z08_SNII_SILICATE], silicate * exp(-1.0));
    Near(state.mass[DUSTLIB_Z08_SNIA_IRON], iron * exp(-2.0 / 3.0));
}

static void TestBudgetAtSubnormalMasses(void)
{
    const double quantum = nextafter(0.0, 1.0);
    const DustLibZhukovska2008Elements total = {.c = 0.001, .fe = 3.0 * quantum};
    DustLibZhukovska2008State state = {.mass = {
        [DUSTLIB_Z08_AGB_CARBON] = total.c,
        [DUSTLIB_Z08_AGB_IRON] = quantum, [DUSTLIB_Z08_SNIA_IRON] = quantum,
        [DUSTLIB_Z08_CNM_IRON] = quantum, [DUSTLIB_Z08_PROTECTED_IRON] = quantum,
    }};
    assert(DustLibSpeciesProject(&state).fe > total.fe);
    DustLibSpeciesLimitISM(&total, &state);
    const DustLibZhukovska2008Elements solid = DustLibSpeciesProject(&state);
    assert(solid.fe >= 0.0 && solid.fe <= total.fe);
    assert(solid.c == total.c);
}

static void EqualState(const DustLibZhukovska2008State *actual, const DustLibZhukovska2008State *expected)
{
    for (size_t i = 0; i < DUSTLIB_ZHUKOVSKA_COMPONENTS; ++i)
        assert(actual->mass[i] == expected->mass[i]);
}

static void TestISMOptionsOff(const DustLibModel *model)
{
    const DustLibZhukovska2008Params params = DustLibSpeciesDefaultParams();
    const DustLibZhukovskaISMParams ism = DustLibSpeciesDefaultISMParams();
    const DustLibZhukovska2008Elements total = {.h = 0.7, .c = 0.002, .o = 0.01,
        .mg = 0.001, .si = 0.001, .fe = 0.002};
    DustLibZhukovska2008State original = {.mass = {
        [DUSTLIB_Z08_SNII_SILICATE] = 0.001, [DUSTLIB_Z08_SNII_CARBON] = 0.0001,
        [DUSTLIB_Z08_SNIA_IRON] = 0.0002,
    }};
    DustLibZhukovska2008State extended = original;
    assert(!ism.use_cnm_silicate && !ism.use_iron_inclusions);
    assert(DustLibTrySpeciesGrow(model, &params, NULL, &total, 1e7, &original) == DUSTLIB_OK);
    assert(DustLibTrySpeciesGrow(model, &params, &ism, &total, 1e7, &extended) == DUSTLIB_OK);
    EqualState(&extended, &original);
    assert(DustLibTrySpeciesDestroy(model, &params, NULL, 1e-5, &original) == DUSTLIB_OK);
    assert(DustLibTrySpeciesDestroy(model, &params, &ism, 1e-5, &extended) == DUSTLIB_OK);
    EqualState(&extended, &original);
}

static void TestCNMSilicateGrowth(const DustLibModel *model)
{
    DustLibZhukovska2008Params params = DustLibSpeciesDefaultParams();
    params.cloud_fraction = 0.0;
    DustLibZhukovskaISMParams ism = DustLibSpeciesDefaultISMParams();
    ism.use_cnm_silicate = true;
    ism.cnm_fraction = 0.3;
    ism.cnm_temperature_K = 100.0;
    const DustLibZhukovska2008Elements total = {.h = 0.7, .c = 0.002, .o = 0.01,
        .mg = 0.001, .si = 0.001, .fe = 0.002};
    const DustLibZhukovska2008State seed = {.mass = {
        [DUSTLIB_Z08_SNII_SILICATE] = 0.0001, [DUSTLIB_Z08_SNII_CARBON] = 0.0001,
    }};
    DustLibZhukovska2008State cold = seed;
    assert(DustLibTrySpeciesGrow(model, &params, &ism, &total, 1e4, &cold) == DUSTLIB_OK);
    const double gain = cold.mass[DUSTLIB_Z08_CNM_SILICATE];
    assert(gain > 0.0);
    cold.mass[DUSTLIB_Z08_CNM_SILICATE] = 0.0;
    EqualState(&cold, &seed);

    // A smaller effective radius gives more growth before the element cap.
    ism.cnm_silicate_effective_radius_nm *= 0.5;
    cold = seed;
    assert(DustLibTrySpeciesGrow(model, &params, &ism, &total, 1e4, &cold) == DUSTLIB_OK);
    assert(cold.mass[DUSTLIB_Z08_CNM_SILICATE] > gain);

    DustLibZhukovska2008State no_seed = {0};
    assert(DustLibTrySpeciesGrow(model, &params, &ism, &total, 1e4, &no_seed) == DUSTLIB_OK);
    assert(TotalDust(&no_seed) == 0.0);

    ism.cnm_temperature_K = 300.0;
    cold = seed;
    assert(DustLibTrySpeciesGrow(model, &params, &ism, &total, 1e4, &cold) == DUSTLIB_OK);
    assert(cold.mass[DUSTLIB_Z08_CNM_SILICATE] > 0.0);

    ism.cnm_temperature_K = 301.0;
    DustLibZhukovska2008State warm = seed;
    assert(DustLibTrySpeciesGrow(model, &params, &ism, &total, 1e4, &warm) == DUSTLIB_OK);
    EqualState(&warm, &seed);

    ism.cnm_temperature_K = 100.0;
    ism.cnm_fraction = 0.81;
    params.cloud_fraction = 0.20;
    assert(DustLibTrySpeciesGrow(model, &params, &ism, &total, 1e4, &warm) == DUSTLIB_INVALID_INPUT);
    EqualState(&warm, &seed);
}

static void TestIronProtection(const DustLibModel *model)
{
    DustLibZhukovska2008Params params = DustLibSpeciesDefaultParams();
    params.cloud_fraction = 0.0;
    DustLibZhukovskaISMParams ism = DustLibSpeciesDefaultISMParams();
    ism.use_iron_inclusions = true;
    ism.cnm_fraction = 0.0;
    ism.protected_iron_target_fraction = 0.7;
    const DustLibZhukovska2008Elements total = {.h = 0.7, .o = 0.01,
        .mg = 0.001, .si = 0.001, .fe = 0.002};
    DustLibZhukovska2008State state = {.mass = {
        [DUSTLIB_Z08_SNII_SILICATE] = 0.001, [DUSTLIB_Z08_SNIA_IRON] = 0.0005,
    }};
    const DustLibZhukovska2008State seed = state;
    assert(DustLibTrySpeciesGrow(model, &params, &ism, &total, 0.0, &state) == DUSTLIB_OK);
    assert(DustLibTrySpeciesDestroy(model, &params, &ism, 0.0, &state) == DUSTLIB_OK);
    EqualState(&state, &seed);

    const double initial_mass = TotalDust(&state);
    const double initial_metallic_iron = state.mass[DUSTLIB_Z08_SNIA_IRON];
    const double initial_fe = DustLibSpeciesProject(&state).fe;
    assert(DustLibTrySpeciesGrow(model, &params, &ism, &total, 1e4, &state) == DUSTLIB_OK);
    const double protected = state.mass[DUSTLIB_Z08_PROTECTED_IRON];
    Near(protected, 0.7 * initial_metallic_iron);
    Near(DustLibSpeciesProject(&state).fe, initial_fe);
    Near(TotalDust(&state), initial_mass);
    assert(state.mass[DUSTLIB_Z08_SNII_SILICATE] == 0.001);
    assert(state.mass[DUSTLIB_Z08_CNM_IRON] == 0.0);

    const double exposure = params.reference_sn_pc2_yr / params.reference_ism_msun_pc2 * 4e8;
    const double survival = exp(-1.0);
    const double surviving_metallic_iron = protected + survival * (initial_metallic_iron - protected);
    const double surviving_lattice_iron = survival * (initial_fe - initial_metallic_iron);
    assert(DustLibTrySpeciesDestroy(model, &params, &ism, exposure, &state) == DUSTLIB_OK);
    Near(DustLibSpeciesProject(&state).fe, surviving_metallic_iron + surviving_lattice_iron);
    Near(TotalDust(&state), protected + survival * (initial_mass - protected));
    Near(state.mass[DUSTLIB_Z08_PROTECTED_IRON], 0.7 * surviving_metallic_iron);
    Near(state.mass[DUSTLIB_Z08_SNII_SILICATE], 0.001 * survival);

    // Lattice iron cannot cause the protection step to absorb tiny metallic seeds.
    const double tiny_seed_mass = 1e-10;
    DustLibZhukovska2008State metal_poor = {.mass = {
        [DUSTLIB_Z08_SNII_SILICATE] = 0.001, [DUSTLIB_Z08_SNIA_IRON] = tiny_seed_mass,
    }};
    const double metal_poor_fe = DustLibSpeciesProject(&metal_poor).fe;
    assert(DustLibTrySpeciesGrow(model, &params, &ism, &total, 1e4, &metal_poor) == DUSTLIB_OK);
    Near(metal_poor.mass[DUSTLIB_Z08_PROTECTED_IRON], 0.7 * tiny_seed_mass);
    Near(metal_poor.mass[DUSTLIB_Z08_SNIA_IRON], 0.3 * tiny_seed_mass);
    assert(metal_poor.mass[DUSTLIB_Z08_SNII_SILICATE] == 0.001);
    Near(DustLibSpeciesProject(&metal_poor).fe, metal_poor_fe);

    ism.cnm_fraction = 0.2;
    assert(DustLibTrySpeciesGrow(model, &params, &ism, &total, 1e5, &metal_poor) == DUSTLIB_OK);
    assert(metal_poor.mass[DUSTLIB_Z08_CNM_IRON] > 0.0);

    ism.protected_iron_target_fraction = 1.0;
    DustLibZhukovska2008State protected_only = {.mass = {[DUSTLIB_Z08_SNIA_IRON] = 0.0005}};
    assert(DustLibTrySpeciesDestroy(model, &params, &ism, exposure, &protected_only) == DUSTLIB_OK);
    Near(protected_only.mass[DUSTLIB_Z08_PROTECTED_IRON], 0.0005);
    Near(TotalDust(&protected_only), 0.0005);
}

static void TestSharedISMElementBudget(const DustLibModel *model)
{
    DustLibZhukovska2008Params params = DustLibSpeciesDefaultParams();
    DustLibZhukovskaISMParams ism = DustLibSpeciesDefaultISMParams();
    ism.use_cnm_silicate = true;
    ism.use_iron_inclusions = true;
    ism.cnm_fraction = 0.3;
    ism.cnm_temperature_K = 100.0;
    ism.protected_iron_target_fraction = 0.0;
    const DustLibZhukovska2008Elements total = {.h = 0.7, .c = 0.002, .o = 0.01,
        .mg = 0.001, .si = 0.001, .fe = 0.00012};
    const DustLibZhukovska2008State seed = {.mass = {
        [DUSTLIB_Z08_SNII_SILICATE] = 0.0001, [DUSTLIB_Z08_SNIA_IRON] = 0.00001,
    }};
    DustLibZhukovska2008State state = seed;
    assert(DustLibTrySpeciesGrow(model, &params, &ism, &total, 1e5, &state) == DUSTLIB_OK);
    assert(state.mass[DUSTLIB_Z08_CNM_SILICATE] > 0.0);
    assert(state.mass[DUSTLIB_Z08_CNM_IRON] > 0.0);
    assert(DustLibTrySpeciesGrow(model, &params, &ism, &total, 1e10, &state) == DUSTLIB_OK);
    const DustLibZhukovska2008Elements solid = DustLibSpeciesProject(&state);
    assert(solid.c <= total.c && solid.o <= total.o && solid.mg <= total.mg &&
           solid.si <= total.si && solid.fe <= total.fe);
    Near(solid.c + solid.o + solid.mg + solid.si + solid.fe, TotalDust(&state));

    // The publications specify different inclusivity at the 300 K cutoff.
    params.cloud_fraction = 0.0;
    ism.cnm_temperature_K = 300.0;
    state = seed;
    assert(DustLibTrySpeciesGrow(model, &params, &ism, &total, 1e5, &state) == DUSTLIB_OK);
    assert(state.mass[DUSTLIB_Z08_CNM_SILICATE] > 0.0);
    assert(state.mass[DUSTLIB_Z08_CNM_IRON] == 0.0);
}

static void TestModeSelection(void)
{
    double weights[DUSTLIB_ROLE_COUNT];
    DustLibElementLayout layout = {.element_count = DUSTLIB_ROLE_COUNT,
        .atomic_weights = weights, .solar_metal_mass_fraction = 0.02};
    for (size_t i = 0; i < DUSTLIB_ROLE_COUNT; ++i) {
        layout.index_by_role[i] = i;
        weights[i] = 12.0 + (double)i;
    }

    DustLibRunParams run = {0};
    DustLibModel *elemental = NULL;
    assert(DustLibSetRunParamMode(&run, DUSTLIB_ELEMENTAL) == DUSTLIB_OK);
    assert(DustLibSetElementalLayout(&run, &layout) == DUSTLIB_OK);
    assert(DustLibInitialize(&run, &elemental) == DUSTLIB_OK);
    assert(DustLibGetMode(elemental) == DUSTLIB_ELEMENTAL);
    assert(DustLibGetElementalProperties(elemental) != NULL);

    run = (DustLibRunParams){0};
    DustLibModel *species = NULL;
    assert(DustLibSetRunParamMode(&run, DUSTLIB_SPECIES) == DUSTLIB_OK);
    assert(DustLibSetRunParamMode(&run, DUSTLIB_MODE_UNSET) == DUSTLIB_INVALID_INPUT);
    assert(DustLibSetRunParamEnabled(&run, false) == DUSTLIB_OK);
    assert(DustLibSetRunParamMode(&run, DUSTLIB_SPECIES) == DUSTLIB_OK);
    assert(run.enabled);
    assert(DustLibSetElementalLayout(&run, &layout) == DUSTLIB_INVALID_INPUT);
    assert(DustLibInitialize(&run, &species) == DUSTLIB_OK);
    assert(DustLibGetMode(species) == DUSTLIB_SPECIES);
    assert(DustLibGetElementalProperties(species) == NULL);

    const DustLibAccretionInput input = {.density_cm3 = 100.0, .temperature_K = 50.0, .metallicity = 0.02};
    double timescale = -1.0;
    assert(DustLibTryElementalAccretionTimescale(species, &input, &timescale) == DUSTLIB_INVALID_INPUT);
    assert(timescale == -1.0);
    assert(DustLibTryElementalAccretionTimescale(elemental, &input, &timescale) == DUSTLIB_OK);
    assert(timescale > 0.0 && isfinite(timescale));

    const DustLibZhukovska2008Params params = DustLibSpeciesDefaultParams();
    DustLibZhukovskaISMParams ism = DustLibSpeciesDefaultISMParams();
    ism.use_cnm_silicate = true;
    ism.use_iron_inclusions = true;
    const DustLibZhukovska2008Elements total = {.h = 1.0, .c = 0.002, .o = 0.01,
        .mg = 0.001, .si = 0.001, .fe = 0.001};
    const DustLibZhukovska2008State seed = {.mass = {
        [DUSTLIB_Z08_SNII_SILICATE] = 0.0001, [DUSTLIB_Z08_SNII_CARBON] = 0.0005,
        [DUSTLIB_Z08_SNIA_IRON] = 0.0001,
    }};
    const double dt = 1e7;
    const double exposure = 1e-3;
    DustLibZhukovska2008State actual = seed;
    assert(DustLibTrySpeciesGrow(elemental, &params, NULL, &total, dt, &actual) == DUSTLIB_INVALID_INPUT);
    EqualState(&actual, &seed);

    DustLibModel *disabled = NULL;
    assert(DustLibSetRunParamEnabled(&run, false) == DUSTLIB_OK);
    assert(DustLibInitialize(&run, &disabled) == DUSTLIB_OK);
    actual = seed;
    assert(DustLibTrySpeciesGrow(disabled, &params, &ism, &total, -dt, &actual) == DUSTLIB_INVALID_INPUT);
    assert(DustLibTrySpeciesDestroy(disabled, &params, &ism, -exposure, &actual) == DUSTLIB_INVALID_INPUT);
    assert(DustLibTrySpeciesGrow(disabled, NULL, &ism, &total, dt, &actual) == DUSTLIB_INVALID_INPUT);
    assert(DustLibTrySpeciesAGBIntegratedYield(disabled, 1.8, 2.0, 0.001, NULL, &actual) == DUSTLIB_INVALID_INPUT);
    EqualState(&actual, &seed);
    assert(DustLibTrySpeciesGrow(disabled, &params, &ism, &total, dt, &actual) == DUSTLIB_OK);
    assert(DustLibTrySpeciesDestroy(disabled, &params, &ism, exposure, &actual) == DUSTLIB_OK);
    EqualState(&actual, &seed);
    assert(DustLibTrySpeciesSNYield(disabled, DUSTLIB_SNII, &total, &actual) == DUSTLIB_OK);
    assert(TotalDust(&actual) == 0.0);
    actual = seed;
    assert(DustLibTrySpeciesAGBYield(disabled, 1.8, 0.001, &actual) == DUSTLIB_OK);
    assert(TotalDust(&actual) == 0.0);
    actual = seed;
    assert(DustLibTrySpeciesAGBIntegratedYield(species, 1.8, 2.0, 0.001, InvalidIMF, &actual) == DUSTLIB_INVALID_RESULT);
    EqualState(&actual, &seed);
    assert(DustLibTrySpeciesAGBIntegratedYield(disabled, 1.8, 2.0, 0.001, InvalidIMF, &actual) == DUSTLIB_OK);
    assert(TotalDust(&actual) == 0.0);

    DustLibFree(disabled);
    DustLibFree(species);
    DustLibFree(elemental);
}

int main(void)
{
    DustLibRunParams run = {0};
    DustLibModel *model = NULL;
    assert(DustLibSetRunParamMode(&run, DUSTLIB_SPECIES) == DUSTLIB_OK);
    assert(DustLibInitialize(&run, &model) == DUSTLIB_OK);

    TestStellarYields(model);
    TestTabulatedSNIaComponents(model);
    TestCloudGrowth(model);
    TestFullCloudFraction(model);
    TestBudgetAndDestruction(model);
    TestBudgetAtSubnormalMasses();
    TestISMOptionsOff(model);
    TestCNMSilicateGrowth(model);
    TestIronProtection(model);
    TestSharedISMElementBudget(model);
    TestModeSelection();
    DustLibFree(model);
    puts("Zhukovska dust evolution tests passed");
    return 0;
}
