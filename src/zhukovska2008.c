#include "dustlib_zhukovska2008.h"
#include "dustlib_internal.h"

#include <math.h>

enum Element { C, O, MG, SI, FE, ELEMENTS };
enum Material { SILICATE, CARBON, SIC, IRON, MATERIALS };

/* Eq. (10). Use the §4.3.1 olivine/pyroxene mixture for the aggregate
 * silicate bins, including their unresolved stellar sub-species. */
#define SILICATE_O (3.32 * 15.999)
#define SILICATE_MG (1.056 * 24.305)
#define SILICATE_FE (0.264 * 55.85)
#define SILICATE_MASS (SILICATE_O + SILICATE_MG + 28.085 + SILICATE_FE)
#define SIC_MASS (12.01 + 28.085)

static const double composition[MATERIALS][ELEMENTS] = {
    [SILICATE] = {[O] = SILICATE_O / SILICATE_MASS, [MG] = SILICATE_MG / SILICATE_MASS,
        [SI] = 28.085 / SILICATE_MASS, [FE] = SILICATE_FE / SILICATE_MASS},
    [CARBON] = {[C] = 1.0},
    [SIC] = {[C] = 12.01 / SIC_MASS, [SI] = 28.085 / SIC_MASS},
    [IRON] = {[FE] = 1.0},
};

static const enum Material component_material[DUSTLIB_ZHUKOVSKA_COMPONENTS] = {
    [DUSTLIB_Z08_AGB_SILICATE] = SILICATE, [DUSTLIB_Z08_AGB_CARBON] = CARBON,
    [DUSTLIB_Z08_AGB_SIC] = SIC, [DUSTLIB_Z08_AGB_IRON] = IRON,
    [DUSTLIB_Z08_SNII_SILICATE] = SILICATE, [DUSTLIB_Z08_SNII_CARBON] = CARBON,
    [DUSTLIB_Z08_SNII_SIC] = SIC, [DUSTLIB_Z08_SNII_IRON] = IRON,
    [DUSTLIB_Z08_SNIA_IRON] = IRON, [DUSTLIB_Z08_CLOUD_SILICATE] = SILICATE,
    [DUSTLIB_Z08_CLOUD_CARBON] = CARBON, [DUSTLIB_Z08_CLOUD_IRON] = IRON,
    [DUSTLIB_Z08_CNM_SILICATE] = SILICATE, [DUSTLIB_Z08_CNM_IRON] = IRON,
    [DUSTLIB_Z08_PROTECTED_IRON] = IRON,
};

DustLibZhukovska2008Params DustLibZhukovska2008DefaultParams(void)
{
    return (DustLibZhukovska2008Params){
        .cloud_fraction = 0.2,
        .cloud_lifetime_yr = 1.0e7,
        .cloud_nh_cm3 = 1.0e3,
        .cloud_temperature_K = 10.0,
        .co_fraction = 0.2,
        .reference_ism_msun_pc2 = 9.7,
        .reference_sn_pc2_yr = 1.84e-11,
    };
}

DustLibZhukovskaISMParams DustLibZhukovskaISMDefaultParams(void)
{
    return (DustLibZhukovskaISMParams){
        .cnm_fraction = 0.2,
        .cnm_nh_cm3 = 30.0,
        .cnm_temperature_K = 100.0,
        .cnm_silicate_effective_radius_nm = 7.7,
        .cnm_iron_effective_radius_nm = 0.038,
        .protected_iron_target_fraction = 0.7,
    };
}

static double MaterialMass(const DustLibZhukovska2008State *state, enum Material material)
{
    double mass = 0.0;
    for (size_t i = 0; i < DUSTLIB_ZHUKOVSKA_COMPONENTS; ++i) {
        if (component_material[i] == material)
            mass += state->mass[i];
    }
    return mass;
}

/* The protected reservoir is the last bin. It has no accreting surfaces. */
static double FreeIronMass(const DustLibZhukovska2008State *state)
{
    double mass = 0.0;
    for (size_t i = 0; i < DUSTLIB_Z08_PROTECTED_IRON; ++i) {
        if (component_material[i] == IRON)
            mass += state->mass[i];
    }
    return mass;
}

static double SolidElement(const DustLibZhukovska2008State *state, enum Element element)
{
    double mass = 0.0;
    for (size_t i = 0; i < DUSTLIB_ZHUKOVSKA_COMPONENTS; ++i)
        mass += state->mass[i] * composition[component_material[i]][element];
    return mass;
}

DustLibZhukovska2008Elements DustLibZhukovska2008Project(const DustLibZhukovska2008State *state)
{
    return (DustLibZhukovska2008Elements){
        .c = SolidElement(state, C), .o = SolidElement(state, O), .mg = SolidElement(state, MG),
        .si = SolidElement(state, SI), .fe = SolidElement(state, FE),
    };
}

static bool Nonnegative(double value)
{
    return isfinite(value) && value >= 0.0;
}

static bool Positive(double value)
{
    return isfinite(value) && value > 0.0;
}

static bool ValidState(const DustLibZhukovska2008State *state)
{
    if (!state)
        return false;
    double sum = 0.0;
    for (size_t i = 0; i < DUSTLIB_ZHUKOVSKA_COMPONENTS; ++i) {
        if (!Nonnegative(state->mass[i]))
            return false;
        sum += state->mass[i];
    }
    return isfinite(sum);
}

static void Limit(const DustLibZhukovska2008Elements *total, bool strict,
    DustLibZhukovska2008State *state)
{
    const double available[ELEMENTS] = {total->c, total->o, total->mg, total->si, total->fe};
    for (enum Element element = C; element < ELEMENTS; ++element) {
        const double budget = fmax(available[element], 0.0);
        double solid = SolidElement(state, element);
        bool correcting_roundoff = false;
        while (solid > budget) {
            const double scale = nextafter(budget / solid, 0.0);
            for (size_t i = 0; i < DUSTLIB_ZHUKOVSKA_COMPONENTS; ++i) {
                if (composition[component_material[i]][element] > 0.0) {
                    const double mass = state->mass[i];
                    const double scaled = mass * scale;
                    /* A recomputed sum can still be above the cap. Make the
                     * correction progress even when a subnormal rounds back. */
                    state->mass[i] = correcting_roundoff && scaled == mass ? nextafter(mass, 0.0) : scaled;
                }
            }
            if (!strict)
                break;
            solid = SolidElement(state, element);
            correcting_roundoff = true;
        }
    }
}

void DustLibZhukovska2008Limit(const DustLibZhukovska2008Elements *total,
    DustLibZhukovska2008State *state)
{
    Limit(total, false, state);
}

void DustLibZhukovskaISMLimit(const DustLibZhukovska2008Elements *total,
    DustLibZhukovska2008State *state)
{
    Limit(total, true, state);
}

/* Eqs. (31), (41), (42), (45) and the stated f_0 approximation.
 * Over a step, hold the returned fraction fixed and relax toward it. */
static double CloudGain(const DustLibZhukovska2008Params *params, double exchange_fraction,
    double seed, double maximum, double epsilon, double key_stoichiometry,
    double growth_amu, double formula_amu, double grain_density)
{
    if (seed <= 0.0 || seed >= maximum || epsilon <= 0.0)
        return 0.0;

    const double cloud_growth = params->cloud_lifetime_yr / 4.6e7 *
        (formula_amu / (key_stoichiometry * sqrt(growth_amu))) * (3.0 / grain_density) *
        (epsilon / 3.5e-5) * (params->cloud_nh_cm3 / 1.0e3) *
        sqrt(params->cloud_temperature_K / 10.0);
    const double condensation = (seed / maximum) * (1.0 + cloud_growth);
    const double returned = 1.0 / hypot(1.0, 1.0 / condensation);
    return exchange_fraction * fmax(0.0, maximum * returned - seed);
}

static double FormulaMassLimit(const double pool[ELEMENTS], enum Material material)
{
    double limit = INFINITY;
    for (enum Element e = C; e < ELEMENTS; ++e) {
        if (composition[material][e] > 0.0)
            limit = fmin(limit, pool[e] / composition[material][e]);
    }
    return limit;
}

static void SilicatePool(const DustLibZhukovska2008Elements *total, double sic, double metallic_iron,
    double pool[ELEMENTS])
{
    pool[C] = 0.0;
    pool[O] = total->o;
    pool[MG] = total->mg;
    pool[SI] = fmax(0.0, total->si - sic * composition[SIC][SI]);
    pool[FE] = fmax(0.0, total->fe - metallic_iron);
}

DustLibStatus DustLibZhukovska2008Grow(const DustLibZhukovska2008Params *params,
    const DustLibZhukovska2008Elements *total, double dt_yr, DustLibZhukovska2008State *state)
{
    if (!params || !total || !ValidState(state) || !Nonnegative(dt_yr) ||
        !Nonnegative(params->cloud_fraction) || params->cloud_fraction > 1.0 ||
        !Positive(params->cloud_lifetime_yr) || !Nonnegative(params->cloud_nh_cm3) ||
        !Nonnegative(params->cloud_temperature_K) || !Nonnegative(params->co_fraction) ||
        params->co_fraction > 1.0 || !Nonnegative(total->h) || !Nonnegative(total->c) ||
        !Nonnegative(total->o) || !Nonnegative(total->mg) || !Nonnegative(total->si) ||
        !Nonnegative(total->fe))
        return DUSTLIB_INVALID_INPUT;

    if (dt_yr == 0.0 || params->cloud_fraction == 0.0 || params->cloud_nh_cm3 == 0.0 ||
        params->cloud_temperature_K == 0.0 || total->h == 0.0)
        return DUSTLIB_OK;

    DustLibZhukovska2008State result = *state;
    DustLibZhukovska2008Limit(total, &result);
    /* For dt > 0, the finite-step exchange tends to one as the cloud
     * fraction tends to one. Do not divide by zero at the endpoint. */
    const double exchange_fraction = params->cloud_fraction == 1.0 ? 1.0 :
        -expm1(-dt_yr / params->cloud_lifetime_yr *
            (params->cloud_fraction / (1.0 - params->cloud_fraction)));
    const double sic = MaterialMass(&result, SIC);
    const double iron = FreeIronMass(&result);
    const double protected_iron = result.mass[DUSTLIB_Z08_PROTECTED_IRON];
    const double silicate = MaterialMass(&result, SILICATE);
    double silicate_pool[ELEMENTS];
    SilicatePool(total, sic, iron + protected_iron, silicate_pool);

    /* Eq. (48) chooses the kinetic limiter between Mg and Si. Also enforce
     * the actual inventories of O and Fe when determining the mass cap. */
    const bool mg_is_key = silicate_pool[MG] / composition[SILICATE][MG] <=
        silicate_pool[SI] / composition[SILICATE][SI];
    const double key_mass = mg_is_key ? silicate_pool[MG] : silicate_pool[SI];
    const double key_amu = mg_is_key ? 24.305 : 28.085;
    const double silicate_gain = CloudGain(params, exchange_fraction, silicate,
        FormulaMassLimit(silicate_pool, SILICATE), key_mass / total->h / key_amu,
        mg_is_key ? 1.056 : 1.0, key_amu, 121.41, 3.13);
    result.mass[DUSTLIB_Z08_CLOUD_SILICATE] += silicate_gain;

    const double carbon = MaterialMass(&result, CARBON);
    const double carbon_max = (1.0 - params->co_fraction) * fmax(0.0, total->c - sic * composition[SIC][C]);
    result.mass[DUSTLIB_Z08_CLOUD_CARBON] += CloudGain(params, exchange_fraction,
        carbon, carbon_max, carbon_max / total->h / 12.01, 1.0, 12.01, 12.01, 2.25);

    const double iron_max = fmax(0.0, total->fe - (silicate + silicate_gain) * composition[SILICATE][FE]
        - protected_iron);
    result.mass[DUSTLIB_Z08_CLOUD_IRON] += CloudGain(params, exchange_fraction,
        iron, iron_max, iron_max / total->h / 55.85, 1.0, 55.85, 55.85, 7.86);

    if (!ValidState(&result))
        return DUSTLIB_INVALID_RESULT;
    DustLibZhukovska2008Limit(total, &result);
    *state = result;
    return DUSTLIB_OK;
}

static DustLibStatus Destroy(const DustLibZhukovska2008Params *params, double sn_per_gas_msun,
    bool protect_iron, DustLibZhukovska2008State *state)
{
    if (!params || !ValidState(state) || !Nonnegative(sn_per_gas_msun) ||
        !Positive(params->reference_ism_msun_pc2) || !Positive(params->reference_sn_pc2_yr))
        return DUSTLIB_INVALID_INPUT;
    if (sn_per_gas_msun == 0.0)
        return DUSTLIB_OK;

    /* 2008 Eq. (24) and Table 5. With §4.3 of the 2018 model enabled, use
     * the silicate shock exposure for free Fe and spare the inclusions. */
    const double reference_exposure = sn_per_gas_msun * params->reference_ism_msun_pc2;
    const double silicate_survival = exp(-(reference_exposure / 4.0e8) / params->reference_sn_pc2_yr);
    const double other_survival = exp(-(reference_exposure / 6.0e8) / params->reference_sn_pc2_yr);
    for (size_t i = 0; i < DUSTLIB_ZHUKOVSKA_COMPONENTS; ++i) {
        if (protect_iron && i == DUSTLIB_Z08_PROTECTED_IRON)
            continue;
        const bool fast_destruction = component_material[i] == SILICATE ||
            (protect_iron && component_material[i] == IRON);
        state->mass[i] *= fast_destruction ? silicate_survival : other_survival;
    }
    return DUSTLIB_OK;
}

DustLibStatus DustLibZhukovska2008Destroy(const DustLibZhukovska2008Params *params,
    double sn_per_gas_msun, DustLibZhukovska2008State *state)
{
    return Destroy(params, sn_per_gas_msun, false, state);
}

static bool ValidProtection(const DustLibZhukovskaISMParams *ism)
{
    return ism && (!ism->use_iron_inclusions ||
        (Nonnegative(ism->protected_iron_target_fraction) && ism->protected_iron_target_fraction <= 1.0));
}

/* Instantaneous partition of metallic Fe. The 2008 silicate lattice retains
 * its own Fe, with no effect on the partition or the free metallic seeds. */
static void PartitionIron(const DustLibZhukovskaISMParams *ism, DustLibZhukovska2008State *state)
{
    const double free = FreeIronMass(state);
    const double protected = state->mass[DUSTLIB_Z08_PROTECTED_IRON];
    const double target = ism->protected_iron_target_fraction * (free + protected);
    const double transfer = target - protected;
    if (transfer == 0.0)
        return;

    if (free > 0.0) {
        for (size_t i = 0; i < DUSTLIB_Z08_PROTECTED_IRON; ++i) {
            if (component_material[i] == IRON)
                state->mass[i] = fmax(0.0, state->mass[i] - (state->mass[i] / free) * transfer);
        }
    } else {
        state->mass[DUSTLIB_Z08_CNM_IRON] = -transfer;
    }
    state->mass[DUSTLIB_Z08_PROTECTED_IRON] = target;
}

/* Integrate df/dt = f (1-f) / tau at fixed CNM conditions and abundance.
 * 2016 Eqs. (5)-(9): combine abundance and grain stoichiometry as the mass
 * of the condensible reservoir per H nucleus. Radius includes focusing. */
static double CNMGain(const DustLibZhukovskaISMParams *ism, double dt_yr, double hydrogen,
    double seed, double maximum, double amu, double density, double effective_radius_nm)
{
    if (seed <= 0.0 || seed >= maximum)
        return 0.0;

    const double boltzmann_cgs = 1.380649e-16;
    const double atomic_mass_g = 1.66053906660e-24;
    const double seconds_per_year = 31557600.0;
    const double pi = 3.14159265358979323846;
    const double thermal_speed = sqrt(8.0 * boltzmann_cgs * ism->cnm_temperature_K / (pi * amu * atomic_mass_g));
    const double exposure = (dt_yr * ism->cnm_fraction) * (maximum / hydrogen) *
        (3.0 * atomic_mass_g * thermal_speed * seconds_per_year / (density * 1.0e-7)) *
        (ism->cnm_nh_cm3 / effective_radius_nm);

    const double available = maximum - seed;
    return available * (seed / (seed + available * exp(-exposure))) * (-expm1(-exposure));
}

DustLibStatus DustLibZhukovskaISMGrow(const DustLibZhukovska2008Params *params,
    const DustLibZhukovskaISMParams *ism, const DustLibZhukovska2008Elements *total,
    double dt_yr, DustLibZhukovska2008State *state)
{
    if (!ValidProtection(ism))
        return DUSTLIB_INVALID_INPUT;
    if (!ism->use_cnm_silicate && !ism->use_iron_inclusions)
        return DustLibZhukovska2008Grow(params, total, dt_yr, state);

    if (!params || !ValidState(state) || !Nonnegative(ism->cnm_fraction) || ism->cnm_fraction > 1.0 ||
        params->cloud_fraction + ism->cnm_fraction > 1.0 || !Nonnegative(ism->cnm_nh_cm3) ||
        !Nonnegative(ism->cnm_temperature_K) ||
        (ism->use_cnm_silicate && !Positive(ism->cnm_silicate_effective_radius_nm)) ||
        (ism->use_iron_inclusions && !Positive(ism->cnm_iron_effective_radius_nm)))
        return DUSTLIB_INVALID_INPUT;

    DustLibZhukovska2008State result = *state;
    if (dt_yr > 0.0 && ism->use_iron_inclusions)
        PartitionIron(ism, &result);
    const DustLibStatus status = DustLibZhukovska2008Grow(params, total, dt_yr, &result);
    if (status != DUSTLIB_OK || dt_yr == 0.0)
        return status;

    DustLibZhukovskaISMLimit(total, &result);
    if (ism->cnm_fraction > 0.0 && ism->cnm_nh_cm3 > 0.0 && total->h > 0.0 && ism->cnm_temperature_K > 0.0) {
        if (ism->use_cnm_silicate && ism->cnm_temperature_K <= 300.0) {
            const double silicate = MaterialMass(&result, SILICATE);
            double pool[ELEMENTS];
            SilicatePool(total, MaterialMass(&result, SIC), MaterialMass(&result, IRON), pool);
            const double gain = CNMGain(ism, dt_yr, total->h, silicate, pool[SI] / composition[SILICATE][SI],
                28.085, 3.13, ism->cnm_silicate_effective_radius_nm);
            if (!Nonnegative(gain))
                return DUSTLIB_INVALID_RESULT;
            result.mass[DUSTLIB_Z08_CNM_SILICATE] +=
                fmin(gain, fmax(0.0, FormulaMassLimit(pool, SILICATE) - silicate));
        }
        if (ism->use_iron_inclusions && ism->cnm_temperature_K < 300.0) {
            const double iron = FreeIronMass(&result);
            const double available = fmax(0.0, total->fe - SolidElement(&result, FE));
            result.mass[DUSTLIB_Z08_CNM_IRON] += CNMGain(ism, dt_yr, total->h, iron, iron + available,
                55.85, 7.86, ism->cnm_iron_effective_radius_nm);
        }
    }
    if (!ValidState(&result))
        return DUSTLIB_INVALID_RESULT;
    if (ism->use_iron_inclusions)
        PartitionIron(ism, &result);
    DustLibZhukovskaISMLimit(total, &result);
    *state = result;
    return DUSTLIB_OK;
}

DustLibStatus DustLibZhukovskaISMDestroy(const DustLibZhukovska2008Params *params,
    const DustLibZhukovskaISMParams *ism, double sn_per_gas_msun, DustLibZhukovska2008State *state)
{
    if (!ValidProtection(ism) || !ValidState(state))
        return DUSTLIB_INVALID_INPUT;
    if (!ism->use_iron_inclusions)
        return Destroy(params, sn_per_gas_msun, false, state);

    DustLibZhukovska2008State result = *state;
    if (sn_per_gas_msun > 0.0)
        PartitionIron(ism, &result);
    const DustLibStatus status = Destroy(params, sn_per_gas_msun, true, &result);
    if (status != DUSTLIB_OK || sn_per_gas_msun == 0.0)
        return status;
    PartitionIron(ism, &result);
    if (!ValidState(&result))
        return DUSTLIB_INVALID_RESULT;
    *state = result;
    return DUSTLIB_OK;
}

DustLibStatus DustLibTrySpeciesGrow(const DustLibModel *model,
    const DustLibZhukovska2008Params *params, const DustLibZhukovskaISMParams *ism,
    const DustLibZhukovska2008Elements *total, double dt_yr, DustLibZhukovska2008State *state)
{
    if (!DustLibHasMode(model, DUSTLIB_SPECIES) || !Nonnegative(dt_yr))
        return DUSTLIB_INVALID_INPUT;

    const double duration = model->enabled ? dt_yr : 0.0;
    return ism ? DustLibZhukovskaISMGrow(params, ism, total, duration, state)
               : DustLibZhukovska2008Grow(params, total, duration, state);
}

DustLibStatus DustLibTrySpeciesDestroy(const DustLibModel *model,
    const DustLibZhukovska2008Params *params, const DustLibZhukovskaISMParams *ism,
    double sn_per_gas_msun, DustLibZhukovska2008State *state)
{
    if (!DustLibHasMode(model, DUSTLIB_SPECIES) || !Nonnegative(sn_per_gas_msun))
        return DUSTLIB_INVALID_INPUT;

    const double exposure = model->enabled ? sn_per_gas_msun : 0.0;
    return ism ? DustLibZhukovskaISMDestroy(params, ism, exposure, state)
               : DustLibZhukovska2008Destroy(params, exposure, state);
}

static DustLibStatus SNYield(bool enabled, DustLibSource source,
    const DustLibZhukovska2008Elements *ejecta, DustLibZhukovska2008State *yield)
{
    if (!ejecta || !yield || !isfinite(ejecta->c) || !isfinite(ejecta->o) ||
        !isfinite(ejecta->mg) || !isfinite(ejecta->si) || !isfinite(ejecta->fe) ||
        (source != DUSTLIB_SNII && source != DUSTLIB_SNIA))
        return DUSTLIB_INVALID_INPUT;

    if (!enabled) {
        *yield = (DustLibZhukovska2008State){0};
        return DUSTLIB_OK;
    }

    /* Eqs. (16)–(21) and Table 5. The efficiencies give surviving dust
     * injected into the ISM. Validate the stoichiometry against the ejecta. */
    DustLibZhukovska2008State result = {{0.0}};
    if (source == DUSTLIB_SNII) {
        result.mass[DUSTLIB_Z08_SNII_SILICATE] = 0.00035 * fmax(0.0, ejecta->si) * (121.41 / 28.085);
        result.mass[DUSTLIB_Z08_SNII_CARBON] = 0.15 * fmax(0.0, ejecta->c);
        result.mass[DUSTLIB_Z08_SNII_SIC] = 0.0003 * fmax(0.0, ejecta->si) / composition[SIC][SI];
        result.mass[DUSTLIB_Z08_SNII_IRON] = 0.001 * fmax(0.0, ejecta->fe);
    } else {
        result.mass[DUSTLIB_Z08_SNIA_IRON] = 0.005 * fmax(0.0, ejecta->fe);
    }

    DustLibZhukovska2008Limit(ejecta, &result);
    *yield = result;
    return DUSTLIB_OK;
}

DustLibStatus DustLibZhukovska2008SNYield(DustLibSource source,
    const DustLibZhukovska2008Elements *ejecta, DustLibZhukovska2008State *yield)
{
    return SNYield(true, source, ejecta, yield);
}

DustLibStatus DustLibTrySpeciesSNYield(const DustLibModel *model, DustLibSource source,
    const DustLibZhukovska2008Elements *ejecta, DustLibZhukovska2008State *yield)
{
    if (!DustLibHasMode(model, DUSTLIB_SPECIES))
        return DUSTLIB_INVALID_INPUT;
    return SNYield(model->enabled, source, ejecta, yield);
}
