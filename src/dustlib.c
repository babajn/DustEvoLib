#include "dustlib_internal.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static const DustLibLocalParams default_local = {
    .metal_dependent_accretion = true,
    .metal_dependent_sn_destruction = true,
    .accretion_min_density_cm3 = 10.0,
    .accretion_max_temperature_K = 1000.0,
    .accretion_timescale_yr = 2.0e7,
    .sn_destruction_efficiency = 0.1,
    .sn_reference_energy_erg = 1.0e51,
    .sn_ambient_density_cm3 = 1.0,
    .growth_mode = DUSTLIB_GROWTH_LOCAL_THRESHOLDS,
    .cold_gas_fraction = 0.1,
    .carbon_max_fraction = DUSTLIB_DEFAULT_CARBON_MAX_FRACTION,
    .accretion_reference_metal_mass_fraction = 0.02,
};

static bool FiniteNonnegative(double value)
{
    return isfinite(value) && value >= 0.0;
}

static bool FinitePositive(double value)
{
    return isfinite(value) && value > 0.0;
}

static bool ValidLayout(const DustLibElementLayout *layout)
{
    if (!layout || !layout->atomic_weights || layout->element_count < DUSTLIB_ROLE_COUNT ||
        layout->element_count > (SIZE_MAX - sizeof(DustLibModel)) / sizeof(DustLibElementProperties) ||
        !FinitePositive(layout->solar_metal_mass_fraction))
        return false;

    for (size_t role = 0; role < DUSTLIB_ROLE_COUNT; ++role) {
        size_t index = layout->index_by_role[role];
        if (index >= layout->element_count || !FinitePositive(layout->atomic_weights[index]))
            return false;
        for (size_t previous = 0; previous < role; ++previous)
            if (layout->index_by_role[previous] == index)
                return false;
    }
    return true;
}

static bool ValidGrowth(const DustLibLocalParams *local)
{
    return local->growth_mode == DUSTLIB_GROWTH_LOCAL_THRESHOLDS ||
        (local->growth_mode == DUSTLIB_GROWTH_COLD_FRACTION &&
         FiniteNonnegative(local->cold_gas_fraction) && local->cold_gas_fraction <= 1.0);
}

static bool ValidLocal(const DustLibLocalParams *local)
{
    return local && FiniteNonnegative(local->accretion_min_density_cm3) &&
        FiniteNonnegative(local->accretion_max_temperature_K) && FinitePositive(local->accretion_timescale_yr) &&
        FiniteNonnegative(local->sn_destruction_efficiency) && local->sn_destruction_efficiency <= 1.0 &&
        FinitePositive(local->sn_reference_energy_erg) && ValidGrowth(local) &&
        FiniteNonnegative(local->carbon_max_fraction) && local->carbon_max_fraction <= 1.0 &&
        (!local->metal_dependent_accretion ||
         (FinitePositive(local->accretion_reference_metal_mass_fraction) &&
          local->accretion_reference_metal_mass_fraction <= 1.0)) &&
        (!local->metal_dependent_sn_destruction || FinitePositive(local->sn_ambient_density_cm3));
}

DustLibStatus DustLibSetRunParamMode(DustLibRunParams *params, DustLibMode mode)
{
    if (!params || (mode != DUSTLIB_ELEMENTAL && mode != DUSTLIB_SPECIES))
        return DUSTLIB_INVALID_INPUT;

    params->mode = mode;
    params->enabled = true;
    params->local = mode == DUSTLIB_ELEMENTAL ? default_local : (DustLibLocalParams){0};
    return DUSTLIB_OK;
}

DustLibStatus DustLibSetRunParamEnabled(DustLibRunParams *params, bool enabled)
{
    if (!params)
        return DUSTLIB_INVALID_INPUT;
    params->enabled = enabled;
    return DUSTLIB_OK;
}

DustLibStatus DustLibSetElementalLayout(DustLibRunParams *params, const DustLibElementLayout *elements)
{
    if (!params || params->mode == DUSTLIB_SPECIES || !ValidLayout(elements))
        return DUSTLIB_INVALID_INPUT;
    params->elements = *elements;
    return DUSTLIB_OK;
}

DustLibStatus DustLibSetElementalLocalParams(DustLibRunParams *params, const DustLibLocalParams *local)
{
    if (!params || params->mode != DUSTLIB_ELEMENTAL || !ValidLocal(local))
        return DUSTLIB_INVALID_INPUT;
    params->local = *local;
    return DUSTLIB_OK;
}

static void InitializeProperties(DustLibModel *model)
{
    for (size_t role = 0; role < DUSTLIB_ROLE_COUNT; ++role) {
        DustLibElementProperties *p = &model->properties[model->index_by_role[role]];
        p->enabled = true;
        if (role == DUSTLIB_ROLE_C) {
            p->condensation_efficiency[DUSTLIB_SNII] = 0.5;
            p->condensation_efficiency[DUSTLIB_AGB_C_RICH] = 1.0;
        } else if (role == DUSTLIB_ROLE_O) {
            p->condensation_efficiency[DUSTLIB_SNII] = 0.8;
        } else {
            p->condensation_efficiency[DUSTLIB_SNII] = 0.8;
            p->condensation_efficiency[DUSTLIB_AGB_O_RICH] = 0.8;
        }
        p->condensation_efficiency[DUSTLIB_SNIA] = p->condensation_efficiency[DUSTLIB_SNII];
    }
}

DustLibStatus DustLibInitialize(const DustLibRunParams *params, DustLibModel **model)
{
    if (!params || !model)
        return DUSTLIB_INVALID_INPUT;
    const DustLibMode mode = params->mode;
    if (mode != DUSTLIB_ELEMENTAL && mode != DUSTLIB_SPECIES)
        return DUSTLIB_INVALID_INPUT;
    if (mode == DUSTLIB_ELEMENTAL && (!ValidLayout(&params->elements) || !ValidLocal(&params->local)))
        return DUSTLIB_INVALID_INPUT;

    const size_t element_count = mode == DUSTLIB_ELEMENTAL ? params->elements.element_count : 0;
    DustLibModel *result = calloc(1, sizeof(*result) + element_count * sizeof(*result->properties));
    if (!result)
        return DUSTLIB_INITIALIZATION_FAILED;

    result->mode = mode;
    result->enabled = params->enabled;
    if (mode == DUSTLIB_ELEMENTAL) {
        result->local = params->local;
        result->element_count = element_count;
        result->solar_metal_mass_fraction = params->elements.solar_metal_mass_fraction;
        memcpy(result->index_by_role, params->elements.index_by_role, sizeof(result->index_by_role));
        for (size_t role = 0; role < DUSTLIB_ROLE_COUNT; ++role)
            result->weight_by_role[role] = params->elements.atomic_weights[result->index_by_role[role]];
        if (result->enabled)
            InitializeProperties(result);
    }
    *model = result;
    return DUSTLIB_OK;
}

void DustLibFree(DustLibModel *model)
{
    free(model);
}

DustLibMode DustLibGetMode(const DustLibModel *model)
{
    return model ? model->mode : DUSTLIB_MODE_UNSET;
}

const DustLibElementProperties *DustLibGetElementalProperties(const DustLibModel *model)
{
    return DustLibHasMode(model, DUSTLIB_ELEMENTAL) ? model->properties : NULL;
}

static bool ValidAccretionInput(const DustLibModel *model, const DustLibAccretionInput *input)
{
    if (!input)
        return false;
    if (DustLibElementalUsesColdFraction(model))
        return !model->local.metal_dependent_accretion || FiniteNonnegative(input->metallicity_over_solar);
    return FiniteNonnegative(input->density_cm3) && FiniteNonnegative(input->temperature_K) &&
        (!model->local.metal_dependent_accretion || FiniteNonnegative(input->metallicity));
}

static DustLibStatus StoreResult(double *output, double value, bool allow_positive_infinity)
{
    if (!isfinite(value) && !(allow_positive_infinity && value == INFINITY))
        return DUSTLIB_INVALID_RESULT;
    *output = value;
    return DUSTLIB_OK;
}

DustLibStatus DustLibTryElementalAccretionTimescale(const DustLibModel *model,
    const DustLibAccretionInput *input, double *years)
{
    if (!DustLibHasMode(model, DUSTLIB_ELEMENTAL) || !years || !ValidAccretionInput(model, input))
        return DUSTLIB_INVALID_INPUT;
    double value = model->enabled ? DustLibElementalComputeAccretionTimescale(model, input) : DBL_MAX;
    return StoreResult(years, value, true);
}

DustLibStatus DustLibTryElementalAccretionGrowthRate(const DustLibModel *model,
    const DustLibAccretionInput *input, double total_element, double solid_element, double *rate)
{
    if (!DustLibHasMode(model, DUSTLIB_ELEMENTAL) || !rate || !ValidAccretionInput(model, input) ||
        !isfinite(total_element) || !isfinite(solid_element))
        return DUSTLIB_INVALID_INPUT;
    double value = model->enabled ? DustLibElementalComputeGrowthRate(model, input, total_element, solid_element) : 0.0;
    return StoreResult(rate, value, false);
}

DustLibStatus DustLibTryElementalAccretionIncrements(const DustLibModel *model,
    const DustLibAccretionInput *input, double dt_years, const double *total,
    const double *solid, double *increment, DustLibAccretionDiagnostics *diagnostics)
{
    if (!DustLibHasMode(model, DUSTLIB_ELEMENTAL) || !total || !solid || !increment ||
        !FiniteNonnegative(dt_years) || !ValidAccretionInput(model, input))
        return DUSTLIB_INVALID_INPUT;
    const bool cold = DustLibElementalUsesColdFraction(model);
    bool metal_available = true;
    if (model->local.metal_dependent_accretion) {
        const double metallicity = cold ? input->metallicity_over_solar : input->metallicity;
        metal_available = metallicity > 0.0;
    }

    DustLibAccretionDiagnostics report = {0};
    double role_increment[DUSTLIB_ROLE_COUNT] = {0};
    for (size_t index = 0; index < model->element_count; ++index) {
        if (!FiniteNonnegative(solid[index]) || !FiniteNonnegative(total[index]))
            return DUSTLIB_INVALID_INPUT;
        if (solid[index] > total[index])
            ++report.overtotal_count;
    }
    for (size_t role = 0; role < DUSTLIB_ROLE_COUNT; ++role) {
        const size_t index = model->index_by_role[role];
        if (solid[index] > total[index])
            report.overtotal_roles |= 1u << role;
    }

    const bool eligible = cold ? model->local.cold_gas_fraction > 0.0 :
        input->density_cm3 >= model->local.accretion_min_density_cm3 &&
        input->temperature_K <= model->local.accretion_max_temperature_K;
    if (model->enabled && dt_years > 0.0 && eligible && metal_available) {
        const double time = DustLibElementalComputeAccretionTimescale(model, input);
        if (!(time >= 0.0))
            return DUSTLIB_INVALID_RESULT;
        if (time != INFINITY)
            DustLibElementalComputeAccretionIncrements(model, time, dt_years, total, solid, role_increment, &report);
    }

    for (size_t index = 0; index < model->element_count; ++index)
        increment[index] = 0.0;
    for (size_t role = 0; role < DUSTLIB_ROLE_COUNT; ++role)
        increment[model->index_by_role[role]] = role_increment[role];
    if (diagnostics)
        *diagnostics = report;
    return DUSTLIB_OK;
}

static bool ValidLocalDestructionInput(const DustLibModel *model, double gas_mass, double metallicity)
{
    return DustLibHasMode(model, DUSTLIB_ELEMENTAL) && FiniteNonnegative(gas_mass) &&
        (!model->local.metal_dependent_sn_destruction || isfinite(metallicity));
}

DustLibStatus DustLibTryElementalDestructionFractionPerEvent(const DustLibModel *model,
    double gas_mass_msun, double metallicity, double *fraction)
{
    if (!fraction || !ValidLocalDestructionInput(model, gas_mass_msun, metallicity))
        return DUSTLIB_INVALID_INPUT;
    double value = model->enabled ? DustLibElementalComputeDestructionFraction(model, gas_mass_msun, metallicity) : 0.0;
    return StoreResult(fraction, value, false);
}

DustLibStatus DustLibTryElementalDestructionTimescaleDiagnostic(const DustLibModel *model,
    double gas_mass_msun, double metallicity, double sn_equivalent, double *time)
{
    if (!time || !ValidLocalDestructionInput(model, gas_mass_msun, metallicity) ||
        !FiniteNonnegative(sn_equivalent))
        return DUSTLIB_INVALID_INPUT;
    double value = model->enabled && sn_equivalent != 0.0
        ? DustLibElementalComputeDestructionDiagnostic(model, gas_mass_msun, metallicity, sn_equivalent) : DBL_MAX;
    return StoreResult(time, value, true);
}

DustLibStatus DustLibTryElementalDestructionRate(const DustLibModel *model,
    double solid_msun_pc2, double ism_msun_pc2, double sn_pc2_yr,
    double metallicity_over_solar, double *rate)
{
    if (!DustLibHasMode(model, DUSTLIB_ELEMENTAL) || !rate || !isfinite(solid_msun_pc2) ||
        !FiniteNonnegative(ism_msun_pc2) || !FiniteNonnegative(sn_pc2_yr) ||
        !isfinite(metallicity_over_solar))
        return DUSTLIB_INVALID_INPUT;
    double value = model->enabled ? DustLibElementalComputeDestructionRate(model, solid_msun_pc2, ism_msun_pc2,
        sn_pc2_yr, metallicity_over_solar) : 0.0;
    return StoreResult(rate, value, false);
}

static bool OrdinarySputteringInput(double value)
{
    /* With all four inputs in this range, every intermediate stays normal. */
    return value >= 0x1p-160 && value <= 0x1p160;
}

static double SputteringExposure(double density_g_cm3, double temperature_K,
    double grain_radius_um, double dt_years)
{
    const double reference_density = 1.0e-27;
    const double reference_temperature = 2.0e6;
    const double reference_radius = 0.1;
    const double reference_time = 1.7e8;

    /* McKinnon et al. (2017), eqs. (2) and (3). The fractional mass
     * loss rate is three times the fractional radius loss rate. */
    if (OrdinarySputteringInput(density_g_cm3) && OrdinarySputteringInput(temperature_K) &&
        OrdinarySputteringInput(grain_radius_um) && OrdinarySputteringInput(dt_years)) {
        const double suppression = 1.0 + pow(reference_temperature / temperature_K, 2.5);
        return 3.0 * (dt_years / reference_time) * (density_g_cm3 / reference_density) *
            (reference_radius / grain_radius_um) / suppression;
    }

    /* Density and temperature factors can cancel even when their ordinary
     * ratios overflow or underflow. Evaluate their combined scale in log space. */
    const double log_power = 2.5 * (log(reference_temperature) - log(temperature_K));
    const double log_suppression = fmax(log_power, 0.0) + log1p(exp(-fabs(log_power)));
    const double log_exposure = log(3.0 * reference_radius / (reference_time * reference_density)) +
        log(dt_years) + log(density_g_cm3) - log(grain_radius_um) - log_suppression;
    return log_exposure >= log(DBL_MAX) ? INFINITY : exp(log_exposure);
}

DustLibStatus DustLibTryThermalSputteringFraction(double density_g_cm3,
    double temperature_K, double grain_radius_um, double dt_years, double *fraction)
{
    if (!fraction || !FiniteNonnegative(density_g_cm3) || !FiniteNonnegative(temperature_K) ||
        !FinitePositive(grain_radius_um) || !FiniteNonnegative(dt_years))
        return DUSTLIB_INVALID_INPUT;

    if (density_g_cm3 == 0.0 || temperature_K == 0.0 || dt_years == 0.0) {
        *fraction = 0.0;
        return DUSTLIB_OK;
    }

    const double exposure = SputteringExposure(density_g_cm3, temperature_K, grain_radius_um, dt_years);
    return StoreResult(fraction, -expm1(-exposure), false);
}

DustLibStatus DustLibTryElementalClassifyAGBEjecta(const DustLibModel *model,
    const double *ejecta, DustLibSource *source)
{
    if (!DustLibHasMode(model, DUSTLIB_ELEMENTAL) || !ejecta || !source)
        return DUSTLIB_INVALID_INPUT;

    const double minimum = 1.0e-20;
    const double carbon = ejecta[model->index_by_role[DUSTLIB_ROLE_C]] / model->weight_by_role[DUSTLIB_ROLE_C];
    const double oxygen = ejecta[model->index_by_role[DUSTLIB_ROLE_O]] / model->weight_by_role[DUSTLIB_ROLE_O];
    /* Match ASURA's MAX(minimum, count), which leaves an unordered count unchanged. */
    const double nC = minimum > carbon ? minimum : carbon;
    const double nO = minimum > oxygen ? minimum : oxygen;
    *source = nC / nO > 1.0 ? DUSTLIB_AGB_C_RICH : DUSTLIB_AGB_O_RICH;
    return DUSTLIB_OK;
}

DustLibStatus DustLibTryElementalCondense(const DustLibModel *model, DustLibSource source,
    size_t element_index, const double *ejecta, double *solid)
{
    if (!DustLibHasMode(model, DUSTLIB_ELEMENTAL) || !ejecta || !solid || element_index >= model->element_count ||
        (unsigned)source >= DUSTLIB_SOURCE_COUNT)
        return DUSTLIB_INVALID_INPUT;

    const size_t carbon = model->index_by_role[DUSTLIB_ROLE_C];
    const size_t oxygen = model->index_by_role[DUSTLIB_ROLE_O];
    if (source == DUSTLIB_AGB_C_RICH && element_index == carbon) {
        if (!isfinite(ejecta[carbon]) || !isfinite(ejecta[oxygen]))
            return DUSTLIB_INVALID_INPUT;
    } else if (source != DUSTLIB_AGB_C_RICH && element_index == oxygen) {
        for (size_t role = DUSTLIB_ROLE_MG; role <= DUSTLIB_ROLE_FE; ++role)
            if (!isfinite(ejecta[model->index_by_role[role]]))
                return DUSTLIB_INVALID_INPUT;
    } else if (source != DUSTLIB_AGB_C_RICH && !(source == DUSTLIB_AGB_O_RICH && element_index == carbon)) {
        if (!isfinite(ejecta[element_index]))
            return DUSTLIB_INVALID_INPUT;
    }

    return StoreResult(solid, DustLibElementalComputeCondense(model, source, element_index, ejecta), false);
}
