#include "dustlib_internal.h"

#include <float.h>
#include <math.h>

double DustLibLegacyAccretionTimescale(const DustLibModel *model, const DustLibAccretionInput *input)
{
    if (model->profile == DUSTLIB_ONE_ZONE_LEGACY)
        return 2.0e7 / input->metallicity_over_solar;
    if (input->density_cm3 < model->local.accretion_min_density_cm3 ||
        input->temperature_K > model->local.accretion_max_temperature_K)
        return DBL_MAX;
    if (!model->local.metal_dependent_accretion)
        return model->local.accretion_timescale_yr;
#ifdef DUSTLIB_ASURA_INTEL_ARITHMETIC
    const double scaled = (model->local.accretion_timescale_yr * 100.0) * sqrt(50.0 / input->temperature_K);
    return scaled * model->solar_metal_mass_fraction / (input->metallicity * input->density_cm3);
#else
    return model->local.accretion_timescale_yr * (0.1 / 0.1) *
        (model->solar_metal_mass_fraction / input->metallicity) *
        (100.0 / input->density_cm3) * sqrt(50.0 / input->temperature_K);
#endif
}

double DustLibLegacyGrowthRate(const DustLibModel *model, const DustLibAccretionInput *input,
    double total, double solid)
{
    if (total == 0.0)
        return 0.0;
    if (model->profile == DUSTLIB_ONE_ZONE_LEGACY) {
#ifdef DUSTLIB_ONE_ZONE_GCC_ARITHMETIC
        const double scale = (0.1 / 2.0e7) * input->metallicity_over_solar;
        return (scale * solid) * (1.0 - solid / total);
#else
        const double time = 2.0e7 / input->metallicity_over_solar;
        return 0.1 * (1.0 - solid / total) * solid / time;
#endif
    }
    if (solid == 0.0)
        return 0.0;
    const double time = DustLibLegacyAccretionTimescale(model, input);
    const double available = 1.0 - solid / total;
    return solid * ((available > 0.0 ? available : 0.0) / time);
}

static double LocalSweepFactor(const DustLibModel *model, double metallicity)
{
    return pow(metallicity / model->solar_metal_mass_fraction + 0.39, -0.289);
}

static double LocalFixedSweptMass(const DustLibModel *model)
{
    const double energy51 = 1.0e-51 * model->local.sn_reference_energy_erg;
    const double velocity = 200.0 * pow(0.25, 0.1429) * pow(energy51, 0.0714);
    const double velocity100 = 1.0e-2 * velocity;
    return 6800.0 * energy51 / (velocity100 * velocity100);
}

static double LocalFraction(const DustLibModel *model, double gas_mass, double swept_mass, double sweep_factor)
{
    if (isnan(swept_mass))
        return swept_mass;
    double efficiency = model->local.sn_destruction_efficiency;
    if (swept_mass < gas_mass) {
#ifdef DUSTLIB_ASURA_INTEL_ARITHMETIC
        if (model->local.metal_dependent_sn_destruction)
            return (efficiency * 1535.0) * sweep_factor / gas_mass;
        efficiency = (efficiency * swept_mass) / gas_mass;
#else
        (void)sweep_factor;
        efficiency *= swept_mass / gas_mass;
#endif
    }
    return efficiency;
}

double DustLibLegacyDestructionFraction(const DustLibModel *model, double gas_mass, double metallicity)
{
    const double sweep_factor = model->local.metal_dependent_sn_destruction ? LocalSweepFactor(model, metallicity) : 1.0;
    const double swept_mass = model->local.metal_dependent_sn_destruction ? 1535.0 * sweep_factor : LocalFixedSweptMass(model);
    return LocalFraction(model, gas_mass, swept_mass, sweep_factor);
}

double DustLibLegacyDestructionDiagnostic(const DustLibModel *model, double gas_mass,
    double metallicity, double sn_equivalent)
{
    const double sweep_factor = model->local.metal_dependent_sn_destruction ? LocalSweepFactor(model, metallicity) : 1.0;
    const double swept_mass = model->local.metal_dependent_sn_destruction ? 1535.0 * sweep_factor : LocalFixedSweptMass(model);
#ifdef DUSTLIB_ASURA_INTEL_ARITHMETIC
    if (!model->local.metal_dependent_sn_destruction) {
        const double scaled = model->local.sn_destruction_efficiency * swept_mass;
        const double effective_mass = swept_mass < gas_mass ? (scaled * swept_mass) / gas_mass : scaled;
        return gas_mass / (effective_mass * sn_equivalent);
    }
    const double efficiency = LocalFraction(model, gas_mass, swept_mass, sweep_factor);
    return gas_mass / ((swept_mass * sn_equivalent) * efficiency);
#else
    const double efficiency = LocalFraction(model, gas_mass, swept_mass, sweep_factor);
    return gas_mass / (efficiency * swept_mass * sn_equivalent);
#endif
}

double DustLibLegacyDestructionRate(double solid, double ism, double sn_rate, double metallicity_over_solar)
{
    const double sweep_factor = pow(metallicity_over_solar + 0.039, -0.289);
#ifdef DUSTLIB_ONE_ZONE_GCC_ARITHMETIC
    const double scale = (1535.0 * sn_rate) * (1.0 / ism);
    return ((0.1 * solid) * scale) * sweep_factor;
#else
    const double swept_mass = 1535.0 * pow(1.0, -0.202) * sweep_factor;
    const double time = ism / (0.1 * swept_mass * sn_rate);
    return solid / time;
#endif
}

static double OxygenContribution(const DustLibModel *model, DustLibSource source,
    DustLibElementRole role, const double *ejecta)
{
    const size_t index = model->index_by_role[role];
    const double efficiency = model->properties[index].condensation_efficiency[source];
    return efficiency * ejecta[index] / model->weight_by_role[role];
}

static double OxygenDust(const DustLibModel *model, DustLibSource source, const double *ejecta)
{
    const double mg = OxygenContribution(model, source, DUSTLIB_ROLE_MG, ejecta);
    const double si = OxygenContribution(model, source, DUSTLIB_ROLE_SI, ejecta);
    const double sulfur = OxygenContribution(model, source, DUSTLIB_ROLE_S, ejecta);
    const double ca = OxygenContribution(model, source, DUSTLIB_ROLE_CA, ejecta);
    const double fe = OxygenContribution(model, source, DUSTLIB_ROLE_FE, ejecta);
#ifdef DUSTLIB_ASURA_INTEL_ARITHMETIC
    if (model->profile == DUSTLIB_ASURA_LEGACY)
        return 16.0 * (((mg + ca) + (si + sulfur)) + fe);
#endif
#ifdef DUSTLIB_ONE_ZONE_GCC_ARITHMETIC
    if (model->profile == DUSTLIB_ONE_ZONE_LEGACY)
        return 16.0 * (((mg + si) + (sulfur + ca)) + fe);
#endif
    return 16.0 * (0.0 + mg + si + sulfur + ca + fe);
}

double DustLibLegacyCondense(const DustLibModel *model, DustLibSource source,
    size_t index, const double *ejecta)
{
    const size_t carbon = model->index_by_role[DUSTLIB_ROLE_C];
    const size_t oxygen = model->index_by_role[DUSTLIB_ROLE_O];
    const double *efficiency = model->properties[index].condensation_efficiency;
    const bool one_zone = model->profile == DUSTLIB_ONE_ZONE_LEGACY;

    if (source == DUSTLIB_AGB_C_RICH) {
        if (index != carbon)
            return 0.0;
        return efficiency[one_zone ? DUSTLIB_SNII : DUSTLIB_AGB_C_RICH] *
            (ejecta[carbon] - 0.75 * ejecta[oxygen]);
    }
    if (source == DUSTLIB_AGB_O_RICH && index == carbon)
        return 0.0;
    if (index == oxygen)
        return OxygenDust(model, source, ejecta);
    return efficiency[source == DUSTLIB_AGB_O_RICH && !one_zone ? DUSTLIB_AGB_O_RICH : DUSTLIB_SNII] * ejecta[index];
}
