#include "dustlib_internal.h"

#include <float.h>
#include <math.h>

double DustLibElementalComputeAccretionTimescale(const DustLibModel *model, const DustLibAccretionInput *input)
{
    if (DustLibElementalUsesColdFraction(model)) {
        if (!model->local.metal_dependent_accretion)
            return model->local.accretion_timescale_yr;
        const double metallicity = input->metallicity_over_solar * model->solar_metal_mass_fraction;
        if (metallicity == 0.0)
            return INFINITY;
        return model->local.accretion_timescale_yr *
            (model->local.accretion_reference_metal_mass_fraction / metallicity);
    }
    if (input->density_cm3 < model->local.accretion_min_density_cm3 ||
        input->temperature_K > model->local.accretion_max_temperature_K)
        return DBL_MAX;
    if (!model->local.metal_dependent_accretion)
        return model->local.accretion_timescale_yr;
    if (input->metallicity == 0.0)
        return INFINITY;
    const double reference_metallicity = model->local.accretion_reference_metal_mass_fraction;
    return model->local.accretion_timescale_yr * (0.1 / 0.1) *
        (reference_metallicity / input->metallicity) *
        (100.0 / input->density_cm3) * sqrt(50.0 / input->temperature_K);
}

double DustLibElementalComputeGrowthRate(const DustLibModel *model, const DustLibAccretionInput *input,
    double total, double solid)
{
    if (total == 0.0)
        return 0.0;
    const bool cold_fraction = DustLibElementalUsesColdFraction(model);
    if (!cold_fraction && solid == 0.0)
        return 0.0;
    const double time = DustLibElementalComputeAccretionTimescale(model, input);
    const double available = 1.0 - solid / total;
    const double depletion = available > 0.0 ? available : 0.0;
    if (cold_fraction)
        return model->local.cold_gas_fraction * depletion * solid / time;
    return solid * (depletion / time);
}

/* Asano et al. (2013), eq. (14). Number density in cm^-3, mass in solar masses. */
static double AsanoSweptMass(double density_cm3, double metallicity_over_solar)
{
    const double sweep_factor = pow(metallicity_over_solar + 0.039, -0.289);
    return 1535.0 * pow(density_cm3, -0.202) * sweep_factor;
}

static double FixedSweptMass(const DustLibModel *model)
{
    const double energy51 = 1.0e-51 * model->local.sn_reference_energy_erg;
    const double velocity = 200.0 * pow(0.25, 0.1429) * pow(energy51, 0.0714);
    const double velocity100 = 1.0e-2 * velocity;
    return 6800.0 * energy51 / (velocity100 * velocity100);
}

static double LocalSweptMass(const DustLibModel *model, double metallicity)
{
    if (!model->local.metal_dependent_sn_destruction)
        return FixedSweptMass(model);
    const double metallicity_over_solar = metallicity / model->solar_metal_mass_fraction;
    return AsanoSweptMass(model->local.sn_ambient_density_cm3, metallicity_over_solar);
}

static double LocalFraction(const DustLibModel *model, double gas_mass, double swept_mass)
{
    if (isnan(swept_mass))
        return swept_mass;
    double efficiency = model->local.sn_destruction_efficiency;
    if (swept_mass < gas_mass)
        efficiency *= swept_mass / gas_mass;
    return efficiency;
}

double DustLibElementalComputeDestructionFraction(const DustLibModel *model, double gas_mass, double metallicity)
{
    return LocalFraction(model, gas_mass, LocalSweptMass(model, metallicity));
}

double DustLibElementalComputeDestructionDiagnostic(const DustLibModel *model, double gas_mass,
    double metallicity, double sn_equivalent)
{
    const double swept_mass = LocalSweptMass(model, metallicity);
    const double efficiency = LocalFraction(model, gas_mass, swept_mass);
    return gas_mass / (efficiency * swept_mass * sn_equivalent);
}

double DustLibElementalComputeDestructionRate(const DustLibModel *model, double solid, double ism,
    double sn_rate, double metallicity_over_solar)
{
    const double swept_mass = model->local.metal_dependent_sn_destruction
        ? AsanoSweptMass(model->local.sn_ambient_density_cm3, metallicity_over_solar)
        : FixedSweptMass(model);
    const double efficiency = model->local.sn_destruction_efficiency;
    const double time = ism / (efficiency * swept_mass * sn_rate);
    return solid / time;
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
    return 16.0 * (0.0 + mg + si + sulfur + ca + fe);
}

double DustLibElementalComputeCondense(const DustLibModel *model, DustLibSource source,
    size_t index, const double *ejecta)
{
    const size_t carbon = model->index_by_role[DUSTLIB_ROLE_C];
    const size_t oxygen = model->index_by_role[DUSTLIB_ROLE_O];
    const double *efficiency = model->properties[index].condensation_efficiency;

    if (source == DUSTLIB_AGB_C_RICH) {
        if (index != carbon)
            return 0.0;
        const double condensed = efficiency[DUSTLIB_AGB_C_RICH] *
            (ejecta[carbon] - 0.75 * ejecta[oxygen]);
        if (isfinite(condensed) && condensed <= 0.0)
            return 0.0;
        return condensed;
    }
    if (source == DUSTLIB_AGB_O_RICH && index == carbon)
        return 0.0;
    if (index == oxygen)
        return OxygenDust(model, source, ejecta);
    return efficiency[source == DUSTLIB_AGB_O_RICH ? DUSTLIB_AGB_O_RICH : DUSTLIB_SNII] * ejecta[index];
}
