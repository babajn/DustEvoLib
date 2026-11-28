#ifndef DUSTLIB_INTERNAL_H
#define DUSTLIB_INTERNAL_H

#include "dustlib.h"

struct DustLibModel {
    DustLibProfile profile;
    bool enabled;
    DustLibLocalParams local;
    size_t element_count;
    size_t index_by_role[DUSTLIB_ROLE_COUNT];
    double weight_by_role[DUSTLIB_ROLE_COUNT];
    double solar_metal_mass_fraction;
    DustLibElementProperties properties[];
};

static inline bool DustLibUsesColdFraction(const DustLibModel *model)
{
    return model->profile == DUSTLIB_STANDARD && model->local.growth_mode == DUSTLIB_GROWTH_COLD_FRACTION;
}

double DustLibLegacyAccretionTimescale(const DustLibModel *model, const DustLibAccretionInput *input);
double DustLibLegacyGrowthRate(const DustLibModel *model, const DustLibAccretionInput *input,
    double total, double solid);
void DustLibStandardAccretionIncrements(const DustLibModel *model, double time, double dt,
    const double *total, const double *solid, double *increments, DustLibAccretionDiagnostics *diagnostics);
double DustLibLegacyDestructionFraction(const DustLibModel *model, double gas_mass, double metallicity);
double DustLibLegacyDestructionDiagnostic(const DustLibModel *model, double gas_mass,
    double metallicity, double sn_equivalent);
double DustLibLegacyDestructionRate(const DustLibModel *model, double solid, double ism,
    double sn_rate, double metallicity_over_solar);
double DustLibLegacyCondense(const DustLibModel *model, DustLibSource source,
    size_t index, const double *ejecta);

#endif
