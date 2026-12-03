#ifndef DUSTLIB_INTERNAL_H
#define DUSTLIB_INTERNAL_H

#include "dustlib.h"

struct DustLibModel {
    DustLibMode mode;
    bool enabled;
    DustLibLocalParams local;
    size_t element_count;
    size_t index_by_role[DUSTLIB_ROLE_COUNT];
    double weight_by_role[DUSTLIB_ROLE_COUNT];
    double solar_metal_mass_fraction;
    DustLibElementProperties properties[];
};

static inline bool DustLibHasMode(const DustLibModel *model, DustLibMode mode)
{
    return model && model->mode == mode;
}

static inline bool DustLibElementalUsesColdFraction(const DustLibModel *model)
{
    return model->local.growth_mode == DUSTLIB_GROWTH_COLD_FRACTION;
}

double DustLibElementalComputeAccretionTimescale(const DustLibModel *model, const DustLibAccretionInput *input);
double DustLibElementalComputeGrowthRate(const DustLibModel *model, const DustLibAccretionInput *input,
    double total, double solid);
void DustLibElementalComputeAccretionIncrements(const DustLibModel *model, double time, double dt,
    const double *total, const double *solid, double *increments, DustLibAccretionDiagnostics *diagnostics);
double DustLibElementalComputeDestructionFraction(const DustLibModel *model, double gas_mass, double metallicity);
double DustLibElementalComputeDestructionDiagnostic(const DustLibModel *model, double gas_mass,
    double metallicity, double sn_equivalent);
double DustLibElementalComputeDestructionRate(const DustLibModel *model, double solid, double ism,
    double sn_rate, double metallicity_over_solar);
double DustLibElementalComputeCondense(const DustLibModel *model, DustLibSource source,
    size_t index, const double *ejecta);

#endif
