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

double DustLibLegacyAccretionTimescale(const DustLibModel *model, const DustLibAccretionInput *input);
double DustLibLegacyGrowthRate(const DustLibModel *model, const DustLibAccretionInput *input,
    double total, double solid);
double DustLibLegacyDestructionFraction(const DustLibModel *model, double gas_mass, double metallicity);
double DustLibLegacyDestructionDiagnostic(const DustLibModel *model, double gas_mass,
    double metallicity, double sn_equivalent);
double DustLibLegacyDestructionRate(double solid, double ism, double sn_rate, double metallicity_over_solar);
double DustLibLegacyCondense(const DustLibModel *model, DustLibSource source,
    size_t index, const double *ejecta);

#endif
