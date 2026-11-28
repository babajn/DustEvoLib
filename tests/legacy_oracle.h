#ifndef DUSTLIB_LEGACY_ORACLE_H
#define DUSTLIB_LEGACY_ORACLE_H

#include <stdbool.h>
#include <stddef.h>

double OracleLocalAccretion(double density, double temperature, double metallicity, double sun, bool dependent);
double OracleLocalFraction(double gas_mass, double metallicity, double sun, bool dependent);
double OracleLocalDiagnostic(double gas_mass, double metallicity, double sun, double sn, bool dependent);
double OracleOneZoneGrowth(double total, double solid, double z_rel);
double OracleOneZoneDestruction(double solid, double ism, double sn_rate, double z_rel);
double OracleOxygen(const double atoms[5], const double weight[5], bool one_zone);

#endif
