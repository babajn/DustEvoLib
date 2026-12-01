#ifndef DUSTLIB_TEST_REFERENCE_H
#define DUSTLIB_TEST_REFERENCE_H

#include <stdbool.h>

double OracleLocalAccretion(double density, double temperature, double metallicity,
    double reference_metallicity, bool dependent);
double OracleLocalFraction(double gas_mass, double metallicity, double sun, bool dependent);
double OracleLocalDiagnostic(double gas_mass, double metallicity, double sun, double sn, bool dependent);
double OracleContinuousDestruction(double solid, double ism, double sn_rate, double z_rel);
double OracleOxygen(const double atoms[5], const double weight[5]);

#endif
