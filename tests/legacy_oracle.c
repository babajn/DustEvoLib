#include "legacy_oracle.h"

#include <float.h>
#include <math.h>

/* Reference expressions from ASURA 8afe694 and dust_one_zone c5955e5. */

double OracleLocalAccretion(double density, double temperature, double metallicity, double sun, bool dependent)
{
    if (density < 10.0 || temperature > 1000.0)
        return DBL_MAX;
    if (!dependent)
        return 5.0e7;
    return 2.0e7 * (sun / metallicity) * (100.0 / density) * sqrt(50.0 / temperature);
}

static double FixedSweptMass(void)
{
    const double energy = 1.0e-51 * 1.0e51;
    const double speed = 200.0 * pow(0.25, 0.1429) * pow(energy, 0.0714);
    return 6800.0 * energy / ((1.0e-2 * speed) * (1.0e-2 * speed));
}

double OracleLocalFraction(double gas_mass, double metallicity, double sun, bool dependent)
{
    const double fit = pow(metallicity / sun + 0.39, -0.289);
    const double swept_mass = dependent ? 1535.0 * fit : FixedSweptMass();
    if (gas_mass <= swept_mass)
        return 0.1;
    return 0.1 * (swept_mass / gas_mass);
}

double OracleLocalDiagnostic(double gas_mass, double metallicity, double sun, double sn, bool dependent)
{
    if (sn == 0.0)
        return DBL_MAX;
    const double fraction = OracleLocalFraction(gas_mass, metallicity, sun, dependent);
    const double swept_mass = dependent ? 1535.0 * pow(metallicity / sun + 0.39, -0.289) : FixedSweptMass();
    return gas_mass / (fraction * swept_mass * sn);
}

double OracleOneZoneGrowth(double total, double solid, double z_rel)
{
    if (total == 0.0)
        return 0.0;
    return 0.1 * (1.0 - solid / total) * solid / (2.0e7 / z_rel);
}

double OracleOneZoneDestruction(double solid, double ism, double sn_rate, double z_rel)
{
    double fit = pow(z_rel + 0.039, -0.289);
    double swept = 1535.0 * pow(1.0, -0.202) * fit;
    return solid / (ism / (0.1 * swept * sn_rate));
}

double OracleOxygen(const double atoms[5], const double weight[5])
{
    double yield[5];
    for (int element = 0; element < 5; ++element)
        yield[element] = 0.8 * atoms[element] / weight[element];
    double sum = 0.0;
    for (int element = 0; element < 5; ++element)
        sum += yield[element];
    return sum * 16.0;
}
