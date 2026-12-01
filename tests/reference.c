#include "reference.h"

#include <float.h>
#include <math.h>

double OracleLocalAccretion(double density, double temperature, double metallicity,
    double reference_metallicity, bool dependent)
{
    if (density < 10.0 || temperature > 1000.0)
        return DBL_MAX;
    if (!dependent)
        return 5.0e7;
    if (metallicity == 0.0)
        return INFINITY;
    return 2.0e7 * (reference_metallicity / metallicity) * (100.0 / density) * sqrt(50.0 / temperature);
}

static double FixedSweptMass(void)
{
    const double energy = 1.0e-51 * 1.0e51;
    const double speed = 200.0 * pow(0.25, 0.1429) * pow(energy, 0.0714);
    return 6800.0 * energy / ((1.0e-2 * speed) * (1.0e-2 * speed));
}

static double AsanoSweptMassAtUnitDensity(double z_rel)
{
    return 1535.0 * pow(z_rel + 0.039, -0.289);
}

double OracleLocalFraction(double gas_mass, double metallicity, double sun, bool dependent)
{
    const double swept_mass = dependent ? AsanoSweptMassAtUnitDensity(metallicity / sun) : FixedSweptMass();
    if (gas_mass <= swept_mass)
        return 0.1;
    return 0.1 * (swept_mass / gas_mass);
}

double OracleLocalDiagnostic(double gas_mass, double metallicity, double sun, double sn, bool dependent)
{
    if (sn == 0.0)
        return DBL_MAX;
    const double fraction = OracleLocalFraction(gas_mass, metallicity, sun, dependent);
    const double swept_mass = dependent ? AsanoSweptMassAtUnitDensity(metallicity / sun) : FixedSweptMass();
    return gas_mass / (fraction * swept_mass * sn);
}

double OracleContinuousDestruction(double solid, double ism, double sn_rate, double z_rel)
{
    return solid / (ism / (0.1 * AsanoSweptMassAtUnitDensity(z_rel) * sn_rate));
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
