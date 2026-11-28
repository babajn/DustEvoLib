#include "legacy_oracle.h"

#include <float.h>
#include <math.h>

/* Reference expressions from ASURA 8afe694 and dust_one_zone c5955e5. The
 * production-mode branches transcribe independent instructions from the
 * respective archived host binaries, including compiler reassociation. */

double OracleLocalAccretion(double density, double temperature, double metallicity, double sun, bool dependent)
{
    if (density < 10.0 || temperature > 1000.0)
        return DBL_MAX;
    if (!dependent)
        return 5.0e7;
#ifdef DUSTLIB_ASURA_INTEL_ARITHMETIC
    double numerator = sqrt(50.0 / temperature);
    numerator *= 2.0e9;
    numerator *= sun;
    return numerator / (metallicity * density);
#else
    return 2.0e7 * (sun / metallicity) * (100.0 / density) * sqrt(50.0 / temperature);
#endif
}

static double FixedSweptMass(void)
{
#ifdef DUSTLIB_ASURA_INTEL_ARITHMETIC
    return 0x1.3bcfb20c93909p+11;
#else
    const double energy = 1.0e-51 * 1.0e51;
    const double speed = 200.0 * pow(0.25, 0.1429) * pow(energy, 0.0714);
    return 6800.0 * energy / ((1.0e-2 * speed) * (1.0e-2 * speed));
#endif
}

double OracleLocalFraction(double gas_mass, double metallicity, double sun, bool dependent)
{
    const double fit = pow(metallicity / sun + 0.39, -0.289);
    const double swept_mass = dependent ? 1535.0 * fit : FixedSweptMass();
    if (gas_mass <= swept_mass)
        return 0.1;
#ifdef DUSTLIB_ASURA_INTEL_ARITHMETIC
    return (dependent ? 153.5 * fit : 0x1.f94c50141f4dcp+7) / gas_mass;
#else
    return 0.1 * (swept_mass / gas_mass);
#endif
}

double OracleLocalDiagnostic(double gas_mass, double metallicity, double sun, double sn, bool dependent)
{
    if (sn == 0.0)
        return DBL_MAX;
    const double fraction = OracleLocalFraction(gas_mass, metallicity, sun, dependent);
    const double swept_mass = dependent ? 1535.0 * pow(metallicity / sun + 0.39, -0.289) : FixedSweptMass();
#ifdef DUSTLIB_ASURA_INTEL_ARITHMETIC
    if (!dependent) {
        const double effective_mass = gas_mass > swept_mass
            ? 0x1.37ad6d56b2a7fp+19 / gas_mass : 0x1.f94c50141f4dcp+7;
        return gas_mass / (sn * effective_mass);
    }
    return gas_mass / ((sn * swept_mass) * fraction);
#else
    return gas_mass / (fraction * swept_mass * sn);
#endif
}

double OracleOneZoneGrowth(double total, double solid, double z_rel)
{
    if (total == 0.0)
        return 0.0;
#ifdef DUSTLIB_ONE_ZONE_GCC_ARITHMETIC
    double available = 1.0 - solid / total;
    return available * (solid * (z_rel * 5.0e-9));
#else
    return 0.1 * (1.0 - solid / total) * solid / (2.0e7 / z_rel);
#endif
}

double OracleOneZoneDestruction(double solid, double ism, double sn_rate, double z_rel)
{
    double fit = pow(z_rel + 0.039, -0.289);
#ifdef DUSTLIB_ONE_ZONE_GCC_ARITHMETIC
    const double inv_ism = 1.0 / ism;
    const double shock_area_rate = sn_rate * 1535.0 * inv_ism;
    return fit * (0.1 * solid * shock_area_rate);
#else
    double swept = 1535.0 * pow(1.0, -0.202) * fit;
    return solid / (ism / (0.1 * swept * sn_rate));
#endif
}

double OracleOxygen(const double atoms[5], const double weight[5], bool one_zone)
{
    double yield[5];
    for (int element = 0; element < 5; ++element)
        yield[element] = 0.8 * atoms[element] / weight[element];
#ifdef DUSTLIB_ASURA_INTEL_ARITHMETIC
    if (!one_zone)
        return ((yield[3] + yield[0]) + (yield[1] + yield[2]) + yield[4]) * 16.0;
#elif defined(DUSTLIB_ONE_ZONE_GCC_ARITHMETIC)
    if (one_zone)
        return ((yield[1] + yield[0]) + (yield[2] + yield[3]) + yield[4]) * 16.0;
#else
    (void)one_zone;
#endif
    double sum = 0.0;
    for (int element = 0; element < 5; ++element)
        sum += yield[element];
    return sum * 16.0;
}
