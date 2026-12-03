#include "dustlib_internal.h"

#include <float.h>
#include <limits.h>
#include <math.h>

static double AvailableMass(double mass, double limit)
{
    if (mass >= limit)
        return 0.0;
    const double available = limit - mass;
    /* A rounded subtraction can make the caller's addition exceed the limit. */
    return mass + available > limit ? nextafter(available, 0.0) : available;
}

static double EulerIncrement(double mass, double limit, double time, double dt, bool cold, double fraction)
{
    const double depletion = 1.0 - mass / limit;
    if (depletion <= 0.0)
        return 0.0;
    if (time == 0.0)
        return INFINITY;

    const double rate = cold ? fraction * depletion * mass / time : mass * (depletion / time);
    if (isfinite(rate) && rate >= DBL_MIN)
        return rate * dt;

    /* Recover a representable increment when forming the rate first would
     * overflow or underflow. The caller can clip a truly overflowing step. */
    int mass_exp, depletion_exp, dt_exp, fraction_exp, time_exp;
    double significand = frexp(mass, &mass_exp) * frexp(depletion, &depletion_exp);
    significand *= frexp(dt, &dt_exp);
    significand *= frexp(fraction, &fraction_exp);
    significand /= frexp(time, &time_exp);
    return scalbn(significand, mass_exp + depletion_exp + dt_exp + fraction_exp - time_exp);
}

static double ClipIncrement(double increment, double mass, double limit, size_t role,
    DustLibAccretionDiagnostics *diagnostics)
{
    const double available = AvailableMass(mass, limit);
    if (increment > available) {
        diagnostics->individual_cap_roles |= 1u << role;
        return available;
    }
    return increment;
}

static double ScaledOxygenDemand(const DustLibModel *model, const double *increments, int *exponent)
{
    double ratios[DUSTLIB_ROLE_COUNT];
    int exponents[DUSTLIB_ROLE_COUNT];
    int largest_exp = INT_MIN;
    for (size_t role = DUSTLIB_ROLE_MG; role <= DUSTLIB_ROLE_FE; ++role) {
        if (increments[role] == 0.0)
            continue;
        int mass_exp, weight_exp;
        ratios[role] = frexp(increments[role], &mass_exp) /
            frexp(model->weight_by_role[role], &weight_exp);
        exponents[role] = mass_exp - weight_exp;
        if (exponents[role] > largest_exp)
            largest_exp = exponents[role];
    }

    double sum = 0.0;
    for (size_t role = DUSTLIB_ROLE_MG; role <= DUSTLIB_ROLE_FE; ++role)
        if (increments[role] > 0.0)
            sum += scalbn(ratios[role], exponents[role] - largest_exp);

    *exponent = largest_exp + 4;
    return sum;
}

static double OxygenDemand(const DustLibModel *model, const double *increments, int *exponent)
{
    double sum = 0.0;
    bool subnormal_term = false;
    for (size_t role = DUSTLIB_ROLE_MG; role <= DUSTLIB_ROLE_FE; ++role) {
        const double term = increments[role] / model->weight_by_role[role];
        sum += term;
        subnormal_term |= increments[role] > 0.0 && term <= DBL_MIN;
    }
    /* A quotient can underflow even when multiplying the sum by 16 would
     * give a representable oxygen demand. Keep the exponent for comparison. */
    if (subnormal_term)
        return ScaledOxygenDemand(model, increments, exponent);
    *exponent = 0;
    return 16.0 * sum;
}

static double ScaleOxygenIncrement(double increment, double scale, int scale_exp)
{
    int mass_exp;
    const double product = frexp(increment, &mass_exp) * scale;
    const int exponent = mass_exp + scale_exp;
    const double rounded = scalbn(product, exponent);
    if (rounded == 0.0 || rounded > DBL_MIN)
        return rounded;

    /* Round subnormal products toward zero on the binary64 grid. Rounding
     * each one up could exhaust the available oxygen after a common scale. */
    const int subnormal_exp = DBL_MIN_EXP - DBL_MANT_DIG;
    return scalbn(trunc(scalbn(product, exponent - subnormal_exp)), subnormal_exp);
}

static void ApplyOxygenBudget(const DustLibModel *model, double oxygen_available,
    unsigned refractory_roles, double *increments, DustLibAccretionDiagnostics *diagnostics)
{
    if (refractory_roles == 0)
        return;
    if (oxygen_available == 0.0) {
        diagnostics->oxygen_limited_roles = refractory_roles;
        for (size_t role = DUSTLIB_ROLE_MG; role <= DUSTLIB_ROLE_FE; ++role)
            increments[role] = 0.0;
        return;
    }

    int demand_exp;
    double demand = OxygenDemand(model, increments, &demand_exp);
    const double available = demand_exp == 0 ? oxygen_available : scalbn(oxygen_available, -demand_exp);
    if (demand > available) {
        diagnostics->oxygen_limited_roles = refractory_roles;
        const double scale = available / demand;
        if (demand_exp == 0 && scale >= DBL_MIN) {
            for (size_t role = DUSTLIB_ROLE_MG; role <= DUSTLIB_ROLE_FE; ++role) {
                const double scaled = increments[role] * scale;
                if (scaled > 0.0 && scaled <= DBL_MIN) {
                    int scale_exp;
                    const double significand = frexp(scale, &scale_exp);
                    increments[role] = ScaleOxygenIncrement(increments[role], significand, scale_exp);
                } else {
                    increments[role] = scaled;
                }
            }
        } else {
            /* The normalized scale can remain usable when the ordinary
             * demand overflows or its ratio to the budget underflows. */
            if (demand_exp == 0 && scale < DBL_MIN)
                demand = ScaledOxygenDemand(model, increments, &demand_exp);
            int oxygen_exp;
            const double significand = frexp(oxygen_available, &oxygen_exp) / demand;
            for (size_t role = DUSTLIB_ROLE_MG; role <= DUSTLIB_ROLE_FE; ++role)
                increments[role] = ScaleOxygenIncrement(increments[role], significand, oxygen_exp - demand_exp);
        }
        demand = OxygenDemand(model, increments, &demand_exp);
    }
    /* Rounding the shared scale and individual products can leave a small
     * excess in the recomputed oxygen demand. Enforce the mass bound. */
    increments[DUSTLIB_ROLE_O] = fmin(demand_exp == 0 ? demand : scalbn(demand, demand_exp), oxygen_available);
}

void DustLibElementalComputeAccretionIncrements(const DustLibModel *model, double time, double dt,
    const double *total, const double *solid, double *increments, DustLibAccretionDiagnostics *diagnostics)
{
    const bool cold = DustLibElementalUsesColdFraction(model);
    const double fraction = cold ? model->local.cold_gas_fraction : 1.0;
    unsigned refractory_roles = 0;
    for (size_t role = DUSTLIB_ROLE_MG; role <= DUSTLIB_ROLE_FE; ++role) {
        const size_t index = model->index_by_role[role];
        if (solid[index] > 0.0 && solid[index] < total[index]) {
            const double proposal = EulerIncrement(solid[index], total[index], time, dt, cold, fraction);
            increments[role] = ClipIncrement(proposal, solid[index], total[index], role, diagnostics);
            if (increments[role] > 0.0)
                refractory_roles |= 1u << role;
        }
    }
    const size_t oxygen = model->index_by_role[DUSTLIB_ROLE_O];
    ApplyOxygenBudget(model, AvailableMass(solid[oxygen], total[oxygen]), refractory_roles,
        increments, diagnostics);

    const size_t carbon = model->index_by_role[DUSTLIB_ROLE_C];
    if (solid[carbon] > 0.0 && solid[carbon] <= total[carbon]) {
        const double bound = model->local.carbon_max_fraction * total[carbon];
        if (solid[carbon] >= bound) {
            diagnostics->individual_cap_roles |= 1u << DUSTLIB_ROLE_C;
        } else {
            const double proposal = EulerIncrement(solid[carbon], bound, time, dt, cold, fraction);
            increments[DUSTLIB_ROLE_C] = ClipIncrement(proposal, solid[carbon], bound, DUSTLIB_ROLE_C, diagnostics);
        }
    }
}
