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

static double OxygenDemand(const DustLibModel *model, const double *increments)
{
    double sum = 0.0;
    for (size_t role = DUSTLIB_ROLE_MG; role <= DUSTLIB_ROLE_FE; ++role)
        sum += increments[role] / model->weight_by_role[role];
    return 16.0 * sum;
}

static void ScaleSmallOxygenFraction(const DustLibModel *model, double oxygen_available, double *increments)
{
    /* Use a common binary scale even when the demand overflows or the scale
     * underflows. A large refractory increment times a tiny scale can be
     * representable even when the scale itself is not. */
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

    int oxygen_exp;
    const double scale = frexp(oxygen_available, &oxygen_exp) / sum;
    const int scale_exp = oxygen_exp - largest_exp - 4;
    for (size_t role = DUSTLIB_ROLE_MG; role <= DUSTLIB_ROLE_FE; ++role) {
        if (increments[role] == 0.0)
            continue;
        int mass_exp;
        const double mass = frexp(increments[role], &mass_exp);
        increments[role] = scalbn(mass * scale, mass_exp + scale_exp);
    }
}

static void ApplyOxygenBudget(const DustLibModel *model, double oxygen_available,
    unsigned refractory_roles, double *increments, DustLibAccretionDiagnostics *diagnostics)
{
    if (refractory_roles == 0)
        return;
    double demand = OxygenDemand(model, increments);
    if (oxygen_available == 0.0) {
        diagnostics->oxygen_limited_roles = refractory_roles;
        for (size_t role = DUSTLIB_ROLE_MG; role <= DUSTLIB_ROLE_FE; ++role)
            increments[role] = 0.0;
        return;
    }

    if (demand > oxygen_available) {
        diagnostics->oxygen_limited_roles = refractory_roles;
        const double scale = oxygen_available / demand;
        if (scale >= DBL_MIN) {
            for (size_t role = DUSTLIB_ROLE_MG; role <= DUSTLIB_ROLE_FE; ++role)
                increments[role] *= scale;
        } else {
            ScaleSmallOxygenFraction(model, oxygen_available, increments);
        }
        demand = OxygenDemand(model, increments);
    }
    /* Rounding the shared scale and individual products can leave a small
     * excess in the recomputed oxygen demand. Enforce the mass bound. */
    increments[DUSTLIB_ROLE_O] = fmin(demand, oxygen_available);
}

void DustLibStandardAccretionIncrements(const DustLibModel *model, double time, double dt,
    const double *total, const double *solid, double *increments, DustLibAccretionDiagnostics *diagnostics)
{
    const bool cold = DustLibUsesColdFraction(model);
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
