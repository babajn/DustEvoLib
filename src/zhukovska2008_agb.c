#include "dustlib_zhukovska2008.h"
#include "dustlib_internal.h"

#include <math.h>

static const double initial_masses[] = {
    1.00, 1.10, 1.20, 1.25, 1.30, 1.40, 1.50, 1.60, 1.70,
    1.80, 1.90, 2.00, 2.10, 2.20, 2.30, 2.40, 2.50, 3.00,
    3.50, 4.00, 4.01, 4.50, 5.00, 5.50, 6.00, 6.50, 7.00
};

static const double metallicities[] = {
    0.001, 0.002, 0.004, 0.008, 0.015, 0.02, 0.03, 0.04
};

enum {
    AGB_MASS_POINTS = sizeof(initial_masses) / sizeof(initial_masses[0]),
    AGB_METALLICITY_POINTS = sizeof(metallicities) / sizeof(metallicities[0])
};

/*
 * Zhukovska, Gail & Trieloff (2008), A&A 479, 453–480, Appendix Table A.1
 * (doi:10.1051/0004-6361:20077789), transcribed in OneZoneGCE's DustYieldTableAGB.h.
 * Columns are silicate (M-star Mg/Fe silicates and M/S-star quartz), carbon
 * (C-star carbon), SiC (C-star SiC), and metallic iron (sum over M/S/C).
 * Each row gives solar masses ejected over one star's AGB evolution.
 */
static const double agb_yields[AGB_METALLICITY_POINTS][AGB_MASS_POINTS][DUSTLIB_Z08_AGB_IRON + 1] = {
    { /* Z = 0.001 */
        {         0.0,          0.0,          0.0,          0.0},
        {         0.0,     4.124e-6,          0.0,          0.0},
        {         0.0,     3.585e-4,          0.0,          0.0},
        {         0.0,     5.976e-4,          0.0,          0.0},
        {         0.0,     8.878e-4,          0.0,          0.0},
        {         0.0,     1.298e-3,          0.0,          0.0},
        {         0.0,     1.985e-3,          0.0,          0.0},
        {         0.0,      2.52e-3,          0.0,          0.0},
        {         0.0,     3.159e-3,          0.0,          0.0},
        {         0.0,     3.827e-3,     1.122e-9,          0.0},
        {         0.0,     4.209e-3,     1.221e-9,          0.0},
        {         0.0,     4.538e-3,     1.367e-9,          0.0},
        {         0.0,     4.799e-3,     1.483e-9,          0.0},
        {         0.0,     5.096e-3,     1.629e-9,          0.0},
        {         0.0,     5.416e-3,     1.748e-9,          0.0},
        {         0.0,     5.687e-3,     1.895e-9,          0.0},
        {         0.0,     5.788e-3,     2.035e-9,          0.0},
        {         0.0,     6.997e-3,     3.006e-9,          0.0},
        {         0.0,     9.751e-3,     3.842e-9,          0.0},
        {         0.0,     1.283e-2,     4.802e-9,          0.0},
        {         0.0,     1.286e-2,     4.825e-9,          0.0},
        {    1.318e-9,     5.789e-4,     2.185e-9,     1.308e-9},
        {    2.996e-9,     5.812e-4,     2.407e-9,     1.699e-9},
        {     3.76e-9,     5.903e-4,     2.454e-9,       2.1e-9},
        {    4.573e-9,     5.968e-4,     2.537e-9,     2.525e-9},
        {    5.449e-9,     6.158e-4,     2.743e-9,     2.981e-9},
        {    6.369e-9,     6.266e-4,     2.904e-9,     3.467e-9},
    },
    { /* Z = 0.002 */
        {         0.0,          0.0,          0.0,          0.0},
        {         0.0,     3.101e-6,          0.0,          0.0},
        {         0.0,      3.62e-4,     1.275e-9,          0.0},
        {         0.0,     4.663e-4,     1.743e-9,          0.0},
        {         0.0,     7.462e-4,     2.822e-9,          0.0},
        {         0.0,     1.217e-3,     5.096e-9,          0.0},
        {    2.527e-9,     1.735e-3,     7.099e-9,          0.0},
        {         0.0,     2.195e-3,     8.149e-9,          0.0},
        {         0.0,     2.632e-3,     8.617e-9,          0.0},
        {         0.0,     3.188e-3,     1.013e-8,          0.0},
        {         0.0,     3.674e-3,      1.15e-8,          0.0},
        {         0.0,     4.047e-3,     1.318e-8,          0.0},
        {         0.0,     4.156e-3,     1.415e-8,          0.0},
        {         0.0,      4.61e-3,     1.559e-8,          0.0},
        {         0.0,     4.674e-3,     1.704e-8,          0.0},
        {         0.0,      4.95e-3,     1.843e-8,          0.0},
        {         0.0,     5.097e-3,     2.024e-8,          0.0},
        {         0.0,     6.147e-3,     3.049e-8,          0.0},
        {         0.0,     8.874e-3,     4.078e-8,          0.0},
        {         0.0,     1.194e-2,     5.399e-8,          0.0},
        {         0.0,       1.2e-2,     5.429e-8,          0.0},
        {    1.881e-8,     5.119e-4,         2e-8,     1.148e-8},
        {   2.4201e-8,     5.098e-4,     2.269e-8,    1.4922e-8},
        {   3.0299e-8,     5.189e-4,     2.399e-8,    1.7968e-8},
        {   3.6605e-8,     5.335e-4,     2.527e-8,    2.0825e-8},
        {   4.3843e-8,     5.435e-4,     2.768e-8,    2.4827e-8},
        {   5.1651e-8,     5.486e-4,     3.052e-8,    2.9365e-8},
    },
    { /* Z = 0.004 */
        {         0.0,          0.0,          0.0,          0.0},
        {         0.0,     1.486e-6,          0.0,          0.0},
        {         0.0,     2.259e-4,     2.554e-8,          0.0},
        {         0.0,     5.476e-4,     7.297e-8,          0.0},
        {         0.0,     7.373e-4,     9.196e-8,          0.0},
        {         0.0,     1.164e-3,     1.226e-7,          0.0},
        {         0.0,       1.7e-3,     1.652e-7,          0.0},
        {         0.0,     2.442e-3,     1.949e-7,          0.0},
        {         0.0,     3.175e-3,     2.053e-7,          0.0},
        {         0.0,      4.09e-3,     2.349e-7,          0.0},
        {         0.0,     5.151e-3,     2.587e-7,          0.0},
        {         0.0,     5.589e-3,      2.83e-7,          0.0},
        {         0.0,     6.268e-3,     2.881e-7,          0.0},
        {         0.0,      6.85e-3,     3.391e-7,          0.0},
        {         0.0,     7.532e-3,     3.454e-7,          0.0},
        {         0.0,     7.909e-3,     3.793e-7,          0.0},
        {     2.35e-8,     8.647e-3,      3.99e-7,          0.0},
        {         0.0,     1.429e-2,     6.012e-7,     1.095e-9},
        {         0.0,     8.011e-3,     1.128e-6,     1.799e-9},
        {         0.0,     1.063e-2,     1.595e-6,     2.083e-9},
        {         0.0,     1.068e-2,     1.605e-6,     2.087e-9},
        {   5.2254e-7,       4.1e-4,     3.989e-7,    2.8006e-7},
        {   6.8475e-7,     4.018e-4,     4.525e-7,    3.5338e-7},
        {   7.6208e-7,     4.075e-4,     5.197e-7,   4.01271e-7},
        {   8.6311e-7,     4.098e-4,      5.53e-7,    4.5335e-7},
        {   9.7862e-7,     4.219e-4,     6.357e-7,   5.26884e-7},
        {  1.11961e-6,     4.251e-4,     6.819e-7,   6.03398e-7},
    },
    { /* Z = 0.008 */
        {         0.0,          0.0,          0.0,          0.0},
        {   5.0998e-7,      2.87e-7,     1.876e-8,    2.1942e-7},
        {   3.5955e-6,     1.433e-4,     1.265e-6,    2.3189e-6},
        {  1.95815e-6,     1.766e-4,     4.326e-6,   2.37447e-6},
        {  2.01885e-6,     4.135e-4,     5.022e-6,    8.4099e-7},
        {  2.15976e-6,      6.37e-4,     5.923e-6,     9.438e-7},
        {         0.0,     8.459e-4,     7.079e-6,     4.951e-8},
        {         0.0,     1.425e-3,     8.829e-6,     3.255e-8},
        {         0.0,     2.027e-3,     1.006e-5,     1.853e-8},
        {         0.0,      2.68e-3,     1.075e-5,     1.647e-8},
        {         0.0,     3.515e-3,     1.181e-5,     1.071e-8},
        {         0.0,     4.414e-3,     1.314e-5,     1.057e-8},
        {         0.0,     5.319e-3,      1.43e-5,     9.333e-9},
        {         0.0,     5.941e-3,     1.452e-5,     9.407e-9},
        {         0.0,     6.763e-3,     1.586e-5,     9.468e-9},
        {         0.0,     7.417e-3,     1.811e-5,     9.564e-9},
        {         0.0,     8.352e-3,     1.867e-5,     9.541e-9},
        {         0.0,     1.434e-2,     2.673e-5,     9.258e-9},
        {         0.0,     6.406e-3,     4.243e-5,       2.5e-8},
        {         0.0,     8.072e-3,     5.424e-5,      2.81e-8},
        {         0.0,      8.13e-3,     5.448e-5,     2.808e-8},
        {  2.90145e-4,     2.101e-4,     6.921e-6,   6.76868e-5},
        {  3.36209e-4,     2.276e-4,     9.286e-6,    7.7089e-5},
        {3.8811926e-4,     2.332e-4,     8.813e-6,   8.10317e-5},
        {   4.4385e-4,     2.357e-4,      9.48e-6,   8.85908e-5},
        { 4.809944e-4,     2.427e-4,     1.063e-5,    9.2132e-5},
        { 5.185379e-4,     2.441e-4,     1.062e-5,     9.316e-5},
    },
    { /* Z = 0.015 */
        {  1.29642e-4,          0.0,          0.0,     2.627e-5},
        {  1.88504e-4,          0.0,          0.0,      3.49e-5},
        {  2.06285e-4,          0.0,          0.0,     3.778e-5},
        {  2.26722e-4,          0.0,          0.0,     3.795e-5},
        {  2.68386e-4,          0.0,          0.0,     4.413e-5},
        {  2.86989e-4,          0.0,          0.0,     5.319e-5},
        {  3.29598e-4,     8.351e-5,     1.009e-5,   6.86382e-5},
        {  3.63462e-4,     1.147e-5,     9.311e-7,    8.4306e-5},
        {   2.2087e-4,     2.346e-4,     1.798e-5,  2.594979e-4},
        { 1.468054e-4,     4.325e-4,     5.149e-5, 5.9508145e-5},
        {  3.08274e-5,     9.462e-4,     9.924e-5,   1.95668e-5},
        {  3.14338e-5,     1.849e-3,     2.133e-4,    8.9958e-5},
        {  2.39019e-5,     2.686e-3,     2.112e-4,    1.5402e-5},
        {   1.8048e-5,     3.652e-3,     2.184e-4,      1.41e-5},
        {3.5235163e-5,     4.655e-3,     2.366e-4,  2.681968e-6},
        {    3.369e-9,     5.677e-3,     2.411e-4,  3.490327e-6},
        {         0.0,     6.506e-3,     2.634e-4,     6.127e-6},
        {         0.0,     1.338e-2,     3.258e-4,      2.45e-7},
        {         0.0,     8.747e-3,     4.328e-4,     8.492e-7},
        {         0.0,     6.385e-3,     6.015e-4,  6.447038e-6},
        {         0.0,     6.465e-3,      6.03e-4,  6.273029e-6},
        {  1.48688e-3,     9.433e-5,     1.897e-5,   1.51495e-4},
        { 1.657504e-3,     8.266e-5,     2.855e-5,   1.40677e-4},
        {  1.81382e-3,      8.24e-5,     2.789e-5,    1.4774e-4},
        {1.9632729e-3,     7.776e-5,     2.486e-5,   1.45172e-4},
        { 2.102355e-3,     8.094e-5,     2.694e-5,    1.4593e-4},
        {  2.23735e-3,     7.782e-5,     2.819e-5,    1.4766e-4},
    },
    { /* Z = 0.02 */
        {  3.81555e-4,          0.0,          0.0,     5.077e-5},
        {  4.70175e-4,          0.0,          0.0,     6.522e-5},
        {   5.9671e-4,          0.0,          0.0,     7.449e-5},
        {   6.8868e-4,          0.0,          0.0,     8.641e-5},
        {   6.5423e-4,          0.0,          0.0,     7.955e-5},
        {   7.6582e-4,          0.0,          0.0,     9.015e-5},
        {   8.8321e-4,          0.0,          0.0,     1.144e-4},
        {  9.18037e-4,          0.0,          0.0,   1.10978e-4},
        {   9.5894e-4,       1.2e-4,     1.673e-5,  1.278483e-4},
        {  1.01512e-3,     5.696e-5,     1.897e-5,    1.6908e-4},
        {  1.04666e-3,     2.813e-4,     3.244e-5,  2.589029e-4},
        {   6.9431e-4,     4.076e-4,     2.934e-5,     3.042e-4},
        {  1.00459e-4,     8.662e-4,     2.168e-4,    3.5386e-4},
        {  1.52295e-4,     1.393e-3,      2.58e-4,   1.44332e-4},
        {   7.6231e-5,     2.465e-3,     3.925e-4,    9.9102e-5},
        {2.4945493e-5,     4.675e-3,     6.101e-4, 1.47801875e-4},
        {    2.647e-5,      5.49e-3,     6.391e-4,     3.434e-5},
        {         0.0,      1.21e-2,     7.337e-4,     2.153e-6},
        {         0.0,     1.091e-2,     9.519e-4,  5.245383e-6},
        {    4.269e-9,     9.796e-3,     1.218e-3, 1.6852688e-5},
        {    4.285e-9,     9.851e-3,     1.225e-3, 1.7032674e-5},
        {2.80497352e-3,     4.291e-5,     2.049e-5,   1.99723e-4},
        {3.1023758e-3,     2.435e-5,     2.458e-5,    1.8497e-4},
        {  3.37018e-3,     4.102e-5,      1.96e-5,   1.75077e-4},
        { 3.611473e-3,     3.825e-5,     2.678e-5,    1.7275e-4},
        { 3.859593e-3,       3.6e-5,     2.831e-5,    1.7672e-4},
        {  4.09182e-3,     3.458e-5,     2.761e-5,    1.7929e-4},
    },
    { /* Z = 0.03 */
        {  1.18396e-3,          0.0,          0.0,     1.616e-4},
        {  1.50159e-3,          0.0,          0.0,     1.965e-4},
        {   1.7042e-3,          0.0,          0.0,     2.272e-4},
        {  1.84476e-3,          0.0,          0.0,      2.28e-4},
        {  1.95657e-3,          0.0,          0.0,     2.253e-4},
        {  2.21915e-3,          0.0,          0.0,     2.456e-4},
        {  2.46175e-3,          0.0,          0.0,     2.821e-4},
        {  2.52711e-3,          0.0,          0.0,     3.397e-4},
        {  2.79503e-3,     5.612e-5,     3.828e-6, 2.7321336e-4},
        {  3.07754e-3,     1.531e-4,     3.958e-5,   2.80082e-4},
        {  3.24247e-3,     1.541e-4,     8.287e-5,     4.132e-4},
        {  3.50602e-3,     3.387e-4,     5.386e-5,  3.124887e-4},
        {  3.33908e-3,     4.676e-4,     4.548e-5,  7.248163e-4},
        {   2.5914e-3,     6.144e-4,     3.795e-5,  9.116149e-4},
        { 2.311298e-3,     7.633e-4,     1.523e-4, 9.3464578e-4},
        {    3.262e-4,     1.017e-3,     3.347e-4,   1.55452e-3},
        {   9.3457e-5,     2.126e-3,     5.993e-4,    9.9022e-4},
        {    2.312e-9,     1.087e-2,     1.847e-3, 1.02604216e-4},
        {    6.351e-9,     1.448e-2,     2.133e-3,  5.793807e-5},
        {   1.0847e-8,     1.707e-2,     2.549e-3, 5.8211649e-5},
        {   1.1006e-8,     1.709e-2,      2.55e-3, 5.8861604e-5},
        {   6.7391e-3,     7.382e-5,     2.459e-5,   1.77383e-4},
        {  7.34463e-3,     6.068e-5,      7.03e-6,  1.770297e-4},
        {  7.86637e-3,          0.0,          0.0,     3.104e-4},
        {  8.44209e-3,     1.239e-5,     1.469e-5,   2.08351e-4},
        { 9.001054e-3,     1.327e-5,     1.572e-5,    2.4901e-4},
        { 9.542731e-3,     7.799e-6,     1.579e-5,    2.5459e-4},
    },
    { /* Z = 0.04 */
        {  2.18155e-3,          0.0,          0.0,     2.709e-4},
        {  3.07645e-3,          0.0,          0.0,     3.824e-4},
        {  3.62796e-3,          0.0,          0.0,     4.332e-4},
        {  3.62569e-3,          0.0,          0.0,     4.324e-4},
        {  3.93009e-3,          0.0,          0.0,     4.522e-4},
        {  4.44361e-3,          0.0,          0.0,     4.497e-4},
        {  4.86128e-3,          0.0,          0.0,      4.71e-4},
        {  5.17214e-3,          0.0,          0.0,     5.005e-4},
        {   5.8607e-3,          0.0,          0.0,     5.593e-4},
        {  5.84704e-3,          0.0,          0.0,     4.895e-4},
        {   6.1822e-3,          0.0,          0.0,     4.975e-4},
        {   6.9372e-3,          0.0,          0.0,     5.901e-4},
        {   6.6756e-3,     4.709e-4,     4.692e-5,  5.527094e-4},
        {   6.4948e-3,     3.706e-4,     1.256e-5, 7.7532403e-4},
        {  6.19278e-3,     6.324e-4,      1.39e-4,    1.1061e-3},
        {  5.81803e-3,     8.619e-4,     5.922e-5, 1.60774553e-3},
        { 2.076214e-3,     7.544e-4,     2.513e-4,   2.48063e-3},
        {   1.7173e-8,     9.306e-3,     2.981e-3, 2.308034733e-3},
        {   1.7575e-8,     1.489e-2,     3.484e-3, 4.6983086e-4},
        {   3.0483e-8,     1.816e-2,      4.13e-3,    3.5505e-4},
        {   3.0605e-8,     1.786e-2,     4.115e-3, 3.6244975e-4},
        {  1.23352e-2,     1.619e-4,     7.947e-6,   3.03231e-4},
        {  1.33626e-2,          0.0,          0.0,     3.233e-4},
        {  1.42426e-2,     3.758e-5,     8.865e-6,    3.7142e-4},
        {  1.51809e-2,     5.776e-6,     1.748e-5,    4.6478e-4},
        { 1.619848e-2,     1.354e-5,     3.243e-6,   4.13576e-4},
        {  1.72235e-2,          0.0,          0.0,     4.658e-4},
    },
};

typedef struct {
    size_t lower;
    double upper_weight;
} AGBInterpolationBracket;

static AGBInterpolationBracket Bracket(const double grid[], size_t count, double value)
{
    const double clamped = fmin(fmax(value, grid[0]), grid[count - 1]);
    size_t lower = 0;
    while (lower + 2 < count && clamped > grid[lower + 1])
        ++lower;
    return (AGBInterpolationBracket){
        .lower = lower,
        .upper_weight = (clamped - grid[lower]) / (grid[lower + 1] - grid[lower])
    };
}

static double Interpolate(double lower, double upper, double upper_weight)
{
    return (1.0 - upper_weight) * lower + upper_weight * upper;
}

static DustLibStatus AGBYield(bool enabled, double initial_mass_msun, double Z,
    DustLibZhukovska2008State *yield)
{
    if (!yield || !isfinite(initial_mass_msun) || initial_mass_msun <= 0.0 ||
        !isfinite(Z) || Z < 0.0 || Z > 1.0)
        return DUSTLIB_INVALID_INPUT;

    DustLibZhukovska2008State result = {0};
    /* Section 3.2 uses 0.8–8 solar masses for AGB progenitors. Hold the
     * nearest tabulated yield in the unmodelled mass and metallicity strips. */
    if (enabled && initial_mass_msun >= 0.8 && initial_mass_msun <= 8.0) {
        const AGBInterpolationBracket mass = Bracket(initial_masses, AGB_MASS_POINTS, initial_mass_msun);
        const AGBInterpolationBracket metal = Bracket(metallicities, AGB_METALLICITY_POINTS, Z);
        for (size_t i = DUSTLIB_Z08_AGB_SILICATE; i <= DUSTLIB_Z08_AGB_IRON; ++i) {
            const double low_z = Interpolate(agb_yields[metal.lower][mass.lower][i],
                agb_yields[metal.lower][mass.lower + 1][i], mass.upper_weight);
            const double high_z = Interpolate(agb_yields[metal.lower + 1][mass.lower][i],
                agb_yields[metal.lower + 1][mass.lower + 1][i], mass.upper_weight);
            result.mass[i] = Interpolate(low_z, high_z, metal.upper_weight);
        }
    }
    *yield = result;
    return DUSTLIB_OK;
}

static DustLibStatus AGBIntegratedYield(bool enabled, double mass_lower, double mass_upper,
    double Z, double (*imf_number_density)(double), DustLibZhukovska2008State *yield)
{
    if (!yield || !imf_number_density || !isfinite(mass_lower) || !isfinite(mass_upper) ||
        mass_lower < 0.0 || mass_upper < mass_lower || !isfinite(Z) || Z < 0.0 || Z > 1.0)
        return DUSTLIB_INVALID_INPUT;

    if (!enabled) {
        *yield = (DustLibZhukovska2008State){0};
        return DUSTLIB_OK;
    }

    /* Four-point Gauss–Legendre on each interval of the piecewise-linear
     * yield. The basis functions need only be weighted by the IMF once. */
    static const double node[] = {0.06943184420297371, 0.33000947820757187,
        0.6699905217924281, 0.9305681557970262};
    static const double weight[] = {0.17392742256872693, 0.32607257743127307,
        0.32607257743127307, 0.17392742256872693};

    DustLibZhukovska2008State result = {0};
    double left = fmax(0.8, mass_lower);
    const double end = fmin(8.0, mass_upper);
    if (left < end) {
        DustLibZhukovska2008State left_yield;
        DustLibZhukovska2008AGBYield(left, Z, &left_yield);
        size_t knot = 0;
        while (knot < AGB_MASS_POINTS && initial_masses[knot] <= left)
            ++knot;

        while (left < end) {
            const double right = knot < AGB_MASS_POINTS ? fmin(end, initial_masses[knot]) : end;
            const double width = right - left;
            DustLibZhukovska2008State right_yield;
            DustLibZhukovska2008AGBYield(right, Z, &right_yield);
            double left_weight = 0.0;
            double right_weight = 0.0;
            for (size_t i = 0; i < sizeof(node) / sizeof(node[0]); ++i) {
                const double imf = imf_number_density(left + node[i] * width);
                if (!isfinite(imf) || imf < 0.0)
                    return DUSTLIB_INVALID_RESULT;
                const double count = weight[i] * imf;
                left_weight += count * (1.0 - node[i]);
                right_weight += count * node[i];
            }
            for (size_t i = DUSTLIB_Z08_AGB_SILICATE; i <= DUSTLIB_Z08_AGB_IRON; ++i) {
                result.mass[i] += width * (left_weight * left_yield.mass[i] + right_weight * right_yield.mass[i]);
                if (!isfinite(result.mass[i]))
                    return DUSTLIB_INVALID_RESULT;
            }
            left = right;
            left_yield = right_yield;
            ++knot;
        }
    }

    *yield = result;
    return DUSTLIB_OK;
}

DustLibStatus DustLibZhukovska2008AGBYield(double initial_mass_msun, double Z,
    DustLibZhukovska2008State *yield)
{
    return AGBYield(true, initial_mass_msun, Z, yield);
}

DustLibStatus DustLibZhukovska2008AGBIntegratedYield(double mass_lower, double mass_upper,
    double Z, double (*imf_number_density)(double), DustLibZhukovska2008State *yield)
{
    return AGBIntegratedYield(true, mass_lower, mass_upper, Z, imf_number_density, yield);
}

DustLibStatus DustLibTrySpeciesAGBYield(const DustLibModel *model, double initial_mass_msun,
    double Z, DustLibZhukovska2008State *yield)
{
    if (!DustLibHasMode(model, DUSTLIB_SPECIES))
        return DUSTLIB_INVALID_INPUT;
    return AGBYield(model->enabled, initial_mass_msun, Z, yield);
}

DustLibStatus DustLibTrySpeciesAGBIntegratedYield(const DustLibModel *model,
    double mass_lower, double mass_upper, double Z, double (*imf_number_density)(double),
    DustLibZhukovska2008State *yield)
{
    if (!DustLibHasMode(model, DUSTLIB_SPECIES))
        return DUSTLIB_INVALID_INPUT;
    return AGBIntegratedYield(model->enabled, mass_lower, mass_upper, Z, imf_number_density, yield);
}
