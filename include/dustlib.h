#ifndef DUSTLIB_H
#define DUSTLIB_H

#include <stdbool.h>
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    DUSTLIB_OK = 0,
    DUSTLIB_INVALID_INPUT,
    DUSTLIB_INVALID_RESULT,
    DUSTLIB_INITIALIZATION_FAILED
} DustLibStatus;

typedef enum {
    DUSTLIB_ASURA_LEGACY,
    DUSTLIB_ONE_ZONE_LEGACY,
    DUSTLIB_STANDARD
} DustLibProfile;

typedef enum {
    DUSTLIB_ROLE_C,
    DUSTLIB_ROLE_O,
    DUSTLIB_ROLE_MG,
    DUSTLIB_ROLE_SI,
    DUSTLIB_ROLE_S,
    DUSTLIB_ROLE_CA,
    DUSTLIB_ROLE_FE,
    DUSTLIB_ROLE_COUNT
} DustLibElementRole;

typedef enum {
    DUSTLIB_SNII,
    DUSTLIB_SNIA,
    DUSTLIB_AGB_C_RICH,
    DUSTLIB_AGB_O_RICH,
    DUSTLIB_SOURCE_COUNT
} DustLibSource;

typedef struct {
    size_t element_count;
    size_t index_by_role[DUSTLIB_ROLE_COUNT];
    const double *atomic_weights;
    double solar_metal_mass_fraction;
} DustLibElementLayout;

typedef struct {
    bool enabled;
    double condensation_efficiency[DUSTLIB_SOURCE_COUNT];
} DustLibElementProperties;

typedef enum {
    DUSTLIB_GROWTH_LOCAL_THRESHOLDS = 0,
    DUSTLIB_GROWTH_COLD_FRACTION
} DustLibGrowthMode;

/* 1 - 10^(-0.213) from the reference carbon depletion. */
#define DUSTLIB_DEFAULT_CARBON_MAX_FRACTION 0.38764960827522654

typedef struct {
    bool metal_dependent_accretion;
    bool metal_dependent_sn_destruction;
    double accretion_min_density_cm3;
    double accretion_max_temperature_K;
    double accretion_timescale_yr;
    double sn_destruction_efficiency;
    double sn_reference_energy_erg;
    /* Ambient number density for standard metal-dependent SN destruction. */
    double sn_ambient_density_cm3;
    /* Standard profile only. Cold-fraction growth uses n=100 cm^-3 and T=50 K. */
    DustLibGrowthMode growth_mode;
    double cold_gas_fraction;
    double carbon_max_fraction;
    /* Reference mass fraction for standard metal-dependent accretion. */
    double accretion_reference_metal_mass_fraction;
} DustLibLocalParams;

typedef struct {
    /* Masks use (1u << DustLibElementRole). */
    unsigned individual_cap_roles;
    unsigned oxygen_limited_roles;
    unsigned overtotal_roles;
    /* Counts all configured elements, including those outside the masks. */
    size_t overtotal_count;
} DustLibAccretionDiagnostics;

typedef struct {
    DustLibProfile profile;
    bool enabled;
    DustLibElementLayout elements;
    DustLibLocalParams local;
} DustLibRunParams;

typedef struct DustLibModel DustLibModel;

typedef struct {
    /* Hydrogen nuclei per cm^3 for standard growth with local thresholds. */
    double density_cm3;
    double temperature_K;
    double metallicity;
    double metallicity_over_solar;
} DustLibAccretionInput;

/* Start with zeroed parameters and select the profile before applying overrides. */
DustLibStatus DustLibSetRunParamProfile(DustLibRunParams *params, DustLibProfile profile);
DustLibStatus DustLibSetRunParamEnabled(DustLibRunParams *params, bool enabled);
DustLibStatus DustLibSetRunParamElements(DustLibRunParams *params, const DustLibElementLayout *elements);
DustLibStatus DustLibSetRunParamLocal(DustLibRunParams *params, const DustLibLocalParams *local);

/* Initialization copies required values. The table returned by the getter lives as long as the model. */
DustLibStatus DustLibInitialize(const DustLibRunParams *params, DustLibModel **model);
void DustLibFree(DustLibModel *model);
const DustLibElementProperties *DustLibGetDustProperties(const DustLibModel *model);

/* Calculations leave the destination untouched on error. The model is read-only. */
DustLibStatus DustLibTryAccretionTimescale(const DustLibModel *model,
    const DustLibAccretionInput *input, double *years);
/* Both element quantities must use the same mass or surface density unit. Rates are per year. */
DustLibStatus DustLibTryAccretionGrowthRate(const DustLibModel *model,
    const DustLibAccretionInput *input, double total_element, double solid_element, double *rate);
/* Standard profile only. All arrays use the configured element layout and a
 * common mass unit. The nonnegative increments are for a step in years.
 * Subnormal refractory products of the common oxygen scale round toward zero.
 * Diagnostics may be NULL. Overtotal inputs receive zero growth and are
 * counted even at zero dt. Outputs are untouched on error. */
DustLibStatus DustLibTryAccretionIncrements(const DustLibModel *model,
    const DustLibAccretionInput *input, double dt_years, const double *total,
    const double *solid, double *increment, DustLibAccretionDiagnostics *diagnostics);
/* Local SN destruction uses an event coefficient and a separate legacy diagnostic. */
DustLibStatus DustLibTryDestructionFractionPerEvent(const DustLibModel *model,
    double gas_mass_msun, double metallicity, double *fraction);
DustLibStatus DustLibTryDestructionTimescaleDiagnostic(const DustLibModel *model,
    double gas_mass_msun, double metallicity, double sn_equivalent, double *time);
/* Continuous destruction is supported by the standard and one-zone legacy profiles. */
DustLibStatus DustLibTryDestructionRate(const DustLibModel *model,
    double solid_msun_pc2, double ism_msun_pc2, double sn_pc2_yr,
    double metallicity_over_solar, double *rate);
/* Thermal sputtering mass loss in [0, 1] over a step with fixed gas conditions
 * and representative grain radius. Zero density, temperature, or duration
 * gives zero loss. Inputs must be finite, with a strictly positive radius. */
DustLibStatus DustLibTryThermalSputteringFraction(double density_g_cm3,
    double temperature_K, double grain_radius_um, double dt_years, double *fraction);

/* Use unweighted AGB ejecta in the caller's mass unit with the ASURA
 * 1e-20 number-count floor. A C/O ratio greater than 1 is carbon-rich.
 * Other ratios, including NaN, are oxygen-rich. */
DustLibStatus DustLibTryClassifyAGBEjecta(const DustLibModel *model,
    const double *ejecta, DustLibSource *source);

/* Ejecta and result use the same mass unit. The array follows the configured element layout. */
DustLibStatus DustLibTryCondense(const DustLibModel *model, DustLibSource source,
    size_t element_index, const double *ejecta, double *solid);

#ifdef __cplusplus
}
#endif

#endif
