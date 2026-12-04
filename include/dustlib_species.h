#ifndef DUSTLIB_SPECIES_H
#define DUSTLIB_SPECIES_H

#include "dustlib.h"

#define DUSTLIB_ZHUKOVSKA_ISM_EXTENSIONS 1
#define DUSTLIB_ZHUKOVSKA_FULL_CLOUD_FRACTION 1

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    DUSTLIB_Z08_AGB_SILICATE,
    DUSTLIB_Z08_AGB_CARBON,
    DUSTLIB_Z08_AGB_SIC,
    DUSTLIB_Z08_AGB_IRON,
    DUSTLIB_Z08_SNII_SILICATE,
    DUSTLIB_Z08_SNII_CARBON,
    DUSTLIB_Z08_SNII_SIC,
    DUSTLIB_Z08_SNII_IRON,
    DUSTLIB_Z08_SNIA_IRON,
    DUSTLIB_Z08_CLOUD_SILICATE,
    DUSTLIB_Z08_CLOUD_CARBON,
    DUSTLIB_Z08_CLOUD_IRON,
    DUSTLIB_ZHUKOVSKA2008_COMPONENTS,
    DUSTLIB_Z08_CNM_SILICATE = DUSTLIB_ZHUKOVSKA2008_COMPONENTS,
    DUSTLIB_Z08_CNM_IRON,
    DUSTLIB_Z08_PROTECTED_IRON,
    /* Optional tabulated SNIa yields. Keep the existing component indices. */
    DUSTLIB_Z08_SNIA_SILICATE,
    DUSTLIB_Z08_SNIA_CARBON,
    DUSTLIB_Z08_SNIA_SIC,
    DUSTLIB_ZHUKOVSKA_COMPONENTS
} DustLibZhukovska2008Component;

/* A caller owns one state per gas parcel or annulus. All masses and element
 * budgets in a call use the same mass or surface-density unit. */
typedef struct {
    double mass[DUSTLIB_ZHUKOVSKA_COMPONENTS];
} DustLibZhukovska2008State;

/* Element masses, including hydrogen mass h, or element surface densities.
 * For every growth or limit call, total includes gas and dust together. */
typedef struct {
    double h, c, o, mg, si, fe;
} DustLibZhukovska2008Elements;

typedef struct {
    /* Whole-ISM molecular cloud mass fraction, including the limit at 1. */
    double cloud_fraction;
    double cloud_lifetime_yr;
    double cloud_nh_cm3;
    double cloud_temperature_K;
    double co_fraction;
    double reference_ism_msun_pc2;
    double reference_sn_pc2_yr;
} DustLibZhukovska2008Params;

typedef struct {
    bool use_cnm_silicate;
    bool use_iron_inclusions;
    /* Fraction of the whole ISM in the CNM, disjoint from cloud_fraction. */
    double cnm_fraction;
    double cnm_nh_cm3;
    double cnm_temperature_K;
    /* Effective a_3, including the Coulomb correction to the cross section. */
    double cnm_silicate_effective_radius_nm;
    double cnm_iron_effective_radius_nm;
    /* Fraction of metallic Fe targeted for protection, excluding lattice Fe. */
    double protected_iron_target_fraction;
} DustLibZhukovskaISMParams;

/* Require DUSTLIB_SPECIES. For each state, use the same ISM extension flags
 * for growth and destruction across steps. Pass NULL for ism when using
 * the 2008 prescription alone. Local cloud and CNM conditions may vary.
 * Growth uses total elements (gas plus dust) and needs seeds of the same species.
 * CNM growth rates are weighted by the fraction of the ISM in the CNM.
 * The SN exposure is the number of events per solar mass of ISM, or the
 * surface SN rate times the step divided by the ISM surface mass density.
 * Both functions validate their inputs. A disabled model or an error leaves
 * state unchanged. */
DustLibStatus DustLibTrySpeciesGrow(const DustLibModel *model,
    const DustLibZhukovska2008Params *params, const DustLibZhukovskaISMParams *ism,
    const DustLibZhukovska2008Elements *total, double dt_yr, DustLibZhukovska2008State *state);
DustLibStatus DustLibTrySpeciesDestroy(const DustLibModel *model,
    const DustLibZhukovska2008Params *params, const DustLibZhukovskaISMParams *ism,
    double sn_per_gas_msun, DustLibZhukovska2008State *state);

/* Require DUSTLIB_SPECIES. For valid inputs, a disabled model returns a zero
 * yield without calling the IMF callback, which must still be non-NULL. */
/* SN condensation returns a complete state in the input ejecta mass unit. */
DustLibStatus DustLibTrySpeciesSNYield(const DustLibModel *model, DustLibSource source,
    const DustLibZhukovska2008Elements *ejecta, DustLibZhukovska2008State *yield);
/* AGB yields are in solar masses per star. Z is the initial metal mass fraction. */
DustLibStatus DustLibTrySpeciesAGBYield(const DustLibModel *model, double initial_mass_msun,
    double Z, DustLibZhukovska2008State *yield);
/* The IMF gives stars per unit progenitor mass per solar mass formed. The
 * integrated yield is in solar masses of dust per solar mass formed. */
DustLibStatus DustLibTrySpeciesAGBIntegratedYield(const DustLibModel *model,
    double mass_lower, double mass_upper, double Z, double (*imf_number_density)(double),
    DustLibZhukovska2008State *yield);

DustLibZhukovska2008Params DustLibSpeciesDefaultParams(void);
/* The 2016 silicate growth and 2018 metallic Fe options default to false. */
DustLibZhukovskaISMParams DustLibSpeciesDefaultISMParams(void);
DustLibZhukovska2008Elements DustLibSpeciesProject(const DustLibZhukovska2008State *state);

/* Cap over-budget components without changing their stoichiometry.
 * With the ISM extensions, use DustLibSpeciesLimitISM after transport or
 * mixing to recheck the elemental cap after rounding. */
void DustLibSpeciesLimit(const DustLibZhukovska2008Elements *total,
    DustLibZhukovska2008State *state);
void DustLibSpeciesLimitISM(const DustLibZhukovska2008Elements *total,
    DustLibZhukovska2008State *state);

#ifdef __cplusplus
}
#endif

#endif
