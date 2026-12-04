#ifndef DUSTLIB_STELLAR_YIELDS_H
#define DUSTLIB_STELLAR_YIELDS_H

#include "dustlib.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct DustLibStellarYieldTable DustLibStellarYieldTable;

typedef struct {
    double silicate;
    double carbon;
    double sic;
    double iron;
} DustLibStellarYield;

/* Read an immutable whitespace-separated table. The exact column names are
 * Z mass_msun silicate carbon sic iron for mass-dependent tables, and
 * Z silicate carbon sic iron otherwise. Blank lines and # comments are
 * allowed. Input lines can contain up to 4095 bytes. Z is the initial metal
 * mass fraction. Yields are in solar masses per progenitor or explosion. Row
 * coordinates must be unique. On failure, *table is unchanged and error
 * receives a diagnostic if supplied. */
DustLibStatus DustLibLoadStellarYieldTable(const char *path, bool mass_dependent,
    DustLibStellarYieldTable **table, char *error, size_t error_size);
void DustLibFreeStellarYieldTable(DustLibStellarYieldTable *table);

/* Interpolate linearly in initial mass at each adjacent Z, then interpolate
 * linearly in Z. Use the nearest endpoint outside either tabulated range.
 * Mass is ignored for mass-independent tables. The output remains unchanged
 * on error. */
DustLibStatus DustLibTryStellarYield(const DustLibStellarYieldTable *table, double mass,
    double z, DustLibStellarYield *yield);

/* For mass-dependent tables, integrate mass_lower through mass_upper with
 * the IMF's number of stars per progenitor mass interval per solar mass
 * formed. The output is dust in solar masses per solar mass formed. */
DustLibStatus DustLibTryIntegratedStellarYield(const DustLibStellarYieldTable *table,
    double mass_lower, double mass_upper, double z, double (*imf)(double),
    DustLibStellarYield *yield);

/* Integrate a fixed mass interval at every table metallicity for reuse. The
 * returned mass-independent table holds dust per solar mass formed and can be
 * queried and freed through the same API. On failure, *integrated is unchanged. */
DustLibStatus DustLibPrepareIntegratedStellarYield(const DustLibStellarYieldTable *table,
    double mass_lower, double mass_upper, double (*imf)(double),
    DustLibStellarYieldTable **integrated);

#ifdef __cplusplus
}
#endif

#endif
