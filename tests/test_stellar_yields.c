#define _POSIX_C_SOURCE 200809L
#undef NDEBUG

#include "dustlib_stellar_yields.h"

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

static void Near(double actual, double expected)
{
    assert(fabs(actual - expected) <= 1.0e-12);
}

static DustLibStatus LoadText(const char *contents, bool mass_dependent,
    DustLibStellarYieldTable **table, char *error, size_t error_size)
{
    char path[] = "/tmp/dustlib-stellar-yields-XXXXXX";
    const int descriptor = mkstemp(path);
    assert(descriptor >= 0);
    FILE *file = fdopen(descriptor, "w");
    assert(file);
    assert(fputs(contents, file) >= 0);
    assert(fclose(file) == 0);
    const DustLibStatus result = DustLibLoadStellarYieldTable(path, mass_dependent, table, error, error_size);
    assert(unlink(path) == 0);
    return result;
}

static double LinearIMF(double mass)
{
    return mass;
}

static double NegativeIMF(double mass)
{
    return -mass;
}

static double SalpeterIMF(double mass)
{
    return pow(mass, -2.35);
}

static void TestMassDependent(void)
{
    /* Both metallicity groups have a different set of mass knots. */
    const char *data = "# test fixture\n\n"
        " Z\tmass_msun   silicate carbon sic iron # comment\n"
        "0.03 4 16 8 24 32\n"
        "0.01 3 10 5 15 20\n"
        "0.03 2 8 4 12 16\n"
        "0.01 1 2 1 3 4";
    DustLibStellarYieldTable *table = NULL;
    assert(LoadText(data, true, &table, NULL, 0) == DUSTLIB_OK);

    DustLibStellarYield yield;
    assert(DustLibTryStellarYield(table, 2.5, 0.02, &yield) == DUSTLIB_OK);
    Near(yield.silicate, 9.0);
    Near(yield.carbon, 4.5);
    Near(yield.sic, 13.5);
    Near(yield.iron, 18.0);
    assert(DustLibTryStellarYield(table, 0.5, 0.0, &yield) == DUSTLIB_OK);
    Near(yield.carbon, 1.0);
    assert(DustLibTryStellarYield(table, 9.0, 0.08, &yield) == DUSTLIB_OK);
    Near(yield.carbon, 8.0);

    assert(DustLibTryIntegratedStellarYield(table, 1.0, 4.0, 0.02, LinearIMF, &yield) == DUSTLIB_OK);
    /* The interpolated C yield is 2.5, 3.5, 5.5, 6.5 at m=1,2,3,4. */
    const double expected_carbon = (27.5 + 68.5 + 126.5) / 6.0;
    Near(yield.carbon, expected_carbon);
    Near(yield.silicate, 2.0 * expected_carbon);
    Near(yield.sic, 3.0 * expected_carbon);
    Near(yield.iron, 4.0 * expected_carbon);
    assert(DustLibTryIntegratedStellarYield(table, 1.0, 4.0, 0.02, NegativeIMF, &yield) == DUSTLIB_INVALID_RESULT);
    Near(yield.carbon, expected_carbon);

    DustLibStellarYieldTable *prepared = NULL;
    assert(DustLibPrepareIntegratedStellarYield(table, 1.0, 4.0, NegativeIMF, &prepared) == DUSTLIB_INVALID_RESULT);
    assert(!prepared);
    assert(DustLibPrepareIntegratedStellarYield(table, 1.0, 4.0, LinearIMF, &prepared) == DUSTLIB_OK);
    DustLibFreeStellarYieldTable(table);
    assert(DustLibTryStellarYield(prepared, 0.0, 0.02, &yield) == DUSTLIB_OK);
    Near(yield.carbon, expected_carbon);
    DustLibFreeStellarYieldTable(prepared);
}

static void TestPerExplosion(void)
{
    DustLibStellarYieldTable *table = NULL;
    assert(LoadText("Z silicate carbon sic iron\n0.02 0 0.002 0 0.01\n0.04 0 0 0 0.03\n",
        false, &table, NULL, 0) == DUSTLIB_OK);
    DustLibStellarYield yield;
    assert(DustLibTryStellarYield(table, 0.0, 0.03, &yield) == DUSTLIB_OK);
    Near(yield.carbon, 0.001);
    Near(yield.iron, 0.02);
    assert(DustLibTryIntegratedStellarYield(table, 1.0, 4.0, 0.03, LinearIMF, &yield) == DUSTLIB_INVALID_INPUT);
    Near(yield.iron, 0.02);
    DustLibFreeStellarYieldTable(table);
}

static void TestSparseMassGrid(void)
{
    DustLibStellarYieldTable *table = NULL;
    assert(LoadText("Z mass_msun silicate carbon sic iron\n0.02 20 0 0.01 0 0\n",
        true, &table, NULL, 0) == DUSTLIB_OK);
    DustLibStellarYield yield;
    assert(DustLibTryIntegratedStellarYield(table, 8.0, 100.0, 0.02, SalpeterIMF, &yield) == DUSTLIB_OK);
    const double expected = 0.01 * (pow(8.0, -1.35) - pow(100.0, -1.35)) / 1.35;
    assert(fabs(yield.carbon / expected - 1.0) < 1.0e-8);
    DustLibFreeStellarYieldTable(table);
}

static void TestInvalidTables(void)
{
    const char *const invalid[] = {
        "", "# empty\nZ mass_msun silicate carbon sic iron\n",
        "Z silicate carbon sic iron\n0.02 0 0 0 0\n",
        "Z mass_msun silicate carbon sic iron\n0.02 1 0 0 0 0 1\n",
        "Z mass_msun silicate carbon sic iron\n0.02 1 0 0 0\n",
        "Z mass_msun silicate carbon sic iron\n0.02 1 0 0 nan 0\n",
        "Z mass_msun silicate carbon sic iron\n0.02 1 -1 0 0 0\n",
        "Z mass_msun silicate carbon sic iron\n0.02 0 0 0 0 0\n",
        "Z mass_msun silicate carbon sic iron\n2 1 0 0 0 0\n",
        "Z mass_msun silicate carbon sic iron\n0.02 1 0 0 0 0\n0.020 1 0 0 0 1\n",
    };
    for (size_t i = 0; i < sizeof(invalid) / sizeof(*invalid); ++i) {
        DustLibStellarYieldTable *table = NULL;
        char error[256];
        assert(LoadText(invalid[i], true, &table, error, sizeof(error)) == DUSTLIB_INVALID_INPUT);
        assert(!table);
        assert(strstr(error, "dustlib-stellar-yields"));
    }
}

int main(void)
{
    TestMassDependent();
    TestPerExplosion();
    TestSparseMassGrid();
    TestInvalidTables();
    puts("Stellar dust yield table tests passed");
    return 0;
}
