#include "dustlib_stellar_yields.h"

#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum Material { SILICATE, CARBON, SIC, IRON, MATERIALS };

typedef struct {
    double mass[MATERIALS];
} Yield;

typedef struct {
    double z;
    double mass;
    Yield yield;
    size_t line;
} Row;

typedef struct {
    double z;
    size_t first;
    size_t end;
} MetallicityGroup;

struct DustLibStellarYieldTable {
    bool mass_dependent;
    Row *rows;
    MetallicityGroup *groups;
    size_t group_count;
};

/* Up to six fields and one extra slot to detect a surplus column. */
enum { MAX_COLUMNS = 6, LINE_SIZE = 4096 };

static void ReportError(char *error, size_t error_size, const char *path, size_t line,
    const char *message)
{
    if (!error || error_size == 0)
        return;
    if (line > 0)
        snprintf(error, error_size, "%s:%zu: %s", path, line, message);
    else
        snprintf(error, error_size, "%s: %s", path, message);
}

static size_t Split(char *line, char *fields[MAX_COLUMNS + 1])
{
    char *comment = strchr(line, '#');
    if (comment)
        *comment = '\0';
    size_t count = 0;
    char *cursor = line;
    while (*cursor && count <= MAX_COLUMNS) {
        while (isspace((unsigned char)*cursor))
            ++cursor;
        if (!*cursor)
            break;
        fields[count++] = cursor;
        while (*cursor && !isspace((unsigned char)*cursor))
            ++cursor;
        if (*cursor)
            *cursor++ = '\0';
    }
    return count;
}

static bool MatchesHeader(char *fields[], size_t count, bool mass_dependent)
{
    static const char *const names[] = {"Z", "mass_msun", "silicate", "carbon", "sic", "iron"};
    if (count != (mass_dependent ? MAX_COLUMNS : MAX_COLUMNS - 1) || strcmp(fields[0], names[0]))
        return false;
    const size_t offset = mass_dependent ? 0 : 1;
    for (size_t i = 1; i < count; ++i) {
        if (strcmp(fields[i], names[i + offset]))
            return false;
    }
    return true;
}

static bool ParseNumber(const char *field, double *value)
{
    char *end;
    errno = 0;
    const double parsed = strtod(field, &end);
    if (end == field || *end || !isfinite(parsed) || parsed < 0.0 ||
        (errno == ERANGE && parsed == 0.0))
        return false;
    *value = parsed;
    return true;
}

static bool ParseRow(char *fields[], size_t count, bool mass_dependent, Row *row)
{
    if (count != (mass_dependent ? MAX_COLUMNS : MAX_COLUMNS - 1) ||
        !ParseNumber(fields[0], &row->z) || row->z > 1.0)
        return false;
    size_t column = 1;
    if (mass_dependent && (!ParseNumber(fields[column++], &row->mass) || row->mass <= 0.0))
        return false;
    for (size_t i = 0; i < MATERIALS; ++i) {
        if (!ParseNumber(fields[column++], &row->yield.mass[i]))
            return false;
    }
    return true;
}

static int CompareRows(const void *a, const void *b)
{
    const Row *first = a;
    const Row *second = b;
    if (first->z != second->z)
        return first->z < second->z ? -1 : 1;
    if (first->mass != second->mass)
        return first->mass < second->mass ? -1 : 1;
    return 0;
}

static bool AppendRow(Row row, Row **rows, size_t count, size_t *capacity)
{
    if (count == *capacity) {
        if (*capacity > SIZE_MAX / sizeof(**rows) / 2)
            return false;
        const size_t next = *capacity ? 2 * *capacity : 16;
        Row *expanded = realloc(*rows, next * sizeof(*expanded));
        if (!expanded)
            return false;
        *rows = expanded;
        *capacity = next;
    }
    (*rows)[count] = row;
    return true;
}

/* These are small input tables. A bounded line reader also detects embedded
 * NUL bytes, which would otherwise hide malformed trailing fields. */
static int ReadLine(FILE *file, char line[LINE_SIZE])
{
    size_t length = 0;
    int c;
    while ((c = fgetc(file)) != EOF && c != '\n') {
        if (c == '\0' || length == LINE_SIZE - 1)
            return -1;
        line[length++] = (char)c;
    }
    line[length] = '\0';
    return c == EOF && length == 0 ? 0 : 1;
}

static DustLibStatus ReadRows(FILE *file, bool mass_dependent, const char *path,
    Row **rows, size_t *count, char *error, size_t error_size)
{
    bool found_header = false;
    size_t line_number = 0;
    size_t capacity = 0;
    char line[LINE_SIZE];
    int read;
    while ((read = ReadLine(file, line)) > 0) {
        ++line_number;
        char *fields[MAX_COLUMNS + 1];
        const size_t fields_count = Split(line, fields);
        if (!fields_count)
            continue;
        if (!found_header) {
            if (!MatchesHeader(fields, fields_count, mass_dependent)) {
                const char *expected = mass_dependent ?
                    "expected header Z mass_msun silicate carbon sic iron" :
                    "expected header Z silicate carbon sic iron";
                ReportError(error, error_size, path, line_number, expected);
                return DUSTLIB_INVALID_INPUT;
            }
            found_header = true;
            continue;
        }
        Row row = {.line = line_number};
        if (!ParseRow(fields, fields_count, mass_dependent, &row)) {
            ReportError(error, error_size, path, line_number, "invalid yield row");
            return DUSTLIB_INVALID_INPUT;
        }
        if (!AppendRow(row, rows, *count, &capacity)) {
            ReportError(error, error_size, path, line_number, "cannot allocate yield rows");
            return DUSTLIB_INITIALIZATION_FAILED;
        }
        ++*count;
    }
    if (read < 0 || ferror(file)) {
        ReportError(error, error_size, path, line_number + 1,
            read < 0 ? "line too long or contains a NUL byte" : "cannot read yield table");
        return read < 0 ? DUSTLIB_INVALID_INPUT : DUSTLIB_INITIALIZATION_FAILED;
    }
    if (!*count) {
        ReportError(error, error_size, path, 0, "yield table has no rows");
        return DUSTLIB_INVALID_INPUT;
    }
    return DUSTLIB_OK;
}

DustLibStatus DustLibLoadStellarYieldTable(const char *path, bool mass_dependent,
    DustLibStellarYieldTable **table, char *error, size_t error_size)
{
    if (error && error_size)
        *error = '\0';
    if (!path || !*path || !table) {
        ReportError(error, error_size, path && *path ? path : "yield table", 0, "invalid input");
        return DUSTLIB_INVALID_INPUT;
    }

    FILE *file = fopen(path, "r");
    if (!file) {
        ReportError(error, error_size, path, 0, strerror(errno));
        return DUSTLIB_INITIALIZATION_FAILED;
    }
    Row *rows = NULL;
    size_t count = 0;
    DustLibStatus status = ReadRows(file, mass_dependent, path, &rows, &count, error, error_size);
    fclose(file);
    if (status != DUSTLIB_OK) {
        free(rows);
        return status;
    }

    qsort(rows, count, sizeof(*rows), CompareRows);
    size_t group_count = 1;
    for (size_t i = 1; i < count; ++i) {
        if (rows[i].z != rows[i - 1].z)
            ++group_count;
        else if (rows[i].mass == rows[i - 1].mass) {
            ReportError(error, error_size, path, rows[i].line, "duplicate table coordinates");
            free(rows);
            return DUSTLIB_INVALID_INPUT;
        }
    }

    DustLibStellarYieldTable *loaded = malloc(sizeof(*loaded));
    MetallicityGroup *groups = malloc(group_count * sizeof(*groups));
    if (!loaded || !groups) {
        ReportError(error, error_size, path, 0, "cannot allocate yield table");
        free(loaded);
        free(groups);
        free(rows);
        return DUSTLIB_INITIALIZATION_FAILED;
    }

    size_t group = 0;
    size_t first = 0;
    for (size_t i = 1; i < count; ++i) {
        if (rows[i].z != rows[first].z) {
            groups[group++] = (MetallicityGroup){rows[first].z, first, i};
            first = i;
        }
    }
    groups[group] = (MetallicityGroup){rows[first].z, first, count};
    *loaded = (DustLibStellarYieldTable){mass_dependent, rows, groups, group_count};
    *table = loaded;
    return DUSTLIB_OK;
}

void DustLibFreeStellarYieldTable(DustLibStellarYieldTable *table)
{
    if (!table)
        return;
    free(table->groups);
    free(table->rows);
    free(table);
}

static bool ValidMetallicity(double z)
{
    return isfinite(z) && z >= 0.0 && z <= 1.0;
}

static DustLibStellarYield PublicYield(Yield yield)
{
    return (DustLibStellarYield){.silicate = yield.mass[SILICATE], .carbon = yield.mass[CARBON],
        .sic = yield.mass[SIC], .iron = yield.mass[IRON]};
}

static Yield Interpolate(Yield lower, Yield upper, double upper_weight)
{
    Yield result;
    for (size_t i = 0; i < MATERIALS; ++i)
        result.mass[i] = (1.0 - upper_weight) * lower.mass[i] + upper_weight * upper.mass[i];
    return result;
}

typedef struct {
    MetallicityGroup lower;
    MetallicityGroup upper;
    double upper_weight;
} GroupBracket;

static GroupBracket BracketMetallicity(const DustLibStellarYieldTable *table, double z)
{
    size_t first = 0;
    size_t end = table->group_count;
    while (first < end) {
        const size_t mid = first + (end - first) / 2;
        if (table->groups[mid].z < z)
            first = mid + 1;
        else
            end = mid;
    }
    if (first == table->group_count)
        --first;
    const MetallicityGroup upper = table->groups[first];
    if (first == 0 || upper.z <= z)
        return (GroupBracket){upper, upper, 0.0};
    const MetallicityGroup lower = table->groups[first - 1];
    return (GroupBracket){lower, upper, (z - lower.z) / (upper.z - lower.z)};
}

static size_t FirstMassAbove(const Row *rows, MetallicityGroup group, double mass)
{
    size_t first = group.first;
    size_t end = group.end;
    while (first < end) {
        const size_t mid = first + (end - first) / 2;
        if (rows[mid].mass <= mass)
            first = mid + 1;
        else
            end = mid;
    }
    return first;
}

static Yield YieldInGroup(const Row *rows, MetallicityGroup group, double mass)
{
    const size_t upper = FirstMassAbove(rows, group, mass);
    if (upper == group.first)
        return rows[group.first].yield;
    if (upper == group.end)
        return rows[group.end - 1].yield;
    const Row *lower = &rows[upper - 1];
    return Interpolate(lower->yield, rows[upper].yield,
        (mass - lower->mass) / (rows[upper].mass - lower->mass));
}

static Yield YieldAtMass(const Row *rows, GroupBracket bracket, double mass)
{
    const Yield lower = YieldInGroup(rows, bracket.lower, mass);
    if (bracket.upper_weight == 0.0)
        return lower;
    return Interpolate(lower, YieldInGroup(rows, bracket.upper, mass), bracket.upper_weight);
}

DustLibStatus DustLibTryStellarYield(const DustLibStellarYieldTable *table, double mass,
    double z, DustLibStellarYield *yield)
{
    if (!table || !yield || !ValidMetallicity(z) ||
        (table->mass_dependent && (!isfinite(mass) || mass <= 0.0)))
        return DUSTLIB_INVALID_INPUT;
    const GroupBracket bracket = BracketMetallicity(table, z);
    *yield = PublicYield(YieldAtMass(table->rows, bracket, table->mass_dependent ? mass : 0.0));
    return DUSTLIB_OK;
}

static bool AddInterval(Yield *total, double left, double width, Yield left_yield,
    Yield right_yield, double (*imf)(double))
{
    /* The same four-point Gauss–Legendre rule as for the built-in AGB table. */
    static const double nodes[] = {0.06943184420297371, 0.33000947820757187,
        0.6699905217924281, 0.9305681557970262};
    static const double weights[] = {0.17392742256872693, 0.32607257743127307,
        0.32607257743127307, 0.17392742256872693};

    double left_weight = 0.0;
    double right_weight = 0.0;
    for (size_t i = 0; i < sizeof(nodes) / sizeof(*nodes); ++i) {
        const double number_density = imf(left + nodes[i] * width);
        if (!isfinite(number_density) || number_density < 0.0)
            return false;
        const double count = weights[i] * number_density;
        left_weight += count * (1.0 - nodes[i]);
        right_weight += count * nodes[i];
    }
    for (size_t i = 0; i < MATERIALS; ++i) {
        total->mass[i] += width * (left_weight * left_yield.mass[i] + right_weight * right_yield.mass[i]);
        if (!isfinite(total->mass[i]))
            return false;
    }
    return true;
}

static bool ValidIntegration(const DustLibStellarYieldTable *table, double mass_lower,
    double mass_upper, double (*imf)(double))
{
    return table && table->mass_dependent && imf && isfinite(mass_lower) &&
        isfinite(mass_upper) && mass_lower >= 0.0 && mass_upper >= mass_lower;
}

static bool Integrate(const Row *rows, GroupBracket bracket, double mass_lower,
    double mass_upper, double (*imf)(double), Yield *yield)
{
    double left = mass_lower;
    Yield left_yield = YieldAtMass(rows, bracket, left);
    size_t lower_knot = FirstMassAbove(rows, bracket.lower, left);
    size_t upper_knot = FirstMassAbove(rows, bracket.upper, left);
    Yield total = {0};
    while (left < mass_upper) {
        /* A wide interval can have a constant yield and a steep IMF, as
         * outside a table edge. Bound each quadrature interval accordingly. */
        double right = fmin(mass_upper, left + fmax(0.125, 0.25 * left));
        if (lower_knot < bracket.lower.end)
            right = fmin(right, rows[lower_knot].mass);
        if (upper_knot < bracket.upper.end)
            right = fmin(right, rows[upper_knot].mass);

        const Yield right_yield = YieldAtMass(rows, bracket, right);
        if (!AddInterval(&total, left, right - left, left_yield, right_yield, imf))
            return false;
        if (lower_knot < bracket.lower.end && rows[lower_knot].mass == right)
            ++lower_knot;
        if (upper_knot < bracket.upper.end && rows[upper_knot].mass == right)
            ++upper_knot;
        left = right;
        left_yield = right_yield;
    }
    *yield = total;
    return true;
}

DustLibStatus DustLibTryIntegratedStellarYield(const DustLibStellarYieldTable *table,
    double mass_lower, double mass_upper, double z, double (*imf)(double),
    DustLibStellarYield *yield)
{
    if (!yield || !ValidMetallicity(z) || !ValidIntegration(table, mass_lower, mass_upper, imf))
        return DUSTLIB_INVALID_INPUT;
    const GroupBracket bracket = BracketMetallicity(table, z);
    Yield result;
    if (!Integrate(table->rows, bracket, mass_lower, mass_upper, imf, &result))
        return DUSTLIB_INVALID_RESULT;
    *yield = PublicYield(result);
    return DUSTLIB_OK;
}

DustLibStatus DustLibPrepareIntegratedStellarYield(const DustLibStellarYieldTable *table,
    double mass_lower, double mass_upper, double (*imf)(double),
    DustLibStellarYieldTable **integrated)
{
    if (!integrated || !ValidIntegration(table, mass_lower, mass_upper, imf))
        return DUSTLIB_INVALID_INPUT;

    const size_t count = table->group_count;
    DustLibStellarYieldTable *prepared = malloc(sizeof(*prepared));
    if (!prepared)
        return DUSTLIB_INITIALIZATION_FAILED;
    *prepared = (DustLibStellarYieldTable){.rows = calloc(count, sizeof(*prepared->rows)),
        .groups = malloc(count * sizeof(*prepared->groups)), .group_count = count};
    if (!prepared->rows || !prepared->groups) {
        DustLibFreeStellarYieldTable(prepared);
        return DUSTLIB_INITIALIZATION_FAILED;
    }
    for (size_t i = 0; i < count; ++i) {
        const MetallicityGroup group = table->groups[i];
        const GroupBracket bracket = {group, group, 0.0};
        prepared->rows[i].z = group.z;
        prepared->groups[i] = (MetallicityGroup){group.z, i, i + 1};
        if (!Integrate(table->rows, bracket, mass_lower, mass_upper, imf, &prepared->rows[i].yield)) {
            DustLibFreeStellarYieldTable(prepared);
            return DUSTLIB_INVALID_RESULT;
        }
    }
    *integrated = prepared;
    return DUSTLIB_OK;
}
