/*
 * buhlmann.c - Implementation of the ZH-L16C tissue model (see buhlmann.h).
 */
#include <stdio.h>
#include <math.h>
#include "buhlmann.h"

int load_coefficients(const char *path, Coefficients *c)
{
    FILE *f = fopen(path, "r");
    if (f == NULL) {
        fprintf(stderr, "Error: cannot open coefficient file %s\n", path);
        return -1;
    }

    char line[256];
    int n = 0;
    if (fgets(line, sizeof line, f) == NULL) { /* skip header line */
        fclose(f);
        return -1;
    }
    while (n < N_CPT && fgets(line, sizeof line, f) != NULL) {
        int id;
        if (sscanf(line, "%d,%lf,%lf,%lf", &id, &c->half_time[n], &c->a[n], &c->b[n]) == 4)
            n++;
    }
    fclose(f);

    if (n != N_CPT) {
        fprintf(stderr, "Error: expected %d compartments in %s, found %d\n", N_CPT, path, n);
        return -1;
    }
    return 0;
}

double ambient_pressure(double depth_m)
{
    return P_SURFACE + BAR_PER_M * depth_m;
}

double inspired_pn2(double p_amb)
{
    /* Air in the lungs is saturated with water vapour, which dilutes the nitrogen */
    return F_N2_AIR * (p_amb - P_H2O);
}

void init_tissues_surface(Tissues *t)
{
    for (int i = 0; i < N_CPT; i++)
        t->p_t[i] = inspired_pn2(P_SURFACE);
}

void haldane_step(Tissues *t, const Coefficients *c, double p_amb, double dt_min)
{
    double p_i = inspired_pn2(p_amb);
    for (int i = 0; i < N_CPT; i++) {
        double k = log(2.0) / c->half_time[i];   /* rate constant [1/min] */
        t->p_t[i] = p_i + (t->p_t[i] - p_i) * exp(-k * dt_min);
    }
}

void schreiner_step(Tissues *t, const Coefficients *c, double p_amb_start,
                    double rate_bar_per_min, double dt_min)
{
    if (rate_bar_per_min == 0.0) {
        haldane_step(t, c, p_amb_start, dt_min);
        return;
    }

    double p_i0 = inspired_pn2(p_amb_start);  /* inspired N2 at start of step [bar] */
    double r = F_N2_AIR * rate_bar_per_min;   /* rate of change of inspired N2 [bar/min] */
    for (int i = 0; i < N_CPT; i++) {
        double k = log(2.0) / c->half_time[i];
        t->p_t[i] = p_i0 + r * (dt_min - 1.0 / k)
                  - (p_i0 - t->p_t[i] - r / k) * exp(-k * dt_min);
    }
}

double m_value(const Coefficients *c, int i, double p_amb)
{
    return p_amb / c->b[i] + c->a[i];
}

double gradient_factor(const Coefficients *c, int i, double p_t, double p_amb)
{
    return (p_t - p_amb) / (m_value(c, i, p_amb) - p_amb);
}

double ceiling_pressure(const Coefficients *c, const Tissues *t)
{
    double p_ceil = 0.0;
    for (int i = 0; i < N_CPT; i++) {
        double p_tol = (t->p_t[i] - c->a[i]) * c->b[i]; /* tolerated ambient pressure */
        if (p_tol > p_ceil)
            p_ceil = p_tol;
    }
    return p_ceil;
}
