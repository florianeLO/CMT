/*
 * main_buhlmann.c - Computes nitrogen loading in the 16 ZH-L16C compartments
 *                   along a dive profile.
 *
 * Usage:
 *   bin/buhlmann <coefficient_file> [dt_seconds] < profile.csv > results.csv
 *
 * Input (standard input): CSV with header "time_min,depth_m" giving the
 *   waypoints of the dive; depth varies linearly between two waypoints.
 * Output (standard output): CSV with, at every time step, the depth, the
 *   ambient pressure, the N2 pressure in each compartment, the maximum
 *   gradient factor, the leading compartment and the ceiling depth.
 */
#include <stdio.h>
#include <stdlib.h>
#include "buhlmann.h"

#define MAX_POINTS 1000

static void write_header(void)
{
    printf("time_min,depth_m,p_amb_bar");
    for (int i = 0; i < N_CPT; i++)
        printf(",p_t%d_bar", i + 1);
    printf(",gf_max,leading_cpt,ceiling_m\n");
}

static void write_row(double time, double depth, const Tissues *t, const Coefficients *c)
{
    double p_amb = ambient_pressure(depth);
    double gf_max = -1e9;
    int lead = 0;

    printf("%.4f,%.4f,%.5f", time, depth, p_amb);
    for (int i = 0; i < N_CPT; i++) {
        printf(",%.5f", t->p_t[i]);
        double gf = gradient_factor(c, i, t->p_t[i], p_amb);
        if (gf > gf_max) {
            gf_max = gf;
            lead = i + 1;
        }
    }

    double ceiling_m = (ceiling_pressure(c, t) - P_SURFACE) / BAR_PER_M;
    if (ceiling_m < 0.0)
        ceiling_m = 0.0;
    printf(",%.5f,%d,%.3f\n", gf_max, lead, ceiling_m);
}

int main(int argc, char *argv[])
{
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <coefficient_file> [dt_seconds] < profile.csv > results.csv\n", argv[0]);
        return 1;
    }

    Coefficients coef;
    if (load_coefficients(argv[1], &coef) != 0)
        return 1;

    double dt = (argc >= 3) ? atof(argv[2]) / 60.0 : 10.0 / 60.0; /* output step [min] */
    if (dt <= 0.0) {
        fprintf(stderr, "Error: dt_seconds must be positive\n");
        return 1;
    }

    /* Read the dive profile from standard input */
    double time[MAX_POINTS], depth[MAX_POINTS];
    int n = 0;
    char line[256];
    if (fgets(line, sizeof line, stdin) == NULL) {   /* skip header line */
        fprintf(stderr, "Error: empty profile\n");
        return 1;
    }
    while (n < MAX_POINTS && fgets(line, sizeof line, stdin) != NULL) {
        if (sscanf(line, "%lf,%lf", &time[n], &depth[n]) == 2) {
            if (depth[n] < 0.0 || (n > 0 && time[n] <= time[n - 1])) {
                fprintf(stderr, "Error: invalid waypoint on line %d\n", n + 2);
                return 1;
            }
            n++;
        }
    }
    if (n < 2) {
        fprintf(stderr, "Error: the profile needs at least two waypoints\n");
        return 1;
    }

    /* Simulation */
    Tissues tis;
    init_tissues_surface(&tis);
    write_header();
    write_row(time[0], depth[0], &tis, &coef);

    for (int s = 0; s < n - 1; s++) {
        double rate_m = (depth[s + 1] - depth[s]) / (time[s + 1] - time[s]); /* [m/min] */
        double rate_p = rate_m * BAR_PER_M;                                  /* [bar/min] */
        double t = time[s];

        while (t < time[s + 1] - 1e-9) {
            double h = dt;
            if (t + h > time[s + 1])
                h = time[s + 1] - t;  /* last, shorter step to land on the waypoint */

            double d_start = depth[s] + rate_m * (t - time[s]);
            schreiner_step(&tis, &coef, ambient_pressure(d_start), rate_p, h);
            t += h;
            write_row(t, depth[s] + rate_m * (t - time[s]), &tis, &coef);
        }
    }
    return 0;
}
